#' Specify a Normal–Inverse-Gamma conjugate prior for AR/X or SETAR/X
#'
#' @param order Integer autoregressive order between 1 and 12.
#' @param n_xreg Nonnegative integer number of exogenous predictors.
#' @param intercept_var,ar_var,xreg_var Positive diagonal prior variance
#'   scaling factors in `C0` for the intercept, AR lags, and exogenous slopes.
#' @param a0,b0 Positive Inverse-Gamma shape and rate hyperparameters for the
#'   innovation variance `sigma2 ~ InvGamma(a0, b0)` (mean `b0 / (a0 - 1)` for
#'   `a0 > 1`).
#' @param m0 Optional prior mean vector of length `1 + order + n_xreg`. Defaults
#'   to zero.
#' @param C0 Optional symmetric positive definite prior covariance scaling
#'   matrix of dimension `1 + order + n_xreg`. When supplied, overrides
#'   `intercept_var`, `ar_var`, and `xreg_var`.
#' @return An object of class `nig_prior`.
#' @export
nig_prior <- function(
  order,
  n_xreg = 0L,
  intercept_var = 100,
  ar_var = 10,
  xreg_var = 10,
  a0 = 2,
  b0 = 25,
  m0 = NULL,
  C0 = NULL
) {
  if (
    !is.numeric(order) ||
      length(order) != 1L ||
      !is.finite(order) ||
      order != floor(order) ||
      order < 1L ||
      order > 12L
  ) {
    stop("order must be an integer between 1 and 12.", call. = FALSE)
  }
  if (
    !is.numeric(n_xreg) ||
      length(n_xreg) != 1L ||
      !is.finite(n_xreg) ||
      n_xreg != floor(n_xreg) ||
      n_xreg < 0L
  ) {
    stop("n_xreg must be a nonnegative integer.", call. = FALSE)
  }
  order <- as.integer(order)
  n_xreg <- as.integer(n_xreg)
  d <- 1L + order + n_xreg
  coef_names <- c(
    "intercept",
    paste0("ar", seq_len(order)),
    if (n_xreg) paste0("x", seq_len(n_xreg))
  )

  check_pos_scalar <- function(x, label) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
      stop(label, " must be a positive finite scalar.", call. = FALSE)
    }
  }
  check_pos_scalar(a0, "a0")
  check_pos_scalar(b0, "b0")

  if (is.null(m0)) {
    m0 <- rep(0, d)
  } else if (!is.numeric(m0) || length(m0) != d || any(!is.finite(m0))) {
    stop("m0 must be a finite numeric vector of length ", d, ".", call. = FALSE)
  }
  m0 <- as.numeric(m0)
  names(m0) <- coef_names

  if (is.null(C0)) {
    check_pos_scalar(intercept_var, "intercept_var")
    check_pos_scalar(ar_var, "ar_var")
    check_pos_scalar(xreg_var, "xreg_var")
    C0_diag <- c(
      intercept_var,
      rep(ar_var, order),
      if (n_xreg) rep(xreg_var, n_xreg)
    )
    R0 <- diag(1 / sqrt(C0_diag), nrow = d, ncol = d)
  } else {
    if (
      !is.matrix(C0) ||
        !is.numeric(C0) ||
        !identical(as.integer(dim(C0)), c(d, d)) ||
        any(!is.finite(C0)) ||
        max(abs(C0 - t(C0))) > 1e-10
    ) {
      stop("C0 must be a finite symmetric d x d matrix.", call. = FALSE)
    }
    chol_c0 <- tryCatch(chol(C0), error = function(e) NULL)
    if (is.null(chol_c0)) {
      stop("C0 must be positive definite.", call. = FALSE)
    }
    R0 <- chol(chol2inv(chol_c0))
    C0_diag <- diag(C0)
  }

  structure(
    list(
      m0 = m0,
      R0 = unname(R0),
      C0_diag = as.numeric(C0_diag),
      a0 = as.numeric(a0),
      b0 = as.numeric(b0),
      order = order,
      n_xreg = n_xreg,
      d = d,
      coef_names = coef_names
    ),
    class = "nig_prior"
  )
}

#' Update a Normal–Inverse-Gamma conjugate posterior from centered QR statistics
#'
#' @param stats An object from [gaussian_ar_stats()], or `NULL` for zero new
#'   observations.
#' @param prior An object from [nig_prior()] or a previous `nig_posterior`.
#' @param transformation Either `"identity"` or `"softplus"`. Log-Gaussian
#'   Bayesian inference is excluded by protocol.
#' @param scale Positive finite softplus scale for `"softplus"`, or `NULL` for
#'   `"identity"`.
#' @param log_jacobian Precomputed sum of original-scale log-Jacobians for the
#'   observations in `stats`.
#' @return An object of class `nig_posterior`.
#' @details Uses centered QR stacking without matrix inversion so batch fits
#'   and sequential updates yield identical Cholesky precision factors `R`
#'   and posterior hyperparameters `(m, a, b)`.
#' @export
nig_posterior_from_stats <- function(
  stats,
  prior,
  transformation = c("identity", "softplus"),
  scale = NULL,
  log_jacobian = 0
) {
  if (
    is.character(transformation) &&
      length(transformation) == 1L &&
      identical(transformation, "log")
  ) {
    stop(
      "Log-Gaussian Bayesian inference is excluded by experimental protocol.",
      call. = FALSE
    )
  }
  transformation <- match.arg(transformation)
  check_glucose_scale(transformation, scale)
  if (
    !is.numeric(log_jacobian) ||
      length(log_jacobian) != 1L ||
      !is.finite(log_jacobian)
  ) {
    stop("log_jacobian must be a finite numeric scalar.", call. = FALSE)
  }

  if (inherits(prior, "nig_posterior")) {
    if (
      prior$transformation != transformation ||
        !isTRUE(all.equal(prior$scale, scale, tolerance = 1e-12))
    ) {
      stop(
        "Sequential posterior update must preserve transformation and softplus scale.",
        call. = FALSE
      )
    }
    m0 <- prior$m
    R0 <- prior$R
    a0 <- prior$a
    b0 <- prior$b
    order <- prior$order
    n_xreg <- prior$n_xreg
    d <- prior$d
    coef_names <- prior$coef_names
    prev_n <- prior$n
    prev_latent_ml <- prior$latent_log_marginal_likelihood
    prev_jac <- prior$log_jacobian
  } else if (inherits(prior, "nig_prior")) {
    m0 <- prior$m0
    R0 <- prior$R0
    a0 <- prior$a0
    b0 <- prior$b0
    order <- prior$order
    n_xreg <- prior$n_xreg
    d <- prior$d
    coef_names <- prior$coef_names
    prev_n <- 0L
    prev_latent_ml <- 0
    prev_jac <- 0
  } else {
    stop("prior must be a nig_prior or nig_posterior object.", call. = FALSE)
  }

  if (is.null(stats)) {
    m_n <- m0
    R_n <- R0
    a_n <- a0
    b_n <- b0
    n_add <- 0L
    step_latent_ml <- 0
  } else {
    if (
      !inherits(stats, "gaussian_ar_stats") ||
        stats$order != order ||
        stats$n_xreg != n_xreg
    ) {
      stop("stats dimensions must match prior order and n_xreg.", call. = FALSE)
    }
    n_add <- as.integer(stats$n)
    width <- order + n_xreg
    data_aug <- rbind(
      cbind(0, stats$factor),
      sqrt(n_add) * c(1, stats$center)
    )
    stacked <- rbind(
      cbind(R0, as.vector(R0 %*% m0)),
      data_aug
    )
    R_full <- unname(qr.R(qr(stacked, tol = 0)))
    R_n <- R_full[seq_len(d), seq_len(d), drop = FALSE]
    r_n <- R_full[seq_len(d), d + 1L]
    sgn <- ifelse(diag(R_n) < 0, -1, 1)
    R_n <- sweep(R_n, 1L, sgn, "*")
    r_n <- r_n * sgn
    s_n <- if (nrow(R_full) > d) R_full[d + 1L, d + 1L] else 0

    m_n <- as.vector(backsolve(R_n, r_n))
    names(m_n) <- coef_names
    a_n <- a0 + n_add / 2
    b_n <- b0 + 0.5 * s_n^2
    step_latent_ml <- -0.5 *
      n_add *
      log(2 * pi) +
      sum(log(abs(diag(R0)))) -
      sum(log(abs(diag(R_n)))) +
      a0 * log(b0) -
      a_n * log(b_n) +
      lgamma(a_n) -
      lgamma(a0)
  }

  df <- 2 * a_n
  mean_s2 <- if (a_n > 1) b_n / (a_n - 1) else NA_real_
  sd_s2 <- if (a_n > 2) b_n / ((a_n - 1) * sqrt(a_n - 2)) else NA_real_

  companion <- matrix(0, order, order)
  companion[1L, ] <- m_n[1L + seq_len(order)]
  if (order > 1L) {
    companion[cbind(2:order, 1:(order - 1L))] <- 1
  }
  spectral_radius <- max(Mod(eigen(companion, only.values = TRUE)$values))
  stable <- spectral_radius < 1 - 1e-10
  latent_ml <- prev_latent_ml + step_latent_ml
  total_jac <- prev_jac + log_jacobian

  structure(
    list(
      m = m_n,
      R = R_n,
      a = a_n,
      b = b_n,
      df = df,
      n = prev_n + n_add,
      order = order,
      n_xreg = n_xreg,
      d = d,
      coef_names = coef_names,
      transformation = transformation,
      scale = scale,
      log_jacobian = total_jac,
      latent_log_marginal_likelihood = latent_ml,
      log_marginal_likelihood = latent_ml + total_jac,
      posterior_mean_sigma2 = mean_s2,
      posterior_sd_sigma2 = sd_s2,
      posterior_mean_spectral_radius = spectral_radius,
      posterior_mean_stable = stable,
      eligible = is.finite(latent_ml) &&
        is.finite(b_n) &&
        b_n > 0 &&
        all(is.finite(m_n)) &&
        all(diag(R_n) > 0),
      failure_reason = ""
    ),
    class = "nig_posterior"
  )
}

#' Fit a conjugate Normal–Inverse-Gamma AR/X posterior from observations
#'
#' @inheritParams fit_transformed_gaussian_ar
#' @param prior Optional [nig_prior()] (or previous `nig_posterior`); defaults
#'   to [nig_prior()] with package defaults.
#' @return A `nig_posterior` object from [nig_posterior_from_stats()].
#' @export
fit_nig_ar <- function(
  response,
  lags,
  xreg = NULL,
  prior = NULL,
  transformation = c("identity", "softplus"),
  scale = NULL
) {
  if (
    is.character(transformation) &&
      length(transformation) == 1L &&
      identical(transformation, "log")
  ) {
    stop(
      "Log-Gaussian Bayesian inference is excluded by experimental protocol.",
      call. = FALSE
    )
  }
  transformation <- match.arg(transformation)
  check_glucose_scale(transformation, scale)
  if (!is.numeric(response) || !length(response) || any(!is.finite(response))) {
    stop("response must be a nonempty finite numeric vector.", call. = FALSE)
  }
  check_ar_matrix(lags, length(response), "lags")
  n_xreg <- if (is.null(xreg)) 0L else ncol(xreg)
  if (is.null(prior)) {
    prior <- nig_prior(ncol(lags), n_xreg)
  }
  resp_z <- transform_glucose(response, transformation, scale)
  lags_z <- transform_glucose(lags, transformation, scale)
  stats <- gaussian_ar_stats(resp_z, lags_z, xreg)
  log_jac <- sum(glucose_log_jacobian(response, transformation, scale))
  nig_posterior_from_stats(
    stats = stats,
    prior = prior,
    transformation = transformation,
    scale = scale,
    log_jacobian = log_jac
  )
}

#' Sequentially update a Normal–Inverse-Gamma posterior with new transitions
#'
#' @param posterior A `nig_posterior` object.
#' @param stats An object returned by [gaussian_ar_stats()] (or `NULL`).
#' @param log_jacobian Sum of original-scale log-Jacobians for `stats`.
#' @return An updated `nig_posterior` object matching the equivalent batch fit.
#' @export
update_nig_posterior_stats <- function(posterior, stats, log_jacobian = 0) {
  if (!inherits(posterior, "nig_posterior")) {
    stop("posterior must be a nig_posterior object.", call. = FALSE)
  }
  nig_posterior_from_stats(
    stats = stats,
    prior = posterior,
    transformation = posterior$transformation,
    scale = posterior$scale,
    log_jacobian = log_jacobian
  )
}

#' @rdname update_nig_posterior_stats
#' @inheritParams fit_nig_ar
#' @export
update_nig_posterior <- function(posterior, response, lags, xreg = NULL) {
  if (!inherits(posterior, "nig_posterior")) {
    stop("posterior must be a nig_posterior object.", call. = FALSE)
  }
  fit_nig_ar(
    response = response,
    lags = lags,
    xreg = xreg,
    prior = posterior,
    transformation = posterior$transformation,
    scale = posterior$scale
  )
}

#' Fit regime-specific conjugate Normal–Inverse-Gamma posteriors for SETAR/X
#'
#' @inheritParams fit_velocity_setar
#' @param priors Optional list of three [nig_prior()] (or `nig_posterior`)
#'   objects matching `orders` and `xreg`. Defaults to standard [nig_prior()]
#'   per regime.
#' @param transformation Either `"identity"` or `"softplus"`.
#' @return A list of class `nig_velocity_setar_posterior`.
#' @export
fit_nig_velocity_setar <- function(
  response,
  lags,
  orders,
  xreg = NULL,
  priors = NULL,
  transformation = c("identity", "softplus"),
  scale = NULL
) {
  if (
    is.character(transformation) &&
      length(transformation) == 1L &&
      identical(transformation, "log")
  ) {
    stop(
      "Log-Gaussian Bayesian inference is excluded by experimental protocol.",
      call. = FALSE
    )
  }
  transformation <- match.arg(transformation)
  validated <- validate_setar_inputs(
    response = response,
    lags = lags,
    orders = orders,
    xreg = xreg,
    transformation = transformation,
    scale = scale,
    tolerance = 1e-10,
    condition_limit = Inf
  )
  orders <- validated$orders
  n_xreg <- validated$n_xreg
  if (is.null(priors)) {
    priors <- lapply(orders, function(p) nig_prior(p, n_xreg))
  } else if (length(priors) != 3L) {
    stop(
      "priors must be a list of three regime priors/posteriors.",
      call. = FALSE
    )
  }

  regime <- velocity_regime((lags[, 1L] - lags[, 4L]) / 15)
  resp_z <- transform_glucose(response, transformation, scale)
  lags_z <- transform_glucose(
    lags[, seq_len(max(orders)), drop = FALSE],
    transformation,
    scale
  )
  resp_jac <- glucose_log_jacobian(response, transformation, scale)

  regime_posts <- lapply(1:3, function(r) {
    idx <- which(regime == r)
    if (length(idx)) {
      stats_r <- gaussian_ar_stats(
        resp_z[idx],
        lags_z[idx, seq_len(orders[r]), drop = FALSE],
        xreg = if (!is.null(xreg)) xreg[idx, , drop = FALSE] else NULL
      )
      jac_r <- sum(resp_jac[idx])
    } else {
      stats_r <- NULL
      jac_r <- 0
    }
    nig_posterior_from_stats(
      stats = stats_r,
      prior = priors[[r]],
      transformation = transformation,
      scale = scale,
      log_jacobian = jac_r
    )
  })
  assemble_nig_velocity_setar(
    regime_posteriors = regime_posts,
    orders = orders,
    n_xreg = n_xreg,
    transformation = transformation,
    scale = scale
  )
}

assemble_nig_velocity_setar <- function(
  regime_posteriors,
  orders,
  n_xreg,
  transformation,
  scale
) {
  eligible <- all(vapply(regime_posteriors, `[[`, logical(1), "eligible"))
  n_by_regime <- vapply(regime_posteriors, `[[`, integer(1), "n")
  df_by_regime <- vapply(regime_posteriors, `[[`, numeric(1), "df")
  latent_ml <- sum(vapply(
    regime_posteriors,
    `[[`,
    numeric(1),
    "latent_log_marginal_likelihood"
  ))
  log_jac <- sum(vapply(regime_posteriors, `[[`, numeric(1), "log_jacobian"))
  structure(
    list(
      regimes = regime_posteriors,
      orders = as.integer(orders),
      n_xreg = as.integer(n_xreg),
      n = sum(n_by_regime),
      n_by_regime = as.integer(n_by_regime),
      df_by_regime = df_by_regime,
      min_df = min(df_by_regime),
      transformation = transformation,
      scale = scale,
      log_jacobian = log_jac,
      latent_log_marginal_likelihood = latent_ml,
      log_marginal_likelihood = latent_ml + log_jac,
      eligible = eligible,
      failure_reason = ""
    ),
    class = "nig_velocity_setar_posterior"
  )
}

#' Sample exact parameter draws from a Normal–Inverse-Gamma distribution
#'
#' @param posterior A `nig_posterior` or `nig_prior` object.
#' @param nsim Positive integer number of posterior draws.
#' @param seed Optional integer seed for a local `L'Ecuyer-CMRG` stream.
#'   Draws are generated by row so larger `nsim` nest smaller `nsim` identically.
#' @return A list with `beta` (`nsim x d` matrix), `sigma2`, `sigma`, `nsim`,
#'   and `seed`.
#' @export
draw_nig_posterior <- function(posterior, nsim, seed = NULL) {
  if (inherits(posterior, "nig_prior")) {
    m <- posterior$m0
    R <- posterior$R0
    a <- posterior$a0
    b <- posterior$b0
    d <- posterior$d
    nms <- posterior$coef_names
  } else if (inherits(posterior, "nig_posterior")) {
    m <- posterior$m
    R <- posterior$R
    a <- posterior$a
    b <- posterior$b
    d <- posterior$d
    nms <- posterior$coef_names
  } else {
    stop(
      "posterior must be a nig_posterior or nig_prior object.",
      call. = FALSE
    )
  }
  check_step_count(nsim, "nsim", 1L)
  nsim <- as.integer(nsim)
  if (!is.null(seed)) {
    if (
      !is.numeric(seed) ||
        length(seed) != 1L ||
        !is.finite(seed) ||
        seed != floor(seed) ||
        abs(seed) > .Machine$integer.max
    ) {
      stop("seed must be NULL or a finite integer.", call. = FALSE)
    }
    withr::local_seed(
      seed,
      .rng_kind = "L'Ecuyer-CMRG",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    )
  }
  # Generate all d + 1 uniforms per draw row-by-row so larger nsim strictly
  # nests both sigma2 and beta of smaller nsim draws bit-for-bit.
  u_all <- matrix(
    stats::runif(nsim * (d + 1L)),
    nrow = nsim,
    ncol = d + 1L,
    byrow = TRUE
  )
  sigma2 <- 1 / stats::qgamma(u_all[, 1L], shape = a, rate = b)
  sigma <- sqrt(sigma2)
  z_mat <- stats::qnorm(u_all[, -1L, drop = FALSE])
  delta <- t(backsolve(R, t(z_mat)))
  beta <- sweep(delta * sigma, 2L, m, "+")
  colnames(beta) <- nms
  list(
    beta = beta,
    sigma2 = sigma2,
    sigma = sigma,
    nsim = nsim,
    seed = seed
  )
}

softplus_student_t_mean <- function(mean, tau, df, scale) {
  if (df <= 1) {
    return(NA_real_)
  }
  if (tau == 0) {
    return(softplus_inverse_map(mean, scale))
  }
  integrand <- function(t_val) {
    softplus_inverse_map(mean + tau * t_val, scale) * stats::dt(t_val, df)
  }
  crossing <- -mean / tau
  cuts <- c(-Inf, -6, 0, 6, Inf)
  if (abs(crossing) < 60) {
    cuts <- c(cuts, crossing + c(-4, 0, 4))
  }
  cuts <- sort(unique(cuts))
  abs_tol <- max(
    .Machine$double.xmin * .Machine$double.eps,
    integrand(0) * 1e-10
  )
  sum(vapply(
    seq_len(length(cuts) - 1L),
    function(i) {
      stats::integrate(
        integrand,
        lower = cuts[i],
        upper = cuts[i + 1L],
        rel.tol = 1e-8,
        abs.tol = abs_tol,
        subdivisions = 200L
      )$value
    },
    numeric(1)
  ))
}

#' Exact analytical one-step Student-t predictive distribution for NIG AR/X
#'
#' @param posterior A `nig_posterior` or `nig_prior` object.
#' @param history Finite numeric matrix of original-scale glucose lags with
#'   origins in rows and `order` columns ordered newest-first.
#' @param future_xreg Optional matrix (`origins x n_xreg`) or 1-step slice of a
#'   3D scenario array (`origins x steps x n_xreg`) for ARX predictors.
#' @param observed Optional numeric vector of realized glucose (`mg/dL`) at
#'   `origin + 1`. When supplied, Student-t scores are returned.
#' @param transformation Optional override for `nig_prior` inputs (`"identity"`
#'   or `"softplus"`). Ignored when `posterior` is a `nig_posterior`.
#' @param scale Optional softplus scale for `nig_prior` inputs.
#' @param levels Central prediction interval probabilities in `(0, 1)`.
#' @return A list with `latent_mean`, `latent_scale`, `df`, `mean`
#'   (original-scale predictive mean, `NA_real_` when `df <= 1`), and `scores`.
#' @export
predict_nig_onestep <- function(
  posterior,
  history,
  future_xreg = NULL,
  observed = NULL,
  transformation = c("identity", "softplus"),
  scale = NULL,
  levels = c(0.8, 0.95)
) {
  if (inherits(posterior, "nig_posterior")) {
    m <- posterior$m
    R <- posterior$R
    a <- posterior$a
    b <- posterior$b
    order <- posterior$order
    n_xreg <- posterior$n_xreg
    trans <- posterior$transformation
    sc <- posterior$scale
  } else if (inherits(posterior, "nig_prior")) {
    if (
      is.character(transformation) &&
        length(transformation) == 1L &&
        identical(transformation, "log")
    ) {
      stop(
        "Log-Gaussian Bayesian inference is excluded by experimental protocol.",
        call. = FALSE
      )
    }
    trans <- match.arg(transformation)
    check_glucose_scale(trans, scale)
    m <- posterior$m0
    R <- posterior$R0
    a <- posterior$a0
    b <- posterior$b0
    order <- posterior$order
    n_xreg <- posterior$n_xreg
    sc <- scale
  } else {
    stop(
      "posterior must be a nig_posterior or nig_prior object.",
      call. = FALSE
    )
  }

  n <- nrow(history)
  check_ar_matrix(history, n, "history")
  if (ncol(history) < order) {
    stop("history must have at least `order` columns.", call. = FALSE)
  }
  if (trans != "identity" && any(history <= 0)) {
    stop(
      "Softplus predictions require strictly positive history.",
      call. = FALSE
    )
  }
  hist_z <- transform_glucose(
    history[, seq_len(order), drop = FALSE],
    trans,
    sc
  )
  if (n_xreg > 0L) {
    if (is.array(future_xreg) && length(dim(future_xreg)) == 3L) {
      x1 <- future_xreg[, 1L, , drop = FALSE]
      dim(x1) <- c(n, n_xreg)
    } else if (
      is.matrix(future_xreg) && identical(dim(future_xreg), c(n, n_xreg))
    ) {
      x1 <- future_xreg
    } else {
      stop(
        "Supply matching exogenous predictors for one-step prediction.",
        call. = FALSE
      )
    }
    if (any(!is.finite(x1))) {
      stop("Exogenous predictors must be finite.", call. = FALSE)
    }
    X_new <- cbind(1, hist_z, x1)
  } else {
    if (!is.null(future_xreg)) {
      stop("future_xreg must be NULL when n_xreg == 0.", call. = FALSE)
    }
    X_new <- cbind(1, hist_z)
  }

  mu <- as.vector(X_new %*% m)
  v_sol <- forwardsolve(t(R), t(X_new))
  leverage <- colSums(v_sol^2)
  tau2 <- (b / a) * (1 + leverage)
  tau <- sqrt(tau2)
  df <- 2 * a
  point <- if (df <= 1) {
    rep(NA_real_, n)
  } else if (trans == "identity") {
    mu
  } else {
    vapply(
      seq_len(n),
      function(i) softplus_student_t_mean(mu[i], tau[i], df, sc),
      numeric(1)
    )
  }

  scores <- NULL
  if (!is.null(observed)) {
    if (
      !is.numeric(observed) ||
        length(observed) != n ||
        any(!is.finite(observed)) ||
        (trans != "identity" && any(observed <= 0))
    ) {
      stop(
        "observed must be a finite vector of length nrow(history).",
        call. = FALSE
      )
    }
    suffix <- check_gaussian_scoring(observed, rep(0, n), rep(1, n), levels)
    obs_z <- transform_glucose(observed, trans, sc)
    obs_jac <- glucose_log_jacobian(observed, trans, sc)
    log_d <- stats::dt((obs_z - mu) / tau, df, log = TRUE) - log(tau) + obs_jac
    pit <- stats::pt((obs_z - mu) / tau, df)
    z70 <- transform_glucose(70, trans, sc)
    z180 <- transform_glucose(180, trans, sc)
    low <- stats::pt((z70 - mu) / tau, df)
    high <- stats::pt((z180 - mu) / tau, df, lower.tail = FALSE)
    fin <- is.finite(point)
    err <- ifelse(fin, point - observed, NA_real_)
    gmse <- rep(NA_real_, n)
    if (any(fin)) {
      gmse[fin] <- glucose_squared_error(observed[fin], err[fin])
    }
    scores <- data.frame(
      nlpd = -log_d,
      me = err,
      mae = abs(err),
      mse = err^2,
      gmse = gmse,
      pit = pit,
      p_low = low,
      p_high = high,
      brier_low = (low - (observed < 70))^2,
      brier_high = (high - (observed > 180))^2
    )
    for (j in seq_along(levels)) {
      tq <- stats::qt((1 - levels[j]) / 2, df, lower.tail = FALSE)
      lower <- inverse_transform_glucose(mu - tq * tau, trans, sc)
      upper <- inverse_transform_glucose(mu + tq * tau, trans, sc)
      scores[[paste0("lower_", suffix[j])]] <- lower
      scores[[paste0("upper_", suffix[j])]] <- upper
      scores[[paste0("picp_", suffix[j])]] <- as.numeric(
        observed >= lower & observed <= upper
      )
      scores[[paste0("mpiw_", suffix[j])]] <- upper - lower
    }
  }
  list(
    latent_mean = mu,
    latent_scale = tau,
    df = df,
    mean = point,
    scores = scores
  )
}

#' Summarize prior-predictive Student-t behavior for a NIG prior
#'
#' @param prior A `nig_prior` object.
#' @inheritParams predict_nig_onestep
#' @param horizons Target multi-step horizons for finite-moment reporting.
#' @return A single-row data frame with prior-predictive scale, interval
#'   widths, excursion probabilities, and `2 * a0 > h` moment indicators.
#' @export
prior_predictive_check_nig <- function(
  prior,
  history,
  future_xreg = NULL,
  transformation = c("identity", "softplus"),
  scale = NULL,
  horizons = c(3L, 6L, 9L, 12L)
) {
  if (!inherits(prior, "nig_prior")) {
    stop("prior must be a nig_prior object.", call. = FALSE)
  }
  transformation <- match.arg(transformation)
  pred <- predict_nig_onestep(
    posterior = prior,
    history = history,
    future_xreg = future_xreg,
    observed = history[, 1L],
    transformation = transformation,
    scale = scale
  )
  out <- data.frame(
    order = prior$order,
    n_xreg = prior$n_xreg,
    transformation = transformation,
    scale = if (is.null(scale)) NA_real_ else scale,
    prior_df = 2 * prior$a0,
    n_histories = nrow(history),
    median_latent_scale = stats::median(pred$latent_scale),
    median_mpiw_80 = stats::median(pred$scores$mpiw_80),
    median_mpiw_95 = stats::median(pred$scores$mpiw_95),
    mean_p_low = mean(pred$scores$p_low),
    mean_p_high = mean(pred$scores$p_high)
  )
  for (h in horizons) {
    out[[paste0("prior_moment_finite_h", h)]] <- (2 * prior$a0) > h
  }
  out
}
