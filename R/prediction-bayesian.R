validate_bayesian_forecast_args <- function(
  history,
  min_cols,
  horizons,
  trans,
  n_xreg,
  future_xreg,
  observed,
  nsim,
  batch_size,
  seed
) {
  n <- nrow(history)
  check_ar_matrix(history, n, "history")
  if (
    !n ||
      ncol(history) < min_cols ||
      !is.numeric(horizons) ||
      !length(horizons) ||
      any(
        !is.finite(horizons) |
          horizons < 1 |
          horizons != floor(horizons) |
          horizons > .Machine$integer.max
      ) ||
      anyDuplicated(horizons)
  ) {
    stop(
      "Supply matching glucose history and distinct positive integer horizons.",
      call. = FALSE
    )
  }
  if (trans != "identity" && any(history <= 0)) {
    stop("Softplus forecasts require strictly positive history.", call. = FALSE)
  }
  valid_integer <- function(x) {
    is.numeric(x) &&
      length(x) == 1L &&
      is.finite(x) &&
      x >= 1 &&
      x <= .Machine$integer.max &&
      x == floor(x)
  }
  if (
    !valid_integer(nsim) ||
      !valid_integer(batch_size) ||
      (!is.null(seed) &&
        (!is.numeric(seed) ||
          length(seed) != 1L ||
          !is.finite(seed) ||
          seed != floor(seed) ||
          abs(seed) > .Machine$integer.max))
  ) {
    stop(
      "nsim and batch_size must be positive integers and seed an integer.",
      call. = FALSE
    )
  }
  steps <- as.integer(max(horizons))
  if (n_xreg > 0L) {
    if (
      !is.numeric(future_xreg) ||
        !identical(
          as.integer(dim(future_xreg)),
          as.integer(c(n, steps, n_xreg))
        ) ||
        any(!is.finite(future_xreg))
    ) {
      stop(
        "Exogenous Bayesian forecasts require a finite origins x steps x predictors scenario array.",
        call. = FALSE
      )
    }
  } else if (!is.null(future_xreg)) {
    stop("future_xreg must be NULL without exogenous slopes.", call. = FALSE)
  }
  if (!is.null(observed)) {
    if (
      !is.matrix(observed) ||
        !is.numeric(observed) ||
        !identical(
          as.integer(dim(observed)),
          as.integer(c(n, length(horizons)))
        ) ||
        any(!is.finite(observed)) ||
        (trans != "identity" && any(observed <= 0))
    ) {
      stop(
        "observed must be a finite origins x horizons matrix (positive for softplus).",
        call. = FALSE
      )
    }
  }
  list(
    n = n,
    steps = steps,
    nsim = as.integer(nsim),
    batch_size = as.integer(batch_size)
  )
}

bayesian_mixture_score_batch <- function(
  ii,
  h,
  point,
  y_obs,
  zh,
  obs_jac,
  mu,
  sig,
  z70,
  z180,
  probs,
  levels,
  suffix,
  trans,
  scale,
  weights = NULL
) {
  nb <- length(ii)
  if (is.null(weights)) {
    ld <- stats::dnorm(zh, mu, sig, log = TRUE)
    mx <- setar_row_max(ld)
    log_density <- obs_jac + mx + log(rowMeans(exp(ld - mx)))
    pit <- rowMeans(stats::pnorm((zh - mu) / sig))
    low <- rowMeans(stats::pnorm((z70 - mu) / sig))
    high <- rowMeans(stats::pnorm((z180 - mu) / sig, lower.tail = FALSE))
    quant <- setar_mixture_quantiles(mu, sig, probs)
  } else {
    pos <- which(weights > 0)
    mu_p <- mu[, pos, drop = FALSE]
    sig_p <- sig[, pos, drop = FALSE]
    w_p <- weights[pos]
    ld <- stats::dnorm(zh, mu_p, sig_p, log = TRUE)
    ld_w <- sweep(ld, 2L, log(w_p), "+")
    mx <- setar_row_max(ld_w)
    log_density <- obs_jac + mx + log(rowSums(exp(ld_w - mx)))
    pit <- as.vector(stats::pnorm((zh - mu_p) / sig_p) %*% w_p)
    low <- as.vector(stats::pnorm((z70 - mu_p) / sig_p) %*% w_p)
    high <- as.vector(
      stats::pnorm((z180 - mu_p) / sig_p, lower.tail = FALSE) %*% w_p
    )
    quant <- setar_mixture_quantiles(mu, sig, probs, weights = weights)
  }
  fin <- is.finite(point)
  err <- ifelse(fin, point - y_obs, NA_real_)
  gmse <- rep(NA_real_, nb)
  if (any(fin)) {
    gmse[fin] <- glucose_squared_error(y_obs[fin], err[fin])
  }
  row <- data.frame(
    origin_index = ii,
    horizon_steps = as.integer(h),
    nlpd = -log_density,
    me = err,
    mae = abs(err),
    mse = err^2,
    gmse = gmse,
    pit = pit,
    p_low = low,
    p_high = high,
    brier_low = (low - (y_obs < 70))^2,
    brier_high = (high - (y_obs > 180))^2
  )
  n_levels <- length(levels)
  for (l_idx in seq_len(n_levels)) {
    lower <- inverse_transform_glucose(quant[, l_idx], trans, scale)
    upper <- inverse_transform_glucose(quant[, l_idx + n_levels], trans, scale)
    row[[paste0("lower_", suffix[l_idx])]] <- lower
    row[[paste0("upper_", suffix[l_idx])]] <- upper
    row[[paste0("picp_", suffix[l_idx])]] <- as.numeric(
      y_obs >= lower & y_obs <= upper
    )
    row[[paste0("mpiw_", suffix[l_idx])]] <- upper - lower
  }
  row
}

forecast_bayesian_ar_draws <- function(
  draws,
  weights = NULL,
  order,
  n_xreg,
  trans,
  scale,
  df,
  history,
  horizons,
  future_xreg,
  observed,
  batch_size,
  seed,
  levels
) {
  args <- validate_bayesian_forecast_args(
    history = history,
    min_cols = order,
    horizons = horizons,
    trans = trans,
    n_xreg = n_xreg,
    future_xreg = future_xreg,
    observed = observed,
    nsim = length(draws$sigma2),
    batch_size = batch_size,
    seed = seed
  )
  n <- args$n
  steps <- args$steps
  nsim_orig <- args$nsim
  batch_size <- args$batch_size
  suffix <- check_gaussian_scoring(1, 1, 1, levels)
  probs <- c((1 - levels) / 2, (1 + levels) / 2)

  p <- as.integer(order)
  k <- as.integer(n_xreg)
  w_active <- NULL
  beta_mat_all <- draws$beta
  sigma2_vec <- draws$sigma2
  if (!is.null(weights)) {
    pos <- which(weights > 0)
    beta_mat_all <- beta_mat_all[pos, , drop = FALSE]
    sigma2_vec <- sigma2_vec[pos]
    w_active <- weights[pos] / sum(weights[pos])
  }
  nsim <- length(sigma2_vec)
  c_vec <- beta_mat_all[, 1L]
  phi_mat <- beta_mat_all[, 1L + seq_len(p), drop = FALSE]
  beta_mat <- if (k) beta_mat_all[, 1L + p + seq_len(k), drop = FALSE] else NULL

  psi <- matrix(0, nrow = nsim, ncol = steps)
  psi[, 1L] <- 1
  if (steps > 1L) {
    for (h in 2:steps) {
      j <- seq_len(min(p, h - 1L))
      psi[, h] <- rowSums(
        phi_mat[, j, drop = FALSE] * psi[, h - j, drop = FALSE]
      )
    }
  }
  cum_psi2 <- matrix(0, nrow = nsim, ncol = steps)
  cum_psi2[, 1L] <- 1
  if (steps > 1L) {
    for (h in 2:steps) {
      cum_psi2[, h] <- cum_psi2[, h - 1L] + psi[, h]^2
    }
  }
  var_mat <- sweep(cum_psi2[, horizons, drop = FALSE], 1L, sigma2_vec, "*")
  moment_finite <- df > horizons
  if (any(!is.finite(var_mat)) || any(var_mat <= 0)) {
    return(list(
      mean = NULL,
      scores = NULL,
      moment_finite = stats::setNames(moment_finite, as.character(horizons)),
      divergent = TRUE,
      nsim = nsim_orig,
      seed = seed
    ))
  }
  sd_mat <- sqrt(var_mat)

  hist_z <- transform_glucose(
    history[, seq_len(p), drop = FALSE],
    trans,
    scale
  )
  has_obs <- !is.null(observed)
  if (has_obs) {
    obs_z <- transform_glucose(observed, trans, scale)
    obs_jac <- glucose_log_jacobian(observed, trans, scale)
    z70 <- transform_glucose(70, trans, scale)
    z180 <- transform_glucose(180, trans, scale)
  }

  if (k == 0L) {
    W_buf <- vector("list", p + steps - 1L)
    for (j in seq_len(p)) {
      W0 <- matrix(0, nrow = nsim, ncol = 1L + p)
      W0[, 1L + j] <- 1
      W_buf[[p + 1L - j]] <- W0
    }
    W_target <- vector("list", length(horizons))
    for (h in seq_len(steps)) {
      cur <- p + h - 1L
      W_h <- matrix(0, nrow = nsim, ncol = 1L + p)
      W_h[, 1L] <- c_vec
      for (j in seq_len(p)) {
        W_h <- W_h + phi_mat[, j] * W_buf[[cur + 1L - j]]
      }
      if (any(!is.finite(W_h))) {
        return(list(
          mean = NULL,
          scores = NULL,
          moment_finite = stats::setNames(
            moment_finite,
            as.character(horizons)
          ),
          divergent = TRUE,
          nsim = nsim_orig,
          seed = seed
        ))
      }
      pos <- match(h, horizons)
      if (!is.na(pos)) {
        W_target[[pos]] <- t(W_h)
      }
      if (h < steps) {
        W_buf[[cur + 1L]] <- W_h
      }
    }
  }

  eff_batch <- min(batch_size, max(1L, as.integer(floor(65536L / nsim))))
  means <- matrix(
    NA_real_,
    n,
    length(horizons),
    dimnames = list(NULL, as.character(horizons))
  )
  scores <- if (has_obs) vector("list", length(horizons)) else NULL
  batches <- seq.int(1L, n, by = eff_batch)
  if (has_obs) {
    for (pos in seq_along(horizons)) {
      scores[[pos]] <- vector("list", length(batches))
    }
  }

  for (b_idx in seq_along(batches)) {
    b_start <- batches[b_idx]
    ii <- seq.int(b_start, min(b_start + eff_batch - 1L, n))
    nb <- length(ii)
    if (k == 0L) {
      X_hist_b <- cbind(1, hist_z[ii, , drop = FALSE])
      for (pos in seq_along(horizons)) {
        h <- horizons[pos]
        mu <- X_hist_b %*% W_target[[pos]]
        if (any(!is.finite(mu))) {
          return(list(
            mean = NULL,
            scores = NULL,
            moment_finite = stats::setNames(
              moment_finite,
              as.character(horizons)
            ),
            divergent = TRUE,
            nsim = nsim_orig,
            seed = seed
          ))
        }
        sig <- matrix(rep(sd_mat[, pos], each = nb), nrow = nb, ncol = nsim)
        point <- if (!moment_finite[pos]) {
          rep(NA_real_, nb)
        } else if (trans == "identity") {
          if (is.null(w_active)) rowMeans(mu) else as.vector(mu %*% w_active)
        } else {
          sp_mat <- matrix(
            softplus_gaussian_mean_vec(as.vector(mu), as.vector(sig), scale),
            nrow = nb,
            ncol = nsim
          )
          if (is.null(w_active)) {
            rowMeans(sp_mat)
          } else {
            as.vector(sp_mat %*% w_active)
          }
        }
        means[ii, pos] <- point
        if (has_obs) {
          scores[[pos]][[b_idx]] <- bayesian_mixture_score_batch(
            ii = ii,
            h = h,
            point = point,
            y_obs = observed[ii, pos],
            zh = obs_z[ii, pos],
            obs_jac = obs_jac[ii, pos],
            mu = mu,
            sig = sig,
            z70 = z70,
            z180 = z180,
            probs = probs,
            levels = levels,
            suffix = suffix,
            trans = trans,
            scale = scale,
            weights = w_active
          )
        }
      }
      next
    }

    N <- nb * nsim
    Z_buf <- matrix(0, N, p + steps - 1L)
    for (j in seq_len(p)) {
      Z_buf[, p + 1L - j] <- rep(hist_z[ii, j], times = nsim)
    }

    for (h in seq_len(steps)) {
      cur <- p + h - 1L
      mu <- rep(c_vec, each = nb)
      scen_h <- future_xreg[ii, h, , drop = FALSE]
      dim(scen_h) <- c(nb, k)
      mu <- mu + as.vector(scen_h %*% t(beta_mat))
      for (j in seq_len(p)) {
        mu <- mu + rep(phi_mat[, j], each = nb) * Z_buf[, cur + 1L - j]
      }
      if (any(!is.finite(mu))) {
        return(list(
          mean = NULL,
          scores = NULL,
          moment_finite = stats::setNames(
            moment_finite,
            as.character(horizons)
          ),
          divergent = TRUE,
          nsim = nsim_orig,
          seed = seed
        ))
      }
      pos <- match(h, horizons)
      if (!is.na(pos)) {
        dim(mu) <- c(nb, nsim)
        sig <- matrix(rep(sd_mat[, pos], each = nb), nrow = nb, ncol = nsim)
        point <- if (!moment_finite[pos]) {
          rep(NA_real_, nb)
        } else if (trans == "identity") {
          if (is.null(w_active)) rowMeans(mu) else as.vector(mu %*% w_active)
        } else {
          sp_mat <- matrix(
            softplus_gaussian_mean_vec(as.vector(mu), as.vector(sig), scale),
            nrow = nb,
            ncol = nsim
          )
          if (is.null(w_active)) {
            rowMeans(sp_mat)
          } else {
            as.vector(sp_mat %*% w_active)
          }
        }
        means[ii, pos] <- point
        if (has_obs) {
          scores[[pos]][[b_idx]] <- bayesian_mixture_score_batch(
            ii = ii,
            h = h,
            point = point,
            y_obs = observed[ii, pos],
            zh = obs_z[ii, pos],
            obs_jac = obs_jac[ii, pos],
            mu = mu,
            sig = sig,
            z70 = z70,
            z180 = z180,
            probs = probs,
            levels = levels,
            suffix = suffix,
            trans = trans,
            scale = scale,
            weights = w_active
          )
        }
        dim(mu) <- NULL
      }
      if (h < steps) {
        Z_buf[, cur + 1L] <- mu
      }
    }
  }

  score_rows <- if (!has_obs) {
    NULL
  } else {
    combined <- do.call(
      rbind,
      lapply(scores, function(parts) do.call(rbind, parts))
    )
    combined <- combined[
      order(combined$origin_index, match(combined$horizon_steps, horizons)),
      ,
      drop = FALSE
    ]
    rownames(combined) <- NULL
    combined
  }
  list(
    mean = means,
    scores = score_rows,
    moment_finite = stats::setNames(moment_finite, as.character(horizons)),
    divergent = FALSE,
    nsim = nsim_orig,
    seed = seed
  )
}

#' Multi-step Rao–Blackwellized posterior predictive forecasts from weighted draws
#'
#' @param draws List containing `beta` (`nsim x (1 + p + n_xreg)` numeric
#'   matrix) and `sigma2` (length-`nsim` positive finite numeric vector).
#' @param weights Optional nonnegative finite numeric weight vector of length
#'   `nsim` with positive sum (automatically normalized). Defaults to equal
#'   weights.
#' @inheritParams forecast_bayesian_ar
#' @param transformation Either `"identity"` or `"softplus"`.
#' @param scale Positive softplus scale for `"softplus"`, or `NULL`.
#' @param df Positive degrees of freedom for finite-moment indicator checks
#'   (`df > horizons`), defaulting to `Inf`.
#' @return A list matching [forecast_bayesian_ar()] with `mean`, `scores`,
#'   `moment_finite`, `divergent`, `nsim`, and `seed`.
#' @export
forecast_weighted_gaussian_ar <- function(
  draws,
  weights = NULL,
  history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL,
  observed = NULL,
  transformation = c("identity", "softplus"),
  scale = NULL,
  df = Inf,
  batch_size = 128L,
  levels = c(0.8, 0.95)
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
  if (!is.numeric(df) || length(df) != 1L || is.na(df) || df <= 0) {
    stop("df must be a positive scalar (or Inf).", call. = FALSE)
  }
  if (
    !is.list(draws) ||
      !is.matrix(draws$beta) ||
      !is.numeric(draws$beta) ||
      !nrow(draws$beta) ||
      any(!is.finite(draws$beta)) ||
      !is.numeric(draws$sigma2) ||
      length(draws$sigma2) != nrow(draws$beta) ||
      any(!is.finite(draws$sigma2)) ||
      any(draws$sigma2 <= 0)
  ) {
    stop(
      "draws must contain finite numeric `beta` matrix and matching positive finite `sigma2` vector.",
      call. = FALSE
    )
  }
  nsim <- nrow(draws$beta)
  n_xreg <- if (is.null(future_xreg)) {
    0L
  } else if (is.array(future_xreg) && length(dim(future_xreg)) == 3L) {
    dim(future_xreg)[3L]
  } else {
    stop(
      "future_xreg must be NULL or a 3D origins x steps x predictors array.",
      call. = FALSE
    )
  }
  p <- ncol(draws$beta) - 1L - n_xreg
  if (p < 1L) {
    stop(
      "draws$beta must have at least 1 + order + n_xreg columns.",
      call. = FALSE
    )
  }
  norm_w <- if (is.null(weights)) {
    NULL
  } else {
    if (
      !is.numeric(weights) ||
        length(weights) != nsim ||
        any(!is.finite(weights)) ||
        any(weights < 0) ||
        sum(weights) <= 0
    ) {
      stop(
        "weights must be a finite nonnegative numeric vector with positive sum matching nrow(draws$beta).",
        call. = FALSE
      )
    }
    as.numeric(weights) / sum(weights)
  }
  forecast_bayesian_ar_draws(
    draws = draws,
    weights = norm_w,
    order = p,
    n_xreg = n_xreg,
    trans = transformation,
    scale = scale,
    df = df,
    history = history,
    horizons = horizons,
    future_xreg = future_xreg,
    observed = observed,
    batch_size = batch_size,
    seed = draws$seed,
    levels = levels
  )
}

#' Multi-step Rao–Blackwellized posterior predictive forecasts for conjugate AR/X
#'
#' @param posterior An eligible object returned by [fit_nig_ar()] or
#'   [nig_posterior_from_stats()].
#' @param history Finite numeric matrix of original-scale glucose lags with
#'   origins in rows and at least `posterior$order` columns ordered newest-first.
#' @param horizons Distinct positive integer forecast steps.
#' @param future_xreg Causal scenario array (`origins x max(horizons) x n_xreg`)
#'   for ARX predictors, or `NULL` for AR.
#' @param observed Optional finite matrix of realized glucose (`mg/dL`,
#'   `origins x length(horizons)`).
#' @param nsim Positive integer number of static posterior parameter draws.
#' @param batch_size Maximum number of origins evaluated per batch.
#' @param seed Optional integer seed for a local `L'Ecuyer-CMRG` stream.
#' @param levels Distinct central prediction interval probabilities in `(0, 1)`.
#' @return A list with `mean`, `scores`, `moment_finite`, `divergent`, `nsim`,
#'   and `seed`.
#' @details Each posterior draw `(beta, sigma2)` is held fixed across all steps
#'   `1..max(horizons)`, integrating future Gaussian innovations analytically for
#'   exact conditional means and variances per draw. Multi-step original-scale
#'   predictive means are set to `NA_real_` whenever `posterior$df <= horizon`.
#' @export
forecast_bayesian_ar <- function(
  posterior,
  history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL,
  observed = NULL,
  nsim = 512L,
  batch_size = 128L,
  seed = NULL,
  levels = c(0.8, 0.95)
) {
  if (!inherits(posterior, "nig_posterior") || !isTRUE(posterior$eligible)) {
    stop("posterior must be an eligible nig_posterior object.", call. = FALSE)
  }
  check_step_count(nsim, "nsim", 1L)
  draws <- draw_nig_posterior(posterior, nsim = as.integer(nsim), seed = seed)
  forecast_bayesian_ar_draws(
    draws = draws,
    weights = NULL,
    order = posterior$order,
    n_xreg = posterior$n_xreg,
    trans = posterior$transformation,
    scale = posterior$scale,
    df = posterior$df,
    history = history,
    horizons = horizons,
    future_xreg = future_xreg,
    observed = observed,
    batch_size = batch_size,
    seed = seed,
    levels = levels
  )
}

#' Multi-step Rao–Blackwellized forecasts for conjugate velocity-SETAR/X
#'
#' @param posterior An eligible object returned by [fit_nig_velocity_setar()].
#' @param history Finite numeric matrix of original-scale glucose lags with
#'   origins in rows and at least `max(4L, posterior$orders)` columns ordered
#'   newest-first.
#' @inheritParams forecast_bayesian_ar
#' @return A list with `mean`, `scores`, `moment_finite`, `divergent`, `nsim`,
#'   and `seed`.
#' @details Each simulated trajectory `s` holds fixed one independent NIG
#'   parameter draw across all three regimes and steps `1..max(horizons)`,
#'   recomputing active velocity regimes strictly on the original mg/dL scale.
#'   Multi-step predictive means are `NA_real_` whenever `posterior$min_df <= h`.
#' @export
forecast_bayesian_velocity_setar <- function(
  posterior,
  history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL,
  observed = NULL,
  nsim = 512L,
  batch_size = 128L,
  seed = NULL,
  levels = c(0.8, 0.95)
) {
  if (
    !inherits(posterior, "nig_velocity_setar_posterior") ||
      !isTRUE(posterior$eligible)
  ) {
    stop(
      "posterior must be an eligible nig_velocity_setar_posterior object.",
      call. = FALSE
    )
  }
  trans <- posterior$transformation
  scale <- posterior$scale
  orders <- posterior$orders
  k <- posterior$n_xreg
  req_hist <- max(4L, orders)
  args <- validate_bayesian_forecast_args(
    history = history,
    min_cols = req_hist,
    horizons = horizons,
    trans = trans,
    n_xreg = k,
    future_xreg = future_xreg,
    observed = observed,
    nsim = nsim,
    batch_size = batch_size,
    seed = seed
  )
  n <- args$n
  steps <- args$steps
  nsim <- args$nsim
  batch_size <- args$batch_size
  suffix <- check_gaussian_scoring(1, 1, 1, levels)
  probs <- c((1 - levels) / 2, (1 + levels) / 2)

  Z_std <- setar_normal_innovations(nsim, steps, seed)
  draws_list <- lapply(1:3, function(r) {
    seed_r <- if (is.null(seed)) {
      NULL
    } else {
      as.integer((as.double(seed) + r * 1000003) %% .Machine$integer.max)
    }
    draw_nig_posterior(posterior$regimes[[r]], nsim = nsim, seed = seed_r)
  })
  c_mat <- lapply(draws_list, function(d) d$beta[, 1L])
  phi_mats <- lapply(1:3, function(r) {
    draws_list[[r]]$beta[, 1L + seq_len(orders[r]), drop = FALSE]
  })
  beta_mats <- lapply(1:3, function(r) {
    if (k) {
      draws_list[[r]]$beta[, 1L + orders[r] + seq_len(k), drop = FALSE]
    } else {
      NULL
    }
  })
  sd_vecs <- lapply(draws_list, function(d) d$sigma)

  hist_y <- history[, seq_len(req_hist), drop = FALSE]
  hist_z <- transform_glucose(hist_y, trans, scale)
  has_obs <- !is.null(observed)
  if (has_obs) {
    obs_z <- transform_glucose(observed, trans, scale)
    obs_jac <- glucose_log_jacobian(observed, trans, scale)
    z70 <- transform_glucose(70, trans, scale)
    z180 <- transform_glucose(180, trans, scale)
  }

  eff_batch <- min(batch_size, max(1L, as.integer(floor(65536L / nsim))))
  moment_finite <- posterior$min_df > horizons
  means <- matrix(
    NA_real_,
    n,
    length(horizons),
    dimnames = list(NULL, as.character(horizons))
  )
  scores <- if (has_obs) vector("list", length(horizons)) else NULL
  batches <- seq.int(1L, n, by = eff_batch)
  if (has_obs) {
    for (pos in seq_along(horizons)) {
      scores[[pos]] <- vector("list", length(batches))
    }
  }

  for (b_idx in seq_along(batches)) {
    b_start <- batches[b_idx]
    ii <- seq.int(b_start, min(b_start + eff_batch - 1L, n))
    nb <- length(ii)
    N <- nb * nsim
    Z_traj <- matrix(0, N, req_hist + steps - 1L)
    for (j in seq_len(req_hist)) {
      Z_traj[, req_hist + 1L - j] <- rep(hist_z[ii, j], times = nsim)
    }
    Y_traj <- if (trans == "identity") {
      NULL
    } else {
      mat <- matrix(0, N, req_hist + steps - 1L)
      for (j in seq_len(req_hist)) {
        mat[, req_hist + 1L - j] <- rep(hist_y[ii, j], times = nsim)
      }
      mat
    }

    for (h in seq_len(steps)) {
      cur <- req_hist + h - 1L
      v_h <- if (trans == "identity") {
        (Z_traj[, cur] - Z_traj[, cur - 3L]) / 15
      } else {
        (Y_traj[, cur] - Y_traj[, cur - 3L]) / 15
      }
      if (any(!is.finite(v_h))) {
        return(list(
          mean = NULL,
          scores = NULL,
          moment_finite = stats::setNames(
            moment_finite,
            as.character(horizons)
          ),
          divergent = TRUE,
          nsim = nsim,
          seed = seed
        ))
      }
      s2 <- which(v_h < -2)
      s3 <- which(v_h > 2)

      scen_h <- if (k) {
        arr <- future_xreg[ii, h, , drop = FALSE]
        dim(arr) <- c(nb, k)
        arr
      } else {
        NULL
      }

      mu <- rep(c_mat[[1L]], each = nb)
      if (k) {
        mu <- mu + as.vector(scen_h %*% t(beta_mats[[1L]]))
      }
      phi1 <- phi_mats[[1L]]
      for (j in seq_len(orders[1L])) {
        mu <- mu + rep(phi1[, j], each = nb) * Z_traj[, cur + 1L - j]
      }
      sig <- rep(sd_vecs[[1L]], each = nb)

      if (length(s2)) {
        dr2 <- ((s2 - 1L) %/% nb) + 1L
        m2 <- c_mat[[2L]][dr2]
        if (k) {
          o2 <- ((s2 - 1L) %% nb) + 1L
          m2 <- m2 +
            rowSums(
              scen_h[o2, , drop = FALSE] * beta_mats[[2L]][dr2, , drop = FALSE]
            )
        }
        phi2 <- phi_mats[[2L]]
        for (j in seq_len(orders[2L])) {
          m2 <- m2 + phi2[dr2, j] * Z_traj[s2, cur + 1L - j]
        }
        mu[s2] <- m2
        sig[s2] <- sd_vecs[[2L]][dr2]
      }

      if (length(s3)) {
        dr3 <- ((s3 - 1L) %/% nb) + 1L
        m3 <- c_mat[[3L]][dr3]
        if (k) {
          o3 <- ((s3 - 1L) %% nb) + 1L
          m3 <- m3 +
            rowSums(
              scen_h[o3, , drop = FALSE] * beta_mats[[3L]][dr3, , drop = FALSE]
            )
        }
        phi3 <- phi_mats[[3L]]
        for (j in seq_len(orders[3L])) {
          m3 <- m3 + phi3[dr3, j] * Z_traj[s3, cur + 1L - j]
        }
        mu[s3] <- m3
        sig[s3] <- sd_vecs[[3L]][dr3]
      }

      if (any(!is.finite(mu)) || any(!is.finite(sig))) {
        return(list(
          mean = NULL,
          scores = NULL,
          moment_finite = stats::setNames(
            moment_finite,
            as.character(horizons)
          ),
          divergent = TRUE,
          nsim = nsim,
          seed = seed
        ))
      }

      pos <- match(h, horizons)
      if (!is.na(pos)) {
        dim(mu) <- c(nb, nsim)
        dim(sig) <- c(nb, nsim)
        point <- if (!moment_finite[pos]) {
          rep(NA_real_, nb)
        } else if (trans == "identity") {
          rowMeans(mu)
        } else {
          rowMeans(matrix(
            softplus_gaussian_mean_vec(as.vector(mu), as.vector(sig), scale),
            nrow = nb,
            ncol = nsim
          ))
        }
        means[ii, pos] <- point
        if (has_obs) {
          scores[[pos]][[b_idx]] <- bayesian_mixture_score_batch(
            ii = ii,
            h = h,
            point = point,
            y_obs = observed[ii, pos],
            zh = obs_z[ii, pos],
            obs_jac = obs_jac[ii, pos],
            mu = mu,
            sig = sig,
            z70 = z70,
            z180 = z180,
            probs = probs,
            levels = levels,
            suffix = suffix,
            trans = trans,
            scale = scale
          )
        }
        dim(mu) <- NULL
        dim(sig) <- NULL
      }

      if (h < steps) {
        z_next <- mu + sig * rep(Z_std[, h], each = nb)
        if (any(!is.finite(z_next))) {
          return(list(
            mean = NULL,
            scores = NULL,
            moment_finite = stats::setNames(
              moment_finite,
              as.character(horizons)
            ),
            divergent = TRUE,
            nsim = nsim,
            seed = seed
          ))
        }
        Z_traj[, cur + 1L] <- z_next
        if (trans != "identity") {
          y_next <- inverse_transform_glucose(z_next, trans, scale)
          if (any(!is.finite(y_next))) {
            return(list(
              mean = NULL,
              scores = NULL,
              moment_finite = stats::setNames(
                moment_finite,
                as.character(horizons)
              ),
              divergent = TRUE,
              nsim = nsim,
              seed = seed
            ))
          }
          Y_traj[, cur + 1L] <- y_next
        }
      }
    }
  }

  score_rows <- if (!has_obs) {
    NULL
  } else {
    combined <- do.call(
      rbind,
      lapply(scores, function(parts) do.call(rbind, parts))
    )
    combined <- combined[
      order(combined$origin_index, match(combined$horizon_steps, horizons)),
      ,
      drop = FALSE
    ]
    rownames(combined) <- NULL
    combined
  }
  list(
    mean = means,
    scores = score_rows,
    moment_finite = stats::setNames(moment_finite, as.character(horizons)),
    divergent = FALSE,
    nsim = nsim,
    seed = seed
  )
}
