#' Evaluate conditional Gaussian AR log-likelihood across particle rows
#'
#' @param response Finite numeric response vector.
#' @param lags Finite numeric lag matrix with `nrow(lags) == length(response)`
#'   and `ncol(lags) == ncol(beta) - 1L`.
#' @param beta Finite numeric matrix (`S x (1 + p)`) of intercept and AR lag
#'   coefficients per particle.
#' @param sigma2 Positive finite numeric vector of length `S` giving innovation
#'   variances per particle.
#' @param row_chunk Positive integer maximum rows per chunk to bound temporary
#'   residual memory.
#' @param particle_chunk Positive integer maximum particles per chunk.
#' @return Numeric vector of summed log-likelihoods of length `S`.
#' @export
gaussian_ar_loglik_rows <- function(
  response,
  lags,
  beta,
  sigma2,
  row_chunk = 4096L,
  particle_chunk = 256L
) {
  if (!is.numeric(response) || any(!is.finite(response))) {
    stop("response must be a finite numeric vector.", call. = FALSE)
  }
  if (!is.matrix(lags) || !is.numeric(lags) || any(!is.finite(lags))) {
    stop("lags must be a finite numeric matrix.", call. = FALSE)
  }
  n <- length(response)
  if (nrow(lags) != n) {
    stop("nrow(lags) must match length(response).", call. = FALSE)
  }
  if (
    !is.matrix(beta) ||
      !is.numeric(beta) ||
      !nrow(beta) ||
      ncol(beta) < 2L ||
      any(!is.finite(beta))
  ) {
    stop(
      "beta must be a nonempty finite numeric matrix with at least 2 columns.",
      call. = FALSE
    )
  }
  if (ncol(lags) != ncol(beta) - 1L) {
    stop("ncol(lags) must equal ncol(beta) - 1.", call. = FALSE)
  }
  S <- nrow(beta)
  if (
    !is.numeric(sigma2) ||
      length(sigma2) != S ||
      any(!is.finite(sigma2)) ||
      any(sigma2 <= 0)
  ) {
    stop(
      "sigma2 must be a positive finite numeric vector matching nrow(beta).",
      call. = FALSE
    )
  }
  check_step_count(row_chunk, "row_chunk", 1L)
  check_step_count(particle_chunk, "particle_chunk", 1L)
  row_chunk <- as.integer(row_chunk)
  particle_chunk <- as.integer(particle_chunk)

  if (n == 0L) {
    return(rep(0, S))
  }

  ss <- numeric(S)
  row_starts <- seq.int(1L, n, by = row_chunk)
  part_starts <- seq.int(1L, S, by = particle_chunk)

  for (rs in row_starts) {
    r_idx <- seq.int(rs, min(rs + row_chunk - 1L, n))
    X_chunk <- cbind(1, lags[r_idx, , drop = FALSE])
    y_chunk <- response[r_idx]
    for (ps in part_starts) {
      p_idx <- seq.int(ps, min(ps + particle_chunk - 1L, S))
      mu_chunk <- X_chunk %*% t(beta[p_idx, , drop = FALSE])
      resid <- y_chunk - mu_chunk
      ss[p_idx] <- ss[p_idx] + colSums(resid^2)
    }
  }

  -0.5 * n * log(2 * pi * sigma2) - 0.5 * ss / sigma2
}

#' Evaluate unconstrained Normal–Inverse-Gamma log-prior density
#'
#' @param beta Finite numeric matrix (`S x d`) of regression coefficients.
#' @param log_sigma2 Finite numeric vector of length `S` on the log variance
#'   scale (`tau = log(sigma2)`).
#' @param prior A [nig_prior()] object.
#' @return Numeric vector of log-prior densities in unconstrained
#'   `(beta, log(sigma2))` coordinates (including the `sigma2` Jacobian).
#' @export
nig_log_prior_unconstrained <- function(beta, log_sigma2, prior) {
  if (!inherits(prior, "nig_prior")) {
    stop("prior must be a nig_prior object.", call. = FALSE)
  }
  if (
    !is.matrix(beta) ||
      !is.numeric(beta) ||
      !nrow(beta) ||
      ncol(beta) != prior$d ||
      any(!is.finite(beta))
  ) {
    stop(
      "beta must be a nonempty finite numeric matrix with ",
      prior$d,
      " columns.",
      call. = FALSE
    )
  }
  S <- nrow(beta)
  if (
    !is.numeric(log_sigma2) ||
      length(log_sigma2) != S ||
      any(!is.finite(log_sigma2))
  ) {
    stop(
      "log_sigma2 must be a finite numeric vector matching nrow(beta).",
      call. = FALSE
    )
  }
  d <- prior$d
  diff <- sweep(beta, 2L, prior$m0, "-")
  whitened <- diff %*% t(prior$R0)
  quad <- rowSums(whitened^2)
  inv_s2 <- exp(-log_sigma2)
  log_det_r <- sum(log(abs(diag(prior$R0))))

  -0.5 *
    d *
    log(2 * pi) +
    log_det_r -
    0.5 * d * log_sigma2 -
    0.5 * quad * inv_s2 +
    prior$a0 * log(prior$b0) -
    lgamma(prior$a0) -
    prior$a0 * log_sigma2 -
    prior$b0 * inv_s2
}

weighted_empirical_quantiles <- function(x, weights, probs) {
  n_p <- length(probs)
  if (length(x) == 1L || all(x == x[1L])) {
    return(rep(x[1L], n_p))
  }
  ord <- order(x)
  xs <- x[ord]
  ws <- weights[ord]
  pos <- ws > 0
  xs <- xs[pos]
  ws <- ws[pos]
  ws <- ws / sum(ws)
  if (length(xs) == 1L || all(xs == xs[1L])) {
    return(rep(xs[1L], n_p))
  }
  cw <- cumsum(ws) - 0.5 * ws
  stats::approx(
    x = cw,
    y = xs,
    xout = probs,
    rule = 2L,
    ties = mean
  )$y
}

#' Exact analytical moments and marginal quantiles for a NIG posterior
#'
#' @param posterior An object returned by [nig_posterior_from_stats()].
#' @param probs Probability levels for marginal quantiles (default
#'   `c(0.05, 0.5, 0.95)`).
#' @return A list with exact `mean_beta`, `sd_beta`, `q_beta`, `mean_sigma2`,
#'   `sd_sigma2`, `q_sigma2`, and `probs`.
#' @export
nig_posterior_exact_summary <- function(
  posterior,
  probs = c(0.05, 0.5, 0.95)
) {
  if (!inherits(posterior, "nig_posterior") || !isTRUE(posterior$eligible)) {
    stop("posterior must be an eligible nig_posterior object.", call. = FALSE)
  }
  if (
    !is.numeric(probs) ||
      !length(probs) ||
      any(!is.finite(probs)) ||
      any(probs <= 0 | probs >= 1)
  ) {
    stop("probs must be finite probabilities in (0, 1).", call. = FALSE)
  }
  d <- posterior$d
  a <- posterior$a
  b <- posterior$b
  df <- posterior$df
  R_inv <- backsolve(posterior$R, diag(d))
  cov_diag_scale <- rowSums(R_inv^2)
  sd_beta <- if (a > 1) {
    sqrt((b / (a - 1)) * cov_diag_scale)
  } else {
    rep(NA_real_, d)
  }
  tau_beta <- sqrt((b / a) * cov_diag_scale)
  tq <- stats::qt(probs, df = df)
  q_beta <- sweep(outer(tau_beta, tq), 1L, posterior$m, "+")
  colnames(q_beta) <- paste0("q", format(probs * 100, trim = TRUE))
  rownames(q_beta) <- posterior$coef_names

  mean_s2 <- if (a > 1) b / (a - 1) else NA_real_
  sd_s2 <- if (a > 2) b / ((a - 1) * sqrt(a - 2)) else NA_real_
  q_s2 <- 1 / stats::qgamma(1 - probs, shape = a, rate = b)
  names(q_s2) <- paste0("q", format(probs * 100, trim = TRUE))

  list(
    mean_beta = posterior$m,
    sd_beta = stats::setNames(sd_beta, posterior$coef_names),
    q_beta = q_beta,
    mean_sigma2 = mean_s2,
    sd_sigma2 = sd_s2,
    q_sigma2 = q_s2,
    probs = probs
  )
}

#' Empirical moments and marginal quantiles from weighted parameter draws
#'
#' @param beta Finite numeric matrix (`S x d`) of regression draws.
#' @param sigma2 Positive finite numeric vector of length `S`.
#' @param weights Optional nonnegative weight vector of length `S` with
#'   positive sum (automatically normalized). Defaults to equal weights.
#' @param probs Probability levels for marginal quantiles.
#' @return A list matching [nig_posterior_exact_summary()].
#' @export
weighted_posterior_summary <- function(
  beta,
  sigma2,
  weights = NULL,
  probs = c(0.05, 0.5, 0.95)
) {
  if (
    !is.matrix(beta) ||
      !is.numeric(beta) ||
      !nrow(beta) ||
      any(!is.finite(beta))
  ) {
    stop("beta must be a nonempty finite numeric matrix.", call. = FALSE)
  }
  S <- nrow(beta)
  d <- ncol(beta)
  if (
    !is.numeric(sigma2) ||
      length(sigma2) != S ||
      any(!is.finite(sigma2)) ||
      any(sigma2 <= 0)
  ) {
    stop(
      "sigma2 must be a positive finite numeric vector matching nrow(beta).",
      call. = FALSE
    )
  }
  if (is.null(weights)) {
    w <- rep(1 / S, S)
  } else {
    if (
      !is.numeric(weights) ||
        length(weights) != S ||
        any(!is.finite(weights)) ||
        any(weights < 0) ||
        sum(weights) <= 0
    ) {
      stop(
        "weights must be finite, nonnegative, and have positive sum.",
        call. = FALSE
      )
    }
    w <- as.numeric(weights) / sum(weights)
  }

  mean_beta <- as.vector(crossprod(w, beta))
  names(mean_beta) <- colnames(beta)
  diff_beta <- sweep(beta, 2L, mean_beta, "-")
  var_beta <- as.vector(crossprod(w, diff_beta^2))
  sd_beta <- sqrt(pmax(0, var_beta))
  names(sd_beta) <- colnames(beta)

  q_beta <- matrix(NA_real_, nrow = d, ncol = length(probs))
  for (j in seq_len(d)) {
    q_beta[j, ] <- weighted_empirical_quantiles(beta[, j], w, probs)
  }
  colnames(q_beta) <- paste0("q", format(probs * 100, trim = TRUE))
  rownames(q_beta) <- colnames(beta)

  mean_s2 <- sum(w * sigma2)
  var_s2 <- sum(w * (sigma2 - mean_s2)^2)
  sd_s2 <- sqrt(max(0, var_s2))
  q_s2 <- weighted_empirical_quantiles(sigma2, w, probs)
  names(q_s2) <- paste0("q", format(probs * 100, trim = TRUE))

  list(
    mean_beta = mean_beta,
    sd_beta = sd_beta,
    q_beta = q_beta,
    mean_sigma2 = mean_s2,
    sd_sigma2 = sd_s2,
    q_sigma2 = q_s2,
    probs = probs
  )
}

#' Compare approximate weighted posterior moments against exact NIG truth
#'
#' @param approx A summary object returned by [weighted_posterior_summary()].
#' @param exact A summary object returned by [nig_posterior_exact_summary()].
#' @return A one-row data frame of standardized mean, SD, and quantile errors.
#' @export
compare_posterior_summaries <- function(approx, exact) {
  safe_ratio <- function(num, den) {
    ifelse(is.finite(den) & den > 0, num / den, NA_real_)
  }
  err_beta <- approx$mean_beta - exact$mean_beta
  std_mean_beta <- safe_ratio(abs(err_beta), exact$sd_beta)
  rel_sd_beta <- safe_ratio(abs(approx$sd_beta - exact$sd_beta), exact$sd_beta)
  std_q_beta <- safe_ratio(abs(approx$q_beta - exact$q_beta), exact$sd_beta)

  std_mean_s2 <- safe_ratio(
    abs(approx$mean_sigma2 - exact$mean_sigma2),
    exact$sd_sigma2
  )
  rel_sd_s2 <- safe_ratio(
    abs(approx$sd_sigma2 - exact$sd_sigma2),
    exact$sd_sigma2
  )
  std_q_s2 <- safe_ratio(
    abs(approx$q_sigma2 - exact$q_sigma2),
    exact$sd_sigma2
  )

  data.frame(
    max_std_mean_err_beta = if (all(is.finite(std_mean_beta))) {
      max(std_mean_beta)
    } else {
      NA_real_
    },
    rmse_std_mean_err_beta = if (all(is.finite(std_mean_beta))) {
      sqrt(mean(std_mean_beta^2))
    } else {
      NA_real_
    },
    l2_mean_err_beta = sqrt(sum(err_beta^2)),
    std_mean_err_sigma2 = std_mean_s2,
    abs_mean_err_sigma2 = abs(approx$mean_sigma2 - exact$mean_sigma2),
    max_rel_sd_err_beta = if (all(is.finite(rel_sd_beta))) {
      max(rel_sd_beta)
    } else {
      NA_real_
    },
    rel_sd_err_sigma2 = rel_sd_s2,
    max_std_q_err_beta = if (all(is.finite(std_q_beta))) {
      max(std_q_beta)
    } else {
      NA_real_
    },
    max_std_q_err_sigma2 = if (all(is.finite(std_q_s2))) {
      max(std_q_s2)
    } else {
      NA_real_
    }
  )
}

process_memory_mib <- function() {
  status_file <- "/proc/self/status"
  if (!file.exists(status_file)) {
    return(c(rss_mib = NA_real_, peak_rss_mib = NA_real_))
  }
  lines <- readLines(status_file, warn = FALSE)
  extract_kb <- function(prefix) {
    hit <- grep(paste0("^", prefix, ":"), lines, value = TRUE)
    if (!length(hit)) {
      return(NA_real_)
    }
    val <- suppressWarnings(as.numeric(sub(
      ".*:\\s*([0-9]+).*",
      "\\1",
      hit[1L]
    )))
    val / 1024
  }
  c(rss_mib = extract_kb("VmRSS"), peak_rss_mib = extract_kb("VmHWM"))
}

#' Initialize PSIS-LFO-CV state from initial-stage exact posterior draws
#'
#' @param posterior An eligible stage-1 `nig_posterior` object.
#' @param nsim Positive integer number of posterior draws.
#' @param seed Optional integer seed for initial exact sampling.
#' @return A `psis_lfo_state` list tracking draws, accumulated log ratios,
#'   normalized weights, and refresh count.
#' @export
psis_init <- function(posterior, nsim, seed = NULL) {
  if (!inherits(posterior, "nig_posterior") || !isTRUE(posterior$eligible)) {
    stop("posterior must be an eligible nig_posterior object.", call. = FALSE)
  }
  check_step_count(nsim, "nsim", 1L)
  nsim <- as.integer(nsim)
  draws <- draw_nig_posterior(posterior, nsim = nsim, seed = seed)
  structure(
    list(
      draws = draws,
      log_ratios = rep(0, nsim),
      weights = rep(1 / nsim, nsim),
      nsim = nsim,
      n_refreshes = 0L,
      last_refresh_stage = 1L
    ),
    class = "psis_lfo_state"
  )
}

#' Update PSIS-LFO-CV state with a new validation prefix batch
#'
#' @param state A `psis_lfo_state` object returned by [psis_init()] or a
#'   previous call to [psis_update_stage()].
#' @param response_new Numeric response vector for the newly revealed prefix
#'   transitions.
#' @param lags_new Numeric lag matrix (`nrow == length(response_new)`) matching
#'   the model AR order.
#' @param exact_posterior Exact [nig_posterior_from_stats()] posterior up to the
#'   current stage, evaluated only if Pareto `k > k_threshold` triggers an exact
#'   conjugate refresh.
#' @param k_threshold Positive Pareto `k` diagnostic threshold triggering a
#'   posterior refresh (default `0.7`).
#' @param seed Optional integer seed passed to [draw_nig_posterior()] upon
#'   refresh.
#' @return A list with `state` and `diagnostics`.
#' @export
psis_update_stage <- function(
  state,
  response_new,
  lags_new,
  exact_posterior,
  k_threshold = 0.7,
  seed = NULL
) {
  if (!inherits(state, "psis_lfo_state")) {
    stop("state must be a psis_lfo_state object.", call. = FALSE)
  }
  if (!requireNamespace("loo", quietly = TRUE)) {
    stop("PSIS-LFO-CV requires the 'loo' package.", call. = FALSE)
  }
  if (
    !is.numeric(k_threshold) ||
      length(k_threshold) != 1L ||
      !is.finite(k_threshold) ||
      k_threshold <= 0
  ) {
    stop("k_threshold must be a positive finite scalar.", call. = FALSE)
  }

  t0 <- proc.time()[["elapsed"]]
  ll_new <- gaussian_ar_loglik_rows(
    response = response_new,
    lags = lags_new,
    beta = state$draws$beta,
    sigma2 = state$draws$sigma2
  )
  ll_seconds <- proc.time()[["elapsed"]] - t0

  log_ratios <- state$log_ratios + ll_new
  mx_raw <- max(log_ratios)
  w_raw <- exp(log_ratios - mx_raw)
  w_raw <- w_raw / sum(w_raw)
  raw_ess <- 1 / sum(w_raw^2)

  psis_obj <- suppressWarnings(loo::psis(log_ratios, r_eff = 1))
  pareto_k <- as.numeric(psis_obj$diagnostics$pareto_k[1L])
  psis_n_eff <- as.numeric(psis_obj$diagnostics$n_eff[1L])

  need_refresh <- !is.finite(pareto_k) || pareto_k > k_threshold
  if (need_refresh) {
    if (
      !inherits(exact_posterior, "nig_posterior") ||
        !isTRUE(exact_posterior$eligible)
    ) {
      stop(
        "exact_posterior must be an eligible nig_posterior when PSIS refreshes.",
        call. = FALSE
      )
    }
    t_ref <- proc.time()[["elapsed"]]
    draws_new <- draw_nig_posterior(
      exact_posterior,
      nsim = state$nsim,
      seed = seed
    )
    refresh_seconds <- proc.time()[["elapsed"]] - t_ref
    state$draws <- draws_new
    state$log_ratios <- rep(0, state$nsim)
    state$weights <- rep(1 / state$nsim, state$nsim)
    state$n_refreshes <- state$n_refreshes + 1L
    pareto_k_evaluated <- 0
    ess_evaluated <- as.numeric(state$nsim)
  } else {
    w_psis <- as.numeric(stats::weights(
      psis_obj,
      normalize = TRUE,
      log = FALSE
    ))
    if (
      length(w_psis) != state$nsim ||
        any(!is.finite(w_psis)) ||
        any(w_psis < 0) ||
        sum(w_psis) <= 0
    ) {
      stop("loo::psis returned invalid normalized weights.", call. = FALSE)
    }
    w_psis <- w_psis / sum(w_psis)
    refresh_seconds <- 0
    state$log_ratios <- log_ratios
    state$weights <- w_psis
    pareto_k_evaluated <- pareto_k
    ess_evaluated <- 1 / sum(w_psis^2)
  }

  list(
    state = state,
    diagnostics = list(
      pareto_k_trigger = pareto_k,
      pareto_k_evaluated = pareto_k_evaluated,
      psis_n_eff = psis_n_eff,
      raw_ess = raw_ess,
      ess_evaluated = ess_evaluated,
      refreshed = need_refresh,
      ll_seconds = ll_seconds,
      refresh_seconds = refresh_seconds
    )
  )
}
