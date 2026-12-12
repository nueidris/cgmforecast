#' Normalize log importance or particle weights with log-sum-exp stability
#'
#' @param log_weights Finite numeric vector (may include `-Inf` for zero-mass
#'   particles, provided at least one entry is finite).
#' @return A list with `weights`, normalized `log_weights`, effective sample size
#'   `ess`, and `log_norm_const`.
#' @export
smc_normalize_weights <- function(log_weights) {
  if (
    !is.numeric(log_weights) || !length(log_weights) || any(is.na(log_weights))
  ) {
    stop(
      "log_weights must be a nonempty numeric vector without NA.",
      call. = FALSE
    )
  }
  mx <- max(log_weights)
  if (!is.finite(mx)) {
    stop("At least one particle log-weight must be finite.", call. = FALSE)
  }
  shifted <- exp(log_weights - mx)
  log_z <- mx + log(sum(shifted))
  lw <- log_weights - log_z
  w <- exp(lw)
  w <- w / sum(w)
  list(
    weights = w,
    log_weights = lw,
    ess = 1 / sum(w^2),
    log_norm_const = log_z
  )
}

#' Systematic resampling of particle indices
#'
#' @param weights Nonnegative finite numeric vector with positive sum.
#' @param seed Optional integer seed for a local `L'Ecuyer-CMRG` stream.
#' @return Integer index vector of length `length(weights)`.
#' @export
smc_systematic_resample <- function(weights, seed = NULL) {
  if (
    !is.numeric(weights) ||
      !length(weights) ||
      any(!is.finite(weights)) ||
      any(weights < 0) ||
      sum(weights) <= 0
  ) {
    stop(
      "weights must be a nonempty nonnegative finite vector with positive sum.",
      call. = FALSE
    )
  }
  S <- length(weights)
  w <- as.numeric(weights) / sum(weights)
  cdf <- cumsum(w)
  cdf[S] <- 1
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
  u0 <- stats::runif(1L, min = 0, max = 1 / S)
  u <- u0 + (seq_len(S) - 1L) / S
  findInterval(u, cdf, left.open = TRUE) + 1L
}

#' Initialize Chopin IBIS/SMC particle state from stage-1 exact posterior draws
#'
#' @param posterior An eligible stage-1 `nig_posterior` object.
#' @param n_particles Positive integer particle count.
#' @param seed Optional integer seed for initial exact draws.
#' @return An `smc_ibis_state` list.
#' @export
smc_init <- function(posterior, n_particles, seed = NULL) {
  if (!inherits(posterior, "nig_posterior") || !isTRUE(posterior$eligible)) {
    stop("posterior must be an eligible nig_posterior object.", call. = FALSE)
  }
  check_step_count(n_particles, "n_particles", 1L)
  S <- as.integer(n_particles)
  draws <- draw_nig_posterior(posterior, nsim = S, seed = seed)
  structure(
    list(
      draws = draws,
      weights = rep(1 / S, S),
      log_weights = rep(-log(S), S),
      n_particles = S,
      n_resamples = 0L,
      n_rejuvenations = 0L
    ),
    class = "smc_ibis_state"
  )
}

#' Exact conjugate posterior refresh kernel for idealized IBIS benchmarking
#'
#' @param exact_posterior Exact [nig_posterior_from_stats()] up to the current
#'   stage.
#' @param n_particles Positive integer particle count.
#' @param seed Optional integer seed for [draw_nig_posterior()].
#' @return Rejuvenation result list with `draws`, `acceptance_rate = 1`,
#'   `unique_particles = n_particles`, `historical_likelihood_evals = 0`,
#'   `rejuvenation_seconds`, and `historical_likelihood_seconds = 0`.
#' @export
smc_rejuvenate_conjugate <- function(
  exact_posterior,
  n_particles,
  seed = NULL
) {
  t0 <- proc.time()[["elapsed"]]
  draws <- draw_nig_posterior(exact_posterior, nsim = n_particles, seed = seed)
  elapsed <- proc.time()[["elapsed"]] - t0
  list(
    draws = draws,
    acceptance_rate = 1,
    unique_particles = as.integer(n_particles),
    historical_likelihood_evals = 0,
    rejuvenation_seconds = elapsed,
    historical_likelihood_seconds = 0
  )
}

count_unique_particle_rows <- function(beta, tau) {
  theta <- cbind(beta, tau)
  nrow(unique(theta))
}

#' Nonconjugate-extensible Random-Walk MH rejuvenation kernel for IBIS/SMC
#'
#' @param beta Matrix (`S x d`) of regression coefficients before resampling.
#' @param sigma2 Vector (length `S`) of innovation variances before resampling.
#' @param weights Normalized nonnegative particle weights before resampling.
#' @param response_hist Full cumulative historical response vector up to the
#'   current stage.
#' @param lags_hist Full cumulative historical lag matrix up to the current
#'   stage (`ncol == ncol(beta) - 1`).
#' @param prior A [nig_prior()] object defining the prior in unconstrained
#'   `(beta, log(sigma2))` coordinates.
#' @param n_mh_steps Positive integer number of Random-Walk MH moves per
#'   particle.
#' @param proposal_scale Positive proposal multiplier applied to the Cholesky
#'   factor of the weighted empirical covariance of `(beta, log(sigma2))`.
#'   Defaults to the optimal Gaussian scaling `2.38 / sqrt(d + 1)`.
#' @param seed Optional integer seed for systematic resampling and MH proposals.
#' @param row_chunk,particle_chunk Chunk bounds passed to
#'   [gaussian_ar_loglik_rows()].
#' @return Rejuvenation result list with `draws`, `acceptance_rate`,
#'   `unique_particles`, `historical_likelihood_evals`,
#'   `rejuvenation_seconds`, and `historical_likelihood_seconds`.
#' @export
smc_rejuvenate_mh <- function(
  beta,
  sigma2,
  weights,
  response_hist,
  lags_hist,
  prior,
  n_mh_steps = 10L,
  proposal_scale = NULL,
  seed = NULL,
  row_chunk = 4096L,
  particle_chunk = 256L
) {
  t_start <- proc.time()[["elapsed"]]
  check_step_count(n_mh_steps, "n_mh_steps", 1L)
  n_mh_steps <- as.integer(n_mh_steps)
  S <- nrow(beta)
  d <- ncol(beta)
  p_dim <- d + 1L
  if (is.null(proposal_scale)) {
    proposal_scale <- 2.38 / sqrt(p_dim)
  } else if (
    !is.numeric(proposal_scale) ||
      length(proposal_scale) != 1L ||
      !is.finite(proposal_scale) ||
      proposal_scale <= 0
  ) {
    stop(
      "proposal_scale must be NULL or a positive finite scalar.",
      call. = FALSE
    )
  }

  w <- as.numeric(weights) / sum(weights)
  tau_pre <- log(sigma2)
  theta_pre <- cbind(beta, tau_pre)
  mu_pre <- as.vector(crossprod(w, theta_pre))
  centered <- sweep(theta_pre, 2L, mu_pre, "-")
  denom <- 1 - sum(w^2)
  cov_mat <- if (denom > 0.05) {
    (crossprod(centered, centered * w) / denom)
  } else {
    stats::cov(theta_pre)
  }
  cov_mat <- 0.5 * (cov_mat + t(cov_mat))
  diag_scale <- pmax(diag(cov_mat), 1e-8)
  chol_prop <- tryCatch(
    chol(cov_mat + diag(1e-8 * diag_scale, nrow = p_dim, ncol = p_dim)),
    error = function(e) diag(sqrt(diag_scale), nrow = p_dim, ncol = p_dim)
  )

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

  idx <- smc_systematic_resample(w, seed = NULL)
  beta_cur <- beta[idx, , drop = FALSE]
  tau_cur <- tau_pre[idx]

  # Evaluate current full-history log-posterior only once per unique index.
  u_idx <- unique(idx)
  map_u <- match(idx, u_idx)
  n_hist <- length(response_hist)
  t_ll <- proc.time()[["elapsed"]]
  ll_unique <- gaussian_ar_loglik_rows(
    response = response_hist,
    lags = lags_hist,
    beta = beta[u_idx, , drop = FALSE],
    sigma2 = sigma2[u_idx],
    row_chunk = row_chunk,
    particle_chunk = particle_chunk
  )
  ll_seconds <- proc.time()[["elapsed"]] - t_ll
  ll_evals <- as.double(length(u_idx)) * as.double(n_hist)

  ll_cur <- ll_unique[map_u]
  lp_cur <- nig_log_prior_unconstrained(beta_cur, tau_cur, prior)
  log_post_cur <- ll_cur + lp_cur

  step_mat <- proposal_scale * chol_prop
  total_accepts <- 0
  for (step in seq_len(n_mh_steps)) {
    z <- matrix(stats::rnorm(S * p_dim), nrow = S, ncol = p_dim)
    prop <- cbind(beta_cur, tau_cur) + z %*% step_mat
    beta_prop <- prop[, seq_len(d), drop = FALSE]
    tau_prop <- prop[, p_dim]
    lp_prop <- nig_log_prior_unconstrained(beta_prop, tau_prop, prior)

    t_step_ll <- proc.time()[["elapsed"]]
    ll_prop <- gaussian_ar_loglik_rows(
      response = response_hist,
      lags = lags_hist,
      beta = beta_prop,
      sigma2 = exp(tau_prop),
      row_chunk = row_chunk,
      particle_chunk = particle_chunk
    )
    ll_seconds <- ll_seconds + (proc.time()[["elapsed"]] - t_step_ll)
    ll_evals <- ll_evals + as.double(S) * as.double(n_hist)

    log_post_prop <- ll_prop + lp_prop
    log_u <- log(stats::runif(S))
    acc <- is.finite(log_post_prop) & (log_u < (log_post_prop - log_post_cur))
    if (any(acc)) {
      beta_cur[acc, ] <- beta_prop[acc, , drop = FALSE]
      tau_cur[acc] <- tau_prop[acc]
      log_post_cur[acc] <- log_post_prop[acc]
      total_accepts <- total_accepts + sum(acc)
    }
  }

  colnames(beta_cur) <- colnames(beta)
  s2_cur <- exp(tau_cur)
  list(
    draws = list(
      beta = beta_cur,
      sigma2 = s2_cur,
      sigma = sqrt(s2_cur),
      nsim = S,
      seed = seed
    ),
    acceptance_rate = total_accepts / (as.double(n_mh_steps) * as.double(S)),
    unique_particles = count_unique_particle_rows(beta_cur, tau_cur),
    historical_likelihood_evals = ll_evals,
    rejuvenation_seconds = proc.time()[["elapsed"]] - t_start,
    historical_likelihood_seconds = ll_seconds
  )
}

#' Update Chopin IBIS/SMC state with a new validation prefix batch
#'
#' @param state An `smc_ibis_state` object returned by [smc_init()] or a
#'   previous call to [smc_update_stage()].
#' @param response_new,lags_new Newly revealed observations at the current stage.
#' @param response_hist,lags_hist Cumulative historical observations up to the
#'   current stage (used when `rejuvenation = "mh"` triggers).
#' @param prior A [nig_prior()] object.
#' @param exact_posterior Exact [nig_posterior_from_stats()] up to the current
#'   stage (used when `rejuvenation = "conjugate"` triggers).
#' @param rejuvenation Either `"conjugate"` (idealized conjugate refresh) or
#'   `"mh"` (practical nonconjugate-extensible Random-Walk MH kernel).
#' @param ess_fraction Resampling ESS threshold fraction in `(0, 1]` (default
#'   `0.5`).
#' @param n_mh_steps Number of MH rejuvenation steps when `rejuvenation = "mh"`.
#' @param seed Optional integer seed for resampling and rejuvenation.
#' @param row_chunk,particle_chunk Chunk bounds passed to
#'   [gaussian_ar_loglik_rows()].
#' @return A list with updated `state` and `diagnostics`.
#' @export
smc_update_stage <- function(
  state,
  response_new,
  lags_new,
  response_hist = NULL,
  lags_hist = NULL,
  prior = NULL,
  exact_posterior = NULL,
  rejuvenation = c("conjugate", "mh"),
  ess_fraction = 0.5,
  n_mh_steps = 10L,
  seed = NULL,
  row_chunk = 4096L,
  particle_chunk = 256L
) {
  if (!inherits(state, "smc_ibis_state")) {
    stop("state must be an smc_ibis_state object.", call. = FALSE)
  }
  rejuvenation <- match.arg(rejuvenation)
  if (
    !is.numeric(ess_fraction) ||
      length(ess_fraction) != 1L ||
      !is.finite(ess_fraction) ||
      ess_fraction <= 0 ||
      ess_fraction > 1
  ) {
    stop("ess_fraction must be in (0, 1].", call. = FALSE)
  }

  t0 <- proc.time()[["elapsed"]]
  ll_new <- gaussian_ar_loglik_rows(
    response = response_new,
    lags = lags_new,
    beta = state$draws$beta,
    sigma2 = state$draws$sigma2,
    row_chunk = row_chunk,
    particle_chunk = particle_chunk
  )
  ll_seconds <- proc.time()[["elapsed"]] - t0

  norm_res <- smc_normalize_weights(state$log_weights + ll_new)
  ess_pre <- norm_res$ess
  S <- state$n_particles
  resampled <- ess_pre < ess_fraction * S

  if (resampled) {
    rej <- if (rejuvenation == "conjugate") {
      smc_rejuvenate_conjugate(
        exact_posterior = exact_posterior,
        n_particles = S,
        seed = seed
      )
    } else {
      smc_rejuvenate_mh(
        beta = state$draws$beta,
        sigma2 = state$draws$sigma2,
        weights = norm_res$weights,
        response_hist = response_hist,
        lags_hist = lags_hist,
        prior = prior,
        n_mh_steps = n_mh_steps,
        seed = seed,
        row_chunk = row_chunk,
        particle_chunk = particle_chunk
      )
    }
    state$draws <- rej$draws
    state$weights <- rep(1 / S, S)
    state$log_weights <- rep(-log(S), S)
    state$n_resamples <- state$n_resamples + 1L
    state$n_rejuvenations <- state$n_rejuvenations + 1L
    ess_post <- as.numeric(S)
    acceptance_rate <- rej$acceptance_rate
    unique_particles <- rej$unique_particles
    hist_ll_evals <- rej$historical_likelihood_evals
    rej_seconds <- rej$rejuvenation_seconds
    hist_ll_seconds <- rej$historical_likelihood_seconds
  } else {
    state$weights <- norm_res$weights
    state$log_weights <- norm_res$log_weights
    ess_post <- ess_pre
    acceptance_rate <- NA_real_
    unique_particles <- count_unique_particle_rows(
      state$draws$beta,
      log(state$draws$sigma2)
    )
    hist_ll_evals <- 0
    rej_seconds <- 0
    hist_ll_seconds <- 0
  }

  list(
    state = state,
    diagnostics = list(
      ess_pre = ess_pre,
      ess_post = ess_post,
      resampled = resampled,
      rejuvenated = resampled,
      acceptance_rate = acceptance_rate,
      unique_particles = unique_particles,
      historical_likelihood_evals = hist_ll_evals,
      ll_seconds = ll_seconds,
      rejuvenation_seconds = rej_seconds,
      historical_likelihood_seconds = hist_ll_seconds
    )
  )
}
