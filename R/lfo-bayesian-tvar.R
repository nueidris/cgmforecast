# Conditional Gaussian state filter for the identity-scale TV-AR. Each run
# starts from the stationary distribution, including runs separated by gaps in
# the supplied design rows. No observations beyond `rows` enter the filter.
tvar_filter_draws <- function(
  response,
  lags,
  segment,
  rows,
  draws,
  eval_rows = integer()
) {
  n <- length(response)
  p <- ncol(lags)
  nd <- nrow(draws$phi)
  if (
    !is.matrix(lags) ||
      nrow(lags) != n ||
      p < 1L ||
      length(segment) != n ||
      anyNA(segment) ||
      any(!is.finite(response)) ||
      any(!is.finite(lags)) ||
      !is.matrix(draws$phi) ||
      ncol(draws$phi) != p ||
      nd < 1L ||
      any(lengths(draws[c("intercept", "sigma", "s", "half_life")]) != nd) ||
      any(
        !is.finite(unlist(draws[c(
          "intercept",
          "phi",
          "sigma",
          "s",
          "half_life"
        )]))
      ) ||
      any(draws$sigma <= 0 | draws$s <= 0 | draws$half_life <= 0)
  ) {
    stop("Invalid TV-AR data or natural parameter draws.", call. = FALSE)
  }
  if (
    anyNA(rows) ||
      any(rows < 1L | rows > n) ||
      anyDuplicated(rows) ||
      is.unsorted(rows, strictly = TRUE) ||
      any(!eval_rows %in% rows) ||
      anyDuplicated(eval_rows)
  ) {
    stop(
      "rows must be strictly increasing and eval_rows must be a subset.",
      call. = FALSE
    )
  }
  means <- array(NA_real_, c(length(eval_rows), nd, p))
  covs <- array(NA_real_, c(length(eval_rows), nd, p, p))
  loglik <- numeric(nd)
  for (d in seq_len(nd)) {
    rho <- exp(-log(2) * 5 / draws$half_life[d])
    stationary <- diag(draws$s[d]^2 / p, p)
    m <- numeric(p)
    v <- stationary
    previous <- NA_integer_
    for (r in rows) {
      if (
        is.na(previous) || r != previous + 1L || segment[r] != segment[previous]
      ) {
        m <- numeric(p)
        v <- stationary
      } else {
        m <- rho * m
        v <- rho^2 * v + (1 - rho^2) * stationary
      }
      x <- lags[r, ]
      vx <- as.vector(v %*% x)
      obs_var <- draws$sigma[d]^2 + sum(x * vx)
      resid <- response[r] - draws$intercept[d] - sum(x * (draws$phi[d, ] + m))
      loglik[d] <- loglik[d] + stats::dnorm(resid, 0, sqrt(obs_var), log = TRUE)
      m <- m + vx * resid / obs_var
      v <- v - tcrossprod(vx) / obs_var
      v <- (v + t(v)) / 2
      e <- match(r, eval_rows)
      if (!is.na(e)) {
        means[e, d, ] <- m
        covs[e, d, , ] <- v
      }
      previous <- r
    }
  }
  list(loglik = loglik, mean = means, covariance = covs, eval_rows = eval_rows)
}

# Calculate the Radon-Nikodym ratio against the same posterior sample at its
# last exact fit. Re-evaluating both prefixes avoids accidental state reuse
# across segment gaps or likelihood double counting.
tvar_psis_weights <- function(
  anchor_loglik,
  current_loglik,
  chain_id,
  k_threshold = 0.7
) {
  if (
    length(anchor_loglik) != length(current_loglik) ||
      length(chain_id) != length(current_loglik) ||
      any(!is.finite(c(anchor_loglik, current_loglik))) ||
      !is.finite(k_threshold) ||
      k_threshold <= 0
  ) {
    stop("Invalid TV-AR PSIS likelihoods or threshold.", call. = FALSE)
  }
  log_ratio <- current_loglik - anchor_loglik
  r_eff <- compute_chain_r_eff(log_ratio, chain_id)
  ps <- suppressWarnings(loo::psis(log_ratio, r_eff = r_eff))
  k <- as.numeric(ps$diagnostics$pareto_k[1L])
  raw <- exp(log_ratio - max(log_ratio))
  raw <- raw / sum(raw)
  refresh <- !is.finite(k) || k > k_threshold
  weights <- if (refresh) {
    NULL
  } else {
    check_probability_weights(
      as.numeric(stats::weights(ps, normalize = TRUE, log = FALSE)),
      n = length(raw)
    )
  }
  list(
    weights = weights,
    refresh = refresh,
    pareto_k = k,
    r_eff = r_eff,
    raw_ess = 1 / sum(raw^2),
    psis_n_eff = as.numeric(ps$diagnostics$n_eff[1L])
  )
}

# Paths sample states and intermediate observations; the final observation is
# analytically integrated as a Gaussian mixture (Rao-Blackwellisation).
tvar_forecast_score <- function(
  draws,
  weights,
  history,
  filtered_mean,
  filtered_covariance,
  observed,
  horizons = c(3L, 6L, 9L, 12L),
  paths = 1L,
  seed = 1L,
  levels = c(0.8, 0.95)
) {
  nd <- nrow(draws$phi)
  p <- ncol(draws$phi)
  n <- nrow(history)
  horizons <- check_horizons(horizons)
  paths <- check_step_count(paths, "paths", 1L)
  if (
    !is.matrix(history) ||
      ncol(history) < p ||
      any(!is.finite(history)) ||
      !identical(as.integer(dim(filtered_mean)), c(n, nd, p)) ||
      !identical(as.integer(dim(filtered_covariance)), c(n, nd, p, p)) ||
      any(!is.finite(filtered_mean)) ||
      any(!is.finite(filtered_covariance)) ||
      !is.matrix(observed) ||
      !identical(as.integer(dim(observed)), c(n, length(horizons))) ||
      any(!is.finite(observed))
  ) {
    stop("Invalid TV-AR forecast inputs.", call. = FALSE)
  }
  weights <- check_probability_weights(weights, n = nd)
  suffix <- check_gaussian_scoring(1, 1, 1, levels)
  probs <- c((1 - levels) / 2, (1 + levels) / 2)
  means <- matrix(
    NA_real_,
    n,
    length(horizons),
    dimnames = list(NULL, as.character(horizons))
  )
  mu <- lapply(horizons, function(h) matrix(NA_real_, n, nd * paths))
  sig <- matrix(rep(rep(draws$sigma, each = paths), each = n), nrow = n)
  w <- rep(weights / paths, each = paths)
  set.seed(seed)
  for (i in seq_len(n)) {
    for (d in seq_len(nd)) {
      v <- matrix(filtered_covariance[i, d, , ], p, p)
      eig <- eigen((v + t(v)) / 2, symmetric = TRUE)
      if (min(eig$values) < -1e-8 * max(1, max(abs(eig$values)))) {
        stop("Filtered covariance is not positive semidefinite.", call. = FALSE)
      }
      root <- eig$vectors %*% diag(sqrt(pmax(eig$values, 0)), p)
      rho <- exp(-log(2) * 5 / draws$half_life[d])
      qsd <- sqrt(1 - rho^2) * draws$s[d] / sqrt(p)
      for (b in seq_len(paths)) {
        state <- filtered_mean[i, d, ] + as.vector(root %*% stats::rnorm(p))
        lag <- history[i, seq_len(p)]
        col <- (d - 1L) * paths + b
        for (h in seq_len(max(horizons))) {
          state <- rho * state + stats::rnorm(p, sd = qsd)
          m <- draws$intercept[d] + sum(lag * (draws$phi[d, ] + state))
          pos <- match(h, horizons)
          if (!is.na(pos)) {
            mu[[pos]][i, col] <- m
          }
          if (h < max(horizons)) {
            y <- stats::rnorm(1L, m, draws$sigma[d])
            lag <- c(y, head(lag, p - 1L))
          }
        }
      }
    }
  }
  scores <- vector("list", length(horizons))
  for (j in seq_along(horizons)) {
    means[, j] <- as.vector(mu[[j]] %*% w)
    scores[[j]] <- bayesian_mixture_score_batch(
      ii = seq_len(n),
      h = horizons[j],
      point = means[, j],
      y_obs = observed[, j],
      zh = observed[, j],
      obs_jac = rep(0, n),
      mu = mu[[j]],
      sig = sig,
      z70 = 70,
      z180 = 180,
      probs = probs,
      levels = levels,
      suffix = suffix,
      trans = "identity",
      scale = NULL,
      weights = w
    )
  }
  scores <- do.call(rbind, scores)
  list(
    mean = means,
    scores = scores,
    divergent = any(!is.finite(means)) || any(!is.finite(scores$nlpd)),
    nsim = nd,
    paths = paths,
    seed = seed
  )
}
