arma_impulse_cum_psi2 <- function(phi, theta, steps) {
  nsim <- max(nrow(phi), nrow(theta))
  p <- ncol(phi)
  q <- ncol(theta)
  psi <- matrix(0, nrow = nsim, ncol = steps)
  psi[, 1L] <- 1
  if (steps > 1L) {
    for (h in 2L:steps) {
      val <- numeric(nsim)
      max_j <- min(p, h - 1L)
      if (max_j > 0L) {
        for (j in seq_len(max_j)) {
          val <- val + phi[, j] * psi[, h - j]
        }
      }
      if (h - 1L <= q) {
        val <- val + theta[, h - 1L]
      }
      psi[, h] <- val
    }
  }
  cum_psi2 <- psi^2
  if (steps > 1L) {
    for (h in 2L:steps) {
      cum_psi2[, h] <- cum_psi2[, h - 1L] + cum_psi2[, h]
    }
  }
  cum_psi2
}

validate_bayesian_arma_draws <- function(
  draws,
  n_xreg,
  call = rlang::caller_env()
) {
  if (
    !is.list(draws) ||
      !is.matrix(draws$alpha) ||
      !is.numeric(draws$alpha) ||
      !nrow(draws$alpha) ||
      any(!is.finite(draws$alpha)) ||
      !is.matrix(draws$theta) ||
      !is.numeric(draws$theta) ||
      nrow(draws$theta) != nrow(draws$alpha) ||
      !ncol(draws$theta) ||
      ncol(draws$theta) > 3L ||
      any(!is.finite(draws$theta)) ||
      !is.numeric(draws$sigma2) ||
      length(draws$sigma2) != nrow(draws$alpha) ||
      any(!is.finite(draws$sigma2)) ||
      any(draws$sigma2 <= 0)
  ) {
    cli::cli_abort(
      "{.arg draws} must contain finite numeric {.field alpha}, {.field theta} (1 to 3 cols), and matching positive {.field sigma2}.",
      call = call
    )
  }
  q <- ncol(draws$theta)
  p <- ncol(draws$alpha) - 1L - n_xreg
  if (p < 0L || (p == 0L && q == 0L)) {
    cli::cli_abort(
      "{.arg draws$alpha} must match intercept + AR lags + exogenous predictors.",
      call = call
    )
  }
  list(nsim = nrow(draws$alpha), p = as.integer(p), q = as.integer(q))
}

validate_bayesian_arma_innovations <- function(
  innovation_history,
  n,
  q,
  nsim,
  call = rlang::caller_env()
) {
  if (
    !is.array(innovation_history) ||
      !is.numeric(innovation_history) ||
      length(dim(innovation_history)) != 3L ||
      !identical(
        as.integer(dim(innovation_history)),
        as.integer(c(n, q, nsim))
      ) ||
      any(!is.finite(innovation_history))
  ) {
    cli::cli_abort(
      "{.arg innovation_history} must be a finite origins x q x nsim numeric array.",
      call = call
    )
  }
  invisible(TRUE)
}

#' Weighted multi-step Rao–Blackwellized forecasts for Bayesian ARMA/X draws
#'
#' @param draws Posterior draw list with `alpha`, `theta`, `sigma2`, and optional `seed`.
#' @param weights Optional non-negative particle or PSIS weights (length `nrow(draws$alpha)`).
#' @param history Numeric matrix of original-scale glucose lags (`origins x >= p`), newest first.
#' @param innovation_history Finite numeric array (`origins x q x nsim`) of causally filtered
#'   working-scale innovations per draw, newest first (`e_t, e_{t-1}, ...`).
#' @param horizons Distinct positive integer forecast steps.
#' @param future_xreg Causal scenario array (`origins x max(horizons) x n_xreg`), or `NULL`.
#' @param observed Optional finite matrix of realized glucose (`mg/dL`, `origins x length(horizons)`).
#' @param transformation Working glucose scale (`"identity"` or `"softplus"`). Log-Gaussian is excluded.
#' @param scale Frozen softplus scale parameter when `transformation == "softplus"`, else `NULL`.
#' @param df Moment-existence cutoff; defaults to `Inf`.
#' @param batch_size Maximum number of origins evaluated per batch.
#' @param levels Distinct central prediction interval probabilities in `(0, 1)`.
#' @return A list with `mean`, `scores`, `moment_finite`, `divergent`, `nsim`, and `seed`.
#' @export
forecast_weighted_gaussian_arma <- function(
  draws,
  weights = NULL,
  history,
  innovation_history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL,
  observed = NULL,
  transformation = c("identity", "softplus"),
  scale = NULL,
  df = Inf,
  batch_size = 128L,
  levels = c(0.8, 0.95)
) {
  call <- rlang::caller_env()
  transformation <- check_bayesian_transformation(transformation, call = call)
  check_glucose_scale(transformation, scale)
  df <- check_positive_scalar(df, allow_inf = TRUE, call = call)

  n_xreg <- if (is.null(future_xreg)) {
    0L
  } else if (is.array(future_xreg) && length(dim(future_xreg)) == 3L) {
    dim(future_xreg)[3L]
  } else {
    cli::cli_abort(
      "{.arg future_xreg} must be {.code NULL} or a 3D origins x steps x predictors array.",
      call = call
    )
  }

  dims <- validate_bayesian_arma_draws(draws, n_xreg = n_xreg, call = call)
  nsim_orig <- dims$nsim
  p <- dims$p
  q <- dims$q

  args <- validate_bayesian_forecast_args(
    history = history,
    min_cols = p,
    horizons = horizons,
    trans = transformation,
    n_xreg = n_xreg,
    future_xreg = future_xreg,
    observed = observed,
    nsim = nsim_orig,
    batch_size = batch_size,
    seed = draws$seed,
    call = call
  )
  n <- args$n
  steps <- args$steps
  batch_size <- args$batch_size
  horizons <- as.integer(horizons)

  validate_bayesian_arma_innovations(
    innovation_history = innovation_history,
    n = n,
    q = q,
    nsim = nsim_orig,
    call = call
  )

  norm_w <- if (is.null(weights)) {
    NULL
  } else {
    check_probability_weights(weights, n = nsim_orig, call = call)
  }

  if (is.null(norm_w)) {
    active <- seq_len(nsim_orig)
    w_active <- NULL
  } else {
    active <- which(norm_w > 0)
    w_active <- norm_w[active] / sum(norm_w[active])
  }
  nsim <- length(active)

  alpha_act <- draws$alpha[active, , drop = FALSE]
  theta_act <- draws$theta[active, , drop = FALSE]
  sigma2_act <- draws$sigma2[active]
  c_vec <- alpha_act[, 1L]
  phi_mat <- if (p > 0L) {
    alpha_act[, 1L + seq_len(p), drop = FALSE]
  } else {
    matrix(numeric(), nrow = nsim, ncol = 0L)
  }
  beta_mat <- if (n_xreg > 0L) {
    alpha_act[, 1L + p + seq_len(n_xreg), drop = FALSE]
  } else {
    matrix(numeric(), nrow = nsim, ncol = 0L)
  }

  cum_psi2 <- arma_impulse_cum_psi2(phi_mat, theta_act, steps)
  var_mat <- sigma2_act * cum_psi2[, horizons, drop = FALSE]
  sd_mat <- sqrt(var_mat)
  moment_finite <- horizons < df
  seed <- draws$seed

  if (any(!is.finite(sd_mat)) || any(sd_mat <= 0)) {
    return(divergent_bayesian_forecast(
      moment_finite,
      horizons,
      nsim_orig,
      seed
    ))
  }

  suffix <- check_gaussian_scoring(1, 1, 1, levels)
  probs <- c((1 - levels) / 2, (1 + levels) / 2)
  hist_z <- if (p > 0L) {
    transform_glucose(
      history[, seq_len(p), drop = FALSE],
      transformation,
      scale
    )
  } else {
    matrix(numeric(), nrow = n, ncol = 0L)
  }

  has_obs <- !is.null(observed)
  if (has_obs) {
    obs_z <- transform_glucose(observed, transformation, scale)
    obs_jac <- glucose_log_jacobian(observed, transformation, scale)
    z70 <- transform_glucose(70, transformation, scale)
    z180 <- transform_glucose(180, transformation, scale)
  }

  eff_batch <- min(batch_size, max(1L, as.integer(floor(65536L / nsim))))
  means <- matrix(
    NA_real_,
    nrow = n,
    ncol = length(horizons),
    dimnames = list(NULL, as.character(horizons))
  )
  batches <- seq.int(1L, n, by = eff_batch)
  scores <- if (has_obs) {
    purrr::map(seq_along(horizons), \(pos) vector("list", length(batches)))
  } else {
    NULL
  }

  for (b_idx in seq_along(batches)) {
    b_start <- batches[b_idx]
    ii <- seq.int(b_start, min(b_start + eff_batch - 1L, n))
    nb <- length(ii)

    # Ring buffer of lagged latent states (oldest at low indices, newest pushed at p + h - 1).
    z_buf <- vector("list", p + steps - 1L)
    for (j in seq_len(p)) {
      z_buf[[p + 1L - j]] <- matrix(hist_z[ii, j], nrow = nb, ncol = nsim)
    }

    innov_b <- innovation_history[ii, , active, drop = FALSE]

    for (h in seq_len(steps)) {
      mu <- matrix(rep(c_vec, each = nb), nrow = nb, ncol = nsim)
      cur <- p + h - 1L
      if (p > 0L) {
        for (j in seq_len(p)) {
          mu <- mu + z_buf[[cur + 1L - j]] * rep(phi_mat[, j], each = nb)
        }
      }
      if (h <= q) {
        for (m in seq.int(h, q)) {
          lag_col <- m - h + 1L
          e_slice <- innov_b[, lag_col, , drop = FALSE]
          dim(e_slice) <- c(nb, nsim)
          mu <- mu + e_slice * rep(theta_act[, m], each = nb)
        }
      }
      if (n_xreg > 0L) {
        scen_h <- future_xreg[ii, h, , drop = FALSE]
        dim(scen_h) <- c(nb, n_xreg)
        mu <- mu + scen_h %*% t(beta_mat)
      }

      if (any(!is.finite(mu))) {
        return(divergent_bayesian_forecast(
          moment_finite,
          horizons,
          nsim_orig,
          seed
        ))
      }

      pos <- match(h, horizons)
      if (!is.na(pos)) {
        sig <- matrix(rep(sd_mat[, pos], each = nb), nrow = nb, ncol = nsim)
        point <- if (!moment_finite[pos]) {
          rep(NA_real_, nb)
        } else if (transformation == "identity") {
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
            trans = transformation,
            scale = scale,
            weights = w_active
          )
        }
      }

      if (p > 0L && h < steps) {
        z_buf[[cur + 1L]] <- mu
      }
    }
  }

  list(
    mean = means,
    scores = if (has_obs) {
      combine_forecast_score_batches(scores, horizons)
    } else {
      NULL
    },
    moment_finite = stats::setNames(moment_finite, as.character(horizons)),
    divergent = FALSE,
    nsim = nsim_orig,
    seed = seed
  )
}
