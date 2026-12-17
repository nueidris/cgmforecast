setar_gh_nodes <- function(n) {
  i <- seq_len(n - 1L)
  off <- sqrt(i)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1L)] <- off
  jacobi[cbind(i + 1L, i)] <- off
  eig <- eigen(jacobi, symmetric = TRUE)
  list(x = eig$values, w = eig$vectors[1L, ]^2)
}

setar_gl_nodes <- function(n) {
  i <- seq_len(n - 1L)
  off <- i / sqrt(4 * i^2 - 1)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1L)] <- off
  jacobi[cbind(i + 1L, i)] <- off
  eig <- eigen(jacobi, symmetric = TRUE)
  list(x = eig$values, w = eig$vectors[1L, ]^2)
}

.setar_gh10 <- setar_gh_nodes(10L)
.setar_gh16 <- setar_gh_nodes(16L)
.setar_gl32 <- setar_gl_nodes(32L)

softplus_gaussian_mean_vec <- function(mean, sd, scale) {
  out <- cpp_softplus_gaussian_mean(
    mean = as.numeric(mean),
    sd = as.numeric(sd),
    scale = as.numeric(scale),
    gh10_x = .setar_gh10$x,
    gh10_w = .setar_gh10$w,
    gh16_x = .setar_gh16$x,
    gh16_w = .setar_gh16$w,
    gl32_x = .setar_gl32$x,
    gl32_w = .setar_gl32$w
  )
  fallback <- which(is.na(out))
  if (length(fallback)) {
    out[fallback] <- vapply(
      fallback,
      function(i) softplus_gaussian_mean(mean[i], sd[i], scale),
      numeric(1)
    )
  }
  out
}

setar_normal_innovations <- function(nsim, steps, seed = NULL) {
  half <- as.integer(ceiling(nsim / 2))
  raw <- with_local_rng(
    seed,
    matrix(
      stats::rnorm(half * steps),
      nrow = half,
      ncol = steps,
      byrow = TRUE
    )
  )
  out <- matrix(0, nrow = 2L * half, ncol = steps)
  out[seq.int(1L, 2L * half, by = 2L), ] <- raw
  out[seq.int(2L, 2L * half, by = 2L), ] <- -raw
  out[seq_len(nsim), , drop = FALSE]
}

setar_row_max <- function(mat) {
  matrixStats::rowMaxs(mat)
}

setar_row_min <- function(mat) {
  matrixStats::rowMins(mat)
}

combine_forecast_score_batches <- function(scores, horizons) {
  if (is.null(scores)) {
    return(NULL)
  }
  combined <- scores |>
    purrr::map(data.table::rbindlist) |>
    data.table::rbindlist() |>
    as.data.frame()
  combined <- combined[
    order(combined$origin_index, match(combined$horizon_steps, horizons)),
    ,
    drop = FALSE
  ]
  rownames(combined) <- NULL
  combined
}

setar_mixture_quantiles <- function(
  mu,
  sig,
  probs,
  weights = NULL,
  tol = 5e-4,
  max_iter = 6L
) {
  if (is.null(weights)) {
    return(cpp_mixture_quantiles(
      mu = mu,
      sig = sig,
      probs = as.numeric(probs),
      zq_vec = stats::qnorm(probs),
      tol = as.numeric(tol),
      max_iter = as.integer(max_iter)
    ))
  }
  nb <- nrow(mu)
  norm_w <- check_probability_weights(
    weights,
    ncol(mu),
    require_unit_sum = TRUE
  )
  pos <- which(norm_w > 0)
  mu_pos <- mu[, pos, drop = FALSE]
  sig_pos <- sig[, pos, drop = FALSE]
  w_pos <- norm_w[pos]
  w_mean <- function(mat) as.vector(mat %*% w_pos)
  sd_tot_fn <- function(mu_mat, sig_mat, mu_bar) {
    sqrt(
      as.vector(sig_mat^2 %*% w_pos) +
        as.vector((mu_mat - mu_bar)^2 %*% w_pos)
    )
  }
  mu_min <- setar_row_min(mu_pos)
  mu_max <- setar_row_max(mu_pos)
  sig_min <- setar_row_min(sig_pos)
  sig_max <- setar_row_max(sig_pos)
  mu_bar <- w_mean(mu_pos)
  sd_tot <- sd_tot_fn(mu_pos, sig_pos, mu_bar)

  out <- matrix(NA_real_, nrow = nb, ncol = length(probs))
  for (j in seq_along(probs)) {
    q <- probs[j]
    zq <- stats::qnorm(q)
    lo <- mu_min + (if (zq < 0) sig_max else sig_min) * zq
    hi <- mu_max + (if (zq < 0) sig_min else sig_max) * zq
    exact <- hi - lo <= 1e-12 * pmax(1, abs(lo))
    x <- lo
    active <- which(!exact)
    if (length(active)) {
      x[active] <- pmin(
        pmax(mu_bar[active] + sd_tot[active] * zq, lo[active]),
        hi[active]
      )
      for (iter in seq_len(max_iter)) {
        u <- (x[active] - mu_pos[active, , drop = FALSE]) /
          sig_pos[active, , drop = FALSE]
        f <- w_mean(stats::pnorm(u)) - q
        still <- abs(f) >= tol
        if (!any(still)) {
          break
        }
        act2 <- active[still]
        f2 <- f[still]
        lo[act2] <- ifelse(f2 < 0, x[act2], lo[act2])
        hi[act2] <- ifelse(f2 > 0, x[act2], hi[act2])
        df <- w_mean(
          stats::dnorm(u[still, , drop = FALSE]) / sig_pos[act2, , drop = FALSE]
        )
        xn <- x[act2] - f2 / df
        bad <- !is.finite(xn) | xn <= lo[act2] | xn >= hi[act2]
        x[act2] <- ifelse(bad, 0.5 * (lo[act2] + hi[act2]), xn)
        active <- act2
      }
    }
    out[, j] <- x
  }
  out
}

#' Recursive multi-step probabilistic forecasts for velocity-SETAR/X
#'
#' @param fit An eligible object returned by [fit_velocity_setar()].
#' @param history Finite numeric matrix of original-scale glucose lags with
#'   origins in rows and at least `max(4L, fit$orders)` columns ordered lag 0
#'   (origin) newest-first. Must be strictly positive for `"log"` and
#'   `"softplus"`.
#' @param horizons Distinct positive integer forecast steps.
#' @param future_xreg For SETARX, finite numeric array with dimensions
#'   `origins x max(horizons) x fit$n_xreg`, where `[, h, ]` contains causal
#'   exogenous predictors at `origin + h - 1` under the zero-new-bolus scenario.
#'   Must be `NULL` when `fit$n_xreg == 0`.
#' @param observed Optional finite numeric matrix of observed glucose (`mg/dL`,
#'   strictly positive for `"log"` and `"softplus"`) with dimensions
#'   `origins x length(horizons)`. When supplied, Rao–Blackwellized probabilistic
#'   and point scores are returned.
#' @param nsim Positive integer number of shared Monte Carlo trajectories.
#' @param batch_size Maximum number of origins simulated per batch.
#' @param seed Optional integer seed for a local `L'Ecuyer-CMRG` stream.
#'   Antithetic standard normal draws are generated by row so larger `nsim`
#'   values nest smaller even `nsim` trajectories identically.
#' @param levels Distinct central prediction interval probabilities in `(0, 1)`,
#'   or `numeric(0)` to compute scores without interval bounds.
#' @return A list with `mean` (original-scale predictive mean matrix),
#'   `scores` (`NULL` or an origin-major data frame), `divergent` (logical),
#'   `nsim`, and `seed`. If simulated trajectories overflow or turn non-finite
#'   on any step, returns `divergent = TRUE` with `mean = NULL` and
#'   `scores = NULL` without clipping parameters or paths.
#' @details At each step `h`, the active regime is recomputed from the
#'   simulated (and historical) trajectory on the original mg/dL glucose scale
#'   as `(Y[t+h-1] - Y[t+h-4]) / 15`. At each target horizon `h`, the final
#'   Gaussian innovation is integrated out analytically (Rao–Blackwellization)
#'   for log predictive density, PIT, hypoglycemia (`< 70`) and hyperglycemia
#'   (`> 180`) probabilities, predictive mean, and prediction intervals.
#' @export
forecast_velocity_setar <- function(
  fit,
  history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL,
  observed = NULL,
  nsim = 512L,
  batch_size = 128L,
  seed = NULL,
  levels = c(0.8, 0.95)
) {
  if (!inherits(fit, "velocity_setar_fit") || !isTRUE(fit$eligible)) {
    stop("fit must be an eligible velocity-SETAR fit.", call. = FALSE)
  }
  n <- nrow(history)
  check_ar_matrix(history, n, "history")
  req_hist <- max(4L, fit$orders)
  if (
    !n ||
      ncol(history) < req_hist ||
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
  if (fit$transformation != "identity" && any(history <= 0)) {
    stop(
      "Log and softplus SETAR forecasts require strictly positive history.",
      call. = FALSE
    )
  }
  nsim <- check_step_count(nsim, "nsim", 1L)
  batch_size <- check_step_count(batch_size, "batch_size", 1L)
  seed <- check_seed(seed)
  steps <- as.integer(max(horizons))
  k <- fit$n_xreg
  if (k) {
    if (
      !is.numeric(future_xreg) ||
        !identical(as.integer(dim(future_xreg)), as.integer(c(n, steps, k))) ||
        any(!is.finite(future_xreg))
    ) {
      stop(
        "SETARX requires a finite origins x steps x predictors scenario array.",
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
        (fit$transformation != "identity" && any(observed <= 0))
    ) {
      stop(
        "observed must be a finite origins x horizons matrix (positive for log/softplus).",
        call. = FALSE
      )
    }
  }
  suffix <- if (identical(levels, numeric(0))) {
    character()
  } else {
    check_gaussian_scoring(1, 1, 1, levels)
  }
  probs <- c((1 - levels) / 2, (1 + levels) / 2)

  Z_std <- setar_normal_innovations(nsim, steps, seed)
  trans <- fit$transformation
  scale <- fit$scale
  orders <- fit$orders
  c_v <- vapply(fit$regimes, function(r) r$coef[1L], numeric(1))
  phis <- lapply(1:3, function(r) {
    fit$regimes[[r]]$coef[1L + seq_len(orders[r])]
  })
  betas <- lapply(1:3, function(r) {
    if (k) fit$regimes[[r]]$coef[1L + orders[r] + seq_len(k)] else numeric()
  })
  sd_v <- vapply(fit$regimes, function(r) sqrt(r$sigma2), numeric(1))

  hist_y <- history[, seq_len(req_hist), drop = FALSE]
  hist_z <- transform_glucose(hist_y, trans, scale)

  drift <- if (k) array(0, c(n, steps, 3L)) else NULL
  if (k) {
    for (h in seq_len(steps)) {
      scen_h <- future_xreg[, h, , drop = FALSE]
      dim(scen_h) <- c(n, k)
      for (r in 1:3) {
        drift[, h, r] <- c_v[r] + as.vector(scen_h %*% betas[[r]])
      }
    }
  }

  has_obs <- !is.null(observed)
  if (has_obs) {
    obs_z <- transform_glucose(observed, trans, scale)
    obs_jac <- glucose_log_jacobian(observed, trans, scale)
    z70 <- transform_glucose(70, trans, scale)
    z180 <- transform_glucose(180, trans, scale)
  }

  eff_batch <- min(batch_size, max(1L, as.integer(floor(65536L / nsim))))
  means <- matrix(
    NA_real_,
    n,
    length(horizons),
    dimnames = list(NULL, as.character(horizons))
  )
  scores <- if (has_obs) vector("list", length(horizons)) else NULL
  if (has_obs) {
    for (pos in seq_along(horizons)) {
      scores[[pos]] <- vector("list", ceiling(n / eff_batch))
    }
  }

  thresholds <- fit$thresholds %||% c(-2, 2)
  trans_code <- switch(trans, identity = 0L, log = 1L, softplus = 2L)
  sc_val <- if (trans == "softplus") as.numeric(scale) else 0
  hist_y_empty <- matrix(numeric(), nrow = 0L, ncol = 0L)
  hor_int <- as.integer(horizons)

  batches <- seq.int(1L, n, by = eff_batch)
  for (b_idx in seq_along(batches)) {
    b_start <- batches[b_idx]
    ii <- seq.int(b_start, min(b_start + eff_batch - 1L, n))
    nb <- length(ii)
    batch_res <- cpp_setar_forecast_batch(
      hist_z = hist_z[ii, , drop = FALSE],
      hist_y = if (trans_code == 0L) hist_y_empty else hist_y[ii, , drop = FALSE],
      Z_std = Z_std,
      c_v = c_v,
      sd_v = sd_v,
      phi1 = as.numeric(phis[[1L]]),
      phi2 = as.numeric(phis[[2L]]),
      phi3 = as.numeric(phis[[3L]]),
      drift = if (k) as.numeric(drift[ii, , , drop = FALSE]) else numeric(),
      has_drift = as.integer(k > 0L),
      steps = steps,
      horizons = hor_int,
      trans_code = trans_code,
      scale = sc_val,
      thr_low = thresholds[1L],
      thr_high = thresholds[2L]
    )
    if (isTRUE(batch_res$divergent)) {
      return(list(
        mean = NULL,
        scores = NULL,
        divergent = TRUE,
        nsim = nsim,
        seed = seed
      ))
    }

    for (pos in seq_along(horizons)) {
      h <- horizons[pos]
      mu <- batch_res$mu[[pos]]
      sig <- batch_res$sig[[pos]]
      point <- switch(
        trans,
        identity = rowMeans(mu),
        log = rowMeans(exp(mu + 0.5 * sig^2)),
        softplus = rowMeans(
          matrix(
            softplus_gaussian_mean_vec(as.vector(mu), as.vector(sig), scale),
            nrow = nb,
            ncol = nsim
          )
        )
      )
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
    }
  }

  score_rows <- if (!has_obs) {
    NULL
  } else {
    combine_forecast_score_batches(scores, horizons)
  }
  list(
    mean = means,
    scores = score_rows,
    divergent = FALSE,
    nsim = nsim,
    seed = seed
  )
}
