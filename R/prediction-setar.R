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
  out <- numeric(length(mean))
  z0 <- sd == 0
  if (any(z0)) {
    out[z0] <- softplus_inverse_map(mean[z0], scale)
  }
  small <- !z0 & (sd / scale <= 0.25)
  if (any(small)) {
    m <- mean[small]
    s <- sd[small]
    acc <- numeric(length(m))
    x <- .setar_gh10$x
    w <- .setar_gh10$w
    for (k in seq_along(x)) {
      acc <- acc + w[k] * softplus_inverse_map(m + s * x[k], scale)
    }
    out[small] <- acc
  }
  medium_smooth <- !z0 & !small & (mean - 6.5 * sd >= 0)
  if (any(medium_smooth)) {
    m <- mean[medium_smooth]
    s <- sd[medium_smooth]
    acc <- numeric(length(m))
    x <- .setar_gh16$x
    w <- .setar_gh16$w
    for (k in seq_along(x)) {
      acc <- acc + w[k] * softplus_inverse_map(m + s * x[k], scale)
    }
    out[medium_smooth] <- acc
  }
  rem_idx <- which(!z0 & !small & !medium_smooth)
  if (length(rem_idx)) {
    m <- mean[rem_idx]
    s <- sd[rem_idx]
    r <- m / s
    acc <- m * stats::pnorm(r) + s * stats::dnorm(r)
    cap <- 38 * scale
    lo1 <- pmax(m - 7.5 * s, -cap)
    hi1 <- pmin(m + 7.5 * s, 0)
    span1 <- pmax(0, hi1 - lo1)
    mid1 <- 0.5 * (lo1 + hi1)
    h1 <- 0.5 * span1
    lo2 <- pmax(m - 7.5 * s, 0)
    hi2 <- pmin(m + 7.5 * s, cap)
    span2 <- pmax(0, hi2 - lo2)
    mid2 <- 0.5 * (lo2 + hi2)
    h2 <- 0.5 * span2
    x <- .setar_gl32$x
    w <- .setar_gl32$w
    has1 <- span1 > 0
    if (any(has1)) {
      m1 <- m[has1]
      s1 <- s[has1]
      mid <- mid1[has1]
      hh <- h1[has1]
      sp <- span1[has1]
      r1 <- numeric(length(m1))
      for (k in seq_along(x)) {
        z <- mid + hh * x[k]
        r1 <- r1 + w[k] * log1p(exp(z / scale)) * stats::dnorm((z - m1) / s1)
      }
      acc[has1] <- acc[has1] + (scale / s1) * sp * r1
    }
    has2 <- span2 > 0
    if (any(has2)) {
      m2 <- m[has2]
      s2 <- s[has2]
      mid <- mid2[has2]
      hh <- h2[has2]
      sp <- span2[has2]
      r2 <- numeric(length(m2))
      for (k in seq_along(x)) {
        z <- mid + hh * x[k]
        r2 <- r2 + w[k] * log1p(exp(-z / scale)) * stats::dnorm((z - m2) / s2)
      }
      acc[has2] <- acc[has2] + (scale / s2) * sp * r2
    }
    out[rem_idx] <- acc
    neg_tail <- (m + 4 * s) < 0
    if (any(neg_tail)) {
      bad <- rem_idx[neg_tail]
      out[bad] <- vapply(
        bad,
        function(i) softplus_gaussian_mean(mean[i], sd[i], scale),
        numeric(1)
      )
    }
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
  nb <- nrow(mu)
  if (is.null(weights)) {
    mu_pos <- mu
    sig_pos <- sig
    w_mean <- rowMeans
    sd_tot_fn <- function(mu_mat, sig_mat, mu_bar) {
      sqrt(rowMeans(sig_mat^2) + rowMeans((mu_mat - mu_bar)^2))
    }
  } else {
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
#' @param levels Distinct central prediction interval probabilities in `(0, 1)`.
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
  suffix <- check_gaussian_scoring(1, 1, 1, levels)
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

  batches <- seq.int(1L, n, by = eff_batch)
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
          divergent = TRUE,
          nsim = nsim,
          seed = seed
        ))
      }
      reg_h <- rep.int(1L, N)
      s2 <- which(v_h < -2)
      s3 <- which(v_h > 2)
      if (length(s2)) {
        reg_h[s2] <- 2L
      }
      if (length(s3)) {
        reg_h[s3] <- 3L
      }

      mu <- if (k) rep(drift[ii, h, 1L], times = nsim) else rep(c_v[1L], N)
      phi1 <- phis[[1L]]
      for (j in seq_along(phi1)) {
        mu <- mu + phi1[j] * Z_traj[, cur + 1L - j]
      }
      if (length(s2)) {
        m2 <- if (k) {
          rep(drift[ii, h, 2L], times = nsim)[s2]
        } else {
          rep(c_v[2L], length(s2))
        }
        phi2 <- phis[[2L]]
        for (j in seq_along(phi2)) {
          m2 <- m2 + phi2[j] * Z_traj[s2, cur + 1L - j]
        }
        mu[s2] <- m2
      }
      if (length(s3)) {
        m3 <- if (k) {
          rep(drift[ii, h, 3L], times = nsim)[s3]
        } else {
          rep(c_v[3L], length(s3))
        }
        phi3 <- phis[[3L]]
        for (j in seq_along(phi3)) {
          m3 <- m3 + phi3[j] * Z_traj[s3, cur + 1L - j]
        }
        mu[s3] <- m3
      }
      if (any(!is.finite(mu))) {
        return(list(
          mean = NULL,
          scores = NULL,
          divergent = TRUE,
          nsim = nsim,
          seed = seed
        ))
      }
      sig <- sd_v[reg_h]

      pos <- match(h, horizons)
      if (!is.na(pos)) {
        dim(mu) <- c(nb, nsim)
        dim(sig) <- c(nb, nsim)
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
        dim(mu) <- NULL
        dim(sig) <- NULL
      }

      if (h < steps) {
        z_next <- mu + sig * rep(Z_std[, h], each = nb)
        if (any(!is.finite(z_next))) {
          return(list(
            mean = NULL,
            scores = NULL,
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
