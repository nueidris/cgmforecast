#' Probabilistic forecasts from a conditional Gamma GARMA/X model
#'
#' @param fit Eligible Gamma GARMA fit with coefficients ordered intercept, AR,
#'   MA, exogenous slopes, and fields `shape`, `order`, `ma_order`, `n_xreg`.
#' @param history Positive glucose matrix, origins in rows, p lags newest first.
#' @param innovation_history Matrix of filtered log innovations log(Y)-eta,
#'   origins in rows and q lags newest first, computed using only past data.
#' @param horizons Distinct positive integer steps.
#' @param future_xreg Known origin-time scenario array, origins by steps by
#'   predictors, with step h aligned to the prediction at origin+h.
#' @param observed Optional positive matrix, origins by requested horizons.
#'   When supplied, row-level probabilistic and point scores are returned.
#' @param nsim Number of shared Monte Carlo trajectories used in mixtures.
#' @param batch_size Maximum origins evaluated at a time.
#' @param seed Optional integer seed for a local L'Ecuyer-CMRG stream.
#'   Identical seeds and increasing nsim produce nested trajectories.
#' @param levels Distinct central prediction interval probabilities.
#' @return List with `mean` matrix, `scores` (NULL or an origin-major data
#'   frame including `origin_index` and `horizon_steps`) and Monte Carlo settings.
#'   Infinite means are reported as Inf; point scores then are not finite.
#' @details The final Gamma observation is integrated out analytically. All
#'   origins share simulated log-Gamma innovations, so marginal mixtures have
#'   common random numbers. The mean uses exact Gamma fractional moments, and
#'   is infinite if any required moment does not exist. Parameters, history,
#'   and the covariate scenario are conditioned on; their uncertainty is omitted.
#'   Monte Carlo memory is O(nsim * (max(horizons) + p + q + batch_size)).
#' @export
forecast_gamma_garma <- function(
  fit,
  history,
  innovation_history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL,
  observed = NULL,
  nsim = 1024L,
  batch_size = 128L,
  seed = NULL,
  levels = c(0.8, 0.95)
) {
  if (!inherits(fit, "gamma_garma_fit") || !isTRUE(fit$eligible)) {
    stop("fit must be an eligible Gamma GARMA fit.", call. = FALSE)
  }
  n <- nrow(history)
  check_ar_matrix(history, n, "history")
  check_ar_matrix(innovation_history, n, "innovation_history")
  p <- fit$order
  q <- fit$ma_order
  k <- fit$n_xreg
  if (
    !n ||
      ncol(history) != p ||
      ncol(innovation_history) != q ||
      any(history <= 0) ||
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
      "Supply positive history, matching lag dimensions and distinct positive integer horizons.",
      call. = FALSE
    )
  }
  if (
    length(fit$shape) != 1L ||
      !is.finite(fit$shape) ||
      fit$shape <= 0 ||
      length(fit$coef) != 1L + p + q + k ||
      any(!is.finite(fit$coef))
  ) {
    stop(
      "fit must have finite coefficients and a positive finite shape.",
      call. = FALSE
    )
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
  steps <- max(horizons)
  if (k) {
    if (
      !is.numeric(future_xreg) ||
        !identical(as.integer(dim(future_xreg)), as.integer(c(n, steps, k))) ||
        any(!is.finite(future_xreg))
    ) {
      stop(
        "Gamma GARMA/X requires a finite origins x steps x predictors scenario array.",
        call. = FALSE
      )
    }
  } else if (!is.null(future_xreg)) {
    stop("future_xreg must be NULL without exogenous slopes.", call. = FALSE)
  }
  if (
    !is.null(observed) &&
      (!is.matrix(observed) ||
        !is.numeric(observed) ||
        !identical(
          as.integer(dim(observed)),
          as.integer(c(n, length(horizons)))
        ) ||
        any(!is.finite(observed) | observed <= 0))
  ) {
    stop(
      "observed must be a positive finite origins x horizons matrix.",
      call. = FALSE
    )
  }
  suffix <- check_gaussian_scoring(1, 1, 1, levels)
  if (!is.null(seed)) {
    withr::local_seed(
      seed,
      .rng_kind = "L'Ecuyer-CMRG",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    )
  }
  # By-row generation ensures that a larger nsim retains all earlier paths.
  uniforms <- matrix(stats::runif(nsim * steps), nrow = nsim, byrow = TRUE)
  shape <- fit$shape
  phi <- fit$coef[1L + seq_len(p)]
  theta <- fit$coef[1L + p + seq_len(q)]
  beta <- fit$coef[1L + p + q + seq_len(k)]
  hist <- log(history)
  ehist <- innovation_history
  sim_y <- matrix(0, nsim, p)
  sim_e <- matrix(0, nsim, q)
  psi <- numeric(steps)
  psi[1L] <- 1
  means <- matrix(
    NA_real_,
    n,
    length(horizons),
    dimnames = list(NULL, as.character(horizons))
  )
  scores <- vector("list", length(horizons))
  for (h in seq_len(steps)) {
    eta <- rep(fit$coef[1L], n)
    if (p) {
      eta <- eta + as.vector(hist %*% phi)
    }
    if (q) {
      eta <- eta + as.vector(ehist %*% theta)
    }
    if (k) {
      eta <- eta + as.vector(matrix(future_xreg[, h, ], n, k) %*% beta)
    }
    shift <- rep(0, nsim)
    if (p) {
      shift <- shift + as.vector(sim_y %*% phi)
    }
    if (q) {
      shift <- shift + as.vector(sim_e %*% theta)
    }
    if (h > 1L) {
      j <- seq_len(min(p, h - 1L))
      psi[h] <- sum(phi[j] * psi[h - j])
      if (h - 1L <= q) psi[h] <- psi[h] + theta[h - 1L]
    }
    pos <- match(h, horizons)
    if (!is.na(pos)) {
      powers <- if (h > 1L) psi[seq.int(2L, h)] else numeric()
      log_moment <- if (any(shape + powers <= 0)) {
        Inf
      } else {
        sum(lgamma(shape + powers) - lgamma(shape) - powers * log(shape))
      }
      means[, pos] <- exp(eta + log_moment)
      if (!is.null(observed)) {
        # Mixture CDF for exp(shift) * Gamma(shape, scale=1/shape).
        cdf <- function(log_x) {
          mean(stats::pgamma(exp(log_x + log(shape) - shift), shape))
        }
        quant <- vapply(
          c((1 - levels) / 2, (1 + levels) / 2),
          function(prob) {
            log_q <- log(stats::qgamma(prob, shape)) - log(shape)
            lo <- log_q + min(shift)
            hi <- log_q + max(shift)
            if (lo == hi) {
              lo
            } else {
              stats::uniroot(
                function(x) cdf(x) - prob,
                c(lo, hi),
                tol = 1e-10
              )$root
            }
          },
          numeric(1)
        )
        out <- vector("list", ceiling(n / batch_size))
        for (b in seq_along(out)) {
          ii <- seq.int((b - 1L) * batch_size + 1L, min(b * batch_size, n))
          y <- observed[ii, pos]
          log_ratio <- outer(log(y) + log(shape) - eta[ii], shift, "-")
          ratio <- exp(log_ratio)
          log_d <- shape * log_ratio - ratio - lgamma(shape) - log(y)
          log_d[is.nan(log_d)] <- -Inf
          mx <- apply(log_d, 1L, max)
          log_density <- mx + log(rowMeans(exp(log_d - mx)))
          log_density[!is.finite(mx)] <- -Inf
          pit <- rowMeans(stats::pgamma(ratio, shape))
          low <- rowMeans(stats::pgamma(
            exp(outer(log(70) + log(shape) - eta[ii], shift, "-")),
            shape
          ))
          high <- rowMeans(stats::pgamma(
            exp(outer(log(180) + log(shape) - eta[ii], shift, "-")),
            shape,
            lower.tail = FALSE
          ))
          point <- means[ii, pos]
          err <- point - y
          row <- data.frame(
            origin_index = ii,
            horizon_steps = h,
            nlpd = -log_density,
            me = err,
            mae = abs(err),
            mse = err^2,
            gmse = glucose_squared_error(y, err),
            pit = pit,
            p_low = low,
            p_high = high,
            brier_low = (low - (y < 70))^2,
            brier_high = (high - (y > 180))^2
          )
          for (j in seq_along(levels)) {
            lower <- exp(eta[ii] + quant[j])
            upper <- exp(eta[ii] + quant[j + length(levels)])
            row[[paste0("lower_", suffix[j])]] <- lower
            row[[paste0("upper_", suffix[j])]] <- upper
            row[[paste0("picp_", suffix[j])]] <- as.numeric(
              y >= lower & y <= upper
            )
            row[[paste0("mpiw_", suffix[j])]] <- upper - lower
          }
          out[[b]] <- row
        }
        scores[[pos]] <- as.data.frame(data.table::rbindlist(out))
      }
    }
    if (h < steps) {
      noise <- log(stats::qgamma(uniforms[, h], shape, scale = 1 / shape))
      if (any(!is.finite(noise))) {
        stop(
          "Non-finite simulated log-Gamma innovation; shape is numerically unsupported.",
          call. = FALSE
        )
      }
      if (p) {
        hist <- cbind(eta, hist[, seq_len(p - 1L), drop = FALSE])
        sim_y <- cbind(shift + noise, sim_y[, seq_len(p - 1L), drop = FALSE])
      }
      if (q) {
        ehist <- cbind(rep(0, n), ehist[, seq_len(q - 1L), drop = FALSE])
        sim_e <- cbind(noise, sim_e[, seq_len(q - 1L), drop = FALSE])
      }
    }
  }
  score_rows <- if (is.null(observed)) {
    NULL
  } else {
    as.data.frame(data.table::rbindlist(scores))
  }
  if (!is.null(score_rows)) {
    score_rows <- score_rows[
      order(score_rows$origin_index, match(score_rows$horizon_steps, horizons)),
      ,
      drop = FALSE
    ]
    rownames(score_rows) <- NULL
  }
  list(mean = means, scores = score_rows, nsim = nsim, seed = seed)
}
