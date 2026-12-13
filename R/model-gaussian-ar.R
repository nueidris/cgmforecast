#' Centered square-root sufficient statistics for pooled Gaussian AR/X
#'
#' @param response Finite numeric vector of one-step responses.
#' @param lags Finite numeric matrix with one row per response and columns
#'   ordered lag 1 through lag p, where p is between 1 and 12. Rows must already
#'   respect participant and uninterrupted recording-segment boundaries.
#' @param xreg Optional finite numeric matrix of constructed exogenous inputs,
#'   aligned to each response at time t as `X[t-1]`. No dose model is inferred.
#' @return A list of class `gaussian_ar_stats` containing observation count,
#'   column means, centered augmented square-root factor, order and xreg width.
#' @details These summaries retain a QR square-root of centered predictors and
#'   response, avoiding subtraction of large raw cross-products. Merging uses
#'   the between-batch mean correction. Separate segments share coefficients
#'   but must never share lag histories. All rows are conditional transitions.
#' @export
gaussian_ar_stats <- function(response, lags, xreg = NULL) {
  if (!is.numeric(response) || !length(response) || any(!is.finite(response))) {
    stop("response must be a nonempty finite numeric vector.", call. = FALSE)
  }
  check_ar_matrix(lags, length(response), "lags")
  if (!ncol(lags) %in% 1:12) {
    stop("lags must have between 1 and 12 columns.", call. = FALSE)
  }
  if (is.null(xreg)) {
    xreg <- matrix(numeric(), length(response), 0L)
  }
  check_ar_matrix(xreg, length(response), "xreg")
  augmented <- cbind(lags, xreg, response)
  center <- colMeans(augmented)
  centered <- collapse::TRA(augmented, center, "-")
  structure(
    list(
      n = length(response),
      center = center,
      factor = ar_square_root(centered),
      order = ncol(lags),
      n_xreg = ncol(xreg)
    ),
    class = "gaussian_ar_stats"
  )
}

#' Merge Gaussian AR/X sufficient statistics
#' @param a,b Compatible objects returned by [gaussian_ar_stats()].
#' @return A `gaussian_ar_stats` object for the pooled transitions.
#' @export
add_gaussian_ar_stats <- function(a, b) {
  if (
    !inherits(a, "gaussian_ar_stats") ||
      !inherits(b, "gaussian_ar_stats") ||
      a$order != b$order ||
      a$n_xreg != b$n_xreg
  ) {
    stop("a and b must be compatible Gaussian AR statistics.", call. = FALSE)
  }
  difference <- b$center - a$center
  total <- a$n + b$n
  correction <- sqrt(a$n * (b$n / total)) * difference
  a$factor <- ar_square_root(rbind(a$factor, b$factor, correction))
  a$center <- a$center + (b$n / total) * difference
  a$n <- total
  a
}

#' Extract a smaller-order subset from Gaussian AR/X sufficient statistics
#'
#' @param stats An object returned by [gaussian_ar_stats()].
#' @param order Integer autoregressive order from `1` through `stats$order`.
#' @return A `gaussian_ar_stats` object retaining the first `order` AR lags,
#'   all exogenous columns, and the response column.
#' @export
subset_gaussian_ar_stats <- function(stats, order) {
  if (
    !inherits(stats, "gaussian_ar_stats") ||
      !is.numeric(order) ||
      length(order) != 1L ||
      !is.finite(order) ||
      order != floor(order) ||
      order < 1L ||
      order > stats$order
  ) {
    stop(
      "Supply Gaussian AR statistics and an order between 1 and stats$order.",
      call. = FALSE
    )
  }
  order <- as.integer(order)
  if (order == stats$order) {
    return(stats)
  }
  cols <- c(
    seq_len(order),
    if (stats$n_xreg) stats$order + seq_len(stats$n_xreg),
    stats$order + stats$n_xreg + 1L
  )
  structure(
    list(
      n = stats$n,
      center = stats$center[cols],
      factor = ar_square_root(stats$factor[, cols, drop = FALSE]),
      order = order,
      n_xreg = stats$n_xreg
    ),
    class = "gaussian_ar_stats"
  )
}

#' Fit pooled conditional Gaussian AR/X by QR
#' @inheritParams gaussian_ar_stats
#' @param stability_policy `"exclude"` marks nonstationary fits ineligible;
#'   `"allow"` retains them with explicit diagnostics. Coefficients are never
#'   clipped or constrained. Default exclusion is a synthetic candidate policy.
#' @param tolerance Positive QR relative rank tolerance, also used as the
#'   margin below one for the companion-matrix spectral radius.
#' @return A list of class `gaussian_ar_fit` with `coef` (intercept, AR lags,
#'   exogenous slopes), `sigma2` (RSS/n conditional ML), `rss`, `log_likelihood`,
#'   `n`, `rank`, `condition`, `stable`, `spectral_radius`, `eligible`,
#'   `failure_reason`, `order` and `n_xreg`. Condition is the exact 2-norm
#'   condition number of the centered slope design; it excludes the intercept.
#'   Rank deficiency, numerically zero residual variance and excluded instability
#'   produce an ineligible result rather than stopping candidate evaluation.
#' @details Fits condition on supplied histories, use an intercept and assume
#'   conditionally independent Gaussian innovations across segments. Forecast
#'   uncertainty subsequently conditions on estimated parameters. QR operates
#'   on centered data through its square-root summary, without normal equations.
#'   Residual variance no greater than 100 times machine epsilon squared
#'   times centered response mean square is treated as numerically zero.
#' @export
fit_gaussian_ar <- function(
  response,
  lags,
  xreg = NULL,
  stability_policy = c("exclude", "allow"),
  tolerance = 1e-10
) {
  fit_gaussian_ar_stats(
    gaussian_ar_stats(response, lags, xreg),
    stability_policy,
    tolerance
  )
}

#' Fit Gaussian AR/X from centered sufficient statistics
#' @param stats An object returned by [gaussian_ar_stats()].
#' @inheritParams fit_gaussian_ar
#' @return A `gaussian_ar_fit` as described in [fit_gaussian_ar()].
#' @export
fit_gaussian_ar_stats <- function(
  stats,
  stability_policy = c("exclude", "allow"),
  tolerance = 1e-10
) {
  stability_policy <- match.arg(stability_policy)
  if (
    !inherits(stats, "gaussian_ar_stats") ||
      length(tolerance) != 1L ||
      !is.finite(tolerance) ||
      tolerance <= 0 ||
      tolerance >= 1
  ) {
    stop(
      "Supply Gaussian AR statistics and a tolerance in (0, 1).",
      call. = FALSE
    )
  }
  width <- stats$order + stats$n_xreg
  slopes <- stats$factor[, seq_len(width), drop = FALSE]
  target <- stats$factor[, width + 1L]
  decomposition <- qr(slopes, tol = tolerance)
  rank <- decomposition$rank + 1L
  coefficients <- rep(NA_real_, width + 1L)
  names(coefficients) <- c(
    "intercept",
    paste0("ar", seq_len(stats$order)),
    if (stats$n_xreg) paste0("x", seq_len(stats$n_xreg))
  )
  singular_values <- svd(slopes, nu = 0L, nv = 0L)$d
  condition <- if (decomposition$rank < width) {
    Inf
  } else {
    max(singular_values) / min(singular_values)
  }
  rss <- sigma2 <- spectral_radius <- log_likelihood <- NA_real_
  stable <- FALSE
  reason <- character()
  if (rank < width + 1L) {
    reason <- "rank_deficient"
  } else {
    coefficients[-1L] <- qr.coef(decomposition, target)
    coefficients[1L] <- stats$center[width + 1L] -
      sum(stats$center[seq_len(width)] * coefficients[-1L])
    residuals <- qr.resid(decomposition, target)
    rss <- sum(residuals^2)
    sigma2 <- rss / stats$n
    companion <- matrix(0, stats$order, stats$order)
    companion[1L, ] <- coefficients[1L + seq_len(stats$order)]
    if (stats$order > 1L) {
      companion[cbind(2:stats$order, 1:(stats$order - 1L))] <- 1
    }
    spectral_radius <- max(Mod(eigen(companion, only.values = TRUE)$values))
    stable <- spectral_radius < 1 - tolerance
    variance_floor <- 100 * .Machine$double.eps^2 * sum(target^2) / stats$n
    if (!is.finite(sigma2) || sigma2 <= variance_floor || stats$n <= rank) {
      reason <- c(reason, "nonpositive_or_unidentified_variance")
    } else {
      log_likelihood <- -stats$n / 2 * (log(2 * pi * sigma2) + 1)
    }
    if (!stable && stability_policy == "exclude") {
      reason <- c(reason, "nonstationary")
    }
  }
  structure(
    list(
      coef = coefficients,
      sigma2 = sigma2,
      rss = rss,
      n = stats$n,
      rank = rank,
      condition = condition,
      stable = stable,
      spectral_radius = spectral_radius,
      eligible = !length(reason),
      failure_reason = paste(reason, collapse = ";"),
      order = stats$order,
      n_xreg = stats$n_xreg,
      log_likelihood = log_likelihood,
      stability_policy = stability_policy
    ),
    class = "gaussian_ar_fit"
  )
}

#' Batched analytical Gaussian AR/X marginal forecasts
#' @param fit An eligible result from [fit_gaussian_ar()].
#' @param history Finite numeric matrix, one row per forecast origin, columns
#'   lag zero (origin glucose) through lag p-1, in that order.
#' @param horizons Distinct positive integer forecast steps.
#' @param future_xreg For ARX, a finite numeric array with dimensions
#'   origins by max(horizons) by number of exogenous predictors. Entry `[i,h,k]`
#'   is constructed `X[k]` at origin+h-1 for predicting origin+h. These must be
#'   supplied causal scenarios known at the origin, never realized future doses.
#'   For AR models this must be NULL. No future scenario is constructed here.
#' @return A list with numeric matrices `mean`, `sd` and `variance`, rows in
#'   history order and columns in requested horizon order, named by horizon.
#' @details Parameters are held fixed. Innovation variance propagates through
#'   the MA coefficients: sigma2 times the sum of squared `psi[0:(h-1)]`.
#' @export
forecast_gaussian_ar <- function(
  fit,
  history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL
) {
  if (!inherits(fit, "gaussian_ar_fit") || !isTRUE(fit$eligible)) {
    stop("fit must be an eligible Gaussian AR fit.", call. = FALSE)
  }
  check_ar_matrix(history, nrow(history), "history")
  if (
    ncol(history) != fit$order ||
      !is.numeric(horizons) ||
      !length(horizons) ||
      any(!is.finite(horizons)) ||
      any(
        horizons < 1 |
          horizons > .Machine$integer.max |
          horizons != floor(horizons)
      ) ||
      anyDuplicated(horizons)
  ) {
    stop(
      "Supply p history columns and distinct positive integer horizons.",
      call. = FALSE
    )
  }
  steps <- max(horizons)
  n <- nrow(history)
  if (fit$n_xreg) {
    if (
      !is.numeric(future_xreg) ||
        !identical(
          as.integer(dim(future_xreg)),
          as.integer(c(n, steps, fit$n_xreg))
        ) ||
        any(!is.finite(future_xreg))
    ) {
      stop(
        "ARX requires a finite origins x steps x predictors scenario array.",
        call. = FALSE
      )
    }
  } else if (!is.null(future_xreg)) {
    stop(
      "AR without exogenous slopes requires future_xreg = NULL.",
      call. = FALSE
    )
  }
  phi <- fit$coef[1L + seq_len(fit$order)]
  means <- matrix(NA_real_, n, steps)
  state <- history
  psi <- numeric(steps)
  psi[1L] <- 1
  for (h in seq_len(steps)) {
    next_mean <- as.vector(fit$coef[1L] + state %*% phi)
    if (fit$n_xreg) {
      scenario <- matrix(future_xreg[, h, ], n, fit$n_xreg)
      next_mean <- next_mean +
        as.vector(
          scenario %*% fit$coef[1L + fit$order + seq_len(fit$n_xreg)]
        )
    }
    means[, h] <- next_mean
    state <- cbind(next_mean, state[, seq_len(fit$order - 1L), drop = FALSE])
    if (h > 1L) {
      j <- seq_len(min(fit$order, h - 1L))
      psi[h] <- sum(phi[j] * psi[h - j])
    }
  }
  variances <- fit$sigma2 * cumsum(psi^2)
  means <- means[, horizons, drop = FALSE]
  variance <- matrix(rep(variances[horizons], each = n), n, length(horizons))
  colnames(means) <- colnames(variance) <- as.character(horizons)
  list(mean = means, sd = sqrt(variance), variance = variance)
}

check_ar_matrix <- function(x, rows, label) {
  if (
    !is.matrix(x) ||
      !is.numeric(x) ||
      is.null(rows) ||
      nrow(x) != rows ||
      any(!is.finite(x))
  ) {
    stop(
      label,
      " must be a finite numeric matrix with matching rows.",
      call. = FALSE
    )
  }
}

ar_square_root <- function(x) {
  # Zero tolerance preserves column order; fitting uses rank-aware QR later.
  unname(qr.R(qr(x, tol = 0)))
}
