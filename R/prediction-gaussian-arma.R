#' Batched conditional Gaussian ARMA/X forecasts
#' @param fit An eligible Gaussian ARMA fit.
#' @param history Numeric matrix with one row per origin and p columns,
#'   containing the origin value and earlier values, newest first.
#' @param innovation_history Numeric matrix with one row per origin and q
#'   columns of filtered innovations, newest first. Innovations must be
#'   reconstructed causally within each recording segment using the fitted
#'   model's initialization.
#' @param horizons Distinct positive integer forecast steps.
#' @param future_xreg For ARMAX, a finite numeric array of dimensions origins
#'   by maximum horizon by predictors. Values must be scenarios available at
#'   the origin, such as the zero-new-dose projection of recorded boluses;
#'   realized future doses must not be used. For ARMA this must be NULL.
#' @return A list with matrices `mean`, `sd`, and `variance`, with rows in
#'   origin order and columns in requested horizon order.
#' @details Forecasts condition on the supplied innovation state and fixed
#'   parameters. Future innovations have zero conditional mean and variance
#'   sigma2. Forecast variances sum squared ARMA impulse responses; parameter
#'   uncertainty and uncertainty in the supplied state are not included.
#' @export
forecast_gaussian_arma <- function(
  fit,
  history,
  innovation_history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL
) {
  if (!inherits(fit, "gaussian_arma_fit") || !isTRUE(fit$eligible)) {
    stop("fit must be an eligible Gaussian ARMA fit.", call. = FALSE)
  }
  n <- nrow(history)
  check_ar_matrix(history, n, "history")
  check_ar_matrix(innovation_history, n, "innovation_history")
  p <- fit$order
  q <- fit$ma_order
  if (
    ncol(history) != p ||
      ncol(innovation_history) != q ||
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
      "Supply p and q history columns and distinct positive integer horizons.",
      call. = FALSE
    )
  }
  steps <- max(horizons)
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
        "ARMAX requires a finite origins x steps x predictors scenario array.",
        call. = FALSE
      )
    }
  } else if (!is.null(future_xreg)) {
    stop(
      "ARMA without exogenous slopes requires future_xreg = NULL.",
      call. = FALSE
    )
  }
  phi <- fit$coef[1L + seq_len(p)]
  theta <- fit$coef[1L + p + seq_len(q)]
  beta <- fit$coef[1L + p + q + seq_len(fit$n_xreg)]
  means <- matrix(NA_real_, n, steps)
  psi <- numeric(steps)
  psi[1L] <- 1
  for (h in seq_len(steps)) {
    next_mean <- rep(fit$coef[1L], n)
    if (p) {
      next_mean <- next_mean + as.vector(history %*% phi)
    }
    if (q) {
      next_mean <- next_mean + as.vector(innovation_history %*% theta)
    }
    if (fit$n_xreg) {
      scenario <- matrix(future_xreg[, h, ], n, fit$n_xreg)
      next_mean <- next_mean + as.vector(scenario %*% beta)
    }
    means[, h] <- next_mean
    if (p) {
      history <- cbind(next_mean, history[, seq_len(p - 1L), drop = FALSE])
    }
    if (q) {
      innovation_history <- cbind(
        rep(0, n),
        innovation_history[, seq_len(q - 1L), drop = FALSE]
      )
    }
    if (h > 1L) {
      j <- seq_len(min(p, h - 1L))
      psi[h] <- sum(phi[j] * psi[h - j])
      if (h - 1L <= q) psi[h] <- psi[h] + theta[h - 1L]
    }
  }
  variances <- fit$sigma2 * cumsum(psi^2)
  means <- means[, horizons, drop = FALSE]
  variance <- matrix(rep(variances[horizons], each = n), n, length(horizons))
  colnames(means) <- colnames(variance) <- as.character(horizons)
  list(mean = means, sd = sqrt(variance), variance = variance)
}
