#' Fit a Gaussian forecasting baseline
#'
#' @param history Data frame with unique `origin_id`, `glucose_lag_0`, and,
#'   for extrapolation, `glucose_lag_3`.
#' @param targets Data frame with unique (`origin_id`, `horizon_steps`) pairs
#'   and `target_glucose_mg_dl`. Supply only outcomes observed within the
#'   permitted training prefix for every participant.
#' @param method Either `"persistence"` or `"extrapolation"` (fixed k = 3).
#' @return A fitted baseline with horizon-specific zero-mean error variances.
#'   Variance is the mean squared historical forecast error, without bias
#'   correction. Zero or nonfinite estimates are rejected.
#' @export
fit_baseline <- function(
  history,
  targets,
  method = c("persistence", "extrapolation")
) {
  method <- match.arg(method)
  history <- as.data.frame(history)
  targets <- as.data.frame(targets)
  required <- c("origin_id", "glucose_lag_0")
  if (method == "extrapolation") {
    required <- c(required, "glucose_lag_3")
  }
  if (
    !all(required %in% names(history)) ||
      !all(
        c("origin_id", "horizon_steps", "target_glucose_mg_dl") %in%
          names(targets)
      )
  ) {
    stop("Missing required history or target columns.", call. = FALSE)
  }
  if (
    anyNA(history$origin_id) ||
      anyDuplicated(history$origin_id) ||
      anyNA(targets$origin_id) ||
      anyDuplicated(targets[c("origin_id", "horizon_steps")]) ||
      !nrow(targets) ||
      !is.numeric(targets$horizon_steps) ||
      any(
        !is.finite(targets$horizon_steps) |
          targets$horizon_steps <= 0 |
          targets$horizon_steps != floor(targets$horizon_steps)
      )
  ) {
    stop(
      "Origins and positive integer horizon pairs must be unique and nonmissing.",
      call. = FALSE
    )
  }
  index <- match(targets$origin_id, history$origin_id)
  if (anyNA(index)) {
    stop("Every target must have a matching history.", call. = FALSE)
  }
  prediction <- baseline_mean(
    history[index, , drop = FALSE],
    targets$horizon_steps,
    method
  )
  if (
    !is.numeric(targets$target_glucose_mg_dl) ||
      any(!is.finite(targets$target_glucose_mg_dl))
  ) {
    stop("Target glucose must be finite numeric values.", call. = FALSE)
  }
  squared_error <- (targets$target_glucose_mg_dl - prediction)^2
  variance <- tapply(squared_error, targets$horizon_steps, mean)
  variance <- stats::setNames(as.numeric(variance), names(variance))
  if (any(!is.finite(variance) | variance <= 0)) {
    stop("Baseline error variances must be finite and positive.", call. = FALSE)
  }
  structure(list(method = method, variance = variance), class = "cgm_baseline")
}

baseline_mean <- function(history, horizons, method) {
  current <- history$glucose_lag_0
  if (!is.numeric(current) || any(!is.finite(current))) {
    stop("Current glucose must be finite numeric values.", call. = FALSE)
  }
  if (method == "persistence") {
    return(current)
  }
  previous <- history$glucose_lag_3
  if (!is.numeric(previous) || any(!is.finite(previous))) {
    stop("Lag-three glucose must be finite numeric values.", call. = FALSE)
  }
  current + horizons / 3 * (current - previous)
}

#' Predict with a fitted Gaussian baseline
#'
#' @param fit Object returned by [fit_baseline()].
#' @param history Data frame with the same required history columns used in fit.
#' @param horizons Positive integer horizon steps previously calibrated.
#' @return Data frame with `origin_id`, `horizon_steps`, `mean`, and `variance`.
#' @export
predict_baseline <- function(
  fit,
  history,
  horizons = as.integer(names(fit$variance))
) {
  if (!inherits(fit, "cgm_baseline")) {
    stop("Invalid baseline fit.", call. = FALSE)
  }
  history <- as.data.frame(history)
  required <- c("origin_id", "glucose_lag_0")
  if (fit$method == "extrapolation") {
    required <- c(required, "glucose_lag_3")
  }
  if (
    !all(required %in% names(history)) ||
      anyNA(history$origin_id) ||
      anyDuplicated(history$origin_id)
  ) {
    stop(
      "History must have required columns and unique nonmissing origins.",
      call. = FALSE
    )
  }
  if (
    !is.numeric(horizons) ||
      !length(horizons) ||
      any(!is.finite(horizons)) ||
      any(horizons <= 0 | horizons != floor(horizons)) ||
      anyDuplicated(horizons) ||
      any(!as.character(horizons) %in% names(fit$variance))
  ) {
    stop("Horizons must be unique calibrated positive integers.", call. = FALSE)
  }
  index <- rep(seq_len(nrow(history)), each = length(horizons))
  h <- rep(horizons, times = nrow(history))
  data.frame(
    origin_id = history$origin_id[index],
    horizon_steps = h,
    mean = baseline_mean(history[index, , drop = FALSE], h, fit$method),
    variance = unname(fit$variance[as.character(h)])
  )
}
