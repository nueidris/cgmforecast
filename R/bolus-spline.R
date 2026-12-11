#' Four natural cubic spline weights on a five-minute bolus lag grid
#' @param history_steps Number of five-minute dose bins, including lag zero.
#' @return A matrix with one row per lag and four columns. The basis includes
#'   its intercept and uses fixed, equally spaced interior knots.
#' @export
bolus_spline_basis <- function(history_steps) {
  check_step_count(history_steps, "history_steps", 4L)
  lags <- seq_len(history_steps) - 1L
  splines::ns(lags, df = 4L, intercept = TRUE)
}

#' Project recorded delivered boluses into a zero-new-dose forecast scenario
#' @param doses Numeric matrix of verified delivered units, one row per
#'   origin, starting with the most recent completed interval.
#' @param steps Number of future glucose transitions.
#' @return Array indexed by origin, glucose transition and basis column.
#'   The first transition uses the dose history through the forecast origin.
#' @export
bolus_spline_scenario <- function(doses, steps = 12L) {
  check_step_count(steps, "steps", 1L)
  if (
    !is.matrix(doses) ||
      !is.numeric(doses) ||
      any(!is.finite(doses) | doses < 0)
  ) {
    stop("Use finite nonnegative recorded doses. Missing doses are unknown.")
  }
  basis <- bolus_spline_basis(ncol(doses))
  result <- array(0, c(nrow(doses), steps, ncol(basis)))
  for (h in seq_len(min(steps, ncol(doses)))) {
    past <- seq_len(ncol(doses) - h + 1L)
    result[, h, ] <- doses[, past, drop = FALSE] %*%
      basis[past + h - 1L, , drop = FALSE]
  }
  result
}

lfo_bolus_design <- function(index, design, history_steps) {
  rows <- design$row
  earliest <- pmax(rows - history_steps, 1L)
  covered <- cummax(replace(
    seq_len(nrow(index)),
    index$rapid_insulin_observed,
    0L
  ))
  eligible <- which(
    rows > history_steps &
      index$segment_id[earliest] == index$segment_id[rows] &
      covered[pmax(rows - 1L, 1L)] < rows - history_steps
  )
  lags <- outer(rows[eligible], seq_len(history_steps), `-`)
  doses <- matrix(
    index$rapid_insulin_units[lags],
    length(eligible),
    history_steps
  )
  design$response <- design$response[eligible]
  design$row <- rows[eligible]
  design$lags <- design$lags[eligible, , drop = FALSE]
  design$tranche <- design$tranche[eligible]
  design$xreg <- doses %*% bolus_spline_basis(history_steps)
  design
}
