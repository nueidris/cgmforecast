# Normalized increasing C2 transition in Appendix A. Reflect the upper half
# to evaluate the polynomial near its zero endpoint on both halves.
glucose_transition <- function(distance, width) {
  u <- pmin(1, pmax(0, distance / width))
  x <- 2 * pmin(u, 1 - u)
  lower <- x^3 * (1 - x / 2)
  ifelse(u <= 0.5, lower, 1 - lower)
}

#' Glucose-specific mean squared prediction error
#'
#' Equation (2), Table I, and Appendix A of Del Favero, Facchinetti and
#' Cobelli (2012), doi:10.1109/TBME.2012.2185234. Distances for the
#' sigmoid-like transitions are centered on the published interval midpoints.
#' See docs/mathematical_specifications.md for the printed-coordinate issue.
#' @param observed Finite observed glucose concentrations in mg/dL.
#' @param predicted Finite model point predictions in mg/dL, in matching order.
#' @return A scalar mean loss in squared mg/dL.
#' @export
glucose_mse <- function(observed, predicted) {
  if (
    !is.numeric(observed) ||
      !is.numeric(predicted) ||
      !length(observed) ||
      length(observed) != length(predicted) ||
      any(!is.finite(observed)) ||
      any(!is.finite(predicted))
  ) {
    stop("Supply nonempty, equally sized, finite numeric vectors.")
  }
  mean(glucose_squared_error(observed, predicted - observed))
}

glucose_squared_error <- function(observed, error) {
  low <- glucose_transition(85 - observed, 30) * glucose_transition(error, 10)
  high <- glucose_transition(observed - 155, 100) *
    glucose_transition(-error, 20)
  (1 + 1.5 * low + high) * error^2
}
