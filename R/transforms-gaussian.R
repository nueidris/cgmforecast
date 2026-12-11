#' Transform observed glucose to a Gaussian working scale
#'
#' @param y Finite numeric glucose vector or matrix. Log and softplus require
#'   strictly positive values.
#' @param transformation Identity, log or softplus.
#' @param scale Positive finite softplus scale in glucose units. Use NULL
#'   for identity and log.
#' @return Numeric values with the dimensions of the input.
#' @export
transform_glucose <- function(
  y,
  transformation = c("identity", "log", "softplus"),
  scale = NULL
) {
  transformation <- match.arg(transformation)
  check_glucose_transform(y, transformation, scale)
  switch(
    transformation,
    identity = y,
    log = log(y),
    softplus = y + scale * softplus_log_denominator(y, scale)
  )
}

#' Map the Gaussian working scale back to glucose
#'
#' @param z Finite numeric latent vector or matrix.
#' @inheritParams transform_glucose
#' @return Numeric values with the dimensions of the input. Values outside
#'   the representable double range can underflow to zero or overflow.
#' @details This is a monotonic map for observations or quantiles. For the
#'   mean on the glucose scale, use [transformed_gaussian_mean()].
#' @export
inverse_transform_glucose <- function(
  z,
  transformation = c("identity", "log", "softplus"),
  scale = NULL
) {
  transformation <- match.arg(transformation)
  check_glucose_transform(z, transformation, scale, latent = TRUE)
  switch(
    transformation,
    identity = z,
    log = exp(z),
    softplus = softplus_inverse_map(z, scale)
  )
}

#' Log-Jacobian for the density of observed glucose
#'
#' @inheritParams transform_glucose
#' @return The log derivative of the map from glucose to the latent scale,
#'   with the dimensions of the input. Add it to the latent log density.
#' @export
glucose_log_jacobian <- function(
  y,
  transformation = c("identity", "log", "softplus"),
  scale = NULL
) {
  transformation <- match.arg(transformation)
  check_glucose_transform(y, transformation, scale)
  switch(
    transformation,
    identity = y * 0,
    log = -log(y),
    softplus = -softplus_log_denominator(y, scale)
  )
}

check_glucose_scale <- function(transformation, scale) {
  if (transformation == "softplus") {
    if (
      !is.numeric(scale) ||
        length(scale) != 1L ||
        !is.finite(scale) ||
        scale <= 0
    ) {
      stop("Softplus requires a positive finite scale.", call. = FALSE)
    }
  } else if (!is.null(scale)) {
    stop("Supply a scale only for softplus.", call. = FALSE)
  }
}

check_glucose_transform <- function(x, transformation, scale, latent = FALSE) {
  check_glucose_scale(transformation, scale)
  if (!is.numeric(x) || any(!is.finite(x))) {
    stop("Transformations require finite numeric values.", call. = FALSE)
  }
  if (!latent && transformation != "identity" && any(x <= 0)) {
    stop("Log and softplus require positive observed glucose.", call. = FALSE)
  }
}

softplus_log_denominator <- function(y, scale) {
  ratio <- y / scale
  result <- ratio
  large <- ratio > log(2)
  tiny <- ratio < .Machine$double.xmin
  middle <- !large & !tiny
  result[large] <- log1p(-exp(-ratio[large]))
  result[middle] <- log(-expm1(-ratio[middle]))
  # Computing log(y/a) directly here would first round or underflow y/a.
  result[tiny] <- log(y[tiny]) - log(scale)
  result
}

softplus_inverse_map <- function(z, scale) {
  ratio <- -abs(z) / scale
  correction <- scale * log1p(exp(ratio))
  tiny <- ratio < log(.Machine$double.eps)
  # Rescaling before exponentiating can recover a representable product.
  correction[tiny] <- exp(log(scale) + ratio[tiny])
  pmax(z, 0) + correction
}

#' Fit a conditional Gaussian AR/X with a fixed glucose transformation
#'
#' @inheritParams fit_gaussian_ar
#' @inheritParams transform_glucose
#' @return An object from [fit_gaussian_ar()] with `transformation`, `scale`,
#'   `latent_log_likelihood` and `log_jacobian`. The `log_likelihood` field
#'   includes the Jacobian for every response. Fitted coefficients and
#'   innovation variance are on the working scale. Use
#'   [transform_glucose()] on histories before [forecast_gaussian_ar()].
#' @details The response and each of its supplied glucose lags are transformed.
#'   Exogenous regressors and the conditional response mask are retained.
#' @export
fit_transformed_gaussian_ar <- function(
  response,
  lags,
  xreg = NULL,
  transformation = c("identity", "log", "softplus"),
  scale = NULL,
  stability_policy = c("exclude", "allow"),
  tolerance = 1e-10
) {
  transformation <- match.arg(transformation)
  stability_policy <- match.arg(stability_policy)
  response_latent <- transform_glucose(response, transformation, scale)
  lags_latent <- transform_glucose(lags, transformation, scale)
  fit <- fit_gaussian_ar(
    response_latent,
    lags_latent,
    xreg,
    stability_policy,
    tolerance
  )
  fit$transformation <- transformation
  fit["scale"] <- list(scale)
  fit$latent_log_likelihood <- fit$log_likelihood
  fit$log_jacobian <- sum(glucose_log_jacobian(response, transformation, scale))
  fit$log_likelihood <- fit$latent_log_likelihood + fit$log_jacobian
  fit
}

#' Profile the softplus scale on one initial training design
#'
#' @inheritParams fit_gaussian_ar
#' @param bounds A positive finite increasing pair on the original scale.
#'   Defaults to 0.01 and 10 times the median training response.
#' @param grid_size Number of log-spaced profile evaluations, including both
#'   endpoints.
#' @param flat_tolerance Profile variation at or below this absolute difference
#'   in total log likelihood is flagged as flat if the grid is fully eligible.
#' @return Selected `scale`, fitted `fit`, `log_likelihood`, `n`, `eligible`,
#'   `failure_reason`, and diagnostics `bounds`, `grid`, `likelihood_range`,
#'   `flat`, `boundary`, `boundary_side` and `converged`. The grid includes
#'   endpoint likelihoods and eligibility. The fit is NULL if all trials are
#'   ineligible. Flat and boundary flags describe the profile.
#' @details Call once per candidate structure on its initial training
#'   transitions, then freeze the returned scale for subsequent refits. Fit
#'   all trials on the supplied rows by conditional Gaussian ML and rank
#'   eligible trials by original-scale likelihood. Refine the best grid point
#'   within its adjacent cells using bounded optimization on log scale, and
#'   compare the refined solution with the grid. Endpoints count as boundary
#'   solutions within 1e-6 on log scale.
#' @export
profile_softplus_ar <- function(
  response,
  lags,
  xreg = NULL,
  bounds = NULL,
  stability_policy = c("exclude", "allow"),
  tolerance = 1e-10,
  grid_size = 25L,
  flat_tolerance = 0.01
) {
  stability_policy <- match.arg(stability_policy)
  fit_at_scale <- function(scale) {
    fit_transformed_gaussian_ar(
      response,
      lags,
      xreg,
      "softplus",
      scale,
      stability_policy,
      tolerance
    )
  }
  profile_softplus_scale(
    response,
    fit_at_scale,
    bounds,
    grid_size,
    flat_tolerance
  )
}

profile_softplus_scale <- function(
  response,
  fit_at_scale,
  bounds = NULL,
  grid_size = 25L,
  flat_tolerance = 0.01
) {
  if (!length(response)) {
    stop("Profiling requires a nonempty initial response.", call. = FALSE)
  }
  check_glucose_transform(response, "softplus", 1)
  if (is.null(bounds)) {
    bounds <- stats::median(response) * c(0.01, 10)
  }
  if (
    !is.numeric(bounds) ||
      length(bounds) != 2L ||
      any(!is.finite(bounds)) ||
      bounds[1L] <= 0 ||
      bounds[2L] <= bounds[1L]
  ) {
    stop(
      "Profile bounds must be positive, finite and increasing.",
      call. = FALSE
    )
  }
  if (
    !is.numeric(grid_size) ||
      length(grid_size) != 1L ||
      !is.finite(grid_size) ||
      grid_size < 3L ||
      grid_size > .Machine$integer.max ||
      grid_size != floor(grid_size) ||
      !is.numeric(flat_tolerance) ||
      length(flat_tolerance) != 1L ||
      !is.finite(flat_tolerance) ||
      flat_tolerance < 0
  ) {
    stop(
      "Use at least three grid points and a nonnegative flat tolerance.",
      call. = FALSE
    )
  }

  log_grid <- seq(log(bounds[1L]), log(bounds[2L]), length.out = grid_size)
  scales <- exp(log_grid)
  scales[c(1L, grid_size)] <- bounds
  fits <- lapply(scales, fit_at_scale)
  grid <- data.frame(
    scale = scales,
    log_likelihood = vapply(fits, `[[`, numeric(1), "log_likelihood"),
    eligible = vapply(fits, `[[`, logical(1), "eligible"),
    failure_reason = vapply(fits, `[[`, character(1), "failure_reason")
  )
  valid <- grid$eligible & is.finite(grid$log_likelihood)
  result <- list(
    scale = NA_real_,
    fit = NULL,
    log_likelihood = NA_real_,
    n = length(response),
    eligible = FALSE,
    failure_reason = "no_eligible_profile_fit",
    bounds = bounds,
    grid = grid,
    likelihood_range = NA_real_,
    flat = NA,
    boundary = NA,
    boundary_side = NA_character_,
    converged = FALSE
  )
  if (!any(valid)) {
    return(result)
  }

  best <- which.max(replace(grid$log_likelihood, !valid, -Inf))
  fit <- fits[[best]]
  interval <- log_grid[c(max(1L, best - 1L), min(grid_size, best + 1L))]
  if (diff(interval) > 0) {
    optimum <- stats::optimize(
      function(log_scale) {
        trial <- fit_at_scale(exp(log_scale))
        if (trial$eligible && is.finite(trial$log_likelihood)) {
          trial$log_likelihood
        } else {
          -.Machine$double.xmax
        }
      },
      interval = interval,
      maximum = TRUE,
      tol = 1e-8
    )
    refined <- fit_at_scale(exp(optimum$maximum))
    if (
      refined$eligible &&
        is.finite(refined$log_likelihood) &&
        refined$log_likelihood > fit$log_likelihood
    ) {
      fit <- refined
    }
    result$converged <- refined$eligible && is.finite(refined$log_likelihood)
  }
  boundary <- abs(log(fit$scale) - log(bounds)) <= 1e-6
  result$scale <- fit$scale
  result$fit <- fit
  result$log_likelihood <- fit$log_likelihood
  result$eligible <- TRUE
  result$failure_reason <- ""
  result$likelihood_range <- diff(range(
    c(grid$log_likelihood[valid], fit$log_likelihood)
  ))
  result$flat <- all(valid) && result$likelihood_range <= flat_tolerance
  result$boundary <- any(boundary)
  result$boundary_side <- c("lower", "upper")[which(boundary)[1L]]
  result
}
