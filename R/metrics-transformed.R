#' Predictive means on the original glucose scale
#'
#' @param latent_mean,latent_variance Equally sized finite latent Gaussian
#'   means and nonnegative variances. Input means may be a vector or matrix.
#' @inheritParams transform_glucose
#' @return Original-scale predictive expectations in the shape of
#'   `latent_mean`. A mean beyond representable double range may be infinite
#'   or underflow to zero.
#' @details Identity means are unchanged and lognormal means are analytic.
#'   Softplus expectations are computed by adaptive quadrature over the
#'   standard normal, with a split near the dominant part of the integrand
#'   for negative latent means. Zero variance returns the back-transform.
#' @export
transformed_gaussian_mean <- function(
  latent_mean,
  latent_variance,
  transformation = c("identity", "log", "softplus"),
  scale = NULL
) {
  transformation <- match.arg(transformation)
  check_glucose_transform(latent_mean, transformation, scale, latent = TRUE)
  if (
    !is.numeric(latent_variance) ||
      length(latent_variance) != length(latent_mean) ||
      any(!is.finite(latent_variance) | latent_variance < 0)
  ) {
    stop("Supply a finite nonnegative variance per mean.", call. = FALSE)
  }

  result <- latent_mean
  if (transformation == "log") {
    result[] <- exp(as.vector(latent_mean) + as.vector(latent_variance) / 2)
  } else if (transformation == "softplus") {
    result[] <- vapply(
      seq_along(latent_mean),
      function(i) {
        softplus_gaussian_mean(latent_mean[i], sqrt(latent_variance[i]), scale)
      },
      numeric(1)
    )
  }
  result
}

softplus_gaussian_mean <- function(mean, sd, scale) {
  if (sd == 0) {
    return(softplus_inverse_map(mean, scale))
  }
  integrand <- function(z) {
    softplus_inverse_map(mean + sd * z, scale) * stats::dnorm(z)
  }
  # On the negative latent half-line, exp(Z / a) times the Gaussian
  # density is proportional to a normal with standardized mean sd / a.
  # Its mode within that half-line is capped by the zero crossing.
  crossing <- -mean / sd
  split <- if (mean < 0) min(sd / scale, crossing) else 0
  cuts <- c(-Inf, 0, split, Inf)
  width <- scale / sd
  if (abs(crossing) < 40 && width < 0.125) {
    # Explicitly sample the transition when it is narrow in Gaussian units.
    cuts <- c(cuts, crossing + c(-20, 0, 20) * width)
  }
  cuts <- sort(unique(cuts))
  near_mode <- if (is.finite(split)) {
    split + c(-1, 0, 1) / (1 + split)
  } else {
    0
  }
  absolute_tolerance <- max(
    .Machine$double.xmin * .Machine$double.eps,
    max(integrand(near_mode)) * 1e-11
  )
  sum(vapply(
    seq_len(length(cuts) - 1L),
    function(i) {
      stats::integrate(
        integrand,
        lower = cuts[i],
        upper = cuts[i + 1L],
        rel.tol = 1e-9,
        abs.tol = absolute_tolerance
      )$value
    },
    numeric(1)
  ))
}

#' Score transformed Gaussian forecasts on the original glucose scale
#'
#' @param observed Finite glucose vector in mg/dL, strictly positive for log
#'   and softplus.
#' @inheritParams transformed_gaussian_mean
#' @inheritParams score_gaussian
#' @return Row-level results with the columns of [score_gaussian()]. Point
#'   scores use the original-scale predictive mean, and intervals are mapped
#'   latent quantiles. The latent variances must be strictly positive.
#' @export
score_transformed_gaussian <- function(
  observed,
  latent_mean,
  latent_variance,
  transformation = c("identity", "log", "softplus"),
  scale = NULL,
  levels = c(0.8, 0.95)
) {
  transformation <- match.arg(transformation)
  check_glucose_scale(transformation, scale)
  if (transformation == "identity") {
    return(score_gaussian(observed, latent_mean, latent_variance, levels))
  }
  suffix <- check_gaussian_scoring(
    observed,
    latent_mean,
    latent_variance,
    levels
  )
  at_observed <- transform_glucose(observed, transformation, scale)
  at_events <- transform_glucose(c(70, 180), transformation, scale)
  sd <- sqrt(latent_variance)
  point <- transformed_gaussian_mean(
    latent_mean,
    latent_variance,
    transformation,
    scale
  )
  if (any(!is.finite(point))) {
    stop("A predictive mean exceeds the finite glucose range.", call. = FALSE)
  }
  gaussian_score_rows(
    observed = observed,
    point = point,
    log_density = stats::dnorm(at_observed, latent_mean, sd, log = TRUE) +
      glucose_log_jacobian(observed, transformation, scale),
    pit = stats::pnorm(at_observed, latent_mean, sd),
    low = stats::pnorm(at_events[1L], latent_mean, sd),
    high = stats::pnorm(at_events[2L], latent_mean, sd, lower.tail = FALSE),
    bounds = function(z) {
      list(
        lower = inverse_transform_glucose(
          latent_mean - z * sd,
          transformation,
          scale
        ),
        upper = inverse_transform_glucose(
          latent_mean + z * sd,
          transformation,
          scale
        )
      )
    },
    levels = levels,
    suffix = suffix
  )
}
