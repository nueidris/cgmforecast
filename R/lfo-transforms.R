lfo_scale <- function(transformation, scale) {
  if (transformation == "softplus") scale
}

prepare_lfo_candidates <- function(
  orders,
  transformations,
  bolus_spline = FALSE
) {
  prefix <- c(identity = "", log = "Log-", softplus = "Softplus-")
  candidates <- expand.grid(
    order = orders,
    transformation = transformations,
    bolus_spline = if (bolus_spline) c(FALSE, TRUE) else FALSE,
    stringsAsFactors = FALSE
  )
  candidates$model <- paste0(
    prefix[candidates$transformation],
    ifelse(candidates$bolus_spline, "ARX(", "AR("),
    candidates$order,
    ")"
  )
  candidates$profile_eligible <- TRUE
  candidates$scale <- rep(NA_real_, nrow(candidates))
  candidates$scale_lower <- candidates$scale_upper <- candidates$profile_log_likelihood <-
    rep(NA_real_, nrow(candidates))
  candidates$likelihood_range <- rep(NA_real_, nrow(candidates))
  candidates$flat <- candidates$boundary <- candidates$profile_converged <-
    rep(NA, nrow(candidates))
  candidates$profile_n <- rep(NA_integer_, nrow(candidates))
  candidates$profile_reason <- rep(NA_character_, nrow(candidates))
  candidates$boundary_side <- rep(NA_character_, nrow(candidates))
  candidates
}

profile_lfo_candidate <- function(
  specification,
  design,
  bounds,
  profile_candidate = NULL
) {
  if (specification$transformation != "softplus") {
    return(list(specification = specification, grid = NULL))
  }
  initial <- design$tranche == 0L
  if (!any(initial)) {
    stop("Softplus scale profiling requires initial conditional transitions.")
  }
  profile <- if (!is.null(profile_candidate)) {
    profile_candidate(initial)
  } else {
    profile_softplus_ar(
      design$response[initial],
      design$lags[initial, seq_len(specification$order), drop = FALSE],
      xreg = if (specification$bolus_spline) {
        design$xreg[initial, , drop = FALSE]
      },
      bounds = bounds
    )
  }
  specification$scale <- profile$scale
  specification$scale_lower <- profile$bounds[1L]
  specification$scale_upper <- profile$bounds[2L]
  specification$profile_log_likelihood <- profile$log_likelihood
  specification$likelihood_range <- profile$likelihood_range
  specification$flat <- profile$flat
  specification$boundary <- profile$boundary
  specification$profile_converged <- profile$converged
  specification$profile_n <- profile$n
  specification$profile_eligible <- profile$eligible
  specification$profile_reason <- if (profile$eligible) {
    NA_character_
  } else {
    profile$failure_reason
  }
  specification$boundary_side <- profile$boundary_side
  list(
    specification = specification,
    grid = cbind(model = specification$model, profile$grid)
  )
}
