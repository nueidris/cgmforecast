lfo_scale <- function(transformation, scale) {
  if (transformation == "softplus") scale
}

prepare_lfo_candidates <- function(orders, transformations, design, bounds) {
  prefix <- c(identity = "", log = "Log-", softplus = "Softplus-")
  initial <- design$tranche == 0L
  candidates <- expand.grid(
    order = orders,
    transformation = transformations,
    stringsAsFactors = FALSE
  )
  candidates$model <- paste0(
    prefix[candidates$transformation],
    "AR(",
    candidates$order,
    ")"
  )
  initial_n <- sum(initial)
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
  grids <- lapply(which(candidates$transformation == "softplus"), function(i) {
    if (!initial_n) {
      stop("Softplus scale profiling requires initial conditional transitions.")
    }
    profile <- profile_softplus_ar(
      design$response[initial],
      design$lags[initial, seq_len(candidates$order[i]), drop = FALSE],
      bounds = bounds
    )
    model <- candidates$model[i]
    list(model = model, profile = profile)
  })
  for (result in grids) {
    i <- match(result$model, candidates$model)
    profile <- result$profile
    candidates[
      i,
      c(
        "scale",
        "scale_lower",
        "scale_upper",
        "profile_log_likelihood",
        "likelihood_range",
        "flat",
        "boundary",
        "profile_converged",
        "profile_n",
        "profile_eligible",
        "profile_reason",
        "boundary_side"
      )
    ] <- list(
      profile$scale,
      profile$bounds[1L],
      profile$bounds[2L],
      profile$log_likelihood,
      profile$likelihood_range,
      profile$flat,
      profile$boundary,
      profile$converged,
      profile$n,
      profile$eligible,
      if (profile$eligible) NA_character_ else profile$failure_reason,
      profile$boundary_side
    )
  }
  grid <- data.table::rbindlist(lapply(
    grids,
    function(result) {
      cbind(model = result$model, result$profile$grid)
    }
  ))
  list(specifications = candidates, grid = grid)
}
