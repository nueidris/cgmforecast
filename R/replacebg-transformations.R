run_replacebg_transformations <- function(
  frozen,
  settings,
  verified_manifest,
  workers = 1L
) {
  verified <- verify_replacebg_frozen_cohort(
    frozen,
    verified_manifest,
    label = "Transformation comparison"
  )
  reference <- verified$reference
  cohort <- verified$cohort
  fit <- run_replacebg_cadence(
    cohort,
    settings,
    72L,
    c("identity", "log", "softplus"),
    workers = workers
  )
  diagnostics <- fit$diagnostics
  first <- diagnostics$stage == min(diagnostics$stage)
  if (any(diagnostics$n_fit[first] != reference$initial_eligible_transitions)) {
    cli::cli_abort("The fit changed the initial replication transitions.")
  }
  softplus <- diagnostics$transformation == "softplus"
  refit_scale <- diagnostics$scale[softplus]
  profile_scale <- fit$profiles$scale[match(
    diagnostics$model[softplus],
    fit$profiles$model
  )]
  if (!identical(refit_scale, profile_scale, num.eq = TRUE, single.NA = TRUE)) {
    cli::cli_abort("A softplus refit changed the profiled scale.")
  }
  candidates <- as.data.frame(fit$selection)
  candidates <- candidates[!is.na(candidates$order), ]
  candidates$family <- ifelse(
    grepl("ARX(", candidates$model, fixed = TRUE),
    "ARX",
    "AR"
  )
  valid <- candidates[candidates$eligible, ]
  selected <- select_group_nlpd_winners(
    valid,
    c("transformation", "family", "aggregation")
  )
  keys <- c("transformation", "aggregation", "order")
  paired <- merge(
    valid[valid$family == "AR", c(keys, "nlpd")],
    valid[valid$family == "ARX", c(keys, "nlpd")],
    by = keys,
    suffixes = c("_ar", "_arx")
  )
  paired$nlpd_arx_minus_ar <- paired$nlpd_arx - paired$nlpd_ar
  list(
    cohort = reference,
    timing = fit$timing,
    selected = selected,
    same_order_comparison = paired,
    candidate_selection = fit$selection,
    horizon_scores = fit$scores,
    patient_scores = fit$patient_scores,
    fit_diagnostics = diagnostics,
    profiles = fit$profiles,
    profile_grid = fit$profile_grid
  )
}
