run_replacebg_arma <- function(
  frozen,
  replication,
  settings,
  manifest,
  workers
) {
  verified <- verify_replacebg_frozen_cohort(frozen, manifest, label = "ARMA/X")
  reference <- verified$reference
  cohort <- verified$cohort
  elapsed <- system.time({
    fit <- evaluate_gaussian_arma_lfo(
      cohort$data,
      settings,
      replication,
      workers
    )
  })[["elapsed"]]
  verify_replacebg_lfo_result(fit, cohort, reference, label = "ARMA/X")
  selection <- as.data.frame(fit$selection)
  eligible <- selection[selection$eligible & !is.na(selection$ma_order), ]
  eligible$family <- ifelse(grepl("ARMAX", eligible$model), "ARMAX", "ARMA")
  winners <- select_group_nlpd_winners(
    eligible,
    c("transformation", "family", "aggregation")
  )
  list(
    cohort = reference,
    timing = data.frame(
      workers = workers,
      block_steps = 72L,
      stages = length(unique(fit$diagnostics$stage)),
      fits = nrow(fit$diagnostics),
      invalid_fits = sum(!fit$diagnostics$eligible),
      elapsed_seconds = elapsed
    ),
    selected = winners,
    candidate_selection = selection,
    horizon_scores = fit$horizon_scores,
    patient_scores = fit$patient_scores,
    fit_diagnostics = fit$diagnostics,
    profiles = fit$profiles,
    profile_grid = fit$profile_grid
  )
}
