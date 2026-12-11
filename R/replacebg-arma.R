run_replacebg_arma <- function(
  frozen,
  replication,
  settings,
  manifest,
  workers
) {
  reference <- utils::read.csv(manifest)
  reference <- reference[reference$sample == "full", ]
  cohort <- frozen$full
  if (
    nrow(reference) != 1L ||
      !identical(
        reference$cohort_md5,
        replacebg_pilot_fingerprint(cohort$data)
      ) ||
      !identical(
        reference$origin_keys_md5,
        replacebg_pilot_fingerprint(
          replacebg_origin_keys(cohort$origins)
        )
      )
  ) {
    stop("ARMA/X requires the frozen ReplaceBG replication sample.")
  }
  elapsed <- system.time({
    fit <- evaluate_gaussian_arma_lfo(
      cohort$data,
      settings,
      replication,
      workers
    )
  })[["elapsed"]]
  if (
    !identical(
      replacebg_origin_keys(fit$origins),
      replacebg_origin_keys(cohort$origins)
    )
  ) {
    stop("ARMA/X changed the frozen origin keys.")
  }
  cutoffs <- fit$prefixes[
    fit$origins,
    on = c("dataset", "participant_id", "stage" = "lfo_stage")
  ]
  first <- fit$diagnostics$stage == min(fit$diagnostics$stage)
  if (
    anyNA(cutoffs$prefix_end) ||
      any(cutoffs$prefix_end >= cutoffs$timestamp) ||
      any(
        fit$diagnostics$n_fit[first] != reference$initial_eligible_transitions
      ) ||
      !all(table(fit$diagnostics$model, fit$diagnostics$stage) == 1L)
  ) {
    stop("ARMA/X changed the paired fitting grid or violated the LFO prefixes.")
  }
  selection <- as.data.frame(fit$selection)
  eligible <- selection[selection$eligible & !is.na(selection$ma_order), ]
  eligible$family <- ifelse(grepl("ARMAX", eligible$model), "ARMAX", "ARMA")
  by_family <- split(
    eligible,
    eligible[c("transformation", "family", "aggregation")],
    drop = TRUE
  )
  winners <- data.table::rbindlist(lapply(by_family, function(rows) {
    rows[which.min(rows$nlpd), ]
  }))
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
