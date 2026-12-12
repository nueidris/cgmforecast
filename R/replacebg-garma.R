run_replacebg_garma <- function(
  frozen,
  replication,
  settings,
  manifest,
  workers
) {
  verified <- verify_replacebg_frozen_cohort(
    frozen,
    manifest,
    label = "Gamma-GARMA/X"
  )
  reference <- verified$reference
  cohort <- verified$cohort
  evaluate <- function(options, models = NULL) {
    seconds <- system.time({
      x <- evaluate_gamma_garma_lfo(
        cohort$data,
        options,
        replication,
        workers,
        models
      )
    })[["elapsed"]]
    verify_replacebg_lfo_result(
      x,
      cohort,
      reference,
      label = "Gamma-GARMA/X"
    )
    x$timing <- data.frame(
      workers = workers,
      draws = options$draws,
      seed = options$seed,
      block_steps = 72L,
      stages = length(unique(x$diagnostics$stage)),
      fits = nrow(x$diagnostics),
      invalid_fits = sum(!x$diagnostics$eligible),
      elapsed_seconds = seconds
    )
    x
  }
  pilot <- evaluate(settings)
  eligible <- as.data.frame(pilot$selection)
  eligible <- eligible[eligible$eligible & !is.na(eligible$ma_order), ]
  eligible$family <- ifelse(grepl("GARMAX", eligible$model), "GARMAX", "GARMA")
  eligible$ma_terms <- ifelse(eligible$ma_order == 0L, "q=0", "q>0")
  selected <- select_group_nlpd_winners(
    eligible,
    c("family", "ma_terms", "aggregation")
  )
  if (nrow(selected) == 0L) {
    cli::cli_abort("No eligible Gamma-GARMA/X candidates.")
  }
  check_step_count(
    settings$reference_draws,
    "reference_draws",
    settings$draws + 1L
  )
  settings$draws <- settings$reference_draws
  sensitivity_models <- selected$model[selected$aggregation == "micro"]
  sensitivity <- evaluate(settings, sensitivity_models)
  keys <- c("model", "aggregation", "horizon_steps")
  larger <- sensitivity$horizon_scores[
    sensitivity$horizon_scores$model %in% sensitivity_models,
  ]
  smaller <- pilot$horizon_scores[
    pilot$horizon_scores$model %in% sensitivity_models,
  ]
  paired <- merge(
    smaller,
    larger,
    by = keys,
    suffixes = c("_pilot", "_reference")
  )
  paired$nlpd_reference_minus_pilot <- paired$nlpd_reference - paired$nlpd_pilot
  list(
    cohort = reference,
    timing = rbind(pilot$timing, sensitivity$timing),
    selected = selected,
    candidate_selection = pilot$selection,
    horizon_scores = pilot$horizon_scores,
    patient_scores = pilot$patient_scores,
    fit_diagnostics = pilot$diagnostics,
    simulation_sensitivity = paired
  )
}
