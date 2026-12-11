run_replacebg_garma <- function(
  frozen,
  replication,
  settings,
  manifest,
  workers
) {
  reference <- utils::read.csv(manifest)
  reference <- reference[reference$sample == "full", ]
  cohort <- frozen$full
  hash <- replacebg_pilot_fingerprint(replacebg_origin_keys(cohort$origins))
  if (
    nrow(reference) != 1L ||
      !identical(
        reference$cohort_md5,
        replacebg_pilot_fingerprint(cohort$data)
      ) ||
      !identical(reference$origin_keys_md5, hash)
  ) {
    stop("Gamma-GARMA/X requires the frozen ReplaceBG replication sample.")
  }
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
    prefixes <- x$prefixes[
      x$origins,
      on = c("dataset", "participant_id", "stage" = "lfo_stage")
    ]
    first <- x$diagnostics$stage == min(x$diagnostics$stage)
    if (
      !identical(
        replacebg_origin_keys(x$origins),
        replacebg_origin_keys(cohort$origins)
      ) ||
        anyNA(prefixes$prefix_end) ||
        any(prefixes$prefix_end >= prefixes$timestamp) ||
        any(
          x$diagnostics$n_fit[first] != reference$initial_eligible_transitions
        ) ||
        !all(table(x$diagnostics$model, x$diagnostics$stage) == 1L)
    ) {
      stop(
        "Gamma-GARMA/X changed the frozen cohort, fitting grid or LFO cutoffs."
      )
    }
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
  groups <- split(
    eligible,
    eligible[c("family", "ma_terms", "aggregation")],
    drop = TRUE
  )
  selected <- data.table::rbindlist(lapply(groups, function(rows) {
    rows[which.min(rows$nlpd), ]
  }))
  if (nrow(selected) == 0L) {
    stop("No eligible Gamma-GARMA/X candidates.")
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
