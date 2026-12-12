run_replacebg_setar <- function(
  frozen,
  replication,
  settings,
  manifest,
  workers = 1L,
  models = NULL
) {
  verified <- verify_replacebg_frozen_cohort(
    frozen,
    manifest,
    label = "Velocity-SETAR/X"
  )
  reference <- verified$reference
  cohort <- verified$cohort

  evaluate <- function(options, subset_models = NULL) {
    seconds <- system.time({
      res <- evaluate_velocity_setar_lfo(
        cohort$data,
        options,
        replication,
        workers = workers,
        models = subset_models,
        keep_pit = FALSE
      )
    })[["elapsed"]]
    diag <- res$diagnostics
    verify_replacebg_lfo_result(
      res,
      cohort,
      reference,
      label = "Velocity-SETAR/X",
      diagnostics = diag,
      check_softplus_scale = TRUE,
      check_regime_counts = TRUE
    )
    res$timing <- data.frame(
      run = paste0("draws_", options$draws),
      workers = workers,
      draws = options$draws,
      seed = options$seed,
      block_steps = 72L,
      models = length(unique(diag$model)),
      stages = length(unique(diag$stage)),
      fits = nrow(diag),
      invalid_fits = sum(!diag$eligible),
      elapsed_seconds = seconds
    )
    res
  }

  pilot <- evaluate(settings, subset_models = models)
  selection <- as.data.frame(pilot$selection)
  eligible <- selection[
    selection$eligible & !is.na(selection$p1),
    ,
    drop = FALSE
  ]
  if (!nrow(eligible)) {
    cli::cli_abort("No eligible velocity-SETAR/X candidates.")
  }

  group_cols <- c("transformation", "family", "aggregation")
  selected <- select_group_nlpd_winners(eligible, group_cols)
  common_eligible <- eligible[eligible$common_order, , drop = FALSE]
  selected_common <- if (nrow(common_eligible)) {
    select_group_nlpd_winners(common_eligible, group_cols)
  } else {
    eligible[0, , drop = FALSE]
  }

  ref_draws <- sort(unique(as.integer(settings$reference_draws %||% numeric())))
  for (d in ref_draws) {
    check_step_count(d, "reference_draws", settings$draws + 1L)
  }

  sensitivity_models <- unique(c(
    as.character(selected$model),
    as.character(
      selected_common$model[selected_common$aggregation == "micro"]
    )
  ))
  sensitivity_runs <- purrr::map(ref_draws, \(d) {
    opts <- settings
    opts$draws <- d
    evaluate(opts, subset_models = sensitivity_models)
  })
  sens <- summarize_simulation_sensitivity(
    pilot = pilot,
    sensitivity_runs = sensitivity_runs,
    sensitivity_models = sensitivity_models,
    base_draws = settings$draws,
    ref_draws = ref_draws
  )

  timing <- data.table::rbindlist(c(
    list(pilot$timing),
    purrr::map(sensitivity_runs, \(r) r$timing)
  ))

  list(
    cohort = reference,
    timing = timing,
    selected = selected,
    selected_common_order = selected_common,
    candidate_selection = pilot$selection,
    horizon_scores = pilot$horizon_scores,
    patient_scores = pilot$patient_scores,
    fit_diagnostics = pilot$diagnostics,
    profiles = pilot$profiles,
    profile_grid = pilot$profile_grid,
    simulation_sensitivity = sens$horizons,
    simulation_sensitivity_summary = sens$summary
  )
}
