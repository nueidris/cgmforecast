run_replacebg_bayesian_setar <- function(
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
    label = "Bayesian velocity-SETAR/X"
  )
  reference <- verified$reference
  cohort <- verified$cohort

  evaluate <- function(options, subset_models = NULL) {
    seconds <- system.time({
      res <- evaluate_bayesian_setar_lfo(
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
      label = "Bayesian velocity-SETAR/X",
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
    cli::cli_abort("No eligible Bayesian velocity-SETAR/X candidates.")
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

  # Per-regime prior-predictive check on initial-training histories for micro winners.
  train_orig <- build_forecast_origins(
    cohort$data,
    replication$insulin_history_steps,
    stride_steps = 12L,
    partitions = "train"
  )
  n_chk <- min(nrow(train_orig$origins), 500L)
  chk_idx <- seq_len(n_chk)
  prior_spec <- validate_nig_prior_settings(settings$prior)
  dose_cols <- paste0(
    "rapid_insulin_lag_",
    seq_len(replication$insulin_history_steps) - 1L
  )
  chk_doses <- as.matrix(train_orig$history[chk_idx, dose_cols, with = FALSE])
  chk_scen <- bolus_spline_scenario(chk_doses, 1L)
  micro_sel <- as.data.frame(selected)[selected$aggregation == "micro", ]
  prior_checks <- purrr::map(seq_len(nrow(micro_sel)), \(i) {
    row <- micro_sel[i, ]
    bol <- row$family == "SETARX"
    n_xreg <- if (bol) 4L else 0L
    sc <- if (row$transformation == "softplus") {
      pilot$profiles$scale[match(row$model, pilot$profiles$model)]
    } else {
      NULL
    }
    orders <- c(row$p1, row$p2, row$p3)
    purrr::map(1:3, \(r) {
      pr <- build_bayesian_prior(orders[r], n_xreg, prior_spec)
      h_mat <- as.matrix(train_orig$history[
        chk_idx,
        paste0("glucose_lag_", seq_len(orders[r]) - 1L),
        with = FALSE
      ])
      cbind(
        model = row$model,
        regime = r,
        prior_predictive_check_nig(
          prior = pr,
          history = h_mat,
          future_xreg = if (bol) chk_scen else NULL,
          transformation = row$transformation,
          scale = sc
        )
      )
    }) |>
      data.table::rbindlist()
  }) |>
    data.table::rbindlist()

  last_stage <- max(pilot$diagnostics$stage)
  diag_df <- as.data.frame(pilot$diagnostics)
  posterior_summary <- diag_df[
    diag_df$stage == last_stage & diag_df$model %in% sensitivity_models,
  ]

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
    prior_predictive_check = prior_checks,
    posterior_summary = posterior_summary,
    simulation_sensitivity = sens$horizons,
    simulation_sensitivity_summary = sens$summary
  )
}
