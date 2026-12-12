run_replacebg_bayesian_setar <- function(
  frozen,
  replication,
  settings,
  manifest,
  workers = 1L,
  models = NULL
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
    stop(
      "Bayesian velocity-SETAR/X requires the frozen ReplaceBG replication sample."
    )
  }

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
    prefixes <- res$prefixes[
      res$origins,
      on = c("dataset", "participant_id", "stage" = "lfo_stage")
    ]
    diag <- res$diagnostics
    first <- diag$stage == min(diag$stage)
    softplus <- diag$transformation == "softplus"
    refit_scale <- diag$scale[softplus]
    profile_scale <- res$profiles$scale[match(
      diag$model[softplus],
      res$profiles$model
    )]
    if (
      !identical(
        replacebg_origin_keys(res$origins),
        replacebg_origin_keys(cohort$origins)
      ) ||
        anyNA(prefixes$prefix_end) ||
        any(prefixes$prefix_end >= prefixes$timestamp) ||
        any(diag$n_fit[first] != reference$initial_eligible_transitions) ||
        any(
          diag$n_r1[diag$eligible] +
            diag$n_r2[diag$eligible] +
            diag$n_r3[diag$eligible] !=
            diag$n_fit[diag$eligible]
        ) ||
        !all(table(diag$model, diag$stage) == 1L) ||
        !identical(refit_scale, profile_scale, num.eq = TRUE, single.NA = TRUE)
    ) {
      stop(
        "Bayesian velocity-SETAR/X violated the frozen cohort, LFO cutoffs, or softplus scale."
      )
    }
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
    stop("No eligible Bayesian velocity-SETAR/X candidates.")
  }

  select_winners <- function(tbl) {
    groups <- split(
      tbl,
      tbl[c("transformation", "family", "aggregation")],
      drop = TRUE
    )
    data.table::rbindlist(lapply(groups, function(rows) {
      rows[which.min(rows$nlpd), , drop = FALSE]
    }))
  }

  selected <- select_winners(eligible)
  common_eligible <- eligible[eligible$common_order, , drop = FALSE]
  selected_common <- if (nrow(common_eligible)) {
    select_winners(common_eligible)
  } else {
    eligible[0, , drop = FALSE]
  }

  ref_draws <- settings$reference_draws
  if (is.null(ref_draws)) {
    ref_draws <- numeric()
  }
  ref_draws <- sort(unique(as.integer(ref_draws)))
  for (d in ref_draws) {
    check_step_count(d, "reference_draws", settings$draws + 1L)
  }

  sensitivity_models <- unique(c(
    as.character(selected$model),
    as.character(
      selected_common$model[selected_common$aggregation == "micro"]
    )
  ))
  sensitivity_runs <- lapply(ref_draws, function(d) {
    opts <- settings
    opts$draws <- d
    evaluate(opts, subset_models = sensitivity_models)
  })

  keys <- c("model", "aggregation", "horizon_steps")
  pilot_h <- as.data.frame(pilot$horizon_scores)
  pilot_h <- pilot_h[
    pilot_h$model %in% sensitivity_models,
    c(keys, "nlpd", "mse", "gmse")
  ]
  names(pilot_h)[names(pilot_h) == "nlpd"] <- paste0("nlpd_", settings$draws)

  sens_tables <- lapply(seq_along(ref_draws), function(i) {
    d <- ref_draws[i]
    h_tbl <- as.data.frame(sensitivity_runs[[i]]$horizon_scores)
    h_tbl <- h_tbl[h_tbl$model %in% sensitivity_models, c(keys, "nlpd")]
    merged <- merge(pilot_h, h_tbl, by = keys)
    merged$draws_reference <- d
    merged$nlpd_reference <- merged$nlpd
    merged$nlpd <- NULL
    merged$nlpd_reference_minus_pilot <- merged$nlpd_reference -
      merged[[paste0("nlpd_", settings$draws)]]
    merged
  })
  sensitivity_horizons <- data.table::rbindlist(sens_tables)

  summary_tbl <- pilot_h
  for (i in seq_along(ref_draws)) {
    d <- ref_draws[i]
    h_tbl <- as.data.frame(sensitivity_runs[[i]]$horizon_scores)
    h_tbl <- h_tbl[h_tbl$model %in% sensitivity_models, c(keys, "nlpd")]
    names(h_tbl)[names(h_tbl) == "nlpd"] <- paste0("nlpd_", d)
    summary_tbl <- merge(summary_tbl, h_tbl, by = keys)
  }
  nlpd_cols <- paste0("nlpd_", c(settings$draws, ref_draws))
  summary_dt <- data.table::as.data.table(summary_tbl)
  agg_cols <- c(nlpd_cols, "mse", "gmse")
  sensitivity_summary <- as.data.frame(
    summary_dt[,
      lapply(.SD, mean),
      by = c("model", "aggregation"),
      .SDcols = agg_cols
    ]
  )
  for (d in ref_draws) {
    sensitivity_summary[[paste0("shift_", d, "_minus_", settings$draws)]] <-
      sensitivity_summary[[paste0("nlpd_", d)]] -
      sensitivity_summary[[paste0("nlpd_", settings$draws)]]
  }
  if (length(ref_draws) >= 2L) {
    d_last <- ref_draws[length(ref_draws)]
    d_prev <- ref_draws[length(ref_draws) - 1L]
    sensitivity_summary[[paste0("shift_", d_last, "_minus_", d_prev)]] <-
      sensitivity_summary[[paste0("nlpd_", d_last)]] -
      sensitivity_summary[[paste0("nlpd_", d_prev)]]
  }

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
  prior_checks <- data.table::rbindlist(lapply(
    seq_len(nrow(micro_sel)),
    function(i) {
      row <- micro_sel[i, ]
      bol <- row$family == "SETARX"
      n_xreg <- if (bol) 4L else 0L
      sc <- if (row$transformation == "softplus") {
        pilot$profiles$scale[match(row$model, pilot$profiles$model)]
      } else {
        NULL
      }
      orders <- c(row$p1, row$p2, row$p3)
      data.table::rbindlist(lapply(1:3, function(r) {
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
      }))
    }
  ))

  last_stage <- max(pilot$diagnostics$stage)
  diag_df <- as.data.frame(pilot$diagnostics)
  posterior_summary <- diag_df[
    diag_df$stage == last_stage & diag_df$model %in% sensitivity_models,
  ]

  timing <- data.table::rbindlist(c(
    list(pilot$timing),
    lapply(sensitivity_runs, `[[`, "timing")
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
    simulation_sensitivity = sensitivity_horizons,
    simulation_sensitivity_summary = sensitivity_summary
  )
}
