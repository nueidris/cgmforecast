run_replacebg_setar <- function(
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
    stop("Velocity-SETAR/X requires the frozen ReplaceBG replication sample.")
  }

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
        "Velocity-SETAR/X violated the frozen cohort, LFO cutoffs, or softplus scale."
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
    stop("No eligible velocity-SETAR/X candidates.")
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
    c(
      keys,
      "nlpd",
      "mse",
      "gmse"
    )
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
    simulation_sensitivity = sensitivity_horizons,
    simulation_sensitivity_summary = sensitivity_summary
  )
}
