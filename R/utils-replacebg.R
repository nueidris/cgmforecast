verify_replacebg_frozen_cohort <- function(
  frozen,
  manifest,
  label = "Benchmark",
  call = rlang::caller_env()
) {
  reference <- utils::read.csv(manifest)
  reference <- reference[reference$sample == "full", , drop = FALSE]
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
    cli::cli_abort(
      "{label} requires the frozen ReplaceBG replication sample.",
      call = call
    )
  }
  list(reference = reference, cohort = cohort)
}

verify_replacebg_lfo_result <- function(
  res,
  cohort,
  reference,
  label = "Benchmark",
  diagnostics = res$diagnostics,
  check_unique_model_stage = TRUE,
  check_softplus_scale = FALSE,
  check_regime_counts = FALSE,
  call = rlang::caller_env()
) {
  prefixes <- res$prefixes[
    res$origins,
    on = c("dataset", "participant_id", "stage" = "lfo_stage")
  ]
  diag <- as.data.frame(diagnostics)
  first <- diag$stage == min(diag$stage)
  bad <- !identical(
    replacebg_origin_keys(res$origins),
    replacebg_origin_keys(cohort$origins)
  ) ||
    anyNA(prefixes$prefix_end) ||
    any(prefixes$prefix_end >= prefixes$timestamp) ||
    any(diag$n_fit[first] != reference$initial_eligible_transitions)

  if (!bad && isTRUE(check_unique_model_stage)) {
    bad <- !all(table(diag$model, diag$stage) == 1L)
  }
  if (!bad && isTRUE(check_softplus_scale)) {
    softplus <- diag$transformation == "softplus"
    refit_scale <- diag$scale[softplus]
    profile_scale <- res$profiles$scale[match(
      diag$model[softplus],
      res$profiles$model
    )]
    bad <- !identical(
      refit_scale,
      profile_scale,
      num.eq = TRUE,
      single.NA = TRUE
    )
  }
  if (!bad && isTRUE(check_regime_counts)) {
    elig <- diag$eligible
    bad <- any(
      diag$n_r1[elig] + diag$n_r2[elig] + diag$n_r3[elig] != diag$n_fit[elig]
    )
  }
  if (bad) {
    cli::cli_abort(
      "{label} violated the frozen cohort, origin keys, or LFO prefix cutoffs.",
      call = call
    )
  }
  invisible(TRUE)
}

select_group_nlpd_winners <- function(tbl, group_cols) {
  tbl |>
    split(tbl[group_cols], drop = TRUE) |>
    purrr::map(\(rows) rows[which.min(rows$nlpd), , drop = FALSE]) |>
    data.table::rbindlist()
}

summarize_simulation_sensitivity <- function(
  pilot,
  sensitivity_runs,
  sensitivity_models,
  base_draws,
  ref_draws
) {
  keys <- c("model", "aggregation", "horizon_steps")
  pilot_h <- as.data.frame(pilot$horizon_scores)
  pilot_h <- pilot_h[
    pilot_h$model %in% sensitivity_models,
    c(keys, "nlpd", "mse", "gmse")
  ]
  base_col <- paste0("nlpd_", base_draws)
  names(pilot_h)[names(pilot_h) == "nlpd"] <- base_col

  sens_tables <- purrr::map(seq_along(ref_draws), \(i) {
    d <- ref_draws[[i]]
    h_tbl <- as.data.frame(sensitivity_runs[[i]]$horizon_scores)
    h_tbl <- h_tbl[h_tbl$model %in% sensitivity_models, c(keys, "nlpd")]
    merged <- merge(pilot_h, h_tbl, by = keys)
    merged$draws_reference <- d
    merged$nlpd_reference <- merged$nlpd
    merged$nlpd <- NULL
    merged$nlpd_reference_minus_pilot <- merged$nlpd_reference -
      merged[[base_col]]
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
  nlpd_cols <- paste0("nlpd_", c(base_draws, ref_draws))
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
    sensitivity_summary[[paste0("shift_", d, "_minus_", base_draws)]] <-
      sensitivity_summary[[paste0("nlpd_", d)]] -
      sensitivity_summary[[base_col]]
  }
  if (length(ref_draws) >= 2L) {
    d_last <- ref_draws[length(ref_draws)]
    d_prev <- ref_draws[length(ref_draws) - 1L]
    sensitivity_summary[[paste0("shift_", d_last, "_minus_", d_prev)]] <-
      sensitivity_summary[[paste0("nlpd_", d_last)]] -
      sensitivity_summary[[paste0("nlpd_", d_prev)]]
  }
  list(horizons = sensitivity_horizons, summary = sensitivity_summary)
}
