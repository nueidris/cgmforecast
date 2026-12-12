replacebg_stan_toolchain_table <- function(rstan_ver, stan_ver, cxx_cmd) {
  data.frame(
    r_version = R.version.string,
    rstan_version = rstan_ver,
    stan_version = stan_ver,
    cxx_compiler = cxx_cmd,
    recorded_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    stringsAsFactors = FALSE
  )
}

run_replacebg_bayesian_arma <- function(
  frozen,
  replication,
  settings,
  manifest,
  workers = 1L,
  models = NULL,
  cache_dir = NULL
) {
  verified <- verify_replacebg_frozen_cohort(
    frozen,
    manifest,
    label = "Bayesian ARMA/X"
  )
  reference <- verified$reference
  cohort <- verified$cohort
  out_dir <- settings$output_dir %||% "outputs/replacebg-bayesian-arma"
  stan_cache <- cache_dir %||% file.path(out_dir, "stan-cache")

  eval_run <- function(run_label, opts, subset_models = NULL) {
    elapsed <- unname(system.time({
      res <- evaluate_bayesian_arma_lfo(
        data = cohort$data,
        settings = opts,
        replication = replication,
        workers = workers,
        cache_dir = stan_cache,
        models = subset_models
      )
    })[["elapsed"]])
    diag <- res$diagnostics
    verify_replacebg_lfo_result(
      res = res,
      cohort = cohort,
      reference = reference,
      label = "Bayesian ARMA/X",
      diagnostics = diag,
      check_unique_model_stage = TRUE,
      check_softplus_scale = TRUE
    )
    stan_sum <- as.data.frame(res$stan_summary)
    draws <- as.integer(opts$chains %||% 4L) *
      (as.integer(opts$iter %||% 540L) - as.integer(opts$warmup %||% 220L))
    res$timing <- data.frame(
      run = run_label,
      workers = as.integer(workers),
      draws = draws,
      seed = as.integer(opts$seed %||% 20260412L),
      k_threshold = as.numeric(opts$k_threshold %||% 0.7),
      block_steps = 72L,
      models = length(unique(diag$model)),
      stages = length(unique(diag$stage)),
      fits = nrow(diag),
      invalid_fits = sum(!diag$eligible),
      total_refreshes = sum(diag$refreshed, na.rm = TRUE),
      mean_refreshes_per_model = mean(stan_sum$n_refreshes, na.rm = TRUE),
      total_divergent = sum(diag$n_divergent, na.rm = TRUE),
      max_rhat = max(diag$max_rhat, na.rm = TRUE),
      min_bulk_ess = min(diag$min_bulk_ess, na.rm = TRUE),
      elapsed_seconds = elapsed,
      stringsAsFactors = FALSE
    )
    res
  }

  chains <- as.integer(settings$chains %||% 4L)
  base_draws <- chains *
    (as.integer(settings$iter %||% 540L) -
      as.integer(settings$warmup %||% 220L))
  pilot <- eval_run(
    paste0("draws_", base_draws),
    settings,
    subset_models = models
  )

  selection <- as.data.frame(pilot$selection)
  eligible <- selection[
    selection$eligible & !is.na(selection$order),
    ,
    drop = FALSE
  ]
  if (!nrow(eligible)) {
    cli::cli_abort("No eligible Bayesian ARMA/X candidates.")
  }
  selected <- select_group_nlpd_winners(
    eligible,
    c("transformation", "family", "aggregation")
  )

  timing_rows <- list(pilot$timing)
  sens_summary <- data.frame()
  sens_horizons <- data.frame()
  reference_selected <- data.frame()

  if (
    !is.null(settings$reference_iter) && !is.null(settings$reference_warmup)
  ) {
    ref_draws <- chains *
      (as.integer(settings$reference_iter) -
        as.integer(settings$reference_warmup))
    if (ref_draws > base_draws) {
      ref_opts <- settings
      ref_opts$warmup <- as.integer(settings$reference_warmup)
      ref_opts$iter <- as.integer(settings$reference_iter)
      sensitivity_models <- unique(as.character(selected$model))
      ref_run <- eval_run(
        paste0("draws_", ref_draws),
        ref_opts,
        subset_models = sensitivity_models
      )
      sens <- summarize_simulation_sensitivity(
        pilot = pilot,
        sensitivity_runs = list(ref_run),
        sensitivity_models = sensitivity_models,
        base_draws = base_draws,
        ref_draws = ref_draws
      )
      sens_summary <- sens$summary
      sens_horizons <- sens$horizons
      reference_selected <- as.data.frame(ref_run$selection)
      timing_rows <- c(timing_rows, list(ref_run$timing))
    }
  }
  timing <- as.data.frame(data.table::rbindlist(timing_rows, fill = TRUE))

  ensure_rstan_toolchain()
  rstan_ver <- if (requireNamespace("rstan", quietly = TRUE)) {
    as.character(utils::packageVersion("rstan"))
  } else {
    NA_character_
  }
  stan_ver <- if (requireNamespace("rstan", quietly = TRUE)) {
    as.character(rstan::stan_version())
  } else {
    NA_character_
  }
  cxx_cmd <- tryCatch(
    trimws(paste(
      system2("R", c("CMD", "config", "CXX"), stdout = TRUE),
      collapse = " "
    )),
    error = function(e) NA_character_
  )
  toolchain <- replacebg_stan_toolchain_table(rstan_ver, stan_ver, cxx_cmd)

  list(
    cohort_manifest = reference,
    candidate_selection = pilot$selection,
    selected = selected,
    reference_selected = reference_selected,
    simulation_sensitivity = sens_summary,
    simulation_sensitivity_horizons = sens_horizons,
    horizon_scores = pilot$horizon_scores,
    patient_scores = pilot$patient_scores,
    fit_diagnostics = pilot$diagnostics,
    stan_psis_summary = pilot$stan_summary,
    profiles = pilot$profiles,
    profile_grid = pilot$profile_grid,
    timing = timing,
    toolchain = toolchain
  )
}
