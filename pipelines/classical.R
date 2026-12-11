read_classical_smoke <- function(path) {
  settings <- yaml::read_yaml(path)
  for (key in c("n_participants", "n_train", "n_test", "block_steps")) {
    validate_count(settings[[key]], key, minimum = 1)
  }
  validate_count(settings$simulation_seed, "simulation_seed", minimum = 0)
  settings
}

simulate_ar_validation <- function(settings) {
  fixture <- simulate_cgm(
    settings$n_participants,
    settings$n_train,
    settings$n_test
  )
  steps <- settings$n_train + settings$n_test
  glucose <- withr::with_seed(settings$simulation_seed, {
    replicate(settings$n_participants, {
      135 +
        as.numeric(stats::arima.sim(
          list(ar = c(0.65, -0.22)),
          n = steps,
          n.start = 100L,
          sd = 7
        ))
    })
  })
  fixture$glucose_mg_dl <- as.vector(glucose)
  fixture
}

write_lfo_artifacts <- function(result, directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  tables <- result[c(
    "horizon_scores",
    "selection",
    "prefixes",
    "diagnostics",
    "calibration"
  )]
  tables[["selected_order"]] <- data.frame(order = result$selected_order)
  if (nrow(result$profiles)) {
    tables[["selection_by_transformation"]] <- result$selected_by_transformation
    tables[["softplus_profiles"]] <- result$profiles
    tables[["softplus_profile_grid"]] <- result$profile_grid
  }
  paths <- file.path(directory, paste0(names(tables), ".csv"))
  for (i in seq_along(paths)) {
    data.table::fwrite(tables[[i]], paths[i])
  }
  paths
}

classical_targets <- function() {
  list(
    targets::tar_target(
      classical_smoke_file,
      "configs/classical-smoke.yml",
      format = "file"
    ),
    targets::tar_target(
      classical_smoke_settings,
      read_classical_smoke(classical_smoke_file)
    ),
    targets::tar_target(
      classical_smoke_series,
      standardize_cgm(simulate_ar_validation(classical_smoke_settings))
    ),
    targets::tar_target(
      classical_smoke_results,
      evaluate_gaussian_lfo(
        split_cgm_internal(classical_smoke_series, validation$train_fraction),
        orders = classical_smoke_settings$orders,
        block_steps = classical_smoke_settings$block_steps,
        insulin_history_steps = smoke$insulin_history_steps,
        stride_steps = validation$stride_steps
      )
    ),
    targets::tar_target(
      classical_smoke_artifacts,
      write_lfo_artifacts(classical_smoke_results, "outputs/classical-smoke"),
      format = "file"
    ),
    targets::tar_target(
      transformation_smoke_results,
      evaluate_gaussian_lfo(
        split_cgm_internal(classical_smoke_series, validation$train_fraction),
        orders = classical_smoke_settings$orders,
        block_steps = classical_smoke_settings$block_steps,
        insulin_history_steps = smoke$insulin_history_steps,
        stride_steps = validation$stride_steps,
        transformations = c("identity", "log", "softplus"),
        softplus_bounds = unlist(
          classical_smoke_settings$softplus_bounds,
          use.names = FALSE
        )
      )
    ),
    targets::tar_target(
      transformation_smoke_artifacts,
      write_lfo_artifacts(
        transformation_smoke_results,
        "outputs/transformation-smoke"
      ),
      format = "file"
    )
  )
}
