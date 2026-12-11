read_replacebg_pilot_settings <- function(path) {
  settings <- yaml::read_yaml(path)
  for (key in c(
    "candidate_participants",
    "pilot_participants",
    "window_days",
    "min_initial_transitions",
    "min_validation_origins",
    "stride_steps",
    "insulin_history_steps"
  )) {
    validate_count(settings[[key]], key, minimum = 1)
  }
  if (
    settings$pilot_participants > settings$candidate_participants ||
      settings$insulin_history_steps < 4 ||
      !is.numeric(settings$train_fraction) ||
      length(settings$train_fraction) != 1L ||
      !is.finite(settings$train_fraction) ||
      settings$train_fraction < 0.5 ||
      settings$train_fraction >= 1 ||
      !is.numeric(settings$block_steps) ||
      !length(settings$block_steps) ||
      anyDuplicated(settings$block_steps)
  ) {
    stop("Invalid ReplaceBG pilot configuration.")
  }
  for (steps in settings$block_steps) {
    validate_count(steps, "block_steps", minimum = 1)
  }
  if (
    !is.numeric(settings$orders) ||
      !length(settings$orders) ||
      !all(settings$orders %in% seq_len(12L)) ||
      anyDuplicated(settings$orders)
  ) {
    stop("ReplaceBG pilot orders must be distinct integers from 1 to 12.")
  }
  settings
}

write_replacebg_tables <- function(tables, directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(directory, paste0(names(tables), ".csv"))
  for (index in seq_along(paths)) {
    data.table::fwrite(tables[[index]], paths[index])
  }
  paths
}

save_replacebg_freeze <- function(frozen, settings) {
  write_replacebg_tables(
    c(
      list(pilot_manifest = frozen$manifest),
      frozen$audit
    ),
    settings$output_dir
  )
}

replacebg_pilot_targets <- function() {
  list(
    targets::tar_target(
      replacebg_pilot_config_file,
      "configs/replacebg-pilot.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_pilot_config,
      read_replacebg_pilot_settings(replacebg_pilot_config_file)
    ),
    targets::tar_target(
      replacebg_pilot_frozen,
      prepare_replacebg_pilot(
        replacebg_source_zip,
        training_parquet,
        replacebg_config$source_sha256,
        replacebg_pilot_config
      )
    ),
    targets::tar_target(
      replacebg_pilot_manifest,
      save_replacebg_freeze(replacebg_pilot_frozen, replacebg_pilot_config),
      format = "file"
    ),
    targets::tar_target(
      replacebg_pilot_results,
      run_replacebg_pilot(
        replacebg_pilot_frozen,
        replacebg_pilot_config,
        replacebg_pilot_manifest,
        replacebg_workers
      )
    ),
    targets::tar_target(
      replacebg_pilot_artifacts,
      write_replacebg_tables(
        replacebg_pilot_results,
        replacebg_pilot_config$output_dir
      ),
      format = "file"
    )
  )
}
