prepare_replacebg_replication <- function(
  source,
  train,
  sha256,
  settings,
  pilot,
  audit_files
) {
  if (!length(audit_files) || !all(file.exists(audit_files))) {
    stop("Complete the training cohort audit before freezing replication.")
  }
  records <- extract_replacebg_training(
    source,
    train,
    n_participants = settings$candidate_participants,
    expected_source_sha256 = sha256,
    history_steps = settings$insulin_history_steps
  )
  frozen <- freeze_replacebg_replication(
    records,
    settings,
    exclude_participants = unique(pilot$data$participant_id)
  )
  frozen$input_files <- attr(records, "audit")$files
  frozen
}

replacebg_replication_targets <- function() {
  list(
    targets::tar_target(
      replacebg_cohort_audit,
      replacebg_run(
        replacebg_source_zip,
        training_parquet,
        output_dir = "outputs/replacebg-cohort",
        expected_source_sha256 = replacebg_config$source_sha256,
        cohort_audit = TRUE
      ),
      format = "file"
    ),
    targets::tar_target(
      replacebg_replication_config_file,
      "configs/replacebg-replication.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_replication_config,
      yaml::read_yaml(replacebg_replication_config_file)
    ),
    targets::tar_target(
      replacebg_replication_frozen,
      prepare_replacebg_replication(
        replacebg_source_zip,
        training_parquet,
        replacebg_config$source_sha256,
        replacebg_replication_config,
        replacebg_pilot_frozen,
        replacebg_cohort_audit
      )
    ),
    targets::tar_target(
      replacebg_replication_manifest,
      write_replacebg_tables(
        list(
          cohort_manifest = replacebg_replication_frozen$manifest,
          input_files = replacebg_replication_frozen$input_files
        ),
        replacebg_replication_config$output_dir
      ),
      format = "file"
    ),
    targets::tar_target(
      replacebg_replication_results,
      {
        stopifnot(all(file.exists(replacebg_replication_manifest)))
        run_replacebg_replication(
          replacebg_replication_frozen,
          replacebg_replication_config,
          replacebg_workers
        )
      }
    ),
    targets::tar_target(
      replacebg_replication_artifacts,
      write_replacebg_tables(
        replacebg_replication_results,
        replacebg_replication_config$output_dir
      ),
      format = "file"
    ),
    targets::tar_target(
      replacebg_workers,
      replacebg_benchmark_workers(),
      cue = targets::tar_cue(mode = "always")
    ),
    targets::tar_target(
      replacebg_transformation_results,
      run_replacebg_transformations(
        replacebg_replication_frozen,
        replacebg_replication_config,
        replacebg_replication_manifest[
          basename(replacebg_replication_manifest) == "cohort_manifest.csv"
        ],
        replacebg_workers
      )
    ),
    targets::tar_target(
      replacebg_transformation_artifacts,
      write_replacebg_tables(
        replacebg_transformation_results,
        "outputs/replacebg-transformations"
      ),
      format = "file"
    )
  )
}
