audit_targets <- function() {
  list(
    targets::tar_target(data_config_file, "configs/data.yml", format = "file"),
    targets::tar_target(data_config, yaml::read_yaml(data_config_file)),
    targets::tar_target(
      source_policy_file,
      "configs/public-sources.yml",
      format = "file"
    ),
    targets::tar_target(
      public_sources,
      unlist(
        yaml::read_yaml(source_policy_file)$allowed_sources,
        use.names = FALSE
      )
    ),
    targets::tar_target(
      training_parquet,
      data_config$train_file,
      format = "file"
    ),
    targets::tar_target(test_parquet, data_config$test_file, format = "file"),
    targets::tar_target(
      intake_audit,
      audit_data(
        training_parquet,
        test_parquet,
        data_config$audit_dir,
        public_sources
      ),
      format = "file"
    ),
    targets::tar_target(
      timeline_audit,
      audit_timeline(
        training_parquet,
        test_parquet,
        data_config$audit_dir,
        public_sources
      ),
      format = "file"
    ),
    targets::tar_target(
      inclusion_flow,
      write_inclusion(intake_audit, timeline_audit, data_config$audit_dir),
      format = "file"
    ),
    targets::tar_target(
      sample_audit,
      c(intake_audit, timeline_audit, inclusion_flow),
      format = "file"
    )
  )
}
