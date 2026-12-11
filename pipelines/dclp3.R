dclp3_targets <- function() {
  list(
    targets::tar_target(
      dclp3_config_file,
      "configs/dclp3.yml",
      format = "file"
    ),
    targets::tar_target(
      dclp3_config,
      yaml::read_yaml(dclp3_config_file)
    ),
    targets::tar_target(
      dclp3_source_zip,
      dclp3_config$source_file,
      format = "file"
    ),
    targets::tar_target(
      dclp3_audit,
      audit_dclp3(
        dclp3_source_zip,
        training_parquet,
        dclp3_config$output_dir,
        dclp3_config$source_sha256
      ),
      format = "file"
    )
  )
}
