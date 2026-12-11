replacebg_targets <- function() {
  list(
    targets::tar_target(
      replacebg_config_file,
      "configs/replacebg.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_config,
      yaml::read_yaml(replacebg_config_file)
    ),
    targets::tar_target(
      replacebg_source_zip,
      replacebg_config$source_file,
      format = "file"
    ),
    targets::tar_target(
      replacebg_audit,
      audit_replacebg(
        replacebg_source_zip,
        training_parquet,
        replacebg_config$output_dir,
        replacebg_config$source_sha256
      ),
      format = "file"
    )
  )
}
