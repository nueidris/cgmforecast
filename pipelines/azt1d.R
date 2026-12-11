azt1d_targets <- function() {
  list(
    targets::tar_target(
      azt1d_config_file,
      "configs/azt1d.yml",
      format = "file"
    ),
    targets::tar_target(azt1d_config, yaml::read_yaml(azt1d_config_file)),
    targets::tar_target(
      azt1d_source_zip,
      azt1d_config$source_file,
      format = "file"
    ),
    targets::tar_target(
      azt1d_audit,
      audit_azt1d(
        azt1d_source_zip,
        training_parquet,
        azt1d_config$output_dir,
        azt1d_config$source_sha256
      ),
      format = "file"
    )
  )
}
