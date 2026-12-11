replacebg_garma_targets <- function() {
  list(
    targets::tar_target(
      replacebg_garma_file,
      "configs/replacebg-garma.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_garma_settings,
      yaml::read_yaml(replacebg_garma_file)
    ),
    targets::tar_target(
      replacebg_garma_results,
      run_replacebg_garma(
        replacebg_replication_frozen,
        replacebg_replication_config,
        replacebg_garma_settings,
        replacebg_replication_manifest[
          basename(replacebg_replication_manifest) == "cohort_manifest.csv"
        ],
        replacebg_workers
      )
    ),
    targets::tar_target(
      replacebg_garma_artifacts,
      write_replacebg_tables(
        replacebg_garma_results,
        replacebg_garma_settings$output_dir
      ),
      format = "file"
    )
  )
}
