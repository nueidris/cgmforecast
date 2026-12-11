replacebg_arma_targets <- function() {
  list(
    targets::tar_target(
      replacebg_arma_file,
      "configs/replacebg-arma.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_arma_settings,
      yaml::read_yaml(replacebg_arma_file)
    ),
    targets::tar_target(
      replacebg_arma_results,
      run_replacebg_arma(
        replacebg_replication_frozen,
        replacebg_replication_config,
        replacebg_arma_settings,
        replacebg_replication_manifest[
          basename(replacebg_replication_manifest) == "cohort_manifest.csv"
        ],
        replacebg_workers
      )
    ),
    targets::tar_target(
      replacebg_arma_artifacts,
      write_replacebg_tables(
        replacebg_arma_results,
        replacebg_arma_settings$output_dir
      ),
      format = "file"
    )
  )
}
