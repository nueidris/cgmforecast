replacebg_bayesian_setar_targets <- function() {
  list(
    targets::tar_target(
      replacebg_bayesian_setar_file,
      "configs/replacebg-bayesian-setar.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_bayesian_setar_settings,
      yaml::read_yaml(replacebg_bayesian_setar_file)
    ),
    targets::tar_target(
      replacebg_bayesian_setar_results,
      run_replacebg_bayesian_setar(
        replacebg_replication_frozen,
        replacebg_replication_config,
        replacebg_bayesian_setar_settings,
        replacebg_replication_manifest[
          basename(replacebg_replication_manifest) == "cohort_manifest.csv"
        ],
        replacebg_workers
      )
    ),
    targets::tar_target(
      replacebg_bayesian_setar_artifacts,
      write_replacebg_tables(
        replacebg_bayesian_setar_results,
        replacebg_bayesian_setar_settings$output_dir
      ),
      format = "file"
    )
  )
}
