replacebg_bayesian_ar_targets <- function() {
  list(
    targets::tar_target(
      replacebg_bayesian_ar_file,
      "configs/replacebg-bayesian-ar.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_bayesian_ar_settings,
      yaml::read_yaml(replacebg_bayesian_ar_file)
    ),
    targets::tar_target(
      replacebg_bayesian_ar_results,
      run_replacebg_bayesian_ar(
        replacebg_replication_frozen,
        replacebg_replication_config,
        replacebg_bayesian_ar_settings,
        replacebg_replication_manifest[
          basename(replacebg_replication_manifest) == "cohort_manifest.csv"
        ],
        replacebg_workers
      )
    ),
    targets::tar_target(
      replacebg_bayesian_ar_artifacts,
      write_replacebg_tables(
        replacebg_bayesian_ar_results,
        replacebg_bayesian_ar_settings$output_dir
      ),
      format = "file"
    )
  )
}
