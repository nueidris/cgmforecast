replacebg_psis_smc_targets <- function() {
  list(
    targets::tar_target(
      replacebg_psis_smc_file,
      "configs/replacebg-psis-smc.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_psis_smc_settings,
      yaml::read_yaml(replacebg_psis_smc_file)
    ),
    targets::tar_target(
      replacebg_psis_smc_results,
      run_replacebg_psis_smc(
        replacebg_replication_frozen,
        replacebg_replication_config,
        replacebg_psis_smc_settings,
        replacebg_replication_manifest[
          basename(replacebg_replication_manifest) == "cohort_manifest.csv"
        ],
        replacebg_workers
      )
    ),
    targets::tar_target(
      replacebg_psis_smc_artifacts,
      write_replacebg_psis_smc_outputs(
        replacebg_psis_smc_results,
        replacebg_psis_smc_settings$output_dir
      ),
      format = "file"
    )
  )
}
