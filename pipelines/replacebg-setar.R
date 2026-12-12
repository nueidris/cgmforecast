replacebg_setar_targets <- function() {
  list(
    targets::tar_target(
      replacebg_setar_file,
      "configs/replacebg-setar.yml",
      format = "file"
    ),
    targets::tar_target(
      replacebg_setar_settings,
      yaml::read_yaml(replacebg_setar_file)
    ),
    targets::tar_target(
      replacebg_setar_results,
      run_replacebg_setar(
        replacebg_replication_frozen,
        replacebg_replication_config,
        replacebg_setar_settings,
        replacebg_replication_manifest[
          basename(replacebg_replication_manifest) == "cohort_manifest.csv"
        ],
        replacebg_workers
      )
    ),
    targets::tar_target(
      replacebg_setar_artifacts,
      write_replacebg_tables(
        replacebg_setar_results,
        replacebg_setar_settings$output_dir
      ),
      format = "file"
    )
  )
}
