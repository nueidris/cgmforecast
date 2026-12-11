smoke_targets <- function() {
  list(
    targets::tar_target(
      validation_file,
      "configs/validation.yml",
      format = "file"
    ),
    targets::tar_target(validation, read_validation_settings(validation_file)),
    targets::tar_target(smoke_file, "configs/smoke.yml", format = "file"),
    targets::tar_target(smoke, read_smoke_settings(smoke_file)),
    targets::tar_target(
      synthetic_observations,
      simulate_cgm(
        smoke$n_participants,
        smoke$n_train,
        smoke$n_test
      )
    ),
    targets::tar_target(
      synthetic_series,
      standardize_cgm(synthetic_observations)
    ),
    targets::tar_target(
      synthetic_partitions,
      split_cgm_internal(synthetic_series, validation$train_fraction)
    ),
    targets::tar_target(
      synthetic_origins,
      build_forecast_origins(
        synthetic_partitions,
        insulin_history_steps = smoke$insulin_history_steps,
        ma_history_steps = smoke$ma_history_steps,
        stride_steps = validation$stride_steps
      )
    )
  )
}
