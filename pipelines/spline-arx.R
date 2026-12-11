simulate_spline_arx <- function(settings, history_steps) {
  data <- simulate_ar_validation(settings)
  weights <- as.vector(
    bolus_spline_basis(history_steps) %*% c(0, -1.8, -1.2, 0)
  )
  steps <- settings$n_train + settings$n_test
  withr::with_seed(settings$simulation_seed + 1L, {
    for (i in seq_len(settings$n_participants)) {
      rows <- (i - 1L) * steps + seq_len(steps)
      doses <- stats::rbinom(steps, 1L, 0.12) * stats::runif(steps, 0.5, 3)
      data$rapid_insulin_units[rows] <- doses
      signal <- stats::filter(
        c(rep(0, history_steps), doses),
        weights,
        sides = 1L
      )
      data$glucose_mg_dl[rows] <- data$glucose_mg_dl[rows] +
        as.numeric(signal[history_steps + seq_len(steps) - 1L])
    }
  })
  data
}

spline_arx_targets <- function() {
  list(
    targets::tar_target(
      spline_smoke_file,
      "configs/spline-smoke.yml",
      format = "file"
    ),
    targets::tar_target(spline_smoke, yaml::read_yaml(spline_smoke_file)),
    targets::tar_target(
      spline_smoke_results,
      evaluate_gaussian_lfo(
        split_cgm_internal(
          standardize_cgm(simulate_spline_arx(
            classical_smoke_settings,
            spline_smoke$history_steps
          )),
          validation$train_fraction
        ),
        orders = classical_smoke_settings$orders,
        block_steps = classical_smoke_settings$block_steps,
        insulin_history_steps = spline_smoke$history_steps,
        stride_steps = validation$stride_steps,
        bolus_spline = TRUE
      )
    ),
    targets::tar_target(
      spline_smoke_artifacts,
      write_lfo_artifacts(spline_smoke_results, "outputs/spline-arx-smoke"),
      format = "file"
    )
  )
}
