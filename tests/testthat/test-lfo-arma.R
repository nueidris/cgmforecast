test_that("ARMA/X retains paired origins and prefix-only softplus profiles", {
  raw <- simulate_cgm(2L, 156L, 16L)
  withr::with_seed(230L, {
    raw$glucose_mg_dl <- 130 +
      as.numeric(stats::arima.sim(
        list(ar = 0.65, ma = 0.25),
        nrow(raw),
        sd = 5
      ))
    raw$rapid_insulin_units <- stats::rpois(nrow(raw), 0.3)
  })
  settings <- list(
    ar_orders = 1L,
    ma_orders = 1L,
    transformations = c("identity", "softplus"),
    profile_grid_size = 5L
  )
  replication <- list(
    orders = 1:2,
    insulin_history_steps = 6L,
    stride_steps = 1L
  )
  fit <- function(records) {
    data <- split_cgm_internal(standardize_cgm(records), 0.5)
    result <- evaluate_gaussian_arma_lfo(data, settings, replication)
    origins <- build_forecast_origins(data, 6L, partitions = "validation")
    expect_identical(
      replacebg_origin_keys(result$origins),
      replacebg_origin_keys(origins$origins)
    )
    result
  }
  original <- fit(raw)
  revised <- data.table::copy(raw)
  revised$glucose_mg_dl[95L] <- revised$glucose_mg_dl[95L] + 35
  altered <- fit(revised)
  expect_equal(original$profiles, altered$profiles)
  expect_equal(original$profile_grid, altered$profile_grid)
  expect_equal(unique(original$diagnostics$ma_order), 1L)
  expect_equal(length(unique(original$diagnostics$model)), 4L)
  expect_true(all(
    original$horizon_scores$n[
      original$horizon_scores$aggregation == "micro"
    ] ==
      nrow(original$origins)
  ))
  fitted <- original$diagnostics[
    original$diagnostics$transformation == "softplus",
  ]
  expect_equal(
    fitted$scale,
    original$profiles$scale[match(fitted$model, original$profiles$model)]
  )
})
