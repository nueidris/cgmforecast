test_that("common origins align causal lags and four observed targets", {
  data <- simulate_cgm(2L, 100L, 40L) |>
    standardize_cgm() |>
    split_cgm_internal()
  original <- as.data.frame(data)
  result <- build_forecast_origins(data, insulin_history_steps = 5L)
  expect_identical(as.data.frame(data), original)
  expect_named(result, c("origins", "history", "targets"))
  expect_identical(result$history$origin_id, result$origins$origin_id)
  expect_equal(nrow(result$targets), 4L * nrow(result$origins))
  expect_identical(
    sort(unique(result$targets$horizon_steps)),
    c(3L, 6L, 9L, 12L)
  )
  expect_false(any(grepl("target", names(result$history))))
  expect_false(any(grepl("lag|insulin", names(result$targets))))
  expect_false("test" %in% result$origins$official_partition)

  p1 <- data[data$participant_id == "P001"]
  origins <- result$origins[result$origins$participant_id == "P001"]
  expect_equal(
    origins$timestamp[origins$analysis_partition == "train"],
    p1$timestamp[12:63]
  )
  expect_equal(
    origins$timestamp[origins$analysis_partition == "validation"],
    p1$timestamp[76:88]
  )
  first_validation <- origins$origin_id[
    origins$analysis_partition == "validation"
  ][1L]
  history <- result$history[result$history$origin_id == first_validation]
  expect_equal(history$glucose_lag_0, p1$glucose_mg_dl[76L])
  expect_equal(history$glucose_lag_11, p1$glucose_mg_dl[65L])
  expect_equal(history$rapid_insulin_lag_4, p1$rapid_insulin_units[72L])
  expect_equal(
    origins$velocity_mg_dl_min[origins$origin_id == first_validation],
    (p1$glucose_mg_dl[76L] - p1$glucose_mg_dl[73L]) / 15
  )
  targets <- result$targets[result$targets$origin_id == first_validation]
  expect_equal(targets$target_timestamp, p1$timestamp[c(79L, 82L, 85L, 88L)])
  expect_equal(
    targets$target_glucose_mg_dl,
    p1$glucose_mg_dl[c(79L, 82L, 85L, 88L)]
  )

  official <- build_forecast_origins(data, 5L, partitions = "test")
  expect_true(all(official$origins$official_partition == "test"))
  expect_equal(
    official$origins$timestamp[official$origins$participant_id == "P001"],
    p1$timestamp[112:128]
  )
  data$analysis_partition[data$official_partition == "test"] <- "validation"
  expect_error(build_forecast_origins(data, 5L), "official test membership")
})

test_that("observed zero, missing past insulin and later insulin differ", {
  raw <- simulate_cgm(1L, 100L, 30L)
  raw$rapid_insulin_units[25:38] <- 0
  run <- function(data) {
    data |>
      standardize_cgm() |>
      split_cgm_internal() |>
      build_forecast_origins(insulin_history_steps = 4L)
  }
  clean <- run(raw)
  raw$rapid_insulin_units[30L] <- NA_real_
  raw$rapid_insulin_provenance[30L] <- "missing"
  raw$rapid_insulin_units[34L] <- 90
  raw$glucose_mg_dl[32L] <- raw$glucose_mg_dl[32L] + 25
  revised <- run(raw)

  expect_false(any(raw$timestamp[30:33] %in% revised$origins$timestamp))
  expect_true(raw$timestamp[34L] %in% revised$origins$timestamp)
  early_id <- function(z) {
    z$origins$origin_id[z$origins$timestamp == raw$timestamp[29L]]
  }
  early_history <- function(z) z$history[z$history$origin_id == early_id(z)]
  expect_equal(
    as.data.frame(early_history(clean)),
    as.data.frame(early_history(revised))
  )
  expect_equal(early_history(revised)$rapid_insulin_lag_0, 0)
  expect_equal(early_history(revised)$rapid_insulin_lag_3, 0)
  early_target <- function(z) {
    z$targets$target_glucose_mg_dl[
      z$targets$origin_id == early_id(z) & z$targets$horizon_steps == 3L
    ]
  }
  expect_equal(early_target(revised), early_target(clean) + 25)
})

test_that("holdout timestamps cannot alter development origins", {
  raw <- simulate_cgm(2L, 100L, 32L)
  training <- raw[raw$official_partition == "train"]
  repeated <- data.table::copy(training[c(12L, 28L, 140L)])
  repeated$official_partition <- "test"
  inputs <- list(training, data.table::rbindlist(list(raw, repeated)))
  forecasts <- lapply(inputs, function(input) {
    input |>
      standardize_cgm() |>
      split_cgm_internal() |>
      build_forecast_origins(insulin_history_steps = 4L)
  })
  expect_equal(forecasts[[1]], forecasts[[2]])
})

test_that("histories and targets cannot bridge gaps, duplicates or interpolations", {
  raw <- simulate_cgm(1L, 178L, 48L)
  raw$glucose_provenance[74L] <- "interpolated"
  raw$timestamp[115L] <- raw$timestamp[115L] + 60
  discontinuities <- raw$timestamp[c(35L, 74L, 95L, 115L)]
  input <- data.table::rbindlist(list(raw[-35L], raw[95L]))
  result <- input |>
    standardize_cgm() |>
    split_cgm_internal() |>
    build_forecast_origins(insulin_history_steps = 3L)

  expect_gt(nrow(result$origins), 0L)
  for (time in as.numeric(discontinuities)) {
    earliest <- as.numeric(result$origins$timestamp) - 11L * 300L
    latest <- as.numeric(result$origins$timestamp) + 12L * 300L
    expect_false(any(time >= earliest & time <= latest))
  }
})

test_that("consecutive timestamps do not join trajectories across groups", {
  first <- simulate_cgm(1L, 15L, 1L)[1:15]
  second <- data.table::copy(first)
  second$timestamp <- second$timestamp + 15L * 300L
  second$participant_id <- "P002"
  third <- data.table::copy(second)
  third$timestamp <- third$timestamp + 15L * 300L
  third$dataset <- "second-source"
  segments <- data.table::rbindlist(list(first, second, third)) |>
    standardize_cgm()

  expect_equal(sort(as.integer(table(segments$segment_id))), rep(15L, 3L))
  result <- segments |>
    split_cgm_internal() |>
    build_forecast_origins(insulin_history_steps = 2L)
  expect_equal(nrow(result$origins), 0L)
})

test_that("velocity thresholds are inclusive and history/stride are configurable", {
  expect_identical(
    velocity_regime(c(-2.01, -2, 0, 2, 2.01, NA_real_)),
    c(2L, 1L, 1L, 1L, 3L, NA_integer_)
  )
  raw <- simulate_cgm(2L, 124L, 44L)
  step <- rep(seq_len(168L), 2L)
  raw$glucose_mg_dl <- ifelse(
    raw$participant_id == "P001",
    200 + 10 * step,
    2000 - 10 * step
  )
  data <- split_cgm_internal(standardize_cgm(raw))
  result <- build_forecast_origins(
    data,
    6L,
    ma_history_steps = 20L,
    stride_steps = 3L
  )
  expect_true("glucose_lag_19" %in% names(result$history))
  expect_true(all(abs(result$origins$velocity_mg_dl_min) == 2))
  expect_true(all(result$origins$velocity_regime == 1L))
  first_train <- result$origins$timestamp[
    result$origins$participant_id == "P001" &
      result$origins$analysis_partition == "train"
  ]
  expect_equal(first_train[1L], raw$timestamp[22L])
  expect_true(all(diff(as.numeric(first_train)) == 900))
  expect_error(build_forecast_origins(data, 0L), "insulin_history_steps")
  expect_equal(nrow(build_forecast_origins(data[0], 6L)$origins), 0L)
})
