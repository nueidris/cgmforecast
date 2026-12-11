test_that("replication freezes a distinct cohort and matches cadence origins", {
  raw <- simulate_cgm(4L, 1200L, 12L)
  raw <- raw[raw$official_partition == "train", ]
  raw$dataset <- "ReplaceBG"
  offset <- rep(c(rep(0, 600), rep(14 * 86400, 600)), 4)
  raw$timestamp <- raw$timestamp + offset
  withr::with_seed(57, {
    raw$glucose_mg_dl <- 140 +
      as.numeric(stats::arima.sim(
        list(ar = 0.75),
        nrow(raw),
        sd = 6
      ))
    raw$rapid_insulin_units <- stats::rpois(nrow(raw), 0.2)
  })
  raw$rapid_insulin_provenance <- "recorded"
  settings <- list(
    participants = 3L,
    sensitivity_participants = 2L,
    block_steps = c(72L, 18L),
    window_days = 7L,
    train_fraction = 0.75,
    orders = c(1L, 2L),
    insulin_history_steps = 60L,
    stride_steps = 1L,
    min_initial_transitions = 200L,
    min_validation_origins = 72L
  )
  frozen <- freeze_replacebg_replication(raw, settings, "P001")
  expect_equal(frozen$manifest$participants, c(3L, 2L))
  expect_false("P001" %in% frozen$full$data$participant_id)
  expect_equal(length(unique(frozen$full$data$segment_id)), 6L)
  expect_equal(frozen$manifest$targets, 4L * frozen$manifest$origins)
  result <- run_replacebg_replication(frozen, settings)
  sensitivity <- result$timing[result$timing$sample == "sensitivity", ]
  expect_equal(
    sensitivity$origins,
    rep(frozen$sensitivity$manifest$origins, 2L)
  )
  expect_length(unique(sensitivity$origin_keys_md5), 1L)
  expect_equal(sort(sensitivity$cadence), c(18L, 72L))
  expect_true(is.integer(result$patient_scores$participant_id))
  expect_true(all(result$timing$invalid_fits == 0L))
})
