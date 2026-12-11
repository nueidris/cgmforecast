test_that("AZT1D parsing preserves seconds, mixed readings and missing doses", {
  file <- withr::local_tempfile(fileext = ".csv")
  writeLines(
    c(
      "EventDateTime,Readings (CGM / BGM),TotalBolusInsulinDelivered",
      "2023-01-01 00:00:00,101,",
      "2023-01-01 00:04:59,102,0",
      "2023-01-01 00:05:00,103,1.25"
    ),
    file
  )
  result <- read_azt1d_subject(file)
  expect_equal(diff(result$wall_sec), c(299, 1))
  expect_equal(result$dose, c(NA_real_, 0, 1.25))
  expect_true(all(result$mixed_field))

  writeLines(
    c("EventDateTime,CGM,TotalBolusInsulinDelivered", "2023-01-01,101,"),
    file
  )
  expect_error(read_azt1d_subject(file), "imprecise")
})

test_that("AZT1D identity requires unique reproducible evidence in both panels", {
  scores <- data.frame(
    rule = "ceiling",
    id = c("local", "local", "local", "local", "other"),
    source_id = c(
      "Subject 3",
      "Subject 9",
      "Subject 3",
      "Subject 9",
      "Subject 9"
    ),
    panel = c(0L, 0L, 1L, 1L, 0L),
    equal_ticks = c(100L, 20L, 105L, 10L, 100L),
    equal_days = 5L,
    available_ticks = 110L
  )
  expect_equal(
    azt1d_confirm_mapping(scores),
    data.frame(id = "local", source_id = "Subject 3")
  )
  scores$equal_ticks[[4L]] <- 105L
  expect_equal(nrow(azt1d_confirm_mapping(scores)), 0L)
})

test_that("AZT1D glucose matches reject collisions, substitutions and mixed data", {
  connection <- DBI::dbConnect(duckdb::duckdb(shared_home = FALSE))
  withr::defer(DBI::dbDisconnect(connection, shutdown = TRUE))

  training <- data.frame(
    id = c(rep("local", 12), "mixed", "unmapped"),
    tick = c(seq(0, 3000, 300), 3000, 0, 0),
    on_grid = c(rep(TRUE, 7), FALSE, rep(TRUE, 6)),
    glucose = c(rep(100, 7), 100, 0, NA, 100, 100, 100, 100),
    dose = c(0, rep(NA_real_, 13)),
    local_rows = c(rep(1L, 10), 2L, 2L, 1L, 1L)
  )
  raw <- data.frame(
    source_id = c(rep("Subject 3", 10), "Subject 4"),
    wall_sec = c(0, 1, 599, 599, 601, 602, 1199, 1499, 1799, 2399, -1),
    glucose = c(100, 100, 100, 100, 100, 105, 101, NA, 100, 0, 100),
    dose = c(0, rep(NA_real_, 10)),
    mixed_field = c(rep(FALSE, 10), TRUE)
  )
  mapping <- data.frame(
    id = c("local", "mixed"),
    source_id = c("Subject 3", "Subject 4")
  )
  duckdb::duckdb_register(connection, "training", training)
  duckdb::duckdb_register(connection, "raw", raw)
  duckdb::duckdb_register(connection, "mapping", mapping)
  azt1d_classify(connection)

  result <- DBI::dbGetQuery(
    connection,
    "
    SELECT id, tick, outcome, alignment_seconds, source_dose, local_dose
    FROM compared ORDER BY id, tick
  "
  )
  expect_equal(
    result$outcome,
    c(
      "matched_released_cgm",
      "matched_released_cgm",
      "ambiguous_source_bin",
      "ambiguous_source_bin",
      "different_value",
      "invalid_source_glucose",
      "matched_released_cgm",
      "off_grid_local",
      "invalid_local_glucose",
      "missing_local_glucose",
      "duplicate_local_tick",
      "duplicate_local_tick",
      "matched_cgm_or_bgm",
      "unconfirmed_subject"
    )
  )
  expect_equal(result$alignment_seconds[1:2], c(0, 299))
  expect_equal(result$source_dose[1:2], c(0, NA_real_))
  expect_equal(result$local_dose[1:2], c(0, NA_real_))
})
