test_that("duplicate instants, invalid glucose and gaps break recording runs", {
  dir <- withr::local_tempdir()
  con <- DBI::dbConnect(duckdb::duckdb())
  withr::defer(DBI::dbDisconnect(con, shutdown = TRUE))
  path <- file.path(dir, "fixture.parquet")
  rows <- data.frame(
    source_file = c(rep("public", 8), "excluded"),
    id = "a",
    date = as.POSIXct("2020-02-01", tz = "UTC") +
      60 * c(0, 5, 5, 10, 15, 20, 25, 35, 0),
    CGM = c(90, 85, 85, 80, 85, NA, 90, 94, 75)
  )
  DBI::dbWriteTable(con, "fixture", rows)
  DBI::dbExecute(
    con,
    paste("COPY fixture TO", DBI::dbQuoteString(con, path), "(FORMAT PARQUET)")
  )
  paths <- audit_timeline(path, path, dir, "public")
  times <- utils::read.csv(paths[1])
  expect_equal(times$duplicate_keys, c(1, 1))
  expect_equal(times$valid_harmonized_times, c(5, 5))
  expect_equal(times$nominal_days, rep(40 / 1440, 2))
  segments <- utils::read.csv(paths[3])
  expect_equal(segments$segments[segments$split == "train"], c(3, 1))
})
