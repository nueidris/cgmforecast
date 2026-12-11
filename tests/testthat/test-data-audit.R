test_that("audit gates content and reports split overlap", {
  skip_if_not_installed("DBI")
  skip_if_not_installed("duckdb")
  folder <- tempfile("audit-")
  dir.create(folder)
  con <- DBI::dbConnect(duckdb::duckdb(), config = list(threads = 1))
  on.exit(DBI::dbDisconnect(con, shutdown = TRUE), add = TRUE)
  data <- data.frame(
    source_file = c("allowed", "blocked"),
    id = c("a", "b"),
    date = as.POSIXct(c("2020-01-01", "2020-01-01"), tz = "UTC"),
    CGM = c(100, 999),
    insulin = c(1, 1),
    basal = c(1, 1),
    bolus = c(0, 0),
    carbs = c(0, 0),
    is_test = c(FALSE, FALSE),
    insulin_type_basal = c(NA_character_, NA_character_),
    insulin_type_bolus = c(NA_character_, NA_character_),
    insulin_delivery_modality = c(NA_character_, NA_character_),
    subject_split_across_traintest = c(TRUE, FALSE)
  )
  DBI::dbWriteTable(con, "fixture", data)
  train <- file.path(folder, "train.parquet")
  test <- file.path(folder, "test.parquet")
  for (path in c(train, test)) {
    DBI::dbExecute(
      con,
      sprintf(
        "COPY fixture TO %s (FORMAT PARQUET)",
        DBI::dbQuoteString(con, path)
      )
    )
  }
  output <- file.path(folder, "out")
  paths <- audit_data(train, test, output, "allowed")
  expect_true(all(file.exists(paths)))
  membership <- read.csv(file.path(output, "source_membership.csv"))
  expect_setequal(membership$source_file, c("allowed", "blocked"))
  summary <- read.csv(file.path(output, "training_summary.csv"))
  expect_equal(summary$source_file, "allowed")
  expect_equal(summary$cgm_max, 100)
  overlap <- read.csv(file.path(output, "subject_overlap.csv"))
  expect_equal(overlap$shared, 1)
  timing <- read.csv(file.path(output, "partition_timing.csv"))
  expect_equal(timing$overlapping_or_tied, 1)
  expect_equal(timing$flag_true_all_rows, 1)
  expect_error(audit_data(train, test, output, character()), "allowed_sources")
})
