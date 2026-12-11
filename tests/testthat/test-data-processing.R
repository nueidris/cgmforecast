test_that("CGM standardization preserves provenance and isolates unusable rows", {
  raw <- simulate_cgm(2L, 20L, 5L)
  raw$glucose_provenance[5L] <- "interpolated"
  raw$native_cgm_interval_minutes[7L] <- NA_real_
  raw$rapid_insulin_provenance[9L] <- "unknown"
  raw$rapid_insulin_units[11L] <- NA_real_
  raw$rapid_insulin_provenance[11L] <- NA_character_
  raw <- data.table::rbindlist(list(raw[-14L], raw[16L]))
  raw <- raw[rev(seq_len(nrow(raw)))]
  original <- as.data.frame(raw)

  standardized <- standardize_cgm(raw)
  expect_identical(as.data.frame(raw), original)
  expect_s3_class(standardized, "data.table")
  expect_identical(attr(standardized$timestamp, "tzone"), "UTC")

  t0 <- min(standardized$timestamp)
  first <- standardized[standardized$participant_id == "P001"]
  second <- standardized[standardized$participant_id == "P002"]
  at_minute <- function(minute) which(first$timestamp == t0 + minute * 60)
  expect_equal(first$glucose_provenance[at_minute(20)], "interpolated")
  expect_true(is.na(first$segment_id[at_minute(20)]))
  expect_true(is.na(first$segment_id[at_minute(30)]))
  expect_false(first$glucose_eligible[at_minute(30)])
  expect_false(first$rapid_insulin_observed[at_minute(40)])
  expect_equal(first$rapid_insulin_units[at_minute(40)], 0)
  expect_true(first$rapid_insulin_observed[at_minute(45)])
  expect_equal(first$rapid_insulin_units[at_minute(45)], 0)
  expect_equal(first$rapid_insulin_provenance[at_minute(50)], "missing")
  expect_true(is.na(first$rapid_insulin_units[at_minute(50)]))
  expect_false(
    first$segment_id[at_minute(60)] == first$segment_id[at_minute(70)]
  )
  expect_equal(first$duplicate_timestamp[at_minute(75)], c(TRUE, TRUE))
  expect_true(all(is.na(first$segment_id[at_minute(75)])))
  expect_false(any(second$duplicate_timestamp))
  expect_false(
    first$segment_id[at_minute(95)] == first$segment_id[at_minute(100)]
  )
})

test_that("provenance is required", {
  raw <- simulate_cgm(1L, 24L, 12L)
  raw$glucose_provenance <- NULL
  raw$rapid_insulin_provenance <- NULL
  unknown <- standardize_cgm(raw)
  expect_true(all(unknown$glucose_provenance == "unknown"))
  expect_true(all(unknown$rapid_insulin_provenance == "unknown"))
  expect_true(all(is.na(unknown$segment_id)))

  raw$glucose_provenance <- "native_observed"
  raw$glucose_mg_dl[3L] <- NA_real_
  expect_error(standardize_cgm(raw), "glucose_provenance")
})

test_that("the internal split is chronological, participant-specific and immutable", {
  raw <- simulate_cgm(2L, 71L, 24L)
  raw <- raw[-which(raw$participant_id == "P002")[1:12]]
  standardized <- standardize_cgm(raw)
  standardized <- standardized[rev(seq_len(nrow(standardized)))]
  original <- as.data.frame(standardized)

  internal <- split_cgm_internal(standardized, train_fraction = 0.5)
  expect_identical(as.data.frame(standardized), original)
  counts <- table(internal$participant_id, internal$analysis_partition)
  expect_equal(unname(as.integer(counts[, "train"])), c(36L, 30L))
  expect_equal(unname(as.integer(counts[, "validation"])), c(35L, 29L))
  expect_identical(
    internal$official_partition == "test",
    internal$analysis_partition == "test"
  )
  for (person in unique(internal$participant_id)) {
    train <- internal$participant_id == person &
      internal$analysis_partition == "train"
    validation <- internal$participant_id == person &
      internal$analysis_partition == "validation"
    expect_lt(
      max(internal$timestamp[train]),
      min(internal$timestamp[validation])
    )
  }
  expect_error(split_cgm_internal(standardized, 0.49), "train_fraction")
})
