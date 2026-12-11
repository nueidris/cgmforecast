test_that("prefix records advance separately on staggered, unequal trajectories", {
  raw <- simulate_cgm(2, 64, 16)
  second <- raw$participant_id == "P002"
  raw$timestamp[second] <- raw$timestamp[second] + 31 * 86400
  # Omit 8 verified observations while preserving the elapsed-time gap.
  raw <- raw[-which(second)[29:36], ]
  raw$glucose_mg_dl <- seq_len(nrow(raw)) + 50
  data <- split_cgm_internal(standardize_cgm(raw), train_fraction = 0.5)
  index <- lfo_index(data, 7L)
  prefix <- lfo_prefix_manifest(index, 1:5)
  expect_equal(
    prefix$prefix_observations[prefix$participant_id == "P001"],
    c(32, 39, 46, 53, 60)
  )
  expect_equal(
    prefix$prefix_observations[prefix$participant_id == "P002"],
    c(28, 35, 42, 49, 56)
  )
  expect_gt(
    min(prefix$prefix_end[prefix$participant_id == "P002"]),
    max(prefix$prefix_end[prefix$participant_id == "P001"])
  )
  design <- conditional_ar_design(index, 3L)
  expect_true(all(design$response - design$lags[, 3] == 3))
  expect_equal(length(design$response), 64 + 56 - 3 * 3)
  stage1 <- design$tranche < 1
  expect_equal(sum(stage1), 32 + 28 - 2 * 3)
})

test_that("LFO scoring is paired and cannot fit on the contemporaneous block", {
  raw <- simulate_cgm(3, 96, 28)
  raw$glucose_mg_dl <- withr::with_seed(51, {
    130 +
      unlist(replicate(
        3,
        as.numeric(stats::arima.sim(
          model = list(ar = c(0.44, -0.24)),
          n = 124,
          sd = 8
        )),
        simplify = FALSE
      ))
  })
  evaluate <- function(fixture) {
    data <- split_cgm_internal(standardize_cgm(fixture), 0.65)
    evaluate_gaussian_lfo(data, c(1, 2, 3), 8L, 4L)
  }
  reference <- evaluate(raw)
  changed <- data.table::copy(raw)
  holdout <- changed$official_partition == "test"
  changed$glucose_mg_dl[holdout] <- changed$glucose_mg_dl[holdout] + 70
  expect_equal(evaluate(changed), reference)
  changed$glucose_mg_dl[68L] <- changed$glucose_mg_dl[68L] + 90

  revised <- evaluate(changed)
  diagnostics <- function(fit) fit$diagnostics[fit$diagnostics$stage == 1L, ]
  calibration <- function(fit) fit$calibration[fit$calibration$stage == 1L, ]
  expect_equal(diagnostics(revised), diagnostics(reference))
  expect_equal(calibration(revised), calibration(reference))
  expect_false(identical(
    revised$horizon_scores$nlpd,
    reference$horizon_scores$nlpd
  ))
  stage2 <- reference$diagnostics$stage == 2L
  expect_false(identical(
    revised$diagnostics$sigma2[stage2],
    reference$diagnostics$sigma2[stage2]
  ))

  origin <- reference$origins
  prefix <- reference$prefixes
  matched <- merge(
    origin,
    prefix,
    by.x = c("dataset", "participant_id", "lfo_stage"),
    by.y = c("dataset", "participant_id", "stage")
  )
  expect_equal(nrow(matched), nrow(origin))
  expect_true(all(matched$timestamp > matched$prefix_end))
  expect_true(all(origin$official_partition == "train"))
  scores <- reference$horizon_scores
  expect_true(all(scores$n[scores$aggregation == "micro"] == nrow(origin)))
  order_table <- reference$selection
  ar <- order_table[
    order_table$aggregation == "micro" & !is.na(order_table$order),
  ]
  expect_equal(reference$selected_order, ar$order[which.min(ar$delta_nlpd)])
})
