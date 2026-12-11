test_that("baseline variances use zero-centered prefix errors at each horizon", {
  history <- data.frame(
    origin_id = 1:2,
    glucose_lag_0 = c(100, 110),
    glucose_lag_3 = c(90, 105)
  )
  targets <- data.frame(
    origin_id = rep(1:2, each = 2),
    horizon_steps = rep(c(3, 6), 2),
    target_glucose_mg_dl = c(102, 104, 114, 118)
  )
  fit <- fit_baseline(history, targets)
  expect_equal(unname(fit$variance), c(10, 40))
  predictions <- predict_baseline(fit, history)
  expect_equal(predictions$mean, c(100, 100, 110, 110))
  expect_equal(predictions$variance, c(10, 40, 10, 40))
  trend <- fit_baseline(history, targets, "extrapolation")
  expect_equal(predict_baseline(trend, history)$mean, c(110, 120, 115, 120))
  expect_error(
    fit_baseline(
      history,
      transform(targets, target_glucose_mg_dl = rep(c(100, 100, 110, 110), 1))
    ),
    "positive"
  )
  expect_error(predict_baseline(fit, history, 9), "calibrated")
})

test_that("Gaussian scores and aggregation have explicit definitions", {
  scores <- score_gaussian(c(60, 100, 200), c(70, 100, 180), c(100, 100, 400))
  expect_equal(scores$nlpd[1], -dnorm(60, 70, 10, log = TRUE))
  expect_equal(scores$pit[1], pnorm(60, 70, 10))
  expect_equal(mean(scores$gmse), glucose_mse(c(60, 100, 200), c(70, 100, 180)))
  expect_equal(scores$brier_low[1], (pnorm(70, 70, 10) - 1)^2)
  expect_equal(
    scores$brier_high[3],
    (pnorm(180, 180, 20, lower.tail = FALSE) - 1)^2
  )
  expect_equal(scores$mpiw_80[1], 2 * qnorm(.9) * 10)
  agg <- aggregate_gaussian_scores(scores, c("a", "a", "b"), c(3, 3, 3))
  expect_equal(agg$micro$me, mean(c(10, 0, -20)))
  expect_equal(agg$macro$me, mean(c(5, -20)))
  comparison <- compare_gaussian_scores(agg$micro, agg$micro)
  expect_equal(comparison$equal_horizon$delta_nlpd, 0)
  expect_equal(comparison$equal_horizon$relative_mse, 1)
  zero <- agg$micro
  zero$mse <- 0
  expect_true(is.na(
    compare_gaussian_scores(zero, zero)$equal_horizon$relative_mse
  ))
  expect_error(score_gaussian(1, 1, 0), "positive variance")
})
