test_that("Gaussian conditional ML agrees with independent least squares", {
  set.seed(431)
  lags <- matrix(rnorm(3000), 1000, 3)
  xreg <- matrix(rnorm(2000), 1000, 2)
  response <- 120 +
    lags %*% c(0.5, 0.15, -0.1) +
    xreg %*% c(0.4, -0.7) +
    rnorm(1000, sd = 0.3)
  response <- as.vector(response)
  fit <- fit_gaussian_ar(response, lags, xreg)
  reference <- stats::lm.fit(cbind(1, lags, xreg), response)
  expect_true(fit$eligible)
  expect_equal(
    unname(fit$coef),
    unname(reference$coefficients),
    tolerance = 1e-10
  )
  expect_equal(fit$sigma2, mean(reference$residuals^2), tolerance = 1e-10)
  expect_equal(
    unname(fit$coef),
    c(120, 0.5, 0.15, -0.1, 0.4, -0.7),
    tolerance = 0.03
  )
  expect_equal(
    fit$log_likelihood,
    sum(stats::dnorm(
      response,
      as.vector(cbind(1, lags, xreg) %*% fit$coef),
      sqrt(fit$sigma2),
      log = TRUE
    )),
    tolerance = 1e-9
  )
})

test_that("centered cumulative QR remains accurate with large offsets", {
  set.seed(112)
  lags <- matrix(1e8 + rnorm(600), 300, 2)
  response <- 2e8 + 0.4 * (lags[, 1] - 1e8) + rnorm(300)
  chunks <- split(seq_len(300), rep(1:10, each = 30))
  summaries <- lapply(chunks, function(i) {
    gaussian_ar_stats(response[i], lags[i, , drop = FALSE])
  })
  merged <- fit_gaussian_ar_stats(Reduce(add_gaussian_ar_stats, summaries))
  batch <- fit_gaussian_ar(response, lags)
  expect_equal(merged$coef[-1], batch$coef[-1], tolerance = 1e-7)
  expect_equal(merged$sigma2, batch$sigma2, tolerance = 1e-7)
  expect_equal(merged$n, 300)
  single <- gaussian_ar_stats(response[1], lags[1, , drop = FALSE])
  rest <- gaussian_ar_stats(response[-1], lags[-1, , drop = FALSE])
  expect_equal(
    fit_gaussian_ar_stats(add_gaussian_ar_stats(single, rest))$sigma2,
    batch$sigma2,
    tolerance = 1e-7
  )
})

test_that("rank and stability failures are explicit without clipping", {
  x <- matrix(seq_len(40), 40, 1)
  deficient <- fit_gaussian_ar(seq_len(40), cbind(x, x))
  expect_false(deficient$eligible)
  perfect <- fit_gaussian_ar(3 + 0.5 * x[, 1], x)
  expect_false(perfect$eligible)
  expect_match(deficient$failure_reason, "rank_deficient")
  y <- 2 + 1.2 * x[, 1] + sin(seq_len(40))
  excluded <- fit_gaussian_ar(y, x)
  allowed <- fit_gaussian_ar(y, x, stability_policy = "allow")
  expect_false(excluded$eligible)
  expect_true(allowed$eligible)
  expect_false(allowed$stable)
  expect_equal(excluded$coef, allowed$coef)
  expect_gt(allowed$spectral_radius, 1)
  expect_error(forecast_gaussian_ar(excluded, matrix(1, 1, 1)), "eligible")
  expect_false(fit_gaussian_ar(c(1, 2), matrix(c(1, 2), 2, 1))$eligible)
  expect_error(fit_gaussian_ar(y, matrix(1, 40, 13)), "12")
})

test_that("AR forecast matches closed form and independent path simulation", {
  set.seed(777)
  x <- matrix(rnorm(1000), 1000, 1)
  fit <- fit_gaussian_ar(3 + 0.6 * x[, 1] + rnorm(1000), x)
  history <- matrix(c(110, 150), 2, 1)
  h <- c(1L, 3L, 6L, 12L)
  forecast <- forecast_gaussian_ar(fit, history, h)
  phi <- unname(fit$coef[2])
  intercept <- unname(fit$coef[1])
  expected <- sapply(h, function(k) {
    phi^k * history[, 1] + intercept * (1 - phi^k) / (1 - phi)
  })
  expect_equal(unname(forecast$mean), expected)
  expected_variance <- fit$sigma2 * (1 - phi^(2 * h)) / (1 - phi^2)
  expect_equal(unname(forecast$variance[1, ]), expected_variance)
  paths <- rep(history[1, 1], 100000)
  for (step in seq_len(max(h))) {
    paths <- intercept +
      phi * paths +
      rnorm(length(paths), sd = sqrt(fit$sigma2))
  }
  expect_equal(mean(paths), unname(forecast$mean[1, 4]), tolerance = 0.02)
  expect_equal(
    stats::var(paths),
    unname(forecast$variance[1, 4]),
    tolerance = 0.03
  )
})

test_that("AR2 MA representation and ARX scenario timing are exact", {
  set.seed(12)
  lags <- matrix(rnorm(1000), 500, 2)
  xreg <- matrix(rnorm(500), 500, 1)
  fit <- fit_gaussian_ar(
    2 + lags %*% c(0.5, 0.2) + 0.3 * xreg[, 1] + rnorm(500),
    lags,
    xreg
  )
  fit$coef <- c(intercept = 2, ar1 = 0.5, ar2 = 0.2, x1 = 0.3)
  fit$sigma2 <- 4
  history <- matrix(c(10, 8), 1, 2)
  scenario <- array(c(7, 0, 0), c(1, 3, 1))
  result <- forecast_gaussian_ar(fit, history, 1:3, scenario)
  expect_equal(unname(result$mean[1, ]), c(10.7, 9.35, 8.815))
  expect_equal(unname(result$variance[1, ]), 4 * c(1, 1.25, 1.4525))
  expect_error(forecast_gaussian_ar(fit, history, 1:3), "scenario")
  expect_error(forecast_gaussian_ar(fit, history, c(0, 1)), "positive")
})
