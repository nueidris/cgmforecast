test_that("ARMA forecasts propagate known innovations and impulse variance", {
  fit <- structure(
    list(
      coef = c(2, 0.5, 0.4),
      order = 1L,
      ma_order = 1L,
      n_xreg = 0L,
      sigma2 = 4,
      eligible = TRUE
    ),
    class = "gaussian_arma_fit"
  )
  fc <- forecast_gaussian_arma(
    fit,
    matrix(c(10, 20)),
    matrix(c(1, -1)),
    c(3L, 1L, 2L)
  )
  expect_equal(unname(fc$mean), matrix(c(4.85, 5.9, 7.4, 11.6, 5.7, 7.8), 2))
  expect_equal(unname(fc$variance[1, ]), 4 * c(2.0125, 1, 1.81))
  expect_equal(fc$sd^2, fc$variance)
})

test_that("ARMA forecasts match independent simulated paths", {
  fit <- structure(
    list(
      coef = c(1, 0.6, -0.3, 0.8),
      order = 1L,
      ma_order = 1L,
      n_xreg = 1L,
      sigma2 = 2,
      eligible = TRUE
    ),
    class = "gaussian_arma_fit"
  )
  scenario <- array(c(2, 1, 0), c(1, 3, 1))
  fc <- forecast_gaussian_arma(fit, matrix(5), matrix(-0.5), 1:3, scenario)
  set.seed(52)
  n <- 100000L
  y <- rep(5, n)
  e <- rep(-0.5, n)
  for (h in 1:3) {
    next_e <- rnorm(n, sd = sqrt(2))
    y <- 1 + 0.6 * y - 0.3 * e + 0.8 * scenario[1, h, 1] + next_e
    e <- next_e
    expect_equal(mean(y), unname(fc$mean[1, h]), tolerance = 0.02)
    expect_equal(var(y), unname(fc$variance[1, h]), tolerance = 0.04)
  }
  expect_error(
    forecast_gaussian_arma(fit, matrix(5), matrix(0), 1:3),
    "scenario"
  )
})

test_that("zero AR and MA orders and AR special case are supported", {
  fit <- structure(
    list(
      coef = c(3, 0.5),
      order = 0L,
      ma_order = 1L,
      n_xreg = 0L,
      sigma2 = 2,
      eligible = TRUE
    ),
    class = "gaussian_arma_fit"
  )
  fc <- forecast_gaussian_arma(fit, matrix(numeric(), 1, 0), matrix(2), 1:3)
  expect_equal(unname(fc$mean[1, ]), c(4, 3, 3))
  expect_equal(unname(fc$variance[1, ]), c(2, 2.5, 2.5))
  ar <- structure(
    list(
      coef = c(2, 0.5),
      order = 1L,
      n_xreg = 0L,
      sigma2 = 2,
      eligible = TRUE
    ),
    class = "gaussian_ar_fit"
  )
  arma <- structure(
    c(unclass(ar), list(ma_order = 0L)),
    class = "gaussian_arma_fit"
  )
  history <- matrix(c(3, 4), 2)
  expect_equal(
    forecast_gaussian_arma(arma, history, matrix(numeric(), 2, 0), c(3L, 1L)),
    forecast_gaussian_ar(ar, history, c(3L, 1L))
  )
})
