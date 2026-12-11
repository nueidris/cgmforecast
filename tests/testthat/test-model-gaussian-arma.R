test_that("conditional innovations reset and use structural exogenous inputs", {
  fit <- structure(
    list(
      coef = c(intercept = 1, ar1 = .5, ma1 = .4, x1 = 2),
      order = 1L,
      ma_order = 1L,
      n_xreg = 1L
    ),
    class = "gaussian_arma_fit"
  )
  y <- c(5, 7, 6, 8)
  lags <- matrix(c(2, 5, 3, 6), ncol = 1)
  x <- matrix(c(1, 0, 1, 0), ncol = 1)
  got <- gaussian_arma_innovations(fit, y, lags, c(1, 1, 2, 2), x)
  expect_equal(got, c(1, 3.1, 1.5, 3.4))
  expect_equal(
    got[3:4],
    gaussian_arma_innovations(
      fit,
      y[3:4],
      lags[3:4, , drop = FALSE],
      c(1, 1),
      x[3:4, , drop = FALSE]
    )
  )
})

test_that("analytic recursive derivatives agree with central differences", {
  set.seed(82)
  n <- 100
  y <- rnorm(n)
  lags <- matrix(rnorm(n * 2), n, 2)
  x <- matrix(rnorm(n), n, 1)
  inputs <- arma_inputs(y, lags, rep(1:2, each = n / 2), x)
  pars <- c(.3, .2, -.1, .35, -.15, .7)
  calc <- arma_calculate(pars, y, inputs, 2, gradient = TRUE)
  for (j in seq_along(pars)) {
    up <- down <- pars
    up[j] <- up[j] + 1e-6
    down[j] <- down[j] - 1e-6
    numeric_derivative <- (arma_calculate(up, y, inputs, 2) -
      arma_calculate(down, y, inputs, 2)) /
      2e-6
    expect_equal(calc$derivative[, j], numeric_derivative, tolerance = 1e-7)
  }
})

test_that("zero MA order agrees with conditional ARX maximum likelihood", {
  set.seed(27)
  n <- 300
  lags <- matrix(rnorm(n * 2), n, 2)
  x <- matrix(rnorm(n), n, 1)
  y <- 1 + lags %*% c(.3, -.2) + .6 * x[, 1] + rnorm(n)
  y <- as.numeric(y)
  ar <- fit_gaussian_ar(y, lags, x, stability_policy = "allow")
  arma <- fit_gaussian_arma(
    y,
    lags,
    rep(1L, n),
    x,
    q = 0,
    stability_policy = "allow"
  )
  expect_true(arma$eligible)
  expect_equal(unname(arma$coef), unname(ar$coef), tolerance = 1e-7)
  expect_equal(arma$sigma2, ar$sigma2, tolerance = 1e-7)
  expect_equal(arma$log_likelihood, ar$log_likelihood, tolerance = 1e-7)
})

test_that("structural ARMAX estimation recovers synthetic coefficients", {
  set.seed(8)
  n <- 1500
  x <- matrix(rnorm(n), n, 1)
  y <- numeric(n)
  e <- rnorm(n)
  for (i in 2:n) {
    y[i] <- 2 + .4 * y[i - 1] + .3 * e[i - 1] + .7 * x[i, 1] + e[i]
  }
  fit <- fit_gaussian_arma(
    y[-1],
    matrix(y[-n], ncol = 1),
    rep(1L, n - 1),
    x[-1, , drop = FALSE],
    q = 1
  )
  expect_true(fit$eligible)
  expect_equal(unname(fit$coef), c(2, .4, .3, .7), tolerance = .12)
  expect_equal(fit$burn_in, 0L)
  expect_equal(fit$initialization, "zero")
  expect_equal(fit$n, n - 1)
})

test_that("invalid models and rank deficiency are explicit", {
  y <- seq_len(50)
  expect_error(
    fit_gaussian_arma(y, matrix(numeric(), 50, 0), rep(1, 50), q = 0),
    "positive"
  )
  fit <- fit_gaussian_arma(y, cbind(y, y), rep(1, 50), q = 1)
  expect_false(fit$eligible)
  expect_match(fit$failure_reason, "rank_deficient")
})
