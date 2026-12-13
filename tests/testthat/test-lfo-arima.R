testthat::test_that("IMA(1,1) forecast_gaussian_arima matches exact Box-Jenkins mean and variance", {
  fit_ima <- structure(
    list(
      coef = c(intercept = 0.25, ma1 = -0.35),
      sigma2 = 16.0,
      eligible = TRUE,
      order = 0L,
      ma_order = 1L,
      n_xreg = 0L
    ),
    class = "gaussian_arma_fit"
  )
  z_hist <- matrix(145.0, nrow = 2L, ncol = 1L)
  innov <- matrix(c(3.0, -2.5), nrow = 2L, ncol = 1L)
  hs <- 1:12

  fc <- forecast_gaussian_arima(fit_ima, z_hist, innov, horizons = hs)
  theta <- fit_ima$coef[["ma1"]]
  c0 <- fit_ima$coef[["intercept"]]
  exp_var <- fit_ima$sigma2 * (1 + (hs - 1) * (1 + theta)^2)
  exp_mean <- rbind(
    145.0 + hs * c0 + theta * 3.0,
    145.0 + hs * c0 + theta * (-2.5)
  )

  testthat::expect_lt(max(abs(fc$variance[1L, ] - exp_var)), 1e-12)
  testthat::expect_lt(max(abs(fc$mean - exp_mean)), 1e-12)
})

testthat::test_that("ARI(1,1) forecast_gaussian_arima matches restricted AR(2) level model exactly", {
  c0 <- 0.4
  phi1 <- 0.35
  sigma2 <- 20.0
  fit_ari <- structure(
    list(
      coef = c(intercept = c0, ar1 = phi1),
      sigma2 = sigma2,
      eligible = TRUE,
      order = 1L,
      ma_order = 0L,
      n_xreg = 0L
    ),
    class = "gaussian_arma_fit"
  )
  fit_ar2 <- structure(
    list(
      coef = c(intercept = c0, ar1 = 1 + phi1, ar2 = -phi1),
      sigma2 = sigma2,
      eligible = TRUE,
      order = 2L,
      n_xreg = 0L
    ),
    class = "gaussian_ar_fit"
  )

  z_hist <- matrix(c(160, 152, 130, 140), nrow = 2L, ncol = 2L, byrow = TRUE)
  innov <- matrix(numeric(), nrow = 2L, ncol = 0L)
  hs <- 1:12

  fc_ari <- forecast_gaussian_arima(fit_ari, z_hist, innov, horizons = hs)
  fc_ar2 <- forecast_gaussian_ar(fit_ar2, z_hist, horizons = hs)

  testthat::expect_lt(max(abs(fc_ari$mean - fc_ar2$mean)), 1e-11)
  testthat::expect_lt(max(abs(fc_ari$variance - fc_ar2$variance)), 1e-11)
})

testthat::test_that("ARIMAX(2,1,2) forecast_gaussian_arima matches Monte Carlo simulation", {
  set.seed(20261212L)
  c0 <- 0.1
  phi <- c(0.4, -0.15)
  theta <- c(0.3, -0.1)
  beta <- c(-1.5, 0.8)
  sigma <- 3.5
  fit <- structure(
    list(
      coef = c(intercept = c0, ar1 = phi[1], ar2 = phi[2], ma1 = theta[1], ma2 = theta[2], x1 = beta[1], x2 = beta[2]),
      sigma2 = sigma^2,
      eligible = TRUE,
      order = 2L,
      ma_order = 2L,
      n_xreg = 2L
    ),
    class = "gaussian_arma_fit"
  )

  z_hist <- matrix(c(150, 146, 140), nrow = 1L, ncol = 3L)
  innov <- matrix(c(2.0, -1.0), nrow = 1L, ncol = 2L)
  hs <- 1:12
  scen <- array(stats::rnorm(24, mean = 0.5, sd = 0.2), dim = c(1L, 12L, 2L))

  fc <- forecast_gaussian_arima(fit, z_hist, innov, horizons = hs, future_xreg = scen)

  # Simulate 50,000 trajectories
  nsim <- 50000L
  w1 <- z_hist[1L, 1L] - z_hist[1L, 2L]
  w2 <- z_hist[1L, 2L] - z_hist[1L, 3L]
  z_cur <- rep(z_hist[1L, 1L], nsim)
  w_prev1 <- rep(w1, nsim)
  w_prev2 <- rep(w2, nsim)
  e_prev1 <- rep(innov[1L, 1L], nsim)
  e_prev2 <- rep(innov[1L, 2L], nsim)

  sim_mean <- numeric(12L)
  sim_var <- numeric(12L)
  for (h in hs) {
    eps <- stats::rnorm(nsim, 0, sigma)
    w_h <- c0 + phi[1] * w_prev1 + phi[2] * w_prev2 +
      theta[1] * e_prev1 + theta[2] * e_prev2 +
      sum(scen[1L, h, ] * beta) + eps
    z_cur <- z_cur + w_h
    sim_mean[h] <- mean(z_cur)
    sim_var[h] <- stats::var(z_cur)
    w_prev2 <- w_prev1
    w_prev1 <- w_h
    e_prev2 <- e_prev1
    e_prev1 <- eps
  }

  testthat::expect_lt(max(abs(as.vector(fc$mean) - sim_mean)), 0.25)
  testthat::expect_lt(max(abs(as.vector(fc$variance) - sim_var) / sim_var), 0.02)
})
