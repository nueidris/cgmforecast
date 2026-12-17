test_that("TV-AR filter restarts its stationary state at segment gaps", {
  draws <- list(
    intercept = c(0, 0),
    phi = matrix(c(0.5, 0.5), 2, 1),
    sigma = c(1, 1),
    s = c(0.2, 0.2),
    half_life = c(20, 20)
  )
  filtered <- tvar_filter_draws(
    c(1, 2, 1),
    matrix(c(0, 1, 0), 3, 1),
    c(1, 1, 2),
    1:3,
    draws,
    1:3
  )
  expect_equal(filtered$mean[1, , ], filtered$mean[3, , ])
  expect_equal(filtered$covariance[1, , , ], filtered$covariance[3, , , ])
  expect_equal(filtered$loglik[1], filtered$loglik[2])
  expect_error(tvar_filter_draws(
    c(1, 2, 1),
    matrix(c(0, 1, 0), 3, 1),
    c(1, 1, 2),
    c(1L, 3L, 2L),
    draws
  ))
})

test_that("TV-AR one-step Gaussian mixture integrates observation noise", {
  draws <- list(
    intercept = c(0, 0),
    phi = matrix(c(0.5, 0.5), 2, 1),
    sigma = c(1, 1),
    s = c(1e-12, 1e-12),
    half_life = c(20, 20)
  )
  pred <- tvar_forecast_score(
    draws,
    c(0.5, 0.5),
    matrix(2, 1, 1),
    array(0, c(1, 2, 1)),
    array(0, c(1, 2, 1, 1)),
    matrix(1, 1, 1),
    horizons = 1L,
    paths = 4L
  )
  expect_equal(unname(pred$mean[1, 1]), 1, tolerance = 1e-9)
  expect_equal(pred$scores$nlpd, -dnorm(1, 1, 1, log = TRUE), tolerance = 1e-9)
})
