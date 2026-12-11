test_that("conditional Gamma likelihood fits the Gamma GLM at q=0", {
  x <- seq(85, 170, length.out = 500L)
  lags <- matrix(x, ncol = 1L)
  y <- withr::with_seed(
    329,
    stats::rgamma(length(x), 40, scale = exp(1.5 + 0.7 * log(x)) / 40)
  )
  segment <- rep(1:2, each = 250L)
  fit <- fit_gamma_garma(
    y,
    lags,
    segment,
    q = 0L,
    control = list(factr = 10, pgtol = 1e-7, maxit = 300L)
  )
  expect_true(fit$eligible)
  glm <- stats::glm(y ~ log(x), family = stats::Gamma(link = "log"))
  expect_equal(unname(fit$coef), unname(stats::coef(glm)), tolerance = 2e-5)
  filtered <- gamma_garma_filter(fit, y, lags, segment)
  expect_equal(
    fit$log_likelihood,
    sum(stats::dgamma(
      y,
      fit$shape,
      scale = filtered$mean / fit$shape,
      log = TRUE
    )),
    tolerance = 1e-8
  )

  inputs <- gamma_garma_inputs(y, lags, segment)
  par <- c(1.5, 0.7, 0.2, log(40))
  objective <- function(x) gamma_garma_objective(x, y, inputs, 1L)
  epsilon <- 1e-5 * diag(length(par))
  numeric <- apply(epsilon, 2, function(v) {
    (objective(par + v) - objective(par - v)) / (2e-5)
  })
  expect_equal(
    gamma_garma_objective(par, y, inputs, 1L, gradient = TRUE),
    numeric,
    tolerance = 1e-6
  )
  ma_fit <- fit
  ma_fit$ma_order <- 1L
  ma_fit$coef <- par[1:3]
  innovations <- gamma_garma_filter(ma_fit, y, lags, segment)$innovations
  expect_equal(
    innovations[c(1, 251)],
    log(y[c(1, 251)]) - 1.5 - 0.7 * log(x[c(1, 251)])
  )
})

test_that("Gamma forecasts have exact means and reproducible mixture scores", {
  fit <- structure(
    list(
      coef = c(1.5, .6, .2),
      shape = 8,
      order = 1L,
      ma_order = 1L,
      n_xreg = 0L,
      eligible = TRUE
    ),
    class = "gamma_garma_fit"
  )
  history <- matrix(c(125, 160), ncol = 1L)
  state <- matrix(c(.05, -.03), ncol = 1L)
  actual <- matrix(c(112, 142, 120, 150), nrow = 2L)
  predict <- function(draws) {
    forecast_gamma_garma(
      fit,
      history,
      state,
      horizons = 1:2,
      observed = actual,
      nsim = draws,
      seed = 56L
    )
  }
  prior <- withr::with_seed(45L, {
    before <- .Random.seed
    low <- predict(128L)
    expect_identical(.Random.seed, before)
    low
  })
  high <- predict(1024L)
  mu <- exp(1.5 + .6 * log(history[, 1]) + .2 * state[, 1])
  correction <- exp(lgamma(8.8) - lgamma(8) - .8 * log(8))
  expect_equal(unname(prior$mean[, 1]), mu)
  expect_equal(unname(prior$mean[, 2]), exp(1.5) * mu^.6 * correction)
  expect_equal(
    prior$scores$nlpd[c(1, 3)],
    -stats::dgamma(
      actual[, 1],
      8,
      scale = mu / 8,
      log = TRUE
    )
  )
  expect_equal(
    prior$scores$pit[c(1, 3)],
    stats::pgamma(actual[, 1], 8, scale = mu / 8)
  )
  expect_identical(high$mean, prior$mean)
  expect_identical(predict(128L), prior)
  expect_identical(prior$scores$origin_index, c(1L, 1L, 2L, 2L))
})

test_that("missing Gamma moments leave probabilistic scores available", {
  fit <- structure(
    list(
      coef = c(2, -.8),
      shape = .35,
      order = 1L,
      ma_order = 0L,
      n_xreg = 0L,
      eligible = TRUE
    ),
    class = "gamma_garma_fit"
  )
  x <- forecast_gamma_garma(
    fit,
    matrix(130),
    matrix(numeric(), 1L, 0L),
    horizons = 2L,
    observed = matrix(130),
    nsim = 128L,
    seed = 5L
  )
  expect_true(is.infinite(x$mean[1]))
  expect_true(is.finite(x$scores$nlpd))
  scores <- x$scores
  scores[c("me", "mae", "mse", "gmse")] <- NA_real_
  aggregated <- aggregate_lfo_metrics(
    scores,
    1L,
    2L,
    allow_missing_point = TRUE
  )
  expect_true(is.na(aggregated$micro$gmse))
  expect_equal(aggregated$micro$nlpd, scores$nlpd)
})

test_that("Gamma LFO scores the common origin-horizon grid", {
  raw <- simulate_cgm(2L, 160L, 16L)
  withr::with_seed(23L, {
    raw$glucose_mg_dl <- 135 +
      as.numeric(stats::arima.sim(
        list(ar = .75, ma = .3),
        nrow(raw),
        sd = 5
      ))
    raw$rapid_insulin_units <- stats::rpois(nrow(raw), .25)
  })
  data <- split_cgm_internal(standardize_cgm(raw), .5)
  settings <- list(ar_orders = 0:1, ma_orders = 0:1, draws = 32L, seed = 5L)
  replication <- list(
    orders = 1:4,
    insulin_history_steps = 6L,
    stride_steps = 1L
  )
  result <- evaluate_gamma_garma_lfo(data, settings, replication)
  origins <- build_forecast_origins(data, 6L, partitions = "validation")
  expect_identical(
    replacebg_origin_keys(result$origins),
    replacebg_origin_keys(origins$origins)
  )
  expect_length(unique(result$diagnostics$model), 6L)
  expect_true(all(
    result$horizon_scores$n[
      result$horizon_scores$aggregation == "micro"
    ] ==
      nrow(origins$origins)
  ))
  expect_true(any(
    result$diagnostics$eligible & result$diagnostics$ma_order > 0L
  ))
  gamma_ar <- evaluate_gamma_garma_lfo(
    data,
    settings,
    replication,
    models = "Gamma-GARMA(1,0)"
  )
  expect_equal(
    gamma_ar$selection$nlpd,
    result$selection$nlpd[
      result$selection$model %in% gamma_ar$selection$model
    ]
  )
})
