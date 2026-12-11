test_that("monotone transformations preserve dimensions and extreme tails", {
  y <- matrix(
    c(1e-250, 1e-20, 35, 90, 500, 1e200),
    nrow = 2L,
    dimnames = list(c("a", "b"), c("1", "2", "3"))
  )
  for (transformation in c("log", "softplus")) {
    scale <- if (transformation == "softplus") 37 else NULL
    z <- transform_glucose(y, transformation, scale)
    reconstructed <- inverse_transform_glucose(z, transformation, scale)
    expect_identical(dimnames(z), dimnames(y))
    expect_identical(dimnames(reconstructed), dimnames(y))
    expect_true(all(reconstructed > 0))
    expect_equal(reconstructed / y, y * 0 + 1, tolerance = 1e-12)
  }

  # Both values are representable even when an intermediate ratio is not.
  expect_equal(
    glucose_log_jacobian(1e-250, "softplus", 1e100),
    log(1e100) - log(1e-250)
  )
  recovered <- inverse_transform_glucose(-9e202, "softplus", 1e200)
  expect_true(recovered > 0)
  expect_equal(log(recovered), log(1e200) - 900)
  expect_equal(inverse_transform_glucose(1e250, "softplus", 1e-100), 1e250)
  expect_error(transform_glucose(0, "log"), "positive observed")
  expect_error(transform_glucose(100, "softplus", 0), "positive finite scale")
})

test_that("both original-scale Jacobians equal the log inverse-map slope", {
  y <- c(40, 93, 217)
  step <- 1e-4
  for (transformation in c("log", "softplus")) {
    scale <- if (transformation == "softplus") 50 else NULL
    slope <- (transform_glucose(y + step, transformation, scale) -
      transform_glucose(y - step, transformation, scale)) /
      (2 * step)
    expect_equal(
      glucose_log_jacobian(y, transformation, scale),
      log(slope),
      tolerance = 1e-8
    )
  }
})

test_that("log scores use lognormal probabilities, intervals and means", {
  actual <- c(65, 110, 194)
  m <- log(c(70, 112, 176))
  v <- c(0.03, 0.01, 0.15)
  sd <- sqrt(v)
  scores <- score_transformed_gaussian(actual, m, v, "log")
  point <- exp(m + v / 2)
  expect_equal(scores$me, point - actual)
  expect_equal(scores$gmse, glucose_squared_error(actual, point - actual))
  expect_equal(scores$nlpd, -dlnorm(actual, m, sd, log = TRUE))
  expect_equal(scores$pit, plnorm(actual, m, sd))
  expect_equal(scores$p_low, plnorm(70, m, sd))
  expect_equal(scores$p_high, plnorm(180, m, sd, lower.tail = FALSE))
  expect_equal(scores$lower_80, qlnorm(0.1, m, sd))
  expect_equal(scores$upper_95, qlnorm(0.975, m, sd))
  expect_equal(
    score_transformed_gaussian(actual, m, v, "identity"),
    score_gaussian(actual, m, v)
  )
})

test_that("softplus scores use the pushed-forward latent distribution", {
  actual <- c(60, 80, 210)
  m <- c(-5, 30, 135)
  sd <- c(10, 30, 60)
  scale <- 35
  push <- function(z) scale * log1p(exp(z / scale))
  pull <- function(y) scale * log(expm1(y / scale))
  analytic <- mapply(
    function(mu, s) {
      integrate(
        function(z) push(z) * dnorm(z, mu, s),
        lower = mu - 10 * s,
        upper = mu + 10 * s,
        rel.tol = 1e-11
      )$value
    },
    m,
    sd
  )
  scores <- score_transformed_gaussian(actual, m, sd^2, "softplus", scale)
  expect_equal(scores$me, analytic - actual, tolerance = 1e-8)
  expect_equal(
    scores$nlpd,
    -dnorm(pull(actual), m, sd, log = TRUE) +
      log(1 - exp(-actual / scale))
  )
  expect_equal(scores$pit, pnorm(pull(actual), m, sd))
  expect_equal(scores$p_low, pnorm(pull(70), m, sd))
  expect_equal(scores$p_high, pnorm(pull(180), m, sd, lower.tail = FALSE))
  expect_equal(scores$lower_80, push(qnorm(0.1, m, sd)))
  expect_equal(scores$upper_95, push(qnorm(0.975, m, sd)))
  expect_equal(
    transformed_gaussian_mean(m, rep(0, length(m)), "softplus", scale),
    push(m)
  )

  crossing <- c(10, 3, 0, -3)
  positive_normal_mean <- 10 *
    (dnorm(crossing) - crossing * pnorm(crossing, lower.tail = FALSE))
  tiny_scale_mean <- transformed_gaussian_mean(
    -10 * crossing,
    rep(100, 4),
    "softplus",
    1e-8
  )
  expect_equal(tiny_scale_mean / positive_normal_mean, rep(1, 4))
})

test_that("softplus profiling uses the conditional likelihood and reports shape", {
  set.seed(201)
  simulated <- 20 + as.numeric(arima.sim(list(ar = 0.6), n = 1500, sd = 32))
  y <- inverse_transform_glucose(simulated, "softplus", 30)
  response <- y[-1L]
  lags <- matrix(head(y, -1L))
  profile <- profile_softplus_ar(response, lags)
  expect_true(profile$eligible)
  expect_true(profile$converged)
  expect_false(profile$flat)
  expect_false(profile$boundary)
  expect_identical(profile$n, length(response))
  expect_equal(profile$bounds, median(response) * c(0.01, 10))
  expect_lt(abs(profile$scale - 30), 4)
  expect_gte(profile$log_likelihood, max(profile$grid$log_likelihood))
  a <- profile$scale
  fit <- profile$fit
  pull <- function(y) y + a * log(-expm1(-y / a))
  conditional_mean <- fit$coef[1L] + fit$coef[2L] * pull(lags[, 1L])
  original_log_density <- dnorm(
    pull(response),
    conditional_mean,
    sqrt(fit$sigma2),
    log = TRUE
  ) -
    log(1 - exp(-response / a))
  expect_equal(fit$log_likelihood, sum(original_log_density))
  for (i in c(1L, nrow(profile$grid))) {
    a <- profile$grid$scale[i]
    explicit <- lm(pull(response) ~ pull(lags[, 1L]))
    rss <- sum(residuals(explicit)^2)
    expected <- sum(
      dnorm(residuals(explicit), 0, sqrt(rss / length(response)), log = TRUE)
    ) -
      sum(log(-expm1(-response / a)))
    expect_equal(profile$grid$log_likelihood[i], expected)
  }

  boundary <- profile_softplus_ar(response, lags, bounds = c(300, 1500))
  expect_true(boundary$boundary)
  expect_identical(boundary$boundary_side, "lower")
  expect_equal(boundary$scale, 300)
  flat <- profile_softplus_ar(response, lags, bounds = c(0.001, 0.005))
  expect_true(flat$flat)
  expect_lte(flat$likelihood_range, 0.01)
  invalid <- profile_softplus_ar(response, matrix(100, length(response), 1L))
  expect_false(invalid$eligible)
  expect_false(invalid$converged)
  expect_true(all(invalid$grid$failure_reason == "rank_deficient"))
  expect_null(invalid$fit)
})

test_that("transformed ARX forecasts agree with simulated conditional paths", {
  set.seed(42)
  n <- 400L
  x <- rnorm(n)
  z <- numeric(n)
  for (t in 2:n) {
    z[t] <- 2 + 0.6 * z[t - 1L] + 0.5 * x[t - 1L] + rnorm(1L, sd = 0.4)
  }
  future_xreg <- array(c(0.5, -0.5, 0.25), dim = c(1L, 3L, 1L))
  for (transformation in c("log", "softplus")) {
    scale <- if (transformation == "softplus") 4 else NULL
    y <- inverse_transform_glucose(z, transformation, scale)
    y_lags <- matrix(head(y, -1L))
    x_lags <- matrix(head(x, -1L))
    fit <- fit_transformed_gaussian_ar(
      y[-1L],
      y_lags,
      x_lags,
      transformation,
      scale
    )
    expect_true(fit$eligible)
    reference <- fit_gaussian_ar(z[-1L], matrix(head(z, -1L)), x_lags)
    expect_equal(fit$coef, reference$coef)
    expect_equal(fit$sigma2, reference$sigma2)

    history <- transform_glucose(matrix(tail(y, 1L)), transformation, scale)
    fc <- forecast_gaussian_ar(fit, history, c(1L, 3L), future_xreg)
    means <- transformed_gaussian_mean(
      fc$mean,
      fc$variance,
      transformation,
      scale
    )
    expect_identical(dimnames(means), dimnames(fc$mean))
    sim <- rep(as.numeric(history), 40000L)
    for (h in seq_len(3L)) {
      sim <- fit$coef[1L] +
        fit$coef[2L] * sim +
        fit$coef[3L] * future_xreg[1L, h, 1L] +
        rnorm(length(sim), sd = sqrt(fit$sigma2))
      if (h %in% c(1L, 3L)) {
        original <- inverse_transform_glucose(sim, transformation, scale)
        standard_error <- stats::sd(original) / sqrt(length(original))
        expect_lt(
          abs(mean(original) - means[1L, as.character(h)]),
          4 * standard_error
        )
      }
    }
  }
})
