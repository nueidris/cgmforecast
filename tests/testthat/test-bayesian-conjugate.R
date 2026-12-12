make_synthetic_bayesian_series <- function(n_obs = 500L, seed = 811L) {
  withr::with_seed(seed, {
    y <- numeric(n_obs)
    y[1:4] <- c(140, 141, 140, 142)
    x <- matrix(rnorm(n_obs * 2L), nrow = n_obs, ncol = 2L)
    for (t in 5:n_obs) {
      v <- (y[t - 1L] - y[t - 4L]) / 15
      if (v < -2) {
        y[t] <- 24 + 0.84 * y[t - 1L] - 2.5 * x[t, 1L] + rnorm(1L, sd = 18)
      } else if (v > 2) {
        y[t] <- 18 + 0.88 * y[t - 1L] + 2.0 * x[t, 2L] + rnorm(1L, sd = 18)
      } else {
        y[t] <- 20 + 0.86 * y[t - 1L] + 1.0 * x[t, 1L] + rnorm(1L, sd = 14)
      }
      y[t] <- max(y[t], 45)
    }
    lags <- sapply(1:12, function(k) y[(13L - k):(n_obs - k)])
    list(
      response = y[13:n_obs],
      lags = lags,
      xreg = x[13:n_obs, , drop = FALSE]
    )
  })
}

exact_nig_normal_equations <- function(y, X, prior, log_jac = 0) {
  C0_inv <- crossprod(prior$R0)
  C0_inv_m0 <- as.vector(C0_inv %*% prior$m0)
  Cn_inv <- C0_inv + crossprod(X)
  Cn <- solve(Cn_inv)
  mn <- as.vector(Cn %*% (C0_inv_m0 + crossprod(X, y)))
  an <- prior$a0 + length(y) / 2
  bn <- prior$b0 +
    0.5 *
      (sum(y^2) +
        sum(prior$m0 * C0_inv_m0) -
        sum(mn * as.vector(Cn_inv %*% mn)))
  latent_ml <- -0.5 *
    length(y) *
    log(2 * pi) +
    0.5 *
      (determinant(C0_inv, logarithm = TRUE)$modulus -
        determinant(Cn_inv, logarithm = TRUE)$modulus) +
    prior$a0 * log(prior$b0) -
    an * log(bn) +
    lgamma(an) -
    lgamma(prior$a0)
  list(
    m = mn,
    Cn = Cn,
    Cn_inv = Cn_inv,
    a = an,
    b = bn,
    log_ml = as.numeric(latent_ml) + log_jac
  )
}

test_that("QR-stacked NIG matches normal equations and exact sequential updating", {
  sim <- make_synthetic_bayesian_series(450L, seed = 111L)
  y <- sim$response
  lags <- sim$lags[, 1:4, drop = FALSE]
  xreg <- sim$xreg

  for (tr in c("identity", "softplus")) {
    sc <- if (tr == "softplus") 42 else NULL
    prior <- nig_prior(
      4L,
      ncol(xreg),
      intercept_var = 80,
      ar_var = 8,
      xreg_var = 5,
      a0 = 2.5,
      b0 = 30
    )
    batch <- fit_nig_ar(
      y,
      lags,
      xreg,
      prior = prior,
      transformation = tr,
      scale = sc
    )
    expect_s3_class(batch, "nig_posterior")
    expect_true(batch$eligible)
    expect_true(all(diag(batch$R) > 0))

    y_z <- transform_glucose(y, tr, sc)
    X_z <- cbind(1, transform_glucose(lags, tr, sc), xreg)
    jac <- sum(glucose_log_jacobian(y, tr, sc))
    ref <- exact_nig_normal_equations(y_z, X_z, prior, jac)

    expect_equal(unname(batch$m), ref$m, tolerance = 1e-11)
    expect_equal(
      unname(crossprod(batch$R)),
      unname(ref$Cn_inv),
      tolerance = 1e-10
    )
    expect_equal(batch$a, ref$a, tolerance = 1e-12)
    expect_equal(batch$b, ref$b, tolerance = 1e-10)
    expect_equal(batch$log_marginal_likelihood, ref$log_ml, tolerance = 1e-10)

    # Exact sequential updating over uneven batches including a single-row batch
    p1 <- fit_nig_ar(
      y[1:120],
      lags[1:120, , drop = FALSE],
      xreg[1:120, , drop = FALSE],
      prior = prior,
      transformation = tr,
      scale = sc
    )
    p2 <- update_nig_posterior(
      p1,
      y[121:300],
      lags[121:300, , drop = FALSE],
      xreg[121:300, , drop = FALSE]
    )
    p3 <- update_nig_posterior(
      p2,
      y[301],
      lags[301, , drop = FALSE],
      xreg[301, , drop = FALSE]
    )
    seq_post <- update_nig_posterior(
      p3,
      y[302:length(y)],
      lags[302:length(y), , drop = FALSE],
      xreg[302:length(y), , drop = FALSE]
    )
    expect_equal(seq_post$m, batch$m, tolerance = 1e-11)
    expect_equal(seq_post$R, batch$R, tolerance = 1e-11)
    expect_equal(seq_post$a, batch$a, tolerance = 1e-12)
    expect_equal(seq_post$b, batch$b, tolerance = 1e-10)
    expect_equal(
      seq_post$log_marginal_likelihood,
      batch$log_marginal_likelihood,
      tolerance = 1e-10
    )
    expect_identical(seq_post$n, batch$n)

    # Subset sufficient statistics update agrees identically
    full_stats <- gaussian_ar_stats(
      y_z,
      transform_glucose(sim$lags[, 1:8, drop = FALSE], tr, sc),
      xreg
    )
    sub_post <- nig_posterior_from_stats(
      subset_gaussian_ar_stats(full_stats, 4L),
      prior,
      transformation = tr,
      scale = sc,
      log_jacobian = jac
    )
    expect_equal(sub_post$m, batch$m, tolerance = 1e-11)
    expect_equal(sub_post$b, batch$b, tolerance = 1e-10)
  }

  # Bayesian log-Gaussian exclusion
  expect_error(
    fit_nig_ar(y, lags, transformation = "log"),
    "Log-Gaussian Bayesian inference is excluded"
  )
  expect_error(
    fit_nig_velocity_setar(y, sim$lags, c(2L, 2L, 2L), transformation = "log"),
    "Log-Gaussian Bayesian inference is excluded"
  )
  expect_error(
    predict_nig_onestep(nig_prior(4L), lags, transformation = "log"),
    "Log-Gaussian Bayesian inference is excluded"
  )
})

test_that("draw_nig_posterior preserves RNG, nests draws, and recovers analytical moments", {
  sim <- make_synthetic_bayesian_series(260L, seed = 212L)
  post <- fit_nig_ar(sim$response, sim$lags[, 1:3], sim$xreg)

  draws1 <- withr::with_seed(99L, {
    s0 <- .Random.seed
    d <- draw_nig_posterior(post, 128L, seed = 55L)
    expect_identical(.Random.seed, s0)
    d
  })
  draws2 <- draw_nig_posterior(post, 512L, seed = 55L)
  expect_identical(draws1$beta, draws2$beta[1:128, ])
  expect_identical(draws1$sigma2, draws2$sigma2[1:128])

  large <- draw_nig_posterior(post, 4000L, seed = 88L)
  expect_equal(mean(large$sigma2), post$posterior_mean_sigma2, tolerance = 0.05)
  expect_equal(colMeans(large$beta), post$m, tolerance = 0.05)
  Cn <- chol2inv(post$R)
  expect_equal(
    unname(stats::cov(large$beta)),
    unname(post$posterior_mean_sigma2 * Cn),
    tolerance = 0.12
  )
})

test_that("forecast_bayesian_ar matches analytical 1-step Student-t and static-draw simulation", {
  sim <- make_synthetic_bayesian_series(320L, seed = 313L)
  hist <- rbind(c(140, 138, 136), c(95, 102, 110))
  obs1 <- matrix(c(141, 93), ncol = 1L)
  fx1 <- withr::with_seed(314L, array(rnorm(2L * 1L * 2L), c(2L, 1L, 2L)))

  for (tr in c("identity", "softplus")) {
    sc <- if (tr == "softplus") 40 else NULL
    post <- fit_nig_ar(
      sim$response,
      sim$lags[, 1:3],
      sim$xreg,
      transformation = tr,
      scale = sc
    )
    exact1 <- predict_nig_onestep(
      post,
      hist,
      future_xreg = fx1,
      observed = obs1
    )
    mc1 <- forecast_bayesian_ar(
      post,
      hist,
      horizons = 1L,
      future_xreg = fx1,
      observed = obs1,
      nsim = 4096L,
      seed = 19L
    )
    expect_false(mc1$divergent)
    expect_lt(max(abs(mc1$scores$nlpd - exact1$scores$nlpd)), 0.015)
    expect_lt(max(abs(mc1$scores$pit - exact1$scores$pit)), 0.01)
    expect_lt(max(abs(as.numeric(mc1$mean) - exact1$mean)), 0.15)
    expect_lt(max(abs(mc1$scores$lower_80 - exact1$scores$lower_80)), 0.25)
    expect_lt(max(abs(mc1$scores$upper_95 - exact1$scores$upper_95)), 0.4)
  }

  # Multi-step static draw check against brute-force simulated trajectories
  post_id <- fit_nig_ar(
    sim$response,
    sim$lags[, 1:2],
    NULL,
    transformation = "identity"
  )
  hist2 <- matrix(c(150, 145), nrow = 1L)
  obs2 <- matrix(c(147, 143), nrow = 1L)
  fc <- forecast_bayesian_ar(
    post_id,
    hist2,
    horizons = c(3L, 6L),
    observed = obs2,
    nsim = 2048L,
    seed = 41L
  )
  # Brute-force simulation holding each draw fixed across steps 1..6
  dr <- draw_nig_posterior(post_id, 4096L, seed = 41L)
  hz <- hist2[1L, ]
  sim_res <- withr::with_seed(999L, {
    y_mat <- matrix(0, 4096L, 8L)
    y_mat[, 1L] <- hz[2L]
    y_mat[, 2L] <- hz[1L]
    for (h in 1:6) {
      cur <- 2L + h - 1L
      mu <- dr$beta[, 1L] +
        dr$beta[, 2L] * y_mat[, cur] +
        dr$beta[, 3L] * y_mat[, cur - 1L]
      y_mat[, cur + 1L] <- mu + dr$sigma * rnorm(4096L)
    }
    cbind(mean(y_mat[, 5L]), mean(y_mat[, 8L]))
  })
  expect_lt(abs(fc$mean[1L, 1L] - sim_res[1L]), 0.6)
  expect_lt(abs(fc$mean[1L, 2L] - sim_res[2L]), 1.0)
})

test_that("Bayesian forecasts enforce multi-step finite-moment thresholds cleanly", {
  sim <- make_synthetic_bayesian_series(60L, seed = 414L)
  # a0 = 1.5, n = 3 -> a_n = 3 -> df = 6: finite at h = 3, infinite at h = 6, 9, 12
  prior_low <- nig_prior(2L, 0L, a0 = 1.5, b0 = 25)
  for (tr in c("identity", "softplus")) {
    sc <- if (tr == "softplus") 45 else NULL
    post_low <- fit_nig_ar(
      sim$response[1:3],
      sim$lags[1:3, 1:2, drop = FALSE],
      prior = prior_low,
      transformation = tr,
      scale = sc
    )
    expect_equal(post_low$df, 6)
    hist <- matrix(c(140, 138), nrow = 1L)
    obs <- matrix(c(141, 139, 136, 135), nrow = 1L)
    fc <- forecast_bayesian_ar(
      post_low,
      hist,
      horizons = c(3L, 6L, 9L, 12L),
      observed = obs,
      nsim = 64L,
      seed = 23L
    )
    expect_identical(unname(fc$moment_finite), c(TRUE, FALSE, FALSE, FALSE))
    expect_true(is.finite(fc$mean[1L, 1L]))
    expect_true(all(is.na(fc$mean[1L, 2:4])))
    expect_true(all(is.finite(fc$scores$nlpd)))
    expect_true(is.finite(fc$scores$mse[1L]))
    expect_true(all(is.na(fc$scores$mse[2:4])))
    expect_true(all(is.na(fc$scores$gmse[2:4])))
  }

  # Same moment enforcement for velocity-SETAR when min_df <= h
  post_setar_low <- fit_nig_velocity_setar(
    sim$response[1:5],
    sim$lags[1:5, , drop = FALSE],
    orders = c(2L, 2L, 2L),
    priors = lapply(1:3, function(...) prior_low)
  )
  expect_lte(post_setar_low$min_df, 8)
  fc_setar <- forecast_bayesian_velocity_setar(
    post_setar_low,
    matrix(c(140, 139, 138, 137), nrow = 1L),
    horizons = c(3L, 6L, 9L, 12L),
    observed = matrix(c(141, 139, 136, 135), nrow = 1L),
    nsim = 64L,
    seed = 23L
  )
  expect_true(all(is.finite(fc_setar$scores$nlpd)))
  expect_false(unname(fc_setar$moment_finite["12"]))
  expect_true(all(is.na(fc_setar$mean[, 4L])))
})

test_that("fit_nig_velocity_setar matches separate regime fits and flags divergence cleanly", {
  sim <- make_synthetic_bayesian_series(500L, seed = 515L)
  v <- (sim$lags[, 1L] - sim$lags[, 4L]) / 15
  reg <- velocity_regime(v)
  orders <- c(4L, 2L, 2L)

  for (tr in c("identity", "softplus")) {
    sc <- if (tr == "softplus") 45 else NULL
    post <- fit_nig_velocity_setar(
      sim$response,
      sim$lags,
      orders = orders,
      xreg = sim$xreg,
      transformation = tr,
      scale = sc
    )
    expect_s3_class(post, "nig_velocity_setar_posterior")
    expect_identical(post$n_by_regime, as.integer(tabulate(reg, 3L)))
    for (r in 1:3) {
      idx <- which(reg == r)
      single <- fit_nig_ar(
        sim$response[idx],
        sim$lags[idx, seq_len(orders[r]), drop = FALSE],
        xreg = sim$xreg[idx, , drop = FALSE],
        transformation = tr,
        scale = sc
      )
      expect_equal(post$regimes[[r]]$m, single$m, tolerance = 1e-12)
      expect_equal(post$regimes[[r]]$R, single$R, tolerance = 1e-12)
      expect_equal(post$regimes[[r]]$b, single$b, tolerance = 1e-11)
    }
  }

  # Empty regime cleanly falls back to prior
  keep <- reg != 2L
  post_empty <- fit_nig_velocity_setar(
    sim$response[keep],
    sim$lags[keep, , drop = FALSE],
    orders = c(2L, 2L, 2L)
  )
  expect_true(post_empty$eligible)
  expect_identical(post_empty$n_by_regime[2L], 0L)
  expect_equal(post_empty$regimes[[2L]]$df, 4)

  # Explosive posterior triggers divergent = TRUE without clipping
  explosive_p <- fit_nig_ar(sim$response, sim$lags[, 1:2])
  explosive_p$m <- c(intercept = 0, ar1 = 1e80, ar2 = 0)
  fc_div <- forecast_bayesian_velocity_setar(
    assemble_nig_velocity_setar(
      list(explosive_p, explosive_p, explosive_p),
      orders = c(2L, 2L, 2L),
      n_xreg = 0L,
      transformation = "identity",
      scale = NULL
    ),
    matrix(c(140, 139, 138, 137), nrow = 1L),
    horizons = c(3L, 6L),
    nsim = 8L,
    seed = 3L
  )
  expect_true(fc_div$divergent)
  expect_null(fc_div$mean)
})

test_that("Bayesian AR and SETAR LFO runners verify origin parity, parallel workers, and prior checks", {
  raw <- simulate_cgm(2L, 420L, 48L)
  withr::with_seed(616L, {
    y <- numeric(nrow(raw))
    y[1:4] <- 140
    for (i in 5:nrow(raw)) {
      v <- (y[i - 1L] - y[i - 4L]) / 15
      slope <- if (v < -2) {
        0.85
      } else if (v > 2) {
        0.92
      } else {
        0.88
      }
      y[i] <- max(
        50,
        140 * (1 - slope) + slope * y[i - 1L] + rnorm(1L, sd = 16)
      )
    }
    raw$glucose_mg_dl <- y
    raw$rapid_insulin_units <- stats::rpois(nrow(raw), 0.3)
  })
  data <- split_cgm_internal(standardize_cgm(raw), 0.7)
  replication <- list(
    orders = 1:4,
    insulin_history_steps = 6L,
    stride_steps = 1L
  )
  origins <- build_forecast_origins(data, 6L, partitions = "validation")

  expect_error(
    evaluate_bayesian_ar_lfo(
      data,
      list(orders = 1:2, transformations = "log", draws = 16L, seed = 1L),
      replication
    ),
    "excluded"
  )

  # Prior-predictive check
  chk <- prior_predictive_check_nig(
    nig_prior(2L, 0L),
    as.matrix(origins$history[1:10, c("glucose_lag_0", "glucose_lag_1")])
  )
  expect_true(is.finite(chk$median_mpiw_95))
  expect_true(chk$prior_moment_finite_h3)
  expect_false(chk$prior_moment_finite_h12)

  # Bayesian AR LFO
  ar_settings <- list(
    orders = 1:2,
    transformations = c("identity", "softplus"),
    profile_grid_size = 7L,
    draws = 32L,
    seed = 77L
  )
  ar_out <- evaluate_bayesian_ar_lfo(
    data,
    ar_settings,
    replication,
    workers = 1L,
    block_steps = 36L
  )
  expect_identical(
    replacebg_origin_keys(ar_out$origins),
    replacebg_origin_keys(origins$origins)
  )
  expect_identical(length(unique(ar_out$diagnostics$model)), 8L)
  expect_true(all(ar_out$diagnostics$moment_finite_h12))

  # Bayesian SETAR LFO
  setar_settings <- list(
    r1_orders = 1:2,
    r2_orders = 1:2,
    r3_orders = 1:2,
    transformations = c("identity", "softplus"),
    profile_grid_size = 7L,
    draws = 32L,
    seed = 77L
  )
  setar_out <- evaluate_bayesian_setar_lfo(
    data,
    setar_settings,
    replication,
    workers = 1L,
    block_steps = 36L
  )
  expect_identical(
    replacebg_origin_keys(setar_out$origins),
    replacebg_origin_keys(origins$origins)
  )
  # 2*2*2 = 8 triples * 2 scales * 2 families = 32 models
  expect_identical(length(unique(setar_out$diagnostics$model)), 32L)
  sel_m <- setar_out$selection[
    !is.na(setar_out$selection$p1) & setar_out$selection$aggregation == "micro",
  ]
  expect_identical(sum(sel_m$common_order), 8L)

  skip_if_not_installed("mirai", minimum_version = "2.7.4")
  skip_if(
    Sys.getenv("CGMFORECAST_TEST_PARALLEL") != "true",
    "Set CGMFORECAST_TEST_PARALLEL=true where local worker IPC is available."
  )
  ar_par <- evaluate_bayesian_ar_lfo(
    data,
    ar_settings,
    replication,
    workers = 2L,
    models = c("Bayes-AR(2)", "Bayes-Softplus-ARX(2)"),
    block_steps = 36L
  )
  expect_equal(
    ar_par$selection$nlpd,
    ar_out$selection$nlpd[match(
      ar_par$selection$model,
      ar_out$selection$model
    )],
    tolerance = 1e-12
  )
  setar_par <- evaluate_bayesian_setar_lfo(
    data,
    setar_settings,
    replication,
    workers = 2L,
    models = c("Bayes-SETAR(2,1,2)", "Bayes-Softplus-SETARX(2,2,2)"),
    block_steps = 36L
  )
  expect_equal(
    setar_par$selection$nlpd,
    setar_out$selection$nlpd[match(
      setar_par$selection$model,
      setar_out$selection$model
    )],
    tolerance = 1e-12
  )
})
