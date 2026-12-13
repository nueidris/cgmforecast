make_synthetic_setar_data <- function(n_obs = 600L, seed = 911L) {
  withr::with_seed(seed, {
    y <- numeric(n_obs)
    y[1:4] <- c(140, 141, 140, 142)
    x <- matrix(rnorm(n_obs * 2L), nrow = n_obs, ncol = 2L)
    for (t in 5:n_obs) {
      v <- (y[t - 1L] - y[t - 4L]) / 15
      if (v < -2) {
        y[t] <- 24 + 0.84 * y[t - 1L] - 3.0 * x[t, 1L] + rnorm(1L, sd = 18)
      } else if (v > 2) {
        y[t] <- 18 + 0.88 * y[t - 1L] + 2.5 * x[t, 2L] + rnorm(1L, sd = 18)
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

test_that("subset_gaussian_ar_stats matches direct AR/X fits with merging", {
  sim <- make_synthetic_setar_data(500L, seed = 101L)
  idx1 <- 1:240
  idx2 <- 241:length(sim$response)
  st_merged <- add_gaussian_ar_stats(
    gaussian_ar_stats(sim$response[idx1], sim$lags[idx1, ], sim$xreg[idx1, ]),
    gaussian_ar_stats(sim$response[idx2], sim$lags[idx2, ], sim$xreg[idx2, ])
  )
  for (p in c(1L, 3L, 8L, 12L)) {
    sub_fit <- fit_gaussian_ar_stats(subset_gaussian_ar_stats(st_merged, p))
    dir_fit <- fit_gaussian_ar(
      sim$response,
      sim$lags[, seq_len(p), drop = FALSE],
      sim$xreg
    )
    expect_equal(sub_fit$coef, dir_fit$coef, tolerance = 1e-11)
    expect_equal(sub_fit$sigma2, dir_fit$sigma2, tolerance = 1e-11)
    expect_equal(sub_fit$rss, dir_fit$rss, tolerance = 1e-11)
    expect_equal(sub_fit$condition, dir_fit$condition, tolerance = 1e-10)
    expect_equal(sub_fit$rank, dir_fit$rank)
    expect_equal(
      sub_fit$log_likelihood,
      dir_fit$log_likelihood,
      tolerance = 1e-11
    )
  }

  # Single-row tranche merging also remains exact
  st_a <- gaussian_ar_stats(
    sim$response[1:200],
    sim$lags[1:200, 1:4],
    sim$xreg[1:200, ]
  )
  st_one <- gaussian_ar_stats(
    sim$response[201],
    sim$lags[201, 1:4, drop = FALSE],
    sim$xreg[201, , drop = FALSE]
  )
  merged <- add_gaussian_ar_stats(st_a, st_one)
  expect_equal(
    fit_gaussian_ar_stats(subset_gaussian_ar_stats(merged, 2L))$coef,
    fit_gaussian_ar(
      sim$response[1:201],
      sim$lags[1:201, 1:2],
      sim$xreg[1:201, ]
    )$coef,
    tolerance = 1e-12
  )
})

test_that("fit_velocity_setar assigns original-scale regimes across scales", {
  sim <- make_synthetic_setar_data(900L, seed = 202L)
  # Inject exact boundary observations at V = -2 and V = +2 -> must be regime 1
  sim$lags[1, c(1L, 4L)] <- c(100, 130) # (100 - 130) / 15 = -2
  sim$lags[2, c(1L, 4L)] <- c(130, 100) # (130 - 100) / 15 = +2
  v <- (sim$lags[, 1L] - sim$lags[, 4L]) / 15
  reg <- velocity_regime(v)
  expect_identical(reg[1:2], c(1L, 1L))

  orders <- c(4L, 2L, 3L)
  for (tr in c("identity", "log", "softplus")) {
    sc <- if (tr == "softplus") 45 else NULL
    fit <- fit_velocity_setar(
      sim$response,
      sim$lags,
      orders = orders,
      xreg = sim$xreg,
      transformation = tr,
      scale = sc
    )
    expect_s3_class(fit, "velocity_setar_fit")
    expect_true(fit$eligible)
    expect_identical(fit$n_by_regime, as.integer(tabulate(reg, 3L)))

    manual <- lapply(1:3, function(r) {
      idx <- which(reg == r)
      fit_transformed_gaussian_ar(
        sim$response[idx],
        sim$lags[idx, seq_len(orders[r]), drop = FALSE],
        xreg = sim$xreg[idx, , drop = FALSE],
        transformation = tr,
        scale = sc,
        stability_policy = "allow"
      )
    })
    for (r in 1:3) {
      expect_equal(fit$regimes[[r]]$coef, manual[[r]]$coef, tolerance = 1e-12)
      expect_equal(
        fit$regimes[[r]]$sigma2,
        manual[[r]]$sigma2,
        tolerance = 1e-12
      )
    }
    expect_equal(
      fit$latent_log_likelihood,
      sum(vapply(manual, `[[`, numeric(1), "latent_log_likelihood")),
      tolerance = 1e-11
    )
    expect_equal(
      fit$log_likelihood,
      sum(vapply(manual, `[[`, numeric(1), "log_likelihood")),
      tolerance = 1e-11
    )
  }
})

test_that("fit_velocity_setar flags insufficient, rank-deficient, ill-conditioned, and unstable regimes explicitly", {
  sim <- make_synthetic_setar_data(400L, seed = 303L)
  v <- (sim$lags[, 1L] - sim$lags[, 4L]) / 15
  reg <- velocity_regime(v)

  # 1. Empty / insufficient regime observations
  keep <- reg != 2L
  fit_empty <- fit_velocity_setar(
    sim$response[keep],
    sim$lags[keep, , drop = FALSE],
    orders = c(2L, 2L, 2L)
  )
  expect_false(fit_empty$eligible)
  expect_match(fit_empty$failure_reason, "r2:insufficient_regime_observations")

  # 2. Rank-deficient regime (duplicate xreg column)
  x_dup <- cbind(sim$xreg[, 1L], sim$xreg[, 1L])
  fit_rank <- fit_velocity_setar(
    sim$response,
    sim$lags,
    orders = c(2L, 1L, 1L),
    xreg = x_dup
  )
  expect_false(fit_rank$eligible)
  expect_match(fit_rank$failure_reason, "rank_deficient")

  # 3. Ill-conditioned regime
  fit_cond <- fit_velocity_setar(
    sim$response,
    sim$lags,
    orders = c(4L, 2L, 2L),
    condition_limit = 5
  )
  expect_false(fit_cond$eligible)
  expect_match(fit_cond$failure_reason, "ill_conditioned")

  # 4. Local instability allowed by default but flagged; rejected under "exclude"
  idx2 <- which(reg == 2L)
  sim_unst <- sim
  sim_unst$response[idx2] <- 1.15 *
    sim_unst$lags[idx2, 1L] +
    rnorm(length(idx2), sd = 0.5)
  fit_allow <- fit_velocity_setar(
    sim_unst$response,
    sim_unst$lags,
    orders = c(2L, 1L, 1L),
    stability_policy = "allow"
  )
  expect_true(fit_allow$eligible)
  expect_false(fit_allow$regimes[[2L]]$stable)
  expect_gt(fit_allow$regimes[[2L]]$spectral_radius, 1)

  fit_excl <- fit_velocity_setar(
    sim_unst$response,
    sim_unst$lags,
    orders = c(2L, 1L, 1L),
    stability_policy = "exclude"
  )
  expect_false(fit_excl$eligible)
  expect_match(fit_excl$failure_reason, "r2:nonstationary")
})

test_that("softplus_gaussian_mean_vec matches adaptive quadrature across scales", {
  grid <- expand.grid(
    mu = c(-200, -50, -5, 0, 5, 50, 150, 400),
    sd = c(0, 0.1, 1, 5, 20, 100),
    scale = c(0.1, 1, 10, 50, 200)
  )
  for (sc in unique(grid$scale)) {
    sub <- grid[grid$scale == sc, ]
    exact <- transformed_gaussian_mean(sub$mu, sub$sd^2, "softplus", sc)
    fast <- softplus_gaussian_mean_vec(sub$mu, sub$sd, sc)
    expect_equal(fast, exact, tolerance = 1e-10)
  }
})

test_that("forecast_velocity_setar is exact at h=1, preserves RNG, and nests draws", {
  sim <- make_synthetic_setar_data(900L, seed = 404L)
  orders <- c(4L, 2L, 2L)
  hist <- rbind(
    c(140, 139, 138, 138), # v = +0.13 -> r1
    c(110, 125, 140, 160), # v = -3.33 -> r2
    c(170, 155, 135, 115) # v = +3.67 -> r3
  )
  obs <- matrix(c(142, 108, 175), ncol = 1L)
  fx <- withr::with_seed(405L, array(rnorm(3L * 1L * 2L), c(3L, 1L, 2L)))

  for (tr in c("identity", "log", "softplus")) {
    sc <- if (tr == "softplus") 40 else NULL
    fit <- fit_velocity_setar(
      sim$response,
      sim$lags,
      orders = orders,
      xreg = sim$xreg,
      transformation = tr,
      scale = sc
    )
    fc <- forecast_velocity_setar(
      fit,
      hist,
      horizons = 1L,
      future_xreg = fx,
      observed = obs,
      nsim = 32L,
      seed = 77L
    )
    expect_false(fc$divergent)
    # Exact analytical 1-step conditional mean & variance on latent scale
    hz <- transform_glucose(hist, tr, sc)
    mu1 <- variance1 <- numeric(3L)
    for (i in 1:3) {
      r <- i
      reg_fit <- fit$regimes[[r]]
      p <- orders[r]
      mu1[i] <- reg_fit$coef[1L] +
        sum(reg_fit$coef[1L + seq_len(p)] * hz[i, seq_len(p)]) +
        sum(reg_fit$coef[1L + p + 1:2] * fx[i, 1L, ])
      variance1[i] <- reg_fit$sigma2
    }
    exact <- score_transformed_gaussian(obs[, 1L], mu1, variance1, tr, sc)
    expect_equal(fc$scores$nlpd, exact$nlpd, tolerance = 1e-10)
    expect_equal(fc$scores$pit, exact$pit, tolerance = 1e-10)
    expect_equal(fc$scores$p_low, exact$p_low, tolerance = 1e-10)
    expect_equal(fc$scores$p_high, exact$p_high, tolerance = 1e-10)
    expect_equal(fc$scores$me, exact$me, tolerance = 1e-9)
    expect_equal(fc$scores$lower_80, exact$lower_80, tolerance = 1e-9)
    expect_equal(fc$scores$upper_95, exact$upper_95, tolerance = 1e-9)
  }

  # RNG seed preservation and exact nesting of antithetic standard normals
  before <- withr::with_seed(99L, {
    s0 <- .Random.seed
    out <- forecast_velocity_setar(
      fit_velocity_setar(sim$response, sim$lags, orders = c(2L, 2L, 2L)),
      hist,
      horizons = c(1L, 3L),
      nsim = 64L,
      seed = 123L
    )
    expect_identical(.Random.seed, s0)
    out
  })
  z1 <- setar_normal_innovations(64L, 12L, seed = 123L)
  z2 <- setar_normal_innovations(256L, 12L, seed = 123L)
  expect_identical(z1, z2[1:64, ])
  expect_identical(
    forecast_velocity_setar(
      fit_velocity_setar(sim$response, sim$lags, orders = c(2L, 2L, 2L)),
      hist,
      horizons = c(1L, 3L),
      nsim = 64L,
      seed = 123L
    ),
    before
  )
})

test_that("multi-step SETAR switches regimes, matches AR when identical, and flags divergence", {
  # Equal-regime AR(2) parameters on identity scale must agree with exact AR(2)
  r1 <- structure(
    list(
      coef = c(intercept = 15, ar1 = 0.65, ar2 = 0.25),
      sigma2 = 25,
      rss = 2500,
      n = 100L,
      rank = 3L,
      condition = 1,
      stable = TRUE,
      spectral_radius = 0.9,
      eligible = TRUE,
      failure_reason = "",
      order = 2L,
      n_xreg = 0L,
      log_likelihood = -100,
      stability_policy = "allow"
    ),
    class = "gaussian_ar_fit"
  )
  equal_fit <- assemble_velocity_setar_fit(
    list(r1, r1, r1),
    orders = c(2L, 2L, 2L),
    n_xreg = 0L,
    transformation = "identity",
    scale = NULL,
    log_jacobian = 0
  )
  hist <- matrix(c(145, 140, 138, 137), nrow = 1L)
  obs <- matrix(c(142, 139, 135, 132), nrow = 1L)
  fc_setar <- forecast_velocity_setar(
    equal_fit,
    hist,
    horizons = c(3L, 6L, 9L, 12L),
    observed = obs,
    nsim = 2048L,
    seed = 55L
  )
  fc_ar <- forecast_gaussian_ar(
    r1,
    hist[, 1:2, drop = FALSE],
    c(3L, 6L, 9L, 12L)
  )
  sc_ar <- score_gaussian(obs[1L, ], fc_ar$mean[1L, ], fc_ar$variance[1L, ])
  expect_lt(max(abs(fc_setar$scores$nlpd - sc_ar$nlpd)), 0.03)
  expect_lt(max(abs(as.numeric(fc_setar$mean) - as.numeric(fc_ar$mean))), 1.0)
  expect_lt(max(abs(fc_setar$scores$pit - sc_ar$pit)), 0.025)

  # Distinct regimes that frequently cross thresholds must diverge from frozen r1
  r2 <- r1
  r2$coef <- c(intercept = 60, ar1 = 0.45, ar2 = 0.15)
  r2$sigma2 <- 80
  r3 <- r1
  r3$coef <- c(intercept = 5, ar1 = 0.55, ar2 = 0.40)
  r3$sigma2 <- 80
  switching_fit <- assemble_velocity_setar_fit(
    list(r1, r2, r3),
    orders = c(2L, 2L, 2L),
    n_xreg = 0L,
    transformation = "identity",
    scale = NULL,
    log_jacobian = 0
  )
  hist_switch <- matrix(c(120, 135, 145, 155), nrow = 1L) # V = -35/15 < -2
  fc_sw <- forecast_velocity_setar(
    switching_fit,
    hist_switch,
    horizons = c(3L, 6L),
    nsim = 256L,
    seed = 7L
  )
  fc_r2 <- forecast_gaussian_ar(r2, hist_switch[, 1:2, drop = FALSE], c(3L, 6L))
  expect_gt(abs(fc_sw$mean[1L, 2L] - fc_r2$mean[1L, 2L]), 1.0)

  # Explosive log-scale simulation overflows cleanly without clipping
  r_exp <- r1
  r_exp$coef <- c(intercept = 2, ar1 = 4.5, ar2 = 0)
  r_exp$sigma2 <- 1
  explosive <- assemble_velocity_setar_fit(
    list(r_exp, r_exp, r_exp),
    orders = c(2L, 2L, 2L),
    n_xreg = 0L,
    transformation = "log",
    scale = NULL,
    log_jacobian = 0
  )
  fc_div <- forecast_velocity_setar(
    explosive,
    matrix(c(150, 150, 150, 150), nrow = 1L),
    horizons = c(3L, 6L, 9L, 12L),
    nsim = 16L,
    seed = 1L
  )
  expect_true(fc_div$divergent)
  expect_null(fc_div$mean)
  expect_null(fc_div$scores)
})

test_that("profile_softplus_setar_from_grid matches profile_softplus_setar exactly", {
  sim <- make_synthetic_setar_data(700L, seed = 606L)
  orders <- c(3L, 2L, 2L)
  direct <- profile_softplus_setar(
    sim$response,
    sim$lags,
    orders = orders,
    xreg = sim$xreg,
    grid_size = 9L
  )
  expect_true(direct$eligible)

  reg <- velocity_regime((sim$lags[, 1L] - sim$lags[, 4L]) / 15)
  reg_idx <- lapply(1:3, function(r) which(reg == r))
  scales <- direct$grid$scale
  from_grid <- profile_softplus_setar_from_grid(
    response = sim$response,
    lags = sim$lags,
    regime_idx = reg_idx,
    orders = orders,
    xreg = sim$xreg,
    grid_scales = scales,
    grid_ll = direct$grid$log_likelihood,
    grid_eligible = direct$grid$eligible,
    grid_reason = direct$grid$failure_reason,
    bounds = direct$bounds
  )
  expect_equal(from_grid$scale, direct$scale, tolerance = 1e-12)
  expect_equal(
    from_grid$log_likelihood,
    direct$log_likelihood,
    tolerance = 1e-12
  )
  expect_identical(from_grid$grid, direct$grid)
})

test_that("evaluate_velocity_setar_lfo enforces origin parity, regime invariance, and frozen softplus scales", {
  raw <- simulate_cgm(2L, 420L, 48L)
  withr::with_seed(707L, {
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
  settings <- list(
    r1_orders = 1:3,
    r2_orders = 1:2,
    r3_orders = 1:2,
    transformations = c("identity", "log", "softplus"),
    profile_grid_size = 7L,
    draws = 32L,
    seed = 77L
  )
  replication <- list(
    orders = 1:4,
    insulin_history_steps = 6L,
    stride_steps = 1L
  )
  out <- evaluate_velocity_setar_lfo(
    data,
    settings,
    replication,
    workers = 1L,
    block_steps = 36L,
    keep_pit = TRUE
  )
  origins <- build_forecast_origins(data, 6L, partitions = "validation")
  expect_identical(
    replacebg_origin_keys(out$origins),
    replacebg_origin_keys(origins$origins)
  )
  # 3 * 2 * 2 = 12 triples * 3 scales * 2 families = 72 configurations
  expect_identical(nrow(out$profiles), 24L)
  expect_identical(length(unique(out$diagnostics$model)), 72L)
  sel <- out$selection[
    !is.na(out$selection$p1) & out$selection$aggregation == "micro",
  ]
  expect_identical(nrow(sel), 72L)
  expect_identical(sum(sel$common_order), 12L) # (1,1,1) and (2,2,2) x 3 scales x 2 families
  sp <- out$diagnostics[out$diagnostics$transformation == "softplus", ]
  expect_identical(
    sp$scale,
    out$profiles$scale[match(sp$model, out$profiles$model)]
  )
  expect_true(all(
    out$horizon_scores$n[out$horizon_scores$aggregation == "micro"] ==
      nrow(origins$origins)
  ))
  expect_true(!is.null(out$pit))

  # No-PIT default mode matches scores identically
  out_nopit <- evaluate_velocity_setar_lfo(
    data,
    settings,
    replication,
    workers = 1L,
    models = c("SETAR(1,1,1)", "Softplus-SETARX(3,2,2)"),
    block_steps = 36L,
    keep_pit = FALSE
  )
  expect_null(out_nopit$pit)
  sub_sel <- out$selection[
    out$selection$model %in% c("SETAR(1,1,1)", "Softplus-SETARX(3,2,2)"),
  ]
  sub_sel2 <- out_nopit$selection[
    out_nopit$selection$model %in% c("SETAR(1,1,1)", "Softplus-SETARX(3,2,2)"),
  ]
  expect_equal(sub_sel2$nlpd, sub_sel$nlpd)
  expect_lt(length(serialize(lfo_worker_fn(), NULL)), 2000L)

  skip_if_not_installed("mirai", minimum_version = "2.7.4")
  skip_if(
    Sys.getenv("CGMFORECAST_TEST_PARALLEL") != "true",
    "Set CGMFORECAST_TEST_PARALLEL=true where local worker IPC is available."
  )
  out_par <- evaluate_velocity_setar_lfo(
    data,
    settings,
    replication,
    workers = 2L,
    models = c("SETAR(1,1,1)", "Log-SETARX(2,1,2)", "Softplus-SETARX(3,2,2)"),
    block_steps = 36L
  )
  expect_equal(
    out_par$selection$nlpd,
    out$selection$nlpd[match(out_par$selection$model, out$selection$model)],
    tolerance = 1e-12
  )
})

test_that("two-order velocity-SETAR ties p3 = p2 with distinct tail coefficients and +/-1 thresholds", {
  sim <- make_synthetic_setar_data(380L, seed = 606L)
  fit2 <- fit_velocity_setar(
    response = sim$response,
    lags = sim$lags,
    orders = c(4L, 2L),
    xreg = sim$xreg,
    transformation = "identity",
    thresholds = c(-1, 1)
  )
  fit3 <- fit_velocity_setar(
    response = sim$response,
    lags = sim$lags,
    orders = c(4L, 2L, 2L),
    xreg = sim$xreg,
    transformation = "identity",
    thresholds = c(-1, 1)
  )
  expect_identical(fit2$orders, c(4L, 2L, 2L))
  expect_identical(fit2$thresholds, c(-1, 1))
  expect_equal(fit2$regimes[[1L]]$coef, fit3$regimes[[1L]]$coef, tolerance = 1e-12)
  expect_equal(fit2$regimes[[2L]]$coef, fit3$regimes[[2L]]$coef, tolerance = 1e-12)
  expect_equal(fit2$regimes[[3L]]$coef, fit3$regimes[[3L]]$coef, tolerance = 1e-12)
  expect_gt(max(abs(fit2$regimes[[2L]]$coef - fit2$regimes[[3L]]$coef)), 1e-2)
  expect_error(
    fit_velocity_setar(sim$response, sim$lags, c(4L)),
    "length 2 or 3"
  )

  # LFO-CV with shared_tail_order = TRUE and omitted r3_orders
  raw <- simulate_cgm(2L, 300L, 48L)
  withr::with_seed(607L, {
    y <- numeric(nrow(raw))
    y[1:4] <- 140
    for (i in 5:nrow(raw)) {
      v <- (y[i - 1L] - y[i - 4L]) / 15
      slope <- if (v < -1) 0.78 else if (v > 1) 0.88 else 0.84
      y[i] <- max(
        45,
        140 * (1 - slope) + slope * y[i - 1L] + rnorm(1L, sd = 14)
      )
    }
    raw$glucose_mg_dl <- y
    raw$rapid_insulin_units <- stats::rpois(nrow(raw), 0.3)
  })
  data <- split_cgm_internal(standardize_cgm(raw), 0.7)
  replication <- list(orders = 1:4, insulin_history_steps = 6L, stride_steps = 1L)

  settings_2p <- list(
    r1_orders = 1:3,
    r2_orders = 1:2,
    shared_tail_order = TRUE,
    thresholds = c(-1, 1),
    transformations = c("identity", "softplus"),
    profile_grid_size = 5L,
    draws = 32L,
    seed = 77L
  )
  out_2p <- evaluate_velocity_setar_lfo(
    data,
    settings_2p,
    replication,
    workers = 1L,
    block_steps = 36L
  )
  # 3 * 2 * 2 scales * 2 families = 24 candidate models
  sel_2p <- out_2p$selection[
    !is.na(out_2p$selection$p1) & out_2p$selection$aggregation == "micro",
  ]
  expect_identical(nrow(sel_2p), 24L)
  expect_true(all(sel_2p$p2 == sel_2p$p3))
  expect_true(all(grepl("\\([0-9]+,[0-9]+\\)$", sel_2p$model)))
  expect_true(any(out_2p$diagnostics$eligible &
    abs(out_2p$diagnostics$sigma2_r2 - out_2p$diagnostics$sigma2_r3) > 1e-4))

  # Omitting r3_orders without shared_tail_order also activates 2-order mode
  settings_omit <- settings_2p
  settings_omit$shared_tail_order <- NULL
  out_omit <- evaluate_velocity_setar_lfo(
    data,
    settings_omit,
    replication,
    workers = 1L,
    models = c("SETAR(2,1)", "Softplus-SETARX(3,2)"),
    block_steps = 36L
  )
  sel_omit <- out_omit$selection[
    out_omit$selection$model %in% c("SETAR(2,1)", "Softplus-SETARX(3,2)") &
      out_omit$selection$aggregation == "micro",
  ]
  expect_equal(
    sel_omit$nlpd,
    sel_2p$nlpd[match(sel_omit$model, sel_2p$model)],
    tolerance = 1e-12
  )

  # Exact equivalence vs unrestricted 3-order run on matching p2 == p3 specs
  settings_3p <- settings_2p
  settings_3p$shared_tail_order <- FALSE
  settings_3p$r3_orders <- 1:2
  out_3p <- evaluate_velocity_setar_lfo(
    data,
    settings_3p,
    replication,
    workers = 1L,
    models = c("SETAR(2,1,1)", "Softplus-SETARX(3,2,2)"),
    block_steps = 36L
  )
  sel_3p <- out_3p$selection[
    out_3p$selection$model %in% c("SETAR(2,1,1)", "Softplus-SETARX(3,2,2)") &
      out_3p$selection$aggregation == "micro",
  ]
  expect_equal(sel_omit$nlpd, sel_3p$nlpd, tolerance = 1e-12)
})
