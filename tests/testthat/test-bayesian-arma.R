test_that("Durbin-Levinson kappa-theta bijection is invertible with exact Jacobian", {
  withr::with_seed(101L, {
    for (q in 1:3) {
      for (trial in 1:5) {
        kappa <- stats::runif(q, -0.85, 0.85)
        theta <- arma_kappa_to_theta(kappa)
        expect_length(theta, q)
        ma_roots <- polyroot(c(1, theta))
        expect_lt(max(1 / Mod(ma_roots)), 1 - 1e-10)
        expect_equal(arma_theta_to_kappa(theta), kappa, tolerance = 1e-10)

        # Finite-difference log|det(d theta / d kappa)| verification.
        eps <- 1e-6
        jac <- matrix(0, nrow = q, ncol = q)
        for (j in seq_len(q)) {
          kp <- kappa
          km <- kappa
          kp[j] <- kp[j] + eps
          km[j] <- km[j] - eps
          jac[, j] <- (arma_kappa_to_theta(kp) - arma_kappa_to_theta(km)) /
            (2 * eps)
        }
        num_log_det <- log(abs(det(jac)))
        analytic_log_det <- if (q == 1L) {
          0
        } else if (q == 2L) {
          log1p(-kappa[2L])
        } else {
          log1p(-kappa[2L]) + log1p(-kappa[3L]^2)
        }
        expect_equal(num_log_det, analytic_log_det, tolerance = 1e-6)
      }
    }
  })
})

test_that("incremental segment ARMA filter matches batch gaussian_arma_innovations", {
  withr::with_seed(202L, {
    n <- 120L
    p <- 2L
    q <- 2L
    k <- 2L
    segment <- c(rep(1L, 45L), rep(2L, 35L), rep(3L, 40L))
    xreg <- matrix(rnorm(n * k), nrow = n, ncol = k)
    eps <- rnorm(n, 0, 4)
    response <- numeric(n)
    response[1:2] <- 115
    for (t in 3:n) {
      response[t] <- 24 +
        0.6 * response[t - 1L] +
        0.18 * response[t - 2L] +
        0.35 * eps[t - 1L] -
        0.15 * eps[t - 2L] +
        1.2 * xreg[t, 1L] -
        0.8 * xreg[t, 2L] +
        eps[t]
    }
    lags <- cbind(
      c(115, response[-n]),
      c(115, 115, response[-c(n - 1L, n)])
    )

    fit <- fit_gaussian_arma(
      response = response,
      lags = lags,
      segment = segment,
      xreg = xreg,
      q = q
    )
    expect_true(fit$eligible)

    ref_innov <- gaussian_arma_innovations(
      fit = fit,
      response = response,
      lags = lags,
      segment = segment,
      xreg = xreg
    )

    alpha_vec <- c(
      fit$coef[1L],
      fit$coef[1L + seq_len(p)],
      fit$coef[1L + p + q + seq_len(k)]
    )
    theta_vec <- fit$coef[1L + p + seq_len(q)]
    draws <- list(
      alpha = rbind(alpha_vec, alpha_vec * 0.98 + c(2, 0.01, -0.01, 0, 0)),
      theta = rbind(theta_vec, theta_vec * 0.9),
      sigma2 = c(fit$sigma2, fit$sigma2 * 1.1),
      p = p,
      q = q,
      k = k
    )

    full <- filter_arma_draws_segments(
      response = response,
      lags = lags,
      xreg = xreg,
      segment = segment,
      rows = seq_len(n),
      draws = draws,
      q = q,
      init_tail = NULL,
      keep_values = TRUE,
      particle_chunk = 1L
    )
    expect_equal(full$values[, 1L], ref_innov, tolerance = 1e-12)

    # Split mid-segment across tranches and verify exact loglik + innovation continuity.
    tr1 <- c(1:30, 46:70, 81:95)
    tr2 <- setdiff(seq_len(n), tr1)
    p1 <- filter_arma_draws_segments(
      response = response,
      lags = lags,
      xreg = xreg,
      segment = segment,
      rows = tr1,
      draws = draws,
      q = q,
      init_tail = NULL,
      keep_values = TRUE,
      particle_chunk = 1L
    )
    p2 <- filter_arma_draws_segments(
      response = response,
      lags = lags,
      xreg = xreg,
      segment = segment,
      rows = tr2,
      draws = draws,
      q = q,
      init_tail = p1$tail,
      keep_values = TRUE,
      particle_chunk = 1L
    )
    expect_equal(p1$loglik + p2$loglik, full$loglik, tolerance = 1e-12)
    expect_equal(p1$values, full$values[tr1, , drop = FALSE], tolerance = 1e-12)
    expect_equal(p2$values, full$values[tr2, , drop = FALSE], tolerance = 1e-12)

    # Edge case: single draw and single segment run.
    single_draws <- list(
      alpha = draws$alpha[1L, , drop = FALSE],
      theta = draws$theta[1L, , drop = FALSE],
      sigma2 = draws$sigma2[1L],
      p = p,
      q = q,
      k = k
    )
    s1 <- filter_arma_draws_segments(
      response = response,
      lags = lags,
      xreg = xreg,
      segment = segment,
      rows = 1:45,
      draws = single_draws,
      q = q,
      keep_values = TRUE,
      particle_chunk = 1L
    )
    expect_equal(s1$values[, 1L], ref_innov[1:45], tolerance = 1e-12)
  })
})

test_that("forecast_weighted_gaussian_arma matches classical ARMA/X and rejects log", {
  withr::with_seed(303L, {
    n_obs <- 140L
    p <- 2L
    q <- 2L
    k <- 2L
    seg <- rep(1L, n_obs)
    y <- 130 + cumsum(rnorm(n_obs, 0, 2)) + rnorm(n_obs, 0, 5)
    y <- pmax(y, 45)
    lags <- cbind(
      c(y[1L], y[-n_obs]),
      c(y[1L], y[1L], y[-c(n_obs - 1L, n_obs)])
    )
    xreg <- matrix(rnorm(n_obs * k), nrow = n_obs, ncol = k)

    horizons <- c(3L, 6L, 9L, 12L)
    n_orig <- 8L
    hist_mat <- lags[seq_len(n_orig), , drop = FALSE]
    fut_x <- array(rnorm(n_orig * 12L * k), dim = c(n_orig, 12L, k))
    obs_y <- matrix(runif(n_orig * length(horizons), 85, 175), nrow = n_orig)

    for (trans in c("identity", "softplus")) {
      sc <- if (trans == "softplus") 45 else NULL
      y_tr <- transform_glucose(y, trans, sc)
      l_tr <- transform_glucose(lags, trans, sc)
      fit <- fit_gaussian_arma(y_tr, l_tr, segment = seg, xreg = xreg, q = q)
      expect_true(fit$eligible)
      innov <- gaussian_arma_innovations(
        fit,
        y_tr,
        l_tr,
        segment = seg,
        xreg = xreg
      )
      innov_mat <- cbind(innov[2:(n_orig + 1L)], innov[1:n_orig])

      ref <- forecast_gaussian_arma(
        fit = fit,
        history = transform_glucose(hist_mat, trans, sc),
        innovation_history = innov_mat,
        horizons = horizons,
        future_xreg = fut_x
      )

      draws <- list(
        alpha = matrix(
          c(
            fit$coef[1L],
            fit$coef[1L + seq_len(p)],
            fit$coef[1L + p + q + seq_len(k)]
          ),
          nrow = 1L
        ),
        theta = matrix(fit$coef[1L + p + seq_len(q)], nrow = 1L),
        sigma2 = fit$sigma2,
        p = p,
        q = q,
        k = k
      )
      innov_arr <- array(innov_mat, dim = c(n_orig, q, 1L))
      bayes <- forecast_weighted_gaussian_arma(
        draws = draws,
        weights = c(1.0),
        history = hist_mat,
        innovation_history = innov_arr,
        horizons = horizons,
        future_xreg = fut_x,
        observed = obs_y,
        transformation = trans,
        scale = sc
      )
      expect_false(bayes$divergent)
      if (trans == "identity") {
        expect_equal(unname(bayes$mean), unname(ref$mean), tolerance = 1e-12)
      }
      ref_score <- score_transformed_gaussian(
        observed = as.vector(t(obs_y)),
        latent_mean = as.vector(t(ref$mean)),
        latent_variance = as.vector(t(ref$variance)),
        transformation = trans,
        scale = sc
      )
      expect_equal(bayes$scores$nlpd, ref_score$nlpd, tolerance = 1e-10)
      expect_equal(bayes$scores$pit, ref_score$pit, tolerance = 1e-12)

      # Non-uniform weights and zero-weight filtering produce identical results.
      draws_dup <- list(
        alpha = rbind(draws$alpha, draws$alpha + 5, draws$alpha),
        theta = rbind(draws$theta, draws$theta * 0.5, draws$theta),
        sigma2 = c(draws$sigma2, draws$sigma2 * 2, draws$sigma2),
        p = p,
        q = q,
        k = k
      )
      innov_dup <- array(
        c(innov_mat, innov_mat, innov_mat),
        dim = c(n_orig, q, 3L)
      )
      bayes_wt <- forecast_weighted_gaussian_arma(
        draws = draws_dup,
        weights = c(0.3, 0.0, 0.7),
        history = hist_mat,
        innovation_history = innov_dup,
        horizons = horizons,
        future_xreg = fut_x,
        observed = obs_y,
        transformation = trans,
        scale = sc
      )
      expect_equal(bayes_wt$scores$nlpd, bayes$scores$nlpd, tolerance = 1e-12)
    }

    expect_error(
      forecast_weighted_gaussian_arma(
        draws = list(
          alpha = matrix(c(1, 0.5), nrow = 1L),
          theta = matrix(0.2, nrow = 1L),
          sigma2 = 10
        ),
        history = matrix(110, nrow = 2L, ncol = 1L),
        innovation_history = array(0, dim = c(2L, 1L, 1L)),
        horizons = c(3L, 6L),
        transformation = "log"
      ),
      "excluded",
      class = "rlang_error"
    )
  })
})

test_that("fit_bayesian_arma_stan compiles cleanly and recovers ARMA/X posteriors", {
  skip_if_not_installed("rstan")

  stan_cache <- file.path(tempdir(), "cgmforecast-test-stan")
  stan_path <- compile_bayesian_arma_stan_model(cache_dir = stan_cache)
  expect_true(file.exists(stan_path))

  withr::with_seed(404L, {
    n <- 300L
    seg <- rep(1L, n)
    z0 <- 120 + as.numeric(stats::arima.sim(list(ma = -0.45), n = n, sd = 6))
    fit0 <- fit_bayesian_arma_stan(
      response = z0,
      lags = matrix(numeric(), nrow = n, ncol = 0L),
      segment = seg,
      q = 1L,
      stan_model_path = stan_path,
      chains = 4L,
      warmup = 180L,
      iter = 430L,
      seed = 404L
    )
    expect_s3_class(fit0, "bayesian_arma_stan_fit")
    expect_identical(fit0$nsim, 1000L)
    expect_lt(fit0$diagnostics$max_rhat, 1.05)
    expect_identical(fit0$diagnostics$n_divergent, 0L)
    expect_equal(fit0$diagnostics$frac_invertible, 1.0)

    x1 <- stats::rnorm(n, 0, 1)
    e1 <- stats::rnorm(n, 0, 5)
    z1 <- numeric(n)
    z1[1:2] <- 110
    for (t in 3:n) {
      z1[t] <- 22 +
        0.65 * z1[t - 1] +
        0.15 * z1[t - 2] +
        0.35 * e1[t - 1] -
        0.15 * e1[t - 2] -
        2.0 * x1[t] +
        e1[t]
    }
    lags1 <- cbind(c(z1[1L], z1[-n]), c(z1[1L], z1[1L], z1[-c(n - 1L, n)]))
    fit1 <- fit_bayesian_arma_stan(
      response = z1,
      lags = lags1,
      segment = seg,
      xreg = matrix(x1, ncol = 1L),
      q = 2L,
      stan_model_path = stan_path,
      chains = 4L,
      warmup = 180L,
      iter = 430L,
      seed = 405L
    )
    expect_lt(fit1$diagnostics$max_rhat, 1.05)
    expect_identical(fit1$diagnostics$n_divergent, 0L)
    expect_equal(fit1$diagnostics$frac_invertible, 1.0)
    expect_equal(fit1$diagnostics$frac_stationary, 1.0)
  })
})

test_that("evaluate_bayesian_arma_lfo supports PSIS refresh control, frozen scale, and parallel reproducibility", {
  skip_if_not_installed("rstan")

  stan_cache <- file.path(tempdir(), "cgmforecast-test-stan")
  raw <- simulate_cgm(2L, 240L, 16L)
  withr::with_seed(505L, {
    raw$glucose_mg_dl <- 135 +
      as.numeric(stats::arima.sim(
        list(ar = 0.65, ma = 0.25),
        nrow(raw),
        sd = 5
      ))
    raw$rapid_insulin_units <- stats::rpois(nrow(raw), 0.3)
  })
  data <- split_cgm_internal(standardize_cgm(raw), 0.5)

  replication <- list(
    orders = 1:2,
    insulin_history_steps = 6L,
    stride_steps = 1L
  )
  base_settings <- list(
    ar_orders = 1L,
    ma_orders = 1L,
    transformations = c("identity", "softplus"),
    bolus_spline = FALSE,
    profile_grid_size = 5L,
    chains = 4L,
    warmup = 180L,
    iter = 430L,
    k_threshold = 10.0,
    batch_size = 64L,
    particle_chunk = 64L,
    seed = 505L
  )

  expect_error(
    evaluate_bayesian_arma_lfo(
      data = data,
      settings = utils::modifyList(
        base_settings,
        list(transformations = c("identity", "log"))
      ),
      replication = replication,
      cache_dir = stan_cache
    ),
    "excluded",
    class = "rlang_error"
  )

  res_skip <- evaluate_bayesian_arma_lfo(
    data = data,
    settings = base_settings,
    replication = replication,
    workers = 1L,
    cache_dir = stan_cache
  )
  expect_true(all(res_skip$diagnostics$eligible))
  expect_identical(unique(res_skip$diagnostics$ma_order), 1L)
  expect_identical(length(unique(res_skip$diagnostics$model)), 2L)

  # Stage 1 always refreshes; k_threshold = 10 forces stage 2 to skip refresh via PSIS.
  diag_s2 <- res_skip$diagnostics[res_skip$diagnostics$stage == 2L, ]
  expect_true(all(!diag_s2$refreshed))

  sp_diag <- res_skip$diagnostics[
    res_skip$diagnostics$transformation == "softplus",
  ]
  expect_equal(
    sp_diag$scale,
    res_skip$profiles$scale[match(sp_diag$model, res_skip$profiles$model)]
  )

  # Tight k_threshold = 0.01 forces stage 2 Stan refresh.
  forced_settings <- utils::modifyList(
    base_settings,
    list(k_threshold = 0.01, transformations = "identity")
  )
  res_force <- evaluate_bayesian_arma_lfo(
    data = data,
    settings = forced_settings,
    replication = replication,
    workers = 1L,
    cache_dir = stan_cache
  )
  expect_true(all(res_force$diagnostics$refreshed))

  skip_if(Sys.getenv("CGMFORECAST_TEST_PARALLEL") != "true")
  res_par <- evaluate_bayesian_arma_lfo(
    data = data,
    settings = base_settings,
    replication = replication,
    workers = 2L,
    cache_dir = stan_cache
  )
  expect_equal(
    res_skip$horizon_scores,
    res_par$horizon_scores,
    tolerance = 1e-12
  )
  expect_equal(
    res_skip$diagnostics[, c(
      "stage",
      "model",
      "pareto_k_trigger",
      "ess_evaluated"
    )],
    res_par$diagnostics[, c(
      "stage",
      "model",
      "pareto_k_trigger",
      "ess_evaluated"
    )],
    tolerance = 1e-12
  )
})
