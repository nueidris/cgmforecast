make_synthetic_ar_series <- function(n_obs = 400L, seed = 909L) {
  withr::with_seed(seed, {
    y <- numeric(n_obs)
    y[1:4] <- c(135, 137, 139, 138)
    for (t in 5:n_obs) {
      y[t] <- 18 +
        1.05 * y[t - 1L] -
        0.18 * y[t - 2L] +
        stats::rnorm(1L, sd = 12)
      y[t] <- max(y[t], 45)
    }
    lags <- sapply(1:6, function(k) y[(7L - k):(n_obs - k)])
    list(
      response = y[7:n_obs],
      lags = lags
    )
  })
}

test_that("forecast_weighted_gaussian_ar matches equal-weight and hand-checked mixtures", {
  sim <- make_synthetic_ar_series(320L, seed = 101L)
  y <- sim$response
  lags <- sim$lags[, 1:3, drop = FALSE]
  post_id <- fit_nig_ar(
    y[1:220],
    lags[1:220, , drop = FALSE],
    transformation = "identity"
  )
  post_sp <- fit_nig_ar(
    y[1:220],
    lags[1:220, , drop = FALSE],
    transformation = "softplus",
    scale = 40
  )

  hist_mat <- lags[221:236, , drop = FALSE]
  obs_mat <- cbind(y[223:238], y[226:241])

  for (post in list(post_id, post_sp)) {
    draws <- draw_nig_posterior(post, nsim = 64L, seed = 55L)
    ref_fc <- forecast_bayesian_ar(
      posterior = post,
      history = hist_mat,
      horizons = c(3L, 6L),
      observed = obs_mat,
      nsim = 64L,
      seed = 55L
    )
    w_fc_null <- forecast_weighted_gaussian_ar(
      draws = draws,
      weights = NULL,
      history = hist_mat,
      horizons = c(3L, 6L),
      observed = obs_mat,
      transformation = post$transformation,
      scale = post$scale,
      df = post$df
    )
    w_fc_unif <- forecast_weighted_gaussian_ar(
      draws = draws,
      weights = rep(3, 64L),
      history = hist_mat,
      horizons = c(3L, 6L),
      observed = obs_mat,
      transformation = post$transformation,
      scale = post$scale,
      df = post$df
    )

    expect_equal(w_fc_null$mean, ref_fc$mean, tolerance = 1e-12)
    expect_equal(w_fc_null$scores, ref_fc$scores, tolerance = 1e-12)
    expect_equal(w_fc_unif$mean, ref_fc$mean, tolerance = 1e-12)
    expect_equal(w_fc_unif$scores, ref_fc$scores, tolerance = 1e-12)
  }

  # Exact analytical hand-check for non-uniform weights including zero weight.
  draws_hand <- list(
    beta = rbind(c(10, 0.5), c(30, 0.8), c(999, 0.99)),
    sigma2 = c(4, 9, 100),
    seed = NULL
  )
  w_hand <- c(0.25, 0.75, 0)
  h_hand <- matrix(100, nrow = 1L, ncol = 1L)
  obs_hand <- matrix(95, nrow = 1L, ncol = 1L)
  fc_hand <- forecast_weighted_gaussian_ar(
    draws = draws_hand,
    weights = w_hand,
    history = h_hand,
    horizons = 1L,
    observed = obs_hand,
    transformation = "identity"
  )
  mu1 <- 10 + 0.5 * 100
  mu2 <- 30 + 0.8 * 100
  sd1 <- 2
  sd2 <- 3
  expect_equal(
    as.numeric(fc_hand$mean),
    0.25 * mu1 + 0.75 * mu2,
    tolerance = 1e-12
  )
  expected_dens <- 0.25 *
    stats::dnorm(95, mu1, sd1) +
    0.75 * stats::dnorm(95, mu2, sd2)
  expect_equal(fc_hand$scores$nlpd, -log(expected_dens), tolerance = 1e-12)
  expected_pit <- 0.25 *
    stats::pnorm(95, mu1, sd1) +
    0.75 * stats::pnorm(95, mu2, sd2)
  expect_equal(fc_hand$scores$pit, expected_pit, tolerance = 1e-12)
  expected_low <- 0.25 *
    stats::pnorm(70, mu1, sd1) +
    0.75 * stats::pnorm(70, mu2, sd2)
  expect_equal(fc_hand$scores$p_low, expected_low, tolerance = 1e-12)
})

test_that("chunked Gaussian log-likelihood, unconstrained prior, and NIG exact summary match formulas", {
  sim <- make_synthetic_ar_series(260L, seed = 202L)
  y <- sim$response
  lags <- sim$lags[, 1:3, drop = FALSE]
  prior <- nig_prior(3L, 0L, intercept_var = 50, ar_var = 5, a0 = 2.5, b0 = 20)
  post <- fit_nig_ar(y, lags, prior = prior, transformation = "identity")

  draws <- draw_nig_posterior(post, nsim = 12L, seed = 88L)
  ll_chunked <- gaussian_ar_loglik_rows(
    response = y,
    lags = lags,
    beta = draws$beta,
    sigma2 = draws$sigma2,
    row_chunk = 19L,
    particle_chunk = 5L
  )
  X <- cbind(1, lags)
  ll_naive <- vapply(
    seq_len(12L),
    function(s) {
      sum(stats::dnorm(
        y,
        as.vector(X %*% draws$beta[s, ]),
        sqrt(draws$sigma2[s]),
        log = TRUE
      ))
    },
    numeric(1)
  )
  expect_equal(ll_chunked, ll_naive, tolerance = 1e-10)
  expect_equal(
    gaussian_ar_loglik_rows(
      numeric(0),
      lags[0, , drop = FALSE],
      draws$beta,
      draws$sigma2
    ),
    rep(0, 12L)
  )

  # Unnormalized NIG posterior density check: log_lik + log_prior_tau - log_post_tau is constant!
  tau <- log(draws$sigma2)
  lp_prior <- nig_log_prior_unconstrained(draws$beta, tau, prior)
  post_as_prior <- structure(
    list(
      m0 = post$m,
      R0 = post$R,
      a0 = post$a,
      b0 = post$b,
      d = post$d,
      order = post$order,
      n_xreg = 0L,
      coef_names = post$coef_names
    ),
    class = "nig_prior"
  )
  lp_post <- nig_log_prior_unconstrained(draws$beta, tau, post_as_prior)
  const_diff <- ll_chunked + lp_prior - lp_post
  expect_equal(
    const_diff,
    rep(post$log_marginal_likelihood, length(const_diff)),
    tolerance = 1e-9
  )

  # Exact posterior summary vs chol2inv and large MC sample
  ex <- nig_posterior_exact_summary(post)
  C_post <- (post$b / (post$a - 1)) * chol2inv(post$R)
  expect_equal(unname(ex$sd_beta), sqrt(diag(C_post)), tolerance = 1e-12)

  big_draws <- draw_nig_posterior(post, nsim = 20000L, seed = 999L)
  emp <- weighted_posterior_summary(big_draws$beta, big_draws$sigma2)
  cmp <- compare_posterior_summaries(emp, ex)
  expect_lt(cmp$max_std_mean_err_beta, 0.05)
  expect_lt(cmp$std_mean_err_sigma2, 0.05)
  expect_lt(cmp$max_rel_sd_err_beta, 0.05)
  expect_lt(cmp$max_std_q_err_beta, 0.06)
})

test_that("PSIS-LFO-CV avoids unnecessary refreshes on small batches and refreshes cleanly on shifts", {
  skip_if_not_installed("loo")
  sim <- make_synthetic_ar_series(360L, seed = 303L)
  y <- sim$response
  lags <- sim$lags[, 1:2, drop = FALSE]
  prior <- nig_prior(2L, 0L)

  p1 <- fit_nig_ar(y[1:220], lags[1:220, , drop = FALSE], prior = prior)
  st <- psis_init(p1, nsim = 256L, seed = 11L)

  # Tiny batch increment should have low pareto k and skip refresh.
  p2 <- update_nig_posterior(p1, y[221:232], lags[221:232, , drop = FALSE])
  u1 <- psis_update_stage(
    state = st,
    response_new = y[221:232],
    lags_new = lags[221:232, , drop = FALSE],
    exact_posterior = p2,
    k_threshold = 0.7,
    seed = 12L
  )
  expect_false(u1$diagnostics$refreshed)
  expect_lt(u1$diagnostics$pareto_k_trigger, 0.7)
  expect_equal(sum(u1$state$weights), 1, tolerance = 1e-12)
  expect_identical(u1$state$n_refreshes, 0L)

  # Huge distribution-shifted batch forces pareto k > 0.7 and triggers refresh.
  y_shift <- y[233:300] + 60
  lags_shift <- lags[233:300, , drop = FALSE]
  p3 <- update_nig_posterior(p2, y_shift, lags_shift)
  u2 <- psis_update_stage(
    state = u1$state,
    response_new = y_shift,
    lags_new = lags_shift,
    exact_posterior = p3,
    k_threshold = 0.7,
    seed = 13L
  )
  expect_true(u2$diagnostics$refreshed)
  expect_gt(u2$diagnostics$pareto_k_trigger, 0.7)
  expect_equal(u2$diagnostics$pareto_k_evaluated, 0)
  expect_equal(u2$state$log_ratios, rep(0, 256L))
  expect_identical(u2$state$n_refreshes, 1L)
})

test_that("SMC-IBIS resampling and MH rejuvenation preserve exact NIG target and track likelihood costs", {
  sim <- make_synthetic_ar_series(300L, seed = 404L)
  y <- sim$response
  lags <- sim$lags[, 1:2, drop = FALSE]
  prior <- nig_prior(2L, 0L)

  p1 <- fit_nig_ar(y[1:180], lags[1:180, , drop = FALSE], prior = prior)
  ex1 <- nig_posterior_exact_summary(p1)
  exact_draws <- draw_nig_posterior(p1, nsim = 1024L, seed = 21L)

  # MH kernel initialized at exact target preserves stationary mean and SD.
  rej <- smc_rejuvenate_mh(
    beta = exact_draws$beta,
    sigma2 = exact_draws$sigma2,
    weights = rep(1 / 1024L, 1024L),
    response_hist = y[1:180],
    lags_hist = lags[1:180, , drop = FALSE],
    prior = prior,
    n_mh_steps = 12L,
    seed = 22L,
    row_chunk = 64L,
    particle_chunk = 128L
  )
  expect_gt(rej$acceptance_rate, 0.08)
  expect_lt(rej$acceptance_rate, 0.85)
  expect_gt(rej$unique_particles, 700L)
  expect_gt(rej$historical_likelihood_evals, 12L * 1024L * 180L)

  emp_rej <- weighted_posterior_summary(rej$draws$beta, rej$draws$sigma2)
  cmp_rej <- compare_posterior_summaries(emp_rej, ex1)
  expect_lt(cmp_rej$max_std_mean_err_beta, 0.15)
  expect_lt(cmp_rej$std_mean_err_sigma2, 0.15)

  # Sequential conjugate vs MH IBIS across expanding batches
  st_conj <- smc_init(p1, n_particles = 512L, seed = 31L)
  st_mh <- smc_init(p1, n_particles = 512L, seed = 31L)

  p2 <- update_nig_posterior(p1, y[181:240], lags[181:240, , drop = FALSE])
  ex2 <- nig_posterior_exact_summary(p2)

  upd_conj <- smc_update_stage(
    state = st_conj,
    response_new = y[181:240],
    lags_new = lags[181:240, , drop = FALSE],
    exact_posterior = p2,
    rejuvenation = "conjugate",
    ess_fraction = 0.8,
    seed = 32L
  )
  upd_mh <- smc_update_stage(
    state = st_mh,
    response_new = y[181:240],
    lags_new = lags[181:240, , drop = FALSE],
    response_hist = y[1:240],
    lags_hist = lags[1:240, , drop = FALSE],
    prior = prior,
    rejuvenation = "mh",
    ess_fraction = 0.8,
    n_mh_steps = 10L,
    seed = 32L
  )
  emp_c <- weighted_posterior_summary(
    upd_conj$state$draws$beta,
    upd_conj$state$draws$sigma2,
    upd_conj$state$weights
  )
  emp_m <- weighted_posterior_summary(
    upd_mh$state$draws$beta,
    upd_mh$state$draws$sigma2,
    upd_mh$state$weights
  )
  expect_lt(compare_posterior_summaries(emp_c, ex2)$max_std_mean_err_beta, 0.25)
  expect_lt(compare_posterior_summaries(emp_m, ex2)$max_std_mean_err_beta, 0.30)
})

test_that("evaluate_psis_smc_lfo computes Micro/Macro metrics, regret, diagnostics, and parallel parity", {
  skip_if_not_installed("loo")
  raw <- simulate_cgm(2L, 380L, 48L)
  withr::with_seed(717L, {
    y <- numeric(nrow(raw))
    y[1:3] <- 140
    for (i in 4:nrow(raw)) {
      y[i] <- max(
        50,
        18 + 1.02 * y[i - 1L] - 0.15 * y[i - 2L] + stats::rnorm(1L, sd = 13)
      )
    }
    raw$glucose_mg_dl <- y
  })
  data <- split_cgm_internal(standardize_cgm(raw), 0.7)
  replication <- list(
    orders = 1:4,
    insulin_history_steps = 6L,
    stride_steps = 1L
  )
  cfg <- list(
    orders = 1:3,
    methods = c("exact", "psis", "smc_conjugate", "smc_mh"),
    budgets = c(64L),
    reference_draws = 128L,
    reference_seed = 401L,
    seeds = c(501L, 502L),
    psis_k_threshold = 0.7,
    smc_ess_fraction = 0.7,
    smc_mh_steps = 6L,
    prior = list(
      intercept_var = 100,
      ar_var = 10,
      xreg_var = 10,
      a0 = 2,
      b0 = 25
    )
  )

  out_seq <- evaluate_psis_smc_lfo(
    data = data,
    settings = cfg,
    replication = replication,
    workers = 1L,
    block_steps = 36L
  )

  # Confirm exact paired transition counts match evaluate_bayesian_ar_lfo().
  ar_ref <- evaluate_bayesian_ar_lfo(
    data = data,
    settings = list(
      orders = 1:3,
      transformations = "identity",
      draws = 32L,
      seed = 401L,
      prior = cfg$prior
    ),
    replication = replication,
    workers = 1L,
    models = paste0("Bayes-AR(", 1:3, ")"),
    block_steps = 36L
  )
  ar_nfit <- ar_ref$diagnostics[ar_ref$diagnostics$model == "Bayes-AR(1)", ]
  ps_nfit <- out_seq$stage_diagnostics[
    out_seq$stage_diagnostics$is_reference &
      out_seq$stage_diagnostics$order == 1L,
  ]
  expect_identical(
    as.integer(ps_nfit$n_fit[order(ps_nfit$stage)]),
    as.integer(ar_nfit$n_fit[order(ar_nfit$stage)])
  )

  expect_identical(out_seq$timing$invalid_stage_evaluations, 0L)
  expect_true(all(
    c("micro", "macro") %in% out_seq$selection_regret$aggregation
  ))
  expect_true(all(out_seq$selection_regret$nlpd_regret >= -1e-12))
  expect_true(all(is.finite(out_seq$run_selection_scores$nlpd)))
  expect_true(all(is.finite(out_seq$run_selection_scores$mse)))
  expect_true(all(is.finite(out_seq$run_selection_scores$gmse)))
  expect_true(all(out_seq$method_summary$mean_elapsed_seconds >= 0))

  mh_rows <- out_seq$run_selection_scores[
    out_seq$run_selection_scores$method == "smc_mh",
  ]
  expect_true(all(mh_rows$total_hist_ll_evals >= 0))

  skip_if_not_installed("mirai", minimum_version = "2.7.4")
  skip_if(
    Sys.getenv("CGMFORECAST_TEST_PARALLEL") != "true",
    "Set CGMFORECAST_TEST_PARALLEL=true where local worker IPC is available."
  )
  out_par <- evaluate_psis_smc_lfo(
    data = data,
    settings = cfg,
    replication = replication,
    workers = 2L,
    block_steps = 36L
  )
  ord_s <- order(
    out_seq$run_selection_scores$job_id,
    out_seq$run_selection_scores$aggregation
  )
  ord_p <- order(
    out_par$run_selection_scores$job_id,
    out_par$run_selection_scores$aggregation
  )
  expect_equal(
    out_par$run_selection_scores$nlpd[ord_p],
    out_seq$run_selection_scores$nlpd[ord_s],
    tolerance = 1e-12
  )
  expect_equal(
    out_par$run_selection_scores$mean_std_mean_err_beta[ord_p],
    out_seq$run_selection_scores$mean_std_mean_err_beta[ord_s],
    tolerance = 1e-12
  )
})
