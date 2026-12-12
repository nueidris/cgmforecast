test_that("centralized validation helpers coerce valid inputs and raise cli rlang_error on invalid inputs", {
  expect_identical(check_step_count(3, "steps"), 3L)
  expect_error(
    check_step_count(0, "steps", minimum = 1L),
    class = "rlang_error"
  )
  expect_error(check_step_count(1.5, "steps"), "steps", class = "rlang_error")

  expect_identical(check_scalar_int(NULL, allow_null = TRUE), NULL)
  expect_identical(check_scalar_int(5, min = 1L, max = 10L), 5L)
  expect_error(check_scalar_int(11, min = 1L, max = 10L), class = "rlang_error")

  expect_identical(check_seed(NULL), NULL)
  expect_identical(check_seed(42), 42L)
  expect_error(check_seed(1.25), class = "rlang_error")

  set.seed(999L)
  before_draw <- stats::runif(1L)
  set.seed(999L)
  draw_a <- with_local_rng(123L, stats::rnorm(4L))
  after_draw_a <- stats::runif(1L)

  set.seed(999L)
  ignore <- stats::runif(1L)
  set.seed(999L)
  draw_b <- with_local_rng(123L, stats::rnorm(4L))
  after_draw_b <- stats::runif(1L)

  expect_identical(draw_a, draw_b)
  expect_identical(after_draw_a, before_draw)
  expect_identical(after_draw_b, before_draw)

  expect_identical(check_positive_scalar(2.5), 2.5)
  expect_identical(check_positive_scalar(Inf, allow_inf = TRUE), Inf)
  expect_error(check_positive_scalar(0), class = "rlang_error")
  expect_error(
    check_positive_scalar(Inf, allow_inf = FALSE),
    class = "rlang_error"
  )

  expect_identical(check_probability_scalar(0.95), 0.95)
  expect_identical(check_probability_scalar(1, closed_right = TRUE), 1)
  expect_error(
    check_probability_scalar(1, closed_right = FALSE),
    class = "rlang_error"
  )
  expect_error(check_probability_scalar(0), class = "rlang_error")

  expect_identical(check_ar_orders(c(4, 1, 2)), c(1L, 2L, 4L))
  expect_error(check_ar_orders(c(1, 1)), class = "rlang_error")
  expect_error(check_ar_orders(integer()), class = "rlang_error")

  expect_identical(check_horizons(c(6, 12)), c(6L, 12L))
  expect_error(check_horizons(c(0, 6)), class = "rlang_error")

  expect_identical(check_bayesian_transformation("softplus"), "softplus")
  expect_error(
    check_bayesian_transformation("log"),
    "excluded",
    class = "rlang_error"
  )
  expect_error(check_bayesian_transformation("boxcox"), class = "rlang_error")

  w <- check_probability_weights(c(1, 3), n = 2L, require_unit_sum = FALSE)
  expect_equal(w, c(0.25, 0.75))
  expect_equal(
    check_probability_weights(c(0.25, 0.75), n = 2L, require_unit_sum = TRUE),
    c(0.25, 0.75)
  )
  expect_error(
    check_probability_weights(c(1, 3), n = 2L, require_unit_sum = TRUE),
    class = "rlang_error"
  )
  expect_error(
    check_probability_weights(c(0, 0), n = 2L),
    class = "rlang_error"
  )
  expect_error(
    check_probability_weights(c(-1, 2), n = 2L),
    class = "rlang_error"
  )
})

test_that("lfo_worker_fn carries zero enclosing-frame state", {
  worker_fn <- lfo_worker_fn()
  expect_identical(environment(worker_fn), baseenv())
  expect_lt(length(serialize(worker_fn, NULL)), 4096L)
})

test_that("matrixStats-backed SETAR and Bayesian mixture helpers match base R reference", {
  mu <- rbind(
    c(110, 120, 130, 140),
    c(95, 100, 105, 115)
  )
  sig <- rbind(
    c(10, 12, 15, 20),
    c(8, 9, 11, 14)
  )

  expect_equal(setar_row_max(mu), apply(mu, 1L, max))
  expect_equal(setar_row_min(mu), apply(mu, 1L, min))

  probs <- c(0.1, 0.5, 0.9)
  q_eq <- setar_mixture_quantiles(mu, sig, probs, tol = 1e-8, max_iter = 20L)
  for (i in seq_len(nrow(mu))) {
    for (j in seq_along(probs)) {
      cdf_val <- mean(stats::pnorm((q_eq[i, j] - mu[i, ]) / sig[i, ]))
      expect_equal(cdf_val, probs[j], tolerance = 1e-6)
    }
  }

  weights <- c(0.2, 0.0, 0.3, 0.5)
  q_wt <- setar_mixture_quantiles(
    mu,
    sig,
    probs,
    weights = weights,
    tol = 1e-8,
    max_iter = 20L
  )
  for (i in seq_len(nrow(mu))) {
    for (j in seq_along(probs)) {
      cdf_val <- sum(weights * stats::pnorm((q_wt[i, j] - mu[i, ]) / sig[i, ]))
      expect_equal(cdf_val, probs[j], tolerance = 1e-6)
    }
  }

  y_obs <- c(125, 102)
  obs_jac <- c(0, 0)
  batch_eq <- bayesian_mixture_score_batch(
    ii = 1:2,
    h = 6L,
    point = rowMeans(mu),
    y_obs = y_obs,
    zh = y_obs,
    obs_jac = obs_jac,
    mu = mu,
    sig = sig,
    z70 = 70,
    z180 = 180,
    probs = c(0.1, 0.9),
    levels = 0.8,
    suffix = "80",
    trans = "identity",
    scale = NULL
  )
  ref_nlpd_eq <- vapply(
    seq_len(nrow(mu)),
    function(i) -log(mean(stats::dnorm(y_obs[i], mu[i, ], sig[i, ]))),
    numeric(1L)
  )
  expect_equal(batch_eq$nlpd, ref_nlpd_eq, tolerance = 1e-12)

  batch_wt <- bayesian_mixture_score_batch(
    ii = 1:2,
    h = 6L,
    point = as.vector(mu %*% weights),
    y_obs = y_obs,
    zh = y_obs,
    obs_jac = obs_jac,
    mu = mu,
    sig = sig,
    z70 = 70,
    z180 = 180,
    probs = c(0.1, 0.9),
    levels = 0.8,
    suffix = "80",
    trans = "identity",
    scale = NULL,
    weights = weights
  )
  ref_nlpd_wt <- vapply(
    seq_len(nrow(mu)),
    function(i) -log(sum(weights * stats::dnorm(y_obs[i], mu[i, ], sig[i, ]))),
    numeric(1L)
  )
  expect_equal(batch_wt$nlpd, ref_nlpd_wt, tolerance = 1e-12)
})

test_that("shared ReplaceBG helpers select NLPD winners and validate frozen cohorts", {
  tbl <- data.frame(
    family = c("ar", "ar", "arx", "arx"),
    model = c("ar1", "ar2", "arx1", "arx2"),
    nlpd = c(4.5, 4.1, 4.0, 4.3)
  )
  winners <- select_group_nlpd_winners(tbl, "family")
  expect_identical(sort(winners$model), c("ar2", "arx1"))

  cohort_data <- data.frame(participant_id = c("p1", "p2"), value = c(100, 120))
  origins <- data.frame(
    dataset = c("ReplaceBG", "ReplaceBG"),
    participant_id = c("p1", "p2"),
    timestamp = as.POSIXct(
      c("2020-01-01 00:00:00", "2020-01-01 01:00:00"),
      tz = "UTC"
    ),
    analysis_partition = c("pilot", "pilot")
  )
  frozen <- list(full = list(data = cohort_data, origins = origins))
  manifest <- tempfile(fileext = ".csv")
  on.exit(unlink(manifest), add = TRUE)

  utils::write.csv(
    data.frame(
      sample = "full",
      cohort_md5 = replacebg_pilot_fingerprint(cohort_data),
      origin_keys_md5 = replacebg_pilot_fingerprint(replacebg_origin_keys(
        origins
      )),
      initial_eligible_transitions = 10L
    ),
    manifest,
    row.names = FALSE
  )
  verified <- verify_replacebg_frozen_cohort(
    frozen,
    manifest,
    label = "Unit check"
  )
  expect_identical(verified$reference$initial_eligible_transitions, 10L)

  utils::write.csv(
    data.frame(
      sample = "full",
      cohort_md5 = "00000000000000000000000000000000",
      origin_keys_md5 = replacebg_pilot_fingerprint(replacebg_origin_keys(
        origins
      )),
      initial_eligible_transitions = 10L
    ),
    manifest,
    row.names = FALSE
  )
  expect_error(
    verify_replacebg_frozen_cohort(frozen, manifest, label = "Unit check"),
    "Unit check requires the frozen ReplaceBG replication sample",
    class = "rlang_error"
  )
})

test_that("map_lfo_configurations surfaces worker errors cleanly and tears down daemons", {
  skip_if(Sys.getenv("CGMFORECAST_TEST_PARALLEL") != "true")

  specs <- data.frame(id = c("cfg1", "cfg2"))
  expect_error(
    map_lfo_configurations(
      specifications = specs,
      context = list(),
      workers = 2L,
      evaluator = "nonexistent_evaluator_xyz"
    ),
    "Parallel LFO failed",
    class = "rlang_error"
  )
  expect_identical(mirai::info(), NULL)
})
