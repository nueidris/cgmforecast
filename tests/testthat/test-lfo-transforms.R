test_that("transformed AR and spline ARX freeze separate initial profiles", {
  fixture <- simulate_cgm(3L, 116L, 22L)
  fixture$glucose_mg_dl <- withr::with_seed(92, {
    unlist(replicate(
      3L,
      {
        135 *
          exp(as.numeric(stats::arima.sim(
            model = list(ar = c(0.55, -0.18)),
            n = 138L,
            sd = 0.08
          )))
      },
      simplify = FALSE
    ))
  })
  run <- function(input) {
    canonical <- split_cgm_internal(standardize_cgm(input), 0.65)
    evaluate_gaussian_lfo(
      canonical,
      orders = 1:2,
      block_steps = 10L,
      insulin_history_steps = 4L,
      transformations = c("identity", "log", "softplus"),
      softplus_bounds = c(12, 180),
      bolus_spline = TRUE
    )
  }
  initial <- run(fixture)
  changed <- data.table::copy(fixture)
  changed$glucose_mg_dl[82L] <- changed$glucose_mg_dl[82L] + 40
  revised <- run(changed)
  expect_equal(initial$profiles, revised$profiles)
  expect_equal(initial$profile_grid, revised$profile_grid)
  expect_equal(nrow(initial$profiles), 4L)
  profiles <- initial$profiles
  expect_setequal(
    profiles$model,
    paste0(
      "Softplus-",
      rep(c("AR", "ARX"), each = 2),
      "(",
      1:2,
      ")"
    )
  )
  expect_length(unique(initial$diagnostics$model), 12L)
  expect_true(all(profiles$profile_eligible))
  expect_true(all(profiles$scale >= 12 & profiles$scale <= 180))
  fits <- initial$diagnostics
  first_softplus <- fits$stage == 1L & fits$transformation == "softplus"
  expect_equal(
    fits$log_likelihood[first_softplus],
    profiles$profile_log_likelihood[match(
      fits$model[first_softplus],
      profiles$model
    )]
  )
  expect_identical(
    fits$scale[fits$transformation == "softplus"],
    profiles$scale[match(
      fits$model[fits$transformation == "softplus"],
      profiles$model
    )]
  )
  expect_true(all(fits$eligible))
  design_index <- lfo_index(
    split_cgm_internal(standardize_cgm(fixture), 0.65),
    10L
  )
  design <- lfo_bolus_design(
    design_index,
    conditional_ar_design(design_index, 2L),
    4L
  )
  first <- design$tranche == 0L
  explicit <- profile_softplus_ar(
    design$response[first],
    design$lags[first, 1L, drop = FALSE],
    xreg = design$xreg[first, , drop = FALSE],
    bounds = c(12, 180)
  )
  arx_profile <- profiles[profiles$model == "Softplus-ARX(1)", ]
  expect_equal(arx_profile$scale, explicit$scale)
  expect_equal(arx_profile$profile_log_likelihood, explicit$log_likelihood)
  scores <- initial$horizon_scores
  expect_true(all(
    scores$n[scores$aggregation == "micro"] == nrow(initial$origins)
  ))
  expect_identical(
    initial$selected_by_transformation$transformation,
    c("identity", "log", "softplus")
  )
  expect_match(initial$selected_by_transformation$model[1L], "^AR")
  expect_match(initial$selected_by_transformation$model[2L], "^Log-AR")
  expect_match(initial$selected_by_transformation$model[3L], "^Softplus-AR")
  expect_false(identical(revised$horizon_scores$nlpd, scores$nlpd))
})

test_that("mirai configurations reproduce the one-worker LFO output exactly", {
  skip_if_not_installed("mirai", minimum_version = "2.7.4")
  skip_if(
    Sys.getenv("CGMFORECAST_TEST_PARALLEL") != "true",
    "Set CGMFORECAST_TEST_PARALLEL=true where local worker IPC is available."
  )
  fixture <- simulate_cgm(2L, 200L, 40L)
  data <- split_cgm_internal(standardize_cgm(fixture))
  fit <- function(workers) {
    evaluate_gaussian_lfo(
      data,
      orders = 1:2,
      block_steps = 18L,
      insulin_history_steps = 6L,
      transformations = c("identity", "log", "softplus"),
      bolus_spline = TRUE,
      workers = workers
    )
  }
  expect_identical(fit(2L), fit(1L))
})
