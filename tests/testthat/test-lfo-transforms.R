test_that("transformed candidates freeze their initial-prefix scales and stay paired", {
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
      softplus_bounds = c(12, 180)
    )
  }
  initial <- run(fixture)
  changed <- data.table::copy(fixture)
  changed$glucose_mg_dl[82L] <- changed$glucose_mg_dl[82L] + 40
  revised <- run(changed)
  expect_equal(initial$profiles, revised$profiles)
  expect_equal(initial$profile_grid, revised$profile_grid)
  expect_equal(nrow(initial$profiles), 2L)
  profiles <- initial$profiles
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
