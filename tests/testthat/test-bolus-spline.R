test_that("the spline scenario ages known doses and drops expired doses", {
  basis <- bolus_spline_basis(12L)
  expect_equal(dim(basis), c(12L, 4L))
  doses <- matrix(0, 2, 12)
  doses[1, 1] <- 2
  doses[2, 12] <- 3
  scenario <- bolus_spline_scenario(doses)
  expect_equal(
    unname(scenario[1, , ]),
    unname(2 * as.matrix(basis)),
    ignore_attr = TRUE
  )
  expect_equal(scenario[2, 1, ], 3 * unname(basis[12, ]))
  expect_true(all(scenario[2, -1, ] == 0))
  doses[1, 1] <- NA_real_
  expect_error(bolus_spline_scenario(doses), "unknown")
})

test_that("the paired fit design ends dose history before its response", {
  fixture <- simulate_cgm(1, 48, 12)
  fixture$rapid_insulin_units <- as.numeric(seq_len(nrow(fixture)))
  fixture$rapid_insulin_units[8] <- NA_real_
  fixture$rapid_insulin_provenance[8] <- "missing"
  index <- lfo_index(split_cgm_internal(standardize_cgm(fixture)), 8L)
  design <- lfo_bolus_design(index, conditional_ar_design(index, 2L), 4L)
  expect_equal(design$response[1], index$glucose_mg_dl[5])
  expect_equal(
    unname(design$xreg[1, ]),
    as.vector(matrix(4:1, nrow = 1) %*% bolus_spline_basis(4L))
  )
  expect_true(all(!index$glucose_mg_dl[9:12] %in% design$response))
})
