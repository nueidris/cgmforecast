test_that("published examples fix low-glucose penalties and argument order", {
  observed <- c(85, 70, 50)
  predicted <- rep(120, 3)
  expected <- c(1, 1.75, 2.5) * (predicted - observed)^2
  expect_equal(glucose_mse(observed, predicted), mean(expected))
  expect_equal(glucose_mse(120, 70), 50^2)
})

test_that("both polynomial halves and the hyperglycemic error direction agree", {
  # Normalized quarter point: 0.5^3 * (1 - 0.5/2) = 3/32.
  penalties <- c(1 + 1.5 * 3 / 32, 1 + 1.5 * 29 / 32, 1.25, 2, 1)
  observed <- c(55, 55, 205, 255, 255)
  error <- c(2.5, 7.5, -10, -25, 25)
  for (i in seq_along(error)) {
    expect_equal(
      glucose_mse(observed[i], observed[i] + error[i]),
      penalties[i] * error[i]^2
    )
  }
  expect_error(glucose_mse(1:2, 1), "equally sized")
  expect_error(glucose_mse(NA_real_, 10), "finite")
})
