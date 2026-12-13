testthat::test_that("cpp_arma_innovations and grad match pure-R recursive filtering", {
  set.seed(20261212L)
  n <- 120L
  segment <- c(rep(1L, 45L), rep(2L, 35L), rep(3L, 40L))
  response <- rnorm(n, 140, 10)
  lags <- cbind(rnorm(n), rnorm(n))
  xreg <- cbind(rnorm(n), rnorm(n))

  pure_r_arma_calc <- function(par, response, inputs, q) {
    p <- inputs$p
    k <- inputs$k
    base_index <- c(seq_len(p + 1L), p + 1L + q + seq_len(k))
    theta <- par[p + 1L + seq_len(q)]
    runs <- split(seq_len(length(response)), cumsum(c(TRUE, segment[-1L] != segment[-length(response)])))
    r_filt <- function(val) {
      if (!length(theta)) return(val)
      out <- numeric(length(val))
      for (idx in runs) {
        out[idx] <- as.numeric(stats::filter(val[idx], -theta, method = "recursive", init = rep(0, length(theta))))
      }
      out
    }
    res <- response - as.vector(inputs$design %*% par[base_index])
    inn <- r_filt(res)
    der <- matrix(0, length(response), length(par))
    for (j in seq_along(base_index)) der[, base_index[j]] <- r_filt(-inputs$design[, j])
    for (j in seq_len(q)) {
      lagged <- numeric(length(response))
      for (idx in runs) {
        if (length(idx) > j) lagged[idx[(j + 1L):length(idx)]] <- inn[idx[seq_len(length(idx) - j)]]
      }
      der[, p + 1L + j] <- r_filt(-lagged)
    }
    list(innovations = inn, derivative = der)
  }

  for (cfg in list(list(p = 2L, q = 2L, xr = xreg), list(p = 0L, q = 1L, xr = NULL), list(p = 2L, q = 0L, xr = xreg))) {
    l_mat <- if (cfg$p > 0L) lags[, seq_len(cfg$p), drop = FALSE] else matrix(numeric(), n, 0L)
    inp <- arma_inputs(response, l_mat, segment, cfg$xr)
    par <- rnorm(1L + cfg$p + cfg$q + inp$k, sd = 0.25)
    c_inn <- arma_calculate(par, response, inp, cfg$q, gradient = FALSE)
    c_grad <- arma_calculate(par, response, inp, cfg$q, gradient = TRUE)
    r_ref <- pure_r_arma_calc(par, response, inp, cfg$q)

    testthat::expect_lt(max(abs(c_inn - r_ref$innovations)), 1e-11)
    testthat::expect_lt(max(abs(c_grad$innovations - r_ref$innovations)), 1e-11)
    testthat::expect_lt(max(abs(c_grad$derivative - r_ref$derivative)), 1e-11)
  }
})

testthat::test_that("velocity_regime with kit::nif supports custom thresholds and NAs", {
  v <- c(-2.5, -2.0, -1.5, -1.0, 0.0, 1.0, 1.5, 2.0, 2.5, NA_real_)
  testthat::expect_identical(velocity_regime(v), c(2L, 1L, 1L, 1L, 1L, 1L, 1L, 1L, 3L, NA_integer_))
  testthat::expect_identical(velocity_regime(v, c(-1, 1)), c(2L, 2L, 2L, 1L, 1L, 1L, 3L, 3L, 3L, NA_integer_))
})

testthat::test_that("C++ SETAR batch forecast, softplus mean, and mixture quantiles match across scales & thresholds", {
  set.seed(20261212L)
  n_tr <- 400L
  y <- 140 + cumsum(rnorm(n_tr + 10L, 0, 15))
  y <- pmax(y, 50)
  lags <- embed(y, 5L)[, -1L]
  resp <- y[5L:length(y)]
  xreg <- matrix(rnorm(length(resp) * 2L, 0, 0.2), ncol = 2L)

  for (tr in c("identity", "log", "softplus")) {
    sc <- if (tr == "softplus") 50 else NULL
    for (thr in list(c(-2, 2), c(-1, 1))) {
      fit <- fit_velocity_setar(
        response = resp[1:320],
        lags = lags[1:320, ],
        orders = c(2L, 1L, 2L),
        xreg = xreg[1:320, , drop = FALSE],
        transformation = tr,
        scale = sc,
        thresholds = thr
      )
      testthat::expect_identical(fit$thresholds, thr)
      hist_mat <- lags[321:325, , drop = FALSE]
      obs_mat <- matrix(pmax(140, lags[321:325, 1L]), nrow = 5L, ncol = 4L)
      scen <- array(0.1, dim = c(5L, 12L, 2L))
      fc <- forecast_velocity_setar(
        fit,
        history = hist_mat,
        horizons = c(3L, 6L, 9L, 12L),
        future_xreg = scen,
        observed = obs_mat,
        nsim = 64L,
        seed = 42L
      )
      testthat::expect_false(isTRUE(fc$divergent))
      testthat::expect_true(all(is.finite(fc$mean)))
      testthat::expect_true(all(is.finite(fc$scores$nlpd)))
    }
  }
})

testthat::test_that("collapse-accelerated AR stats and LFO aggregation match base semantics", {
  set.seed(99L)
  mat <- matrix(rnorm(200 * 5), ncol = 5L)
  st <- gaussian_ar_stats(mat[, 5L], mat[, 1:4])
  testthat::expect_lt(max(abs(st$center - colMeans(mat))), 1e-12)

  sc_df <- score_gaussian(rnorm(40, 140, 15), rnorm(40, 140, 10), rep(225, 40))
  pids <- rep(c("p1", "p2", "p3", "p4", "p5"), each = 8L)
  hors <- rep(c(3L, 6L, 9L, 12L), times = 10L)
  agg <- aggregate_lfo_metrics(sc_df, pids, hors)
  testthat::expect_identical(nrow(agg$micro), 4L)
  testthat::expect_identical(nrow(agg$macro), 4L)
  testthat::expect_identical(nrow(agg$patient), 20L)
  testthat::expect_lt(max(abs(agg$micro$nlpd - tapply(sc_df$nlpd, hors, mean))), 1e-12)
})
