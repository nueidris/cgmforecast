testthat::test_that("nig_msap_block_lpd matches Monte Carlo posterior predictive integration for AR and SETAR", {
  set.seed(20261212L)
  n_tot <- 260L
  y <- 130 + stats::arima.sim(list(ar = c(0.65, -0.15)), n = n_tot, sd = 8)
  y <- pmax(as.numeric(y), 45)
  sc <- 50
  lags_all <- embed(y, 5L)[, -1L]
  resp_all <- y[5L:n_tot]
  tr <- 1:200
  oos <- 201:212
  M <- length(oos)

  # 1) Softplus NIG AR(4)
  pr_ar <- nig_prior(4L, 0L)
  post_ar <- fit_nig_ar(resp_all[tr], lags_all[tr, ], prior = pr_ar, transformation = "softplus", scale = sc)
  z_oos <- transform_glucose(resp_all[oos], "softplus", sc)
  l_oos <- transform_glucose(lags_all[oos, ], "softplus", sc)
  lj_oos <- sum(glucose_log_jacobian(resp_all[oos], "softplus", sc))
  X_oos <- cbind(1, l_oos)
  r_ar <- z_oos - as.vector(X_oos %*% post_ar$m)
  W_ar <- backsolve(post_ar$R, t(X_oos), transpose = TRUE)
  exact_ar <- nig_msap_block_lpd(r_ar, W_ar, post_ar$a, post_ar$b) + lj_oos

  draws_ar <- draw_nig_posterior(post_ar, nsim = 50000L, seed = 101L)
  mu_mat <- draws_ar$beta %*% t(X_oos)
  res_mat <- sweep(-mu_mat, 2L, z_oos, "+")
  ll_s <- -0.5 * M * log(2 * pi * draws_ar$sigma2) - 0.5 * rowSums(res_mat^2) / draws_ar$sigma2 + lj_oos
  mx <- max(ll_s)
  mc_ar <- mx + log(mean(exp(ll_s - mx)))
  testthat::expect_lt(abs(exact_ar - mc_ar), 0.02)

  # 2) Softplus NIG Velocity-SETAR(2,1,2)
  orders <- c(2L, 1L, 2L)
  priors <- lapply(orders, nig_prior, n_xreg = 0L)
  post_setar <- fit_nig_velocity_setar(
    response = resp_all[tr],
    lags = lags_all[tr, ],
    orders = orders,
    priors = priors,
    transformation = "softplus",
    scale = sc
  )
  reg_oos <- velocity_regime((lags_all[oos, 1L] - lags_all[oos, 4L]) / 15)
  exact_setar <- lj_oos
  for (r in 1:3) {
    idx <- which(reg_oos == r)
    if (length(idx)) {
      pr <- post_setar$regimes[[r]]
      X_r <- cbind(1, l_oos[idx, seq_len(orders[r]), drop = FALSE])
      r_r <- z_oos[idx] - as.vector(X_r %*% pr$m)
      W_r <- backsolve(pr$R, t(X_r), transpose = TRUE)
      exact_setar <- exact_setar + nig_msap_block_lpd(r_r, W_r, pr$a, pr$b)
    }
  }

  draws_by_r <- lapply(post_setar$regimes, draw_nig_posterior, nsim = 50000L, seed = 202L)
  ll_setar <- rep(lj_oos, 50000L)
  for (r in 1:3) {
    idx <- which(reg_oos == r)
    if (length(idx)) {
      dr <- draws_by_r[[r]]
      X_r <- cbind(1, l_oos[idx, seq_len(orders[r]), drop = FALSE])
      mu_r <- dr$beta %*% t(X_r)
      res_r <- sweep(-mu_r, 2L, z_oos[idx], "+")
      ll_setar <- ll_setar - 0.5 * length(idx) * log(2 * pi * dr$sigma2) - 0.5 * rowSums(res_r^2) / dr$sigma2
    }
  }
  mx_s <- max(ll_setar)
  mc_setar <- mx_s + log(mean(exp(ll_setar - mx_s)))
  testthat::expect_lt(abs(exact_setar - mc_setar), 0.02)
})

testthat::test_that("Classical AR chain-rule M=12-SAP matches exact 12D Multivariate Normal joint log-density", {
  set.seed(20261213L)
  p <- 4L
  M <- 12L
  n_tot <- 250L
  y <- 140 + as.numeric(stats::arima.sim(list(ar = c(0.8, -0.2, 0.1, -0.05)), n = n_tot, sd = 6))
  y <- pmax(y, 50)
  lags_all <- embed(y, p + 1L)[, -1L]
  resp_all <- y[(p + 1L):n_tot]
  tr <- 1:180
  oos <- 181:(180 + M)
  sc <- 50

  z_tr <- transform_glucose(resp_all[tr], "softplus", sc)
  l_tr <- transform_glucose(lags_all[tr, ], "softplus", sc)
  fit <- fit_gaussian_ar(z_tr, l_tr)

  z_oos <- transform_glucose(resp_all[oos], "softplus", sc)
  l_oos <- transform_glucose(lags_all[oos, ], "softplus", sc)
  lj_oos <- glucose_log_jacobian(resp_all[oos], "softplus", sc)

  mu_chain <- fit$coef[1L] + as.vector(l_oos %*% fit$coef[1L + seq_len(p)])
  chain_lpd <- sum(stats::dnorm(z_oos, mean = mu_chain, sd = sqrt(fit$sigma2), log = TRUE) + lj_oos)

  # Exact 12D joint distribution of z_{t+1:t+12} | z_{1:t}
  c0 <- fit$coef[1L]
  phi <- fit$coef[1L + seq_len(p)]
  psi <- numeric(M)
  psi[1L] <- 1
  for (h in 2:M) {
    j <- seq_len(min(p, h - 1L))
    psi[h] <- sum(phi[j] * psi[h - j])
  }
  A <- matrix(0, M, M)
  for (h in seq_len(M)) {
    for (k in seq_len(h)) {
      A[h, k] <- psi[h - k + 1L]
    }
  }
  Sigma <- fit$sigma2 * tcrossprod(A)
  fc <- forecast_gaussian_ar(fit, matrix(l_oos[1L, ], nrow = 1L), horizons = seq_len(M))
  mu_joint <- as.vector(fc$mean)
  chol_S <- chol(Sigma)
  sol <- backsolve(chol_S, z_oos - mu_joint, transpose = TRUE)
  mvn_lpd <- -0.5 * M * log(2 * pi) - sum(log(diag(chol_S))) - 0.5 * sum(sol^2) + sum(lj_oos)

  testthat::expect_lt(abs(chain_lpd - mvn_lpd), 1e-10)
})

testthat::test_that("Classical ARMA M=12-SAP sequential innovation filtering matches gaussian_arma_innovations", {
  set.seed(20261214L)
  M <- 12L
  n_tot <- 260L
  y <- 135 + as.numeric(stats::arima.sim(list(ar = c(0.6, -0.1), ma = c(0.35, 0.15)), n = n_tot, sd = 5))
  y <- pmax(y, 50)
  sc <- 50

  for (spec_pair in list(list(p = 0L, q = 1L), list(p = 2L, q = 2L))) {
    p <- spec_pair$p
    q <- spec_pair$q
    max_lag <- max(1L, p)
    lags_full <- embed(y, max_lag + 1L)[, -1L, drop = FALSE]
    lags_mat <- if (p > 0L) lags_full[, seq_len(p), drop = FALSE] else matrix(numeric(), nrow = nrow(lags_full), ncol = 0L)
    resp <- y[(max_lag + 1L):n_tot]
    z <- transform_glucose(resp, "softplus", sc)
    lz <- if (p > 0L) transform_glucose(lags_mat, "softplus", sc) else lags_mat

    tr <- 1:180
    oos <- 181:(180 + M)
    seg <- rep(1L, length(resp))

    fit <- fit_gaussian_arma(z[tr], lz[tr, , drop = FALSE], segment = seg[tr], q = q)
    all_innov <- gaussian_arma_innovations(fit, z[1:(180 + M)], lz[1:(180 + M), , drop = FALSE], segment = seg[1:(180 + M)])
    lj_oos <- glucose_log_jacobian(resp[oos], "softplus", sc)
    expected_lpd <- sum(stats::dnorm(all_innov[oos], mean = 0, sd = sqrt(fit$sigma2), log = TRUE) + lj_oos)

    # Sequential filtering matching score_msap_classical_arma
    pre_innov <- gaussian_arma_innovations(fit, z[tr], lz[tr, , drop = FALSE], segment = seg[tr])
    state <- matrix(pre_innov[180L - seq_len(q) + 1L], nrow = 1L, ncol = q)
    c0 <- fit$coef[1L]
    phi <- if (p > 0L) fit$coef[1L + seq_len(p)] else numeric()
    theta <- fit$coef[1L + p + seq_len(q)]
    seq_lpd <- 0
    for (h in seq_len(M)) {
      idx_h <- 180L + h
      mu_h <- c0 + as.vector(state %*% theta)
      if (p > 0L) mu_h <- mu_h + sum(lz[idx_h, ] * phi)
      e_h <- z[idx_h] - mu_h
      seq_lpd <- seq_lpd + stats::dnorm(e_h, mean = 0, sd = sqrt(fit$sigma2), log = TRUE) + lj_oos[h]
      if (q == 1L) {
        state[1L, 1L] <- e_h
      } else {
        state <- cbind(e_h, state[, seq_len(q - 1L), drop = FALSE])
      }
    }
    testthat::expect_lt(abs(seq_lpd - expected_lpd), 1e-10)
  }
})
