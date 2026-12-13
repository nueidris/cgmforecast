test_that("filter_arhmm_draws_fp64 matches naive R filter across segments and single-row steps", {
  skip_if_not_installed("reticulate")
  skip_if_not_installed("tensorflow")
  skip_if_not_installed("greta")

  set.seed(101)
  n <- 180L
  p <- 2L
  k <- 3L
  s_draws <- 4L
  segment <- c(rep(1L, 70L), rep(2L, 60L), rep(3L, 50L))
  lags <- matrix(rnorm(n * p, sd = 12), nrow = n, ncol = p)
  response <- 115 + 0.7 * lags[, 1L] - 0.1 * lags[, 2L] + rnorm(n, sd = 4)
  log_jac <- rnorm(n, mean = -0.02, sd = 0.005)

  beta <- array(rnorm(s_draws * (p + 1L) * k, sd = 0.3), dim = c(s_draws, p + 1L, k))
  beta[, 1L, ] <- 40 + rnorm(s_draws * k, sd = 5)
  sigma <- matrix(rep(c(1.5, 4.0, 9.5), each = s_draws), nrow = s_draws, ncol = k)
  p_base <- matrix(c(0.88, 0.08, 0.04, 0.06, 0.84, 0.10, 0.05, 0.15, 0.80), nrow = k, byrow = TRUE)
  p_arr <- array(0, dim = c(s_draws, k, k))
  for (s in seq_len(s_draws)) p_arr[s, , ] <- p_base
  pi0 <- matrix(rep(c(0.6, 0.25, 0.15), each = s_draws), nrow = s_draws, ncol = k)
  draws <- list(beta = beta, sigma = sigma, P = p_arr, pi0 = pi0)

  naive_filter <- function() {
    step_ll <- matrix(0, nrow = n, ncol = s_draws)
    filt <- array(0, dim = c(n, s_draws, k))
    x_mat <- cbind(1, lags)
    for (s in seq_len(s_draws)) {
      for (sid in unique(segment)) {
        idx <- which(segment == sid)
        alpha <- NULL
        for (pos in seq_along(idx)) {
          t <- idx[pos]
          pred <- if (pos == 1L) pi0[s, ] else as.numeric(alpha %*% p_arr[s, , ])
          mu_k <- as.numeric(x_mat[t, ] %*% beta[s, , ])
          log_emit <- stats::dnorm(response[t], mu_k, sigma[s, ], log = TRUE) + log_jac[t]
          lj <- log(pred) + log_emit
          m_lj <- max(lj)
          ll <- m_lj + log(sum(exp(lj - m_lj)))
          step_ll[t, s] <- ll
          alpha <- exp(lj - ll)
          filt[t, s, ] <- alpha
        }
      }
    }
    list(step_ll = step_ll, filt = filt)
  }

  ref <- naive_filter()
  eval_idx <- c(1L, 70L, 71L, 129L, 130L, 180L)
  res_full <- filter_arhmm_draws_fp64(
    response = response,
    lags = lags,
    segment = segment,
    rows = seq_len(n),
    draws = draws,
    log_jac = log_jac,
    eval_rows = eval_idx
  )
  expect_lt(max(abs(res_full$step_log_lik - ref$step_ll)), 1e-11)
  expect_lt(max(abs(res_full$eval_filt_probs - ref$filt[eval_idx, , , drop = FALSE])), 1e-12)

  # Multi-step increment including single-row segment run
  r1 <- filter_arhmm_draws_fp64(
    response, lags, segment, rows = 1:100, draws = draws, log_jac = log_jac
  )
  r2 <- filter_arhmm_draws_fp64(
    response, lags, segment, rows = 101L, draws = draws, log_jac = log_jac,
    eval_rows = 101L, init_tail = r1$tail
  )
  r3 <- filter_arhmm_draws_fp64(
    response, lags, segment, rows = 102:180, draws = draws, log_jac = log_jac,
    eval_rows = c(130L, 180L), init_tail = r2$tail
  )
  inc_ll <- rbind(r1$step_log_lik, r2$step_log_lik, r3$step_log_lik)
  expect_lt(max(abs(inc_ll - res_full$step_log_lik)), 1e-12)
  expect_lt(max(abs(r2$eval_filt_probs[1L, , ] - ref$filt[101L, , ])), 1e-12)
  expect_lt(max(abs(r3$eval_filt_probs[2L, , ] - ref$filt[180L, , ])), 1e-12)
})

test_that("ar_hmm_loglik_tf autodiff matches central finite differences under stop_gradient", {
  skip_if_not_installed("reticulate")
  skip_if_not_installed("tensorflow")
  skip_if_not_installed("greta")

  py_mod <- load_arhmm_python_module(1350L)
  tf <- tensorflow::tf

  set.seed(202)
  n <- 60L
  d <- 3L
  k <- 2L
  x <- matrix(rnorm(n * d), nrow = n, ncol = d)
  y <- rnorm(n, mean = 10, sd = 2)
  runs <- arhmm_segment_runs_zero(c(rep(1L, 35L), rep(2L, 25L)))
  consts64 <- py_mod$build_ar_hmm_constants(
    y, x, runs$seg_starts, runs$seg_ends, log_jac_sum = 0.0, dtype = tf$float64
  )

  bq <- array(rnorm(d * k, sd = 0.5), dim = c(1L, d, k))
  sig <- array(c(1.3, 3.1), dim = c(1L, k))
  p_arr <- array(c(0.9, 0.15, 0.1, 0.85), dim = c(1L, k, k))
  pi0 <- array(c(0.65, 0.35), dim = c(1L, k))

  "%as%" <- reticulate::"%as%"
  eval_ll_grad <- function(bq_in) {
    t_bq <- tf$Variable(bq_in, dtype = tf$float64)
    t_sig <- tf$constant(sig, dtype = tf$float64)
    t_p <- tf$constant(p_arr, dtype = tf$float64)
    t_pi0 <- tf$constant(pi0, dtype = tf$float64)
    with(tf$GradientTape() %as% tape, {
      ll <- py_mod$ar_hmm_loglik_tf(t_bq, t_sig, t_p, t_pi0, consts64)
    })
    g <- tape$gradient(ll, t_bq)
    list(ll = as.numeric(ll$numpy()), grad = as.array(g$numpy()))
  }

  ad <- eval_ll_grad(bq)
  eps <- 1e-6
  fd <- bq * 0
  for (i in seq_len(d)) {
    for (j in seq_len(k)) {
      bp <- bq; bp[1L, i, j] <- bp[1L, i, j] + eps
      bm <- bq; bm[1L, i, j] <- bm[1L, i, j] - eps
      fd[1L, i, j] <- (eval_ll_grad(bp)$ll - eval_ll_grad(bm)$ll) / (2 * eps)
    }
  }
  expect_lt(max(abs(ad$grad - fd)), 1e-6)
})

test_that("forecast_weighted_bayesian_arhmm matches exact h=1 mixture and h=3,6 trajectories", {
  set.seed(303)
  m_orig <- 6L
  s_draws <- 5L
  p <- 3L
  k <- 3L

  history <- matrix(runif(m_orig * p, 95, 165), nrow = m_orig, ncol = p)
  obs_h1 <- matrix(runif(m_orig, 100, 160), nrow = m_orig, ncol = 1L)
  w_draw <- c(0.1, 0.25, 0.15, 0.3, 0.2)

  beta <- array(0, dim = c(s_draws, p + 1L, k))
  beta[, 1L, ] <- rep(c(5, 15, -10), each = s_draws)
  beta[, 2L, ] <- rep(c(0.85, 0.75, 0.90), each = s_draws)
  beta[, 3L, ] <- rep(c(0.10, 0.12, 0.05), each = s_draws)
  beta[, 4L, ] <- rep(c(-0.02, 0.01, -0.03), each = s_draws)
  sigma <- matrix(rep(c(1.8, 4.2, 8.5), each = s_draws), nrow = s_draws, ncol = k)

  p_mat <- matrix(c(0.85, 0.10, 0.05, 0.08, 0.80, 0.12, 0.04, 0.16, 0.80), nrow = k, byrow = TRUE)
  p_arr <- array(0, dim = c(s_draws, k, k))
  for (s in seq_len(s_draws)) p_arr[s, , ] <- p_mat

  filt_probs <- array(runif(m_orig * s_draws * k), dim = c(m_orig, s_draws, k))
  for (m in seq_len(m_orig)) {
    for (s in seq_len(s_draws)) {
      filt_probs[m, s, ] <- filt_probs[m, s, ] / sum(filt_probs[m, s, ])
    }
  }
  draws <- list(beta = beta, sigma = sigma, P = p_arr, pi0 = matrix(1 / k, s_draws, k), seed = 1L)

  # Test h=1 exact S*K mixture parity for both identity and softplus
  for (tr in c("identity", "softplus")) {
    sc <- if (tr == "softplus") 64.0 else NULL
    fc1 <- forecast_weighted_bayesian_arhmm(
      draws = draws,
      weights = w_draw,
      history = history,
      filt_probs = filt_probs,
      horizons = 1L,
      observed = obs_h1,
      transformation = tr,
      scale = sc
    )

    hist_z <- transform_glucose(history, tr, sc)
    obs_z <- transform_glucose(obs_h1, tr, sc)
    obs_jac <- glucose_log_jacobian(obs_h1, tr, sc)
    z70 <- transform_glucose(70, tr, sc)
    z180 <- transform_glucose(180, tr, sc)

    mu_mix <- matrix(0, nrow = m_orig, ncol = s_draws * k)
    sd_mix <- matrix(0, nrow = m_orig, ncol = s_draws * k)
    w_mix <- matrix(0, nrow = m_orig, ncol = s_draws * k)
    for (m in seq_len(m_orig)) {
      idx <- 1L
      for (s in seq_len(s_draws)) {
        p1 <- as.numeric(filt_probs[m, s, ] %*% p_arr[s, , ])
        for (j in seq_len(k)) {
          mu_mix[m, idx] <- beta[s, 1L, j] + sum(beta[s, 1L + seq_len(p), j] * hist_z[m, ])
          sd_mix[m, idx] <- sigma[s, j]
          w_mix[m, idx] <- w_draw[s] * p1[j]
          idx <- idx + 1L
        }
      }
    }

    for (m in seq_len(m_orig)) {
      ref_pt <- if (tr == "identity") {
        sum(w_mix[m, ] * mu_mix[m, ])
      } else {
        sum(w_mix[m, ] * softplus_gaussian_mean_vec(mu_mix[m, ], sd_mix[m, ], sc))
      }
      ld <- stats::dnorm(obs_z[m, 1L], mu_mix[m, ], sd_mix[m, ], log = TRUE)
      ml <- max(log(w_mix[m, ]) + ld)
      ref_nlpd <- -(obs_jac[m, 1L] + ml + log(sum(exp(log(w_mix[m, ]) + ld - ml))))
      ref_pit <- sum(w_mix[m, ] * stats::pnorm((obs_z[m, 1L] - mu_mix[m, ]) / sd_mix[m, ]))
      z_lo80 <- transform_glucose(fc1$scores$lower_80[m], tr, sc)
      z_hi95 <- transform_glucose(fc1$scores$upper_95[m], tr, sc)
      cdf_lo80 <- sum(w_mix[m, ] * stats::pnorm((z_lo80 - mu_mix[m, ]) / sd_mix[m, ]))
      cdf_hi95 <- sum(w_mix[m, ] * stats::pnorm((z_hi95 - mu_mix[m, ]) / sd_mix[m, ]))
      expect_lt(abs(fc1$mean[m, 1L] - ref_pt), 1e-10)
      expect_lt(abs(fc1$scores$nlpd[m] - ref_nlpd), 1e-10)
      expect_lt(abs(fc1$scores$pit[m] - ref_pit), 1e-10)
      expect_lt(abs(cdf_lo80 - 0.10), 1e-10)
      expect_lt(abs(cdf_hi95 - 0.975), 1e-10)
    }
  }

  # Test h=3,6 trajectory collapse when all K regimes share identical parameters (vs exact ARMA forecast)
  beta_eq <- beta
  for (j in 2:k) beta_eq[, , j] <- beta[, , 1L]
  sig_eq <- matrix(sigma[, 1L], nrow = s_draws, ncol = k)
  draws_eq <- list(beta = beta_eq, sigma = sig_eq, P = p_arr, pi0 = draws$pi0, seed = 1L)
  arma_draws <- list(
    alpha = beta_eq[, , 1L, drop = TRUE],
    theta = matrix(0, nrow = s_draws, ncol = 1L),
    sigma2 = sig_eq[, 1L]^2,
    seed = 1L
  )
  obs_36 <- matrix(runif(m_orig * 2L, 100, 150), nrow = m_orig, ncol = 2L)
  fc_hmm_eq <- forecast_weighted_bayesian_arhmm(
    draws = draws_eq, weights = w_draw, history = history, filt_probs = filt_probs,
    horizons = c(3L, 6L), observed = obs_36, transformation = "identity"
  )
  fc_arma_ref <- forecast_weighted_gaussian_arma(
    draws = arma_draws, weights = w_draw, history = history,
    innovation_history = array(0, dim = c(m_orig, 1L, s_draws)),
    horizons = c(3L, 6L), observed = obs_36, transformation = "identity"
  )
  ord_ref <- order(fc_arma_ref$scores$horizon_steps, fc_arma_ref$scores$origin_index)
  expect_lt(max(abs(fc_hmm_eq$mean - fc_arma_ref$mean)), 1e-10)
  expect_lt(max(abs(fc_hmm_eq$scores$nlpd - fc_arma_ref$scores$nlpd[ord_ref])), 1e-10)

  # Test h=3,6 decoupled K-mixture exactness when P = I_K
  p_id <- array(0, dim = c(s_draws, k, k))
  for (s in seq_len(s_draws)) p_id[s, , ] <- diag(k)
  draws_dec <- list(beta = beta, sigma = sigma, P = p_id, pi0 = draws$pi0, seed = 1L)
  fc_dec <- forecast_weighted_bayesian_arhmm(
    draws = draws_dec, weights = w_draw, history = history, filt_probs = filt_probs,
    horizons = c(3L, 6L), observed = obs_36, transformation = "identity"
  )
  # Analytical trajectory per (s, k)
  cum_psi2 <- lapply(seq_len(k), function(j) {
    arma_impulse_cum_psi2(beta[, 1L + seq_len(p), j], matrix(0, s_draws, 1L), 6L)[, c(3L, 6L), drop = FALSE]
  })
  for (m in seq_len(m_orig)) {
    for (hi in 1:2) {
      h_step <- c(3L, 6L)[hi]
      ref_mean <- 0
      for (s in seq_len(s_draws)) {
        for (j in seq_len(k)) {
          buf <- history[m, ]
          for (step in seq_len(h_step)) {
            y_next <- beta[s, 1L, j] + sum(beta[s, 1L + seq_len(p), j] * buf)
            buf <- c(y_next, buf[-p])
          }
          ref_mean <- ref_mean + w_draw[s] * filt_probs[m, s, j] * buf[1L]
        }
      }
      expect_lt(abs(fc_dec$mean[m, hi] - ref_mean), 1e-10)
    }
  }
})

test_that("1-model end-to-end GPU AR-HMM fit, PSIS update, and Rao-Blackwellized forecast run", {
  skip_if_not_installed("reticulate")
  skip_if_not_installed("tensorflow")
  skip_if_not_installed("greta")
  skip_if_not_installed("posterior")
  skip_if_not_installed("loo")

  set.seed(404)
  n <- 300L
  segment <- c(rep(1L, 180L), rep(2L, 120L))
  y <- numeric(n)
  z <- 1L
  for (t in 3:n) {
    if (t == 181L) z <- 1L else z <- if (runif(1L) < 0.9) z else (3L - z)
    mu <- if (z == 1L) 10 + 0.85 * y[t - 1L] + 0.05 * y[t - 2L] else 20 + 0.70 * y[t - 1L]
    y[t] <- mu + rnorm(1L, sd = if (z == 1L) 1.5 else 5.0)
  }
  idx <- which(segment == 1L & seq_len(n) > 2L | segment == 2L & seq_len(n) > 182L)
  lags <- cbind(y[idx - 1L], y[idx - 2L])
  resp <- y[idx]
  seg <- segment[idx]

  train1 <- which(seg == 1L)
  new2 <- which(seg == 2L & seq_along(idx) <= length(train1) + 40L)
  train2 <- c(train1, new2)

  settings <- list(
    gpu_memory_limit_mib = 1350L,
    chains = 2L,
    num_burnin = 50L,
    num_results = 60L,
    num_leapfrog_steps = 8L,
    map_restarts = 2L
  )

  fit <- fit_bayesian_arhmm_greta(
    response = resp[train1],
    lags = lags[train1, , drop = FALSE],
    segment = seg[train1],
    regimes = 2L,
    settings = settings,
    seed = 99L
  )
  expect_true(all(is.finite(fit$draws$beta)))
  expect_true(all(fit$draws$sigma[, 1L] < fit$draws$sigma[, 2L]))
  expect_lt(max(abs(apply(fit$draws$P, c(1L, 2L), sum) - 1)), 1e-6)
  expect_gt(fit$diagnostics$accept_rate, 0.2)

  tail1 <- filter_arhmm_draws_fp64(
    response = resp, lags = lags, segment = seg, rows = train1, draws = fit$draws
  )
  st <- psis_arhmm_init(fit$draws, fit$chain_id, tail1$tail, fit$x_map, fit$diagnostics)
  upd <- psis_arhmm_update_stage(
    state = st, response = resp, lags = lags, segment = seg, log_jac = numeric(length(resp)),
    new_rows = new2, train_rows = train2, regimes = 2L, settings = settings,
    stage_number = 2L, stage_seed = 100L, k_threshold = 0.7
  )
  expect_true(is.finite(upd$pareto_k_trigger))

  orig_rows <- c(tail(train2, 1L) + 1L, tail(train2, 1L) + 4L)
  fp <- extract_arhmm_origin_filt_probs(
    response = resp, lags = lags, segment = seg,
    origin_design_rows = orig_rows, draws = upd$state$draws,
    train_tail = upd$state$train_tail
  )
  fc <- forecast_weighted_bayesian_arhmm(
    draws = upd$state$draws,
    weights = upd$state$weights,
    history = cbind(resp[orig_rows], lags[orig_rows, 1L]),
    filt_probs = fp,
    horizons = c(3L, 6L),
    observed = matrix(110, nrow = length(orig_rows), ncol = 2L),
    transformation = "identity"
  )
  expect_false(fc$divergent)
  expect_true(all(is.finite(fc$scores$nlpd)))
  expect_true(all(is.finite(fc$scores$gmse)))
})
