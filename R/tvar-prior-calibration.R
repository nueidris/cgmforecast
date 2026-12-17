# Prior predictive calibration on frozen initial-prefix histories only.
pacf_to_ar <- function(kappa) {
  phi <- numeric()
  for (k in seq_along(kappa)) {
    if (k == 1L) {
      phi <- kappa[k]
    } else {
      phi <- c(phi - kappa[k] * rev(phi), kappa[k])
    }
  }
  phi
}

calibrate_tvar_prior <- function(prep, n_draws = 4000L, seed = 20261213L) {
  design <- prep$context$design
  initial <- which(design$tranche == 0L)
  stopifnot(length(initial) == 60912L)
  glucose <- design$response[initial]
  center <- mean(glucose)
  scale <- stats::sd(glucose)
  stopifnot(is.finite(scale), scale > 0)
  y <- (design$response[initial] - center) / scale
  lag <- (design$lags[initial, , drop = FALSE] - center) / scale
  pacf1 <- max(-0.995, min(0.995, unname(coef(lm(y ~ lag[, 1]))[2])))
  history <- design$lags[initial, , drop = FALSE]
  change30 <- history[, 1] - history[, 7]
  quiet <- history[, 1] >= 90 & history[, 1] <= 160 & abs(change30) <= 10
  excursion <- history[, 1] < 70 | history[, 1] > 180 | abs(change30) >= 30
  groups <- list(quiet = which(quiet), excursion = which(excursion))
  stopifnot(all(lengths(groups) > 0))
  set.seed(seed)
  priors <- list()
  results <- list()
  for (p in c(1L, 6L)) {
    fit <- lm.fit(cbind(1, lag[, seq_len(p), drop = FALSE]), y)
    sigma0 <- sqrt(mean(fit$residuals^2))
    for (family in c("original", "tighter")) {
      pacf_sd <- if (family == "original") {
        c(0.45, if (p > 1L) 0.25 / sqrt(seq_len(p - 1L)))
      } else {
        c(0.18, if (p > 1L) 0.12 / sqrt(seq_len(p - 1L)))
      }
      intercept_sd <- if (family == "original") 0.10 else 0.02
      sigma_log_sd <- if (family == "original") log(2) else 0.35
      for (s_scale in c(0, 0.02, 0.05, 0.10)) {
        priors[[length(priors) + 1L]] <- data.frame(
          order = p,
          family = family,
          s_halfnormal_scale = s_scale,
          intercept_mean = 0,
          intercept_sd = intercept_sd,
          log_sigma_mean = log(sigma0),
          log_sigma_sd = sigma_log_sd,
          log_half_life_minutes_mean = log(120),
          log_half_life_sd = log(2),
          pacf1_atanh_mean = atanh(pacf1),
          pacf_atanh_sds = paste(pacf_sd, collapse = ";"),
          higher_pacf_atanh_mean = 0,
          coefficient_state_sd = "s/sqrt(p)",
          shock_sd_at_median_s_and_half_life = qnorm(0.75) *
            s_scale /
            sqrt(p) *
            sqrt(1 - exp(-2 * log(2) * 5 / 120)),
          center = center,
          scale = scale,
          seed = seed
        )
        for (group in names(groups)) {
          n_bad <- n_extreme <- n_outside <- 0L
          for (i in seq_len(n_draws)) {
            h <- (history[sample(groups[[group]], 1L), seq_len(p)] - center) /
              scale
            z <- stats::rnorm(p, c(atanh(pacf1), rep(0, p - 1L)), pacf_sd)
            phi <- pacf_to_ar(tanh(z))
            intercept <- stats::rnorm(1, 0, intercept_sd)
            sigma <- exp(stats::rnorm(1, log(sigma0), sigma_log_sd))
            half_life <- exp(stats::rnorm(1, log(120), log(2)))
            rho <- exp(-log(2) * 5 / half_life)
            tau <- abs(stats::rnorm(1, 0, s_scale)) / sqrt(p)
            b <- stats::rnorm(p, 0, tau)
            values <- numeric(12L)
            for (t in seq_len(12L)) {
              b <- rho * b + stats::rnorm(p, 0, tau * sqrt(1 - rho^2))
              next_z <- intercept +
                sum(h * (phi + b)) +
                stats::rnorm(1, 0, sigma)
              values[t] <- center + scale * next_z
              h <- c(next_z, head(h, p - 1L))
            }
            bad <- any(!is.finite(values))
            n_bad <- n_bad + bad
            n_extreme <- n_extreme + (bad || any(values < 40 | values > 400))
            n_outside <- n_outside + (bad || any(values < 70 | values > 180))
          }
          results[[length(results) + 1L]] <- data.frame(
            order = p,
            family = family,
            s_halfnormal_scale = s_scale,
            history_class = group,
            available_histories = length(groups[[group]]),
            simulations = n_draws,
            nonfinite_rate = n_bad / n_draws,
            extreme_rate = n_extreme / n_draws,
            outside_70_180_rate = n_outside / n_draws,
            guardrail_pass = n_bad / n_draws <= 0.01 &&
              n_extreme / n_draws <= 0.10
          )
        }
      }
    }
  }
  list(priors = do.call(rbind, priors), results = do.call(rbind, results))
}
