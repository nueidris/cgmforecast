#' Weighted multi-step Rao-Blackwellized forecasts for Bayesian AR-HMM draws
#'
#' @param draws Posterior draw list containing `beta` (`[nsim, p + 1, K]`),
#'   `sigma` (`[nsim, K]`), `P` (`[nsim, K, K]`), `pi0`, and optional `seed`.
#' @param weights Optional non-negative PSIS importance weights of length `nsim`.
#' @param history Numeric matrix of original-scale glucose lags (`origins x >= p`), newest first.
#' @param filt_probs Numeric 3D array (`origins x nsim x K`) of posterior state filtering
#'   probabilities at each validation origin.
#' @param horizons Strictly increasing positive integer forecast steps.
#' @param observed Optional numeric matrix of realized glucose (`mg/dL`, `origins x length(horizons)`).
#' @param transformation Working glucose scale (`"identity"` or `"softplus"`).
#' @param scale Frozen softplus scale parameter when `transformation == "softplus"`, else `NULL`.
#' @param levels Distinct central prediction interval probabilities in `(0, 1)`,
#'   or `numeric(0)` to compute scores without interval bounds.
#' @return A list with `mean`, `scores`, `divergent`, `nsim`, and `seed`.
#' @export
forecast_weighted_bayesian_arhmm <- function(
  draws,
  weights = NULL,
  history,
  filt_probs,
  horizons = c(3L, 6L, 9L, 12L),
  observed = NULL,
  transformation = c("identity", "softplus"),
  scale = NULL,
  levels = c(0.8, 0.95)
) {
  call <- rlang::caller_env()
  transformation <- check_bayesian_transformation(transformation, call = call)
  check_glucose_scale(transformation, scale)

  if (
    !is.list(draws) ||
      !is.array(draws$beta) ||
      length(dim(draws$beta)) != 3L ||
      !is.matrix(draws$sigma) ||
      !is.array(draws$P) ||
      length(dim(draws$P)) != 3L
  ) {
    cli::cli_abort(
      "{.arg draws} must contain finite arrays {.field beta}, {.field sigma}, and {.field P}.",
      call = call
    )
  }

  nsim_orig <- dim(draws$beta)[1L]
  p <- dim(draws$beta)[2L] - 1L
  k <- dim(draws$beta)[3L]
  n_origins <- nrow(history)
  horizons <- sort(as.integer(horizons))

  if (p < 1L) {
    cli::cli_abort("AR-HMM requires lag order {.val p >= 1}.", call = call)
  }
  if (ncol(history) < p || any(!is.finite(history[, seq_len(p), drop = FALSE]))) {
    cli::cli_abort("{.arg history} must have at least {.val {p}} finite columns.", call = call)
  }
  if (
    !is.array(filt_probs) ||
      length(dim(filt_probs)) != 3L ||
      !identical(as.integer(dim(filt_probs)), as.integer(c(n_origins, nsim_orig, k))) ||
      any(!is.finite(filt_probs))
  ) {
    cli::cli_abort(
      "{.arg filt_probs} must be a finite {.val {n_origins}} x {.val {nsim_orig}} x {.val {k}} array.",
      call = call
    )
  }

  norm_w <- if (is.null(weights)) {
    NULL
  } else {
    check_probability_weights(weights, n = nsim_orig, call = call)
  }
  if (is.null(norm_w)) {
    active <- seq_len(nsim_orig)
    w_active <- rep(1 / nsim_orig, nsim_orig)
  } else {
    active <- which(norm_w > 0)
    w_active <- norm_w[active] / sum(norm_w[active])
  }

  hist_z <- transform_glucose(
    history[, seq_len(p), drop = FALSE],
    transformation,
    scale
  )
  storage.mode(hist_z) <- "double"

  fp_flat <- as.numeric(aperm(filt_probs[, active, , drop = FALSE], c(3L, 2L, 1L)))
  beta_flat <- as.numeric(aperm(draws$beta[active, , , drop = FALSE], c(2L, 3L, 1L)))
  sig_flat <- as.numeric(t(draws$sigma[active, , drop = FALSE]))
  p_flat <- as.numeric(aperm(draws$P[active, , , drop = FALSE], c(3L, 2L, 1L)))

  has_obs <- !is.null(observed)
  if (has_obs) {
    if (!is.matrix(observed) || nrow(observed) != n_origins || ncol(observed) != length(horizons)) {
      cli::cli_abort("{.arg observed} dimensions must match origins x horizons.", call = call)
    }
    obs_y <- observed
    storage.mode(obs_y) <- "double"
    obs_z <- transform_glucose(obs_y, transformation, scale)
    obs_jac <- glucose_log_jacobian(obs_y, transformation, scale)
    z70 <- transform_glucose(70, transformation, scale)
    z180 <- transform_glucose(180, transformation, scale)
  } else {
    obs_y <- matrix(numeric(), nrow = 0L, ncol = 0L)
    obs_z <- matrix(numeric(), nrow = 0L, ncol = 0L)
    obs_jac <- matrix(numeric(), nrow = 0L, ncol = 0L)
    z70 <- 70
    z180 <- 180
  }

  suffix <- if (identical(levels, numeric(0))) {
    character()
  } else {
    check_gaussian_scoring(1, 1, 1, levels)
  }
  probs <- c((1 - levels) / 2, (1 + levels) / 2)
  qprobs <- stats::qnorm(probs)
  is_sp <- identical(transformation, "softplus")
  sc_val <- if (is_sp) as.numeric(scale) else 1.0

  res <- cpp_arhmm_forecast_score_batch(
    hist_z = hist_z,
    filt_probs = fp_flat,
    draw_weights = as.numeric(w_active),
    beta = beta_flat,
    sigma = sig_flat,
    p_trans = p_flat,
    horizons = horizons,
    is_softplus = is_sp,
    scale = sc_val,
    has_obs = has_obs,
    obs_y = obs_y,
    obs_z = obs_z,
    obs_jac = obs_jac,
    z70 = z70,
    z180 = z180,
    probs = probs,
    qprobs = qprobs
  )

  means <- res$mean
  colnames(means) <- as.character(horizons)

  if (!has_obs) {
    return(list(
      mean = means,
      scores = NULL,
      divergent = any(!is.finite(means)),
      nsim = nsim_orig,
      seed = draws$seed
    ))
  }

  scores <- data.frame(
    origin_index = rep(seq_len(n_origins), times = length(horizons)),
    horizon_steps = rep(horizons, each = n_origins),
    nlpd = res$nlpd,
    me = res$me,
    mae = res$mae,
    mse = res$mse,
    gmse = res$gmse,
    pit = res$pit,
    p_low = res$p_low,
    p_high = res$p_high,
    brier_low = res$brier_low,
    brier_high = res$brier_high
  )
  n_levels <- length(levels)
  obs_vec <- as.numeric(obs_y)
  for (l_idx in seq_len(n_levels)) {
    lower <- res$quantiles[, l_idx]
    upper <- res$quantiles[, l_idx + n_levels]
    scores[[paste0("lower_", suffix[l_idx])]] <- lower
    scores[[paste0("upper_", suffix[l_idx])]] <- upper
    scores[[paste0("picp_", suffix[l_idx])]] <- as.numeric(
      obs_vec >= lower & obs_vec <= upper
    )
    scores[[paste0("mpiw_", suffix[l_idx])]] <- upper - lower
  }

  list(
    mean = means,
    scores = scores,
    divergent = any(!is.finite(means)) || any(!is.finite(scores$nlpd)),
    nsim = nsim_orig,
    seed = draws$seed
  )
}
