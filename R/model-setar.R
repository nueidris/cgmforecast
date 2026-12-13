#' Fit pooled conditional velocity-SETAR/X models
#'
#' @param response Finite numeric vector of one-step glucose responses in
#'   mg/dL, strictly positive for `"log"` and `"softplus"`.
#' @param lags Finite numeric matrix of original-scale glucose lags with one
#'   row per response and columns ordered lag 1 through at least
#'   `max(4L, orders)`. Rows must respect participant and contiguous-segment
#'   boundaries.
#' @param orders Integer vector of length 2 or 3 giving the autoregressive orders
#'   `(p1, p2)` (with `p3 = p2` shared for declining and rising regimes, while
#'   estimating independent regime coefficients) or `(p1, p2, p3)` for velocity
#'   regimes 1 (`thresholds[1] <= V <= thresholds[2]`), 2 (`V < thresholds[1]`),
#'   and 3 (`V > thresholds[2]`), each between 1 and 12.
#' @param xreg Optional finite numeric matrix of constructed exogenous inputs
#'   aligned to each response at time `t` as `X[t-1]`.
#' @inheritParams transform_glucose
#' @param stability_policy `"allow"` retains locally nonstationary regime fits
#'   while recording `stable` and `spectral_radius`; `"exclude"` marks
#'   fits with any regime spectral radius at least `1 - tolerance` ineligible.
#' @param tolerance Positive QR relative rank tolerance and spectral-radius
#'   stability margin.
#' @param condition_limit Maximum permitted 2-norm condition number of each
#'   regime's centered slope design matrix. Defaults to `1e10`.
#' @param thresholds Length-two increasing velocity regime cutoffs `c(low, high)`
#'   in mg/dL/min (default `c(-2, 2)`).
#' @return A list of class `velocity_setar_fit` containing per-regime fits in
#'   `regimes`, `orders`, `n_xreg`, total and regime sample sizes `n` and
#'   `n_by_regime`, `transformation`, `scale`, `thresholds`, `latent_log_likelihood`,
#'   `log_jacobian`, `log_likelihood`, `eligible`, `failure_reason`,
#'   `stability_policy`, and `condition_limit`.
#' @details Velocity `V[t] = (Y[t-1] - Y[t-4]) / 15` is always computed on the
#'   original mg/dL glucose scale (`lags[, 1]` is `Y[t-1]` for predicting
#'   `Y[t]`, matching origin velocity `(Y[origin] - Y[origin-3]) / 15` for
#'   `Y[origin+1]`). Regression responses and autoregressive lags are
#'   transformed to the working scale, and conditional ML estimation reduces to
#'   independent centered-QR linear regressions within each regime.
#' @export
fit_velocity_setar <- function(
  response,
  lags,
  orders,
  xreg = NULL,
  transformation = c("identity", "log", "softplus"),
  scale = NULL,
  stability_policy = c("allow", "exclude"),
  tolerance = 1e-10,
  condition_limit = 1e10,
  thresholds = c(-2, 2)
) {
  transformation <- match.arg(transformation)
  stability_policy <- match.arg(stability_policy)
  validated <- validate_setar_inputs(
    response = response,
    lags = lags,
    orders = orders,
    xreg = xreg,
    transformation = transformation,
    scale = scale,
    tolerance = tolerance,
    condition_limit = condition_limit,
    thresholds = thresholds
  )
  orders <- validated$orders
  n_xreg <- validated$n_xreg
  regime <- velocity_regime((lags[, 1L] - lags[, 4L]) / 15, thresholds = thresholds)
  regime_idx <- lapply(1:3, function(r) which(regime == r))
  fit_velocity_setar_indexed(
    response = response,
    lags = lags,
    regime_idx = regime_idx,
    orders = orders,
    xreg = xreg,
    n_xreg = n_xreg,
    transformation = transformation,
    scale = scale,
    stability_policy = stability_policy,
    tolerance = tolerance,
    condition_limit = condition_limit,
    thresholds = thresholds
  )
}

#' Profile the softplus scale on an initial velocity-SETAR/X training design
#'
#' @inheritParams fit_velocity_setar
#' @param bounds Positive finite increasing pair on the original mg/dL scale.
#'   Defaults to `0.01` and `10` times the median training response.
#' @param grid_size Number of log-spaced profile evaluations, including both
#'   endpoints.
#' @param flat_tolerance Profile variation at or below this absolute difference
#'   in total log-likelihood is flagged as flat if the grid is fully eligible.
#' @return A list with `scale`, `fit`, `log_likelihood`, `n`, `eligible`,
#'   `failure_reason`, `bounds`, `grid`, `likelihood_range`, `flat`, `boundary`,
#'   `boundary_side`, and `converged`.
#' @export
profile_softplus_setar <- function(
  response,
  lags,
  orders,
  xreg = NULL,
  bounds = NULL,
  stability_policy = c("allow", "exclude"),
  tolerance = 1e-10,
  condition_limit = 1e10,
  grid_size = 25L,
  flat_tolerance = 0.01,
  thresholds = c(-2, 2)
) {
  stability_policy <- match.arg(stability_policy)
  validated <- validate_setar_inputs(
    response = response,
    lags = lags,
    orders = orders,
    xreg = xreg,
    transformation = "softplus",
    scale = 1,
    tolerance = tolerance,
    condition_limit = condition_limit,
    thresholds = thresholds
  )
  orders <- validated$orders
  n_xreg <- validated$n_xreg
  regime <- velocity_regime((lags[, 1L] - lags[, 4L]) / 15, thresholds = thresholds)
  regime_idx <- lapply(1:3, function(r) which(regime == r))
  fit_at_scale <- function(scale) {
    fit_velocity_setar_indexed(
      response = response,
      lags = lags,
      regime_idx = regime_idx,
      orders = orders,
      xreg = xreg,
      n_xreg = n_xreg,
      transformation = "softplus",
      scale = scale,
      stability_policy = stability_policy,
      tolerance = tolerance,
      condition_limit = condition_limit,
      thresholds = thresholds
    )
  }
  profile_softplus_scale(
    response = response,
    fit_at_scale = fit_at_scale,
    bounds = bounds,
    grid_size = grid_size,
    flat_tolerance = flat_tolerance
  )
}

fit_velocity_setar_indexed <- function(
  response,
  lags,
  regime_idx,
  orders,
  xreg,
  n_xreg,
  transformation,
  scale,
  stability_policy,
  tolerance,
  condition_limit,
  thresholds = c(-2, 2)
) {
  max_order <- max(orders)
  resp_latent <- transform_glucose(response, transformation, scale)
  lags_latent <- transform_glucose(
    lags[, seq_len(max_order), drop = FALSE],
    transformation,
    scale
  )
  regime_fits <- lapply(1:3, function(r) {
    idx <- regime_idx[[r]]
    order_r <- orders[r]
    xreg_r <- if (!is.null(xreg)) xreg[idx, , drop = FALSE] else NULL
    fit_setar_regime(
      response_latent = resp_latent[idx],
      lags_latent = lags_latent[idx, seq_len(order_r), drop = FALSE],
      xreg = xreg_r,
      order = order_r,
      n_xreg = n_xreg,
      stability_policy = stability_policy,
      tolerance = tolerance,
      condition_limit = condition_limit
    )
  })
  log_jacobian <- sum(glucose_log_jacobian(response, transformation, scale))
  assemble_velocity_setar_fit(
    regime_fits = regime_fits,
    orders = orders,
    n_xreg = n_xreg,
    transformation = transformation,
    scale = scale,
    log_jacobian = log_jacobian,
    stability_policy = stability_policy,
    condition_limit = condition_limit,
    thresholds = thresholds
  )
}

fit_setar_regime <- function(
  response_latent,
  lags_latent,
  xreg,
  order,
  n_xreg,
  stability_policy = "allow",
  tolerance = 1e-10,
  condition_limit = 1e10
) {
  n_obs <- length(response_latent)
  if (n_obs <= order + n_xreg + 1L) {
    return(ineligible_setar_regime(
      n = n_obs,
      order = order,
      n_xreg = n_xreg,
      reason = "insufficient_regime_observations",
      stability_policy = stability_policy
    ))
  }
  stats <- gaussian_ar_stats(response_latent, lags_latent, xreg)
  fit_setar_regime_stats(
    stats = stats,
    stability_policy = stability_policy,
    tolerance = tolerance,
    condition_limit = condition_limit
  )
}

fit_setar_regime_stats <- function(
  stats,
  order = stats$order,
  n_xreg = stats$n_xreg,
  stability_policy = "allow",
  tolerance = 1e-10,
  condition_limit = 1e10
) {
  if (is.null(stats) || stats$n <= order + n_xreg + 1L) {
    n_obs <- if (is.null(stats)) 0L else as.integer(stats$n)
    return(ineligible_setar_regime(
      n = n_obs,
      order = order,
      n_xreg = n_xreg,
      reason = "insufficient_regime_observations",
      stability_policy = stability_policy
    ))
  }
  fit <- fit_gaussian_ar_stats(
    stats,
    stability_policy = stability_policy,
    tolerance = tolerance
  )
  full_rank <- fit$rank >= order + n_xreg + 1L
  if (
    full_rank &&
      (!is.finite(fit$condition) || fit$condition > condition_limit)
  ) {
    fit$eligible <- FALSE
    reasons <- if (nzchar(fit$failure_reason)) {
      strsplit(fit$failure_reason, ";", fixed = TRUE)[[1L]]
    } else {
      character()
    }
    if (!"ill_conditioned" %in% reasons) {
      fit$failure_reason <- paste(c(reasons, "ill_conditioned"), collapse = ";")
    }
  }
  fit
}

ineligible_setar_regime <- function(
  n,
  order,
  n_xreg,
  reason,
  stability_policy = "allow"
) {
  width <- order + n_xreg + 1L
  coefficients <- rep(NA_real_, width)
  names(coefficients) <- c(
    "intercept",
    paste0("ar", seq_len(order)),
    if (n_xreg) paste0("x", seq_len(n_xreg))
  )
  structure(
    list(
      coef = coefficients,
      sigma2 = NA_real_,
      rss = NA_real_,
      n = as.integer(n),
      rank = NA_integer_,
      condition = NA_real_,
      stable = FALSE,
      spectral_radius = NA_real_,
      eligible = FALSE,
      failure_reason = reason,
      order = as.integer(order),
      n_xreg = as.integer(n_xreg),
      log_likelihood = NA_real_,
      stability_policy = stability_policy
    ),
    class = "gaussian_ar_fit"
  )
}

assemble_velocity_setar_fit <- function(
  regime_fits,
  orders,
  n_xreg,
  transformation,
  scale,
  log_jacobian,
  stability_policy = "allow",
  condition_limit = 1e10,
  thresholds = c(-2, 2)
) {
  eligible_vec <- vapply(regime_fits, `[[`, logical(1), "eligible")
  eligible <- all(eligible_vec)
  reasons <- character()
  for (r in 1:3) {
    if (!eligible_vec[r]) {
      reasons <- c(
        reasons,
        paste0("r", r, ":", regime_fits[[r]]$failure_reason)
      )
    }
  }
  n_by_regime <- vapply(regime_fits, `[[`, integer(1), "n")
  latent_ll <- if (eligible) {
    sum(vapply(regime_fits, `[[`, numeric(1), "log_likelihood"))
  } else {
    NA_real_
  }
  log_likelihood <- if (eligible) latent_ll + log_jacobian else NA_real_
  structure(
    list(
      regimes = regime_fits,
      orders = as.integer(orders),
      n_xreg = as.integer(n_xreg),
      n = sum(n_by_regime),
      n_by_regime = as.integer(n_by_regime),
      transformation = transformation,
      scale = scale,
      thresholds = as.numeric(thresholds),
      latent_log_likelihood = latent_ll,
      log_jacobian = log_jacobian,
      log_likelihood = log_likelihood,
      eligible = eligible,
      failure_reason = paste(reasons, collapse = ";"),
      stability_policy = stability_policy,
      condition_limit = condition_limit
    ),
    class = "velocity_setar_fit"
  )
}

profile_softplus_setar_from_grid <- function(
  response,
  lags,
  regime_idx,
  orders,
  xreg = NULL,
  grid_scales,
  grid_ll,
  grid_eligible,
  grid_reason,
  bounds,
  stability_policy = "allow",
  tolerance = 1e-10,
  condition_limit = 1e10,
  flat_tolerance = 0.01,
  thresholds = c(-2, 2)
) {
  n_xreg <- if (is.null(xreg)) 0L else ncol(xreg)
  grid_size <- length(grid_scales)
  log_grid <- log(grid_scales)
  grid <- data.frame(
    scale = grid_scales,
    log_likelihood = grid_ll,
    eligible = grid_eligible,
    failure_reason = grid_reason
  )
  valid <- grid$eligible & is.finite(grid$log_likelihood)
  result <- list(
    scale = NA_real_,
    fit = NULL,
    log_likelihood = NA_real_,
    n = length(response),
    eligible = FALSE,
    failure_reason = "no_eligible_profile_fit",
    bounds = bounds,
    grid = grid,
    likelihood_range = NA_real_,
    flat = NA,
    boundary = NA,
    boundary_side = NA_character_,
    converged = FALSE
  )
  if (!any(valid)) {
    return(result)
  }
  fit_at_scale <- function(scale) {
    fit_velocity_setar_indexed(
      response = response,
      lags = lags,
      regime_idx = regime_idx,
      orders = orders,
      xreg = xreg,
      n_xreg = n_xreg,
      transformation = "softplus",
      scale = scale,
      stability_policy = stability_policy,
      tolerance = tolerance,
      condition_limit = condition_limit,
      thresholds = thresholds
    )
  }
  best <- which.max(replace(grid$log_likelihood, !valid, -Inf))
  fit <- fit_at_scale(grid$scale[best])
  interval <- log_grid[c(max(1L, best - 1L), min(grid_size, best + 1L))]
  if (diff(interval) > 0) {
    optimum <- stats::optimize(
      function(log_scale) {
        trial <- fit_at_scale(exp(log_scale))
        if (trial$eligible && is.finite(trial$log_likelihood)) {
          trial$log_likelihood
        } else {
          -.Machine$double.xmax
        }
      },
      interval = interval,
      maximum = TRUE,
      tol = 1e-8
    )
    refined <- fit_at_scale(exp(optimum$maximum))
    if (
      refined$eligible &&
        is.finite(refined$log_likelihood) &&
        refined$log_likelihood > fit$log_likelihood
    ) {
      fit <- refined
    }
    result$converged <- refined$eligible && is.finite(refined$log_likelihood)
  }
  boundary <- abs(log(fit$scale) - log(bounds)) <= 1e-6
  result$scale <- fit$scale
  result$fit <- fit
  result$log_likelihood <- fit$log_likelihood
  result$eligible <- TRUE
  result$failure_reason <- ""
  result$likelihood_range <- diff(range(
    c(grid$log_likelihood[valid], fit$log_likelihood)
  ))
  result$flat <- all(valid) && result$likelihood_range <= flat_tolerance
  result$boundary <- any(boundary)
  result$boundary_side <- c("lower", "upper")[which(boundary)[1L]]
  result
}

validate_setar_inputs <- function(
  response,
  lags,
  orders,
  xreg,
  transformation,
  scale,
  tolerance,
  condition_limit,
  thresholds = c(-2, 2)
) {
  if (
    !is.numeric(thresholds) ||
      length(thresholds) != 2L ||
      any(!is.finite(thresholds)) ||
      thresholds[1L] >= thresholds[2L]
  ) {
    cli::cli_abort("{.arg thresholds} must be an increasing pair of finite numbers.")
  }
  if (!is.numeric(response) || !length(response) || any(!is.finite(response))) {
    stop("response must be a nonempty finite numeric vector.", call. = FALSE)
  }
  orders <- check_setar_orders(orders)
  check_ar_matrix(lags, length(response), "lags")
  if (ncol(lags) < max(4L, orders)) {
    stop(
      "lags must contain at least max(4, orders) original-scale columns.",
      call. = FALSE
    )
  }
  check_glucose_transform(response, transformation, scale)
  check_glucose_transform(
    lags[, seq_len(max(orders)), drop = FALSE],
    transformation,
    scale
  )
  n_xreg <- if (is.null(xreg)) {
    0L
  } else {
    check_ar_matrix(xreg, length(response), "xreg")
    ncol(xreg)
  }
  if (
    !is.numeric(tolerance) ||
      length(tolerance) != 1L ||
      !is.finite(tolerance) ||
      tolerance <= 0 ||
      tolerance >= 1
  ) {
    stop("tolerance must be in (0, 1).", call. = FALSE)
  }
  if (
    !is.numeric(condition_limit) ||
      length(condition_limit) != 1L ||
      is.na(condition_limit) ||
      condition_limit <= 0
  ) {
    stop("condition_limit must be positive (finite or Inf).", call. = FALSE)
  }
  list(orders = orders, n_xreg = as.integer(n_xreg))
}

check_setar_orders <- function(orders) {
  if (
    !is.numeric(orders) ||
      !(length(orders) %in% c(2L, 3L)) ||
      any(!is.finite(orders)) ||
      any(orders != floor(orders)) ||
      any(orders < 1L | orders > 12L)
  ) {
    cli::cli_abort(
      "{.arg orders} must be an integer vector of length 2 or 3 with entries in 1..12."
    )
  }
  orders <- as.integer(orders)
  if (length(orders) == 2L) {
    orders <- c(orders[1L], orders[2L], orders[2L])
  }
  orders
}
