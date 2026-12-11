# Conditional Gamma log-link GARMA/X: e[t] = log(y[t]) - eta[t].
# arma_calculate supplies both the recursion and its exact derivatives.
gamma_garma_inputs <- function(response, lags, segment, xreg = NULL) {
  if (
    !is.numeric(response) ||
      !length(response) ||
      any(!is.finite(response)) ||
      any(response <= 0)
  ) {
    stop("response must contain finite positive values.", call. = FALSE)
  }
  check_ar_matrix(lags, length(response), "lags")
  if (any(lags <= 0)) {
    stop("lags must contain positive values.", call. = FALSE)
  }
  arma_inputs(log(response), log(lags), segment, xreg)
}

gamma_garma_objective <- function(par, response, inputs, q, gradient = FALSE) {
  coefficients <- par[-length(par)]
  shape <- exp(par[length(par)])
  calc <- arma_calculate(coefficients, log(response), inputs, q, gradient)
  e <- if (gradient) calc$innovations else calc
  ratio <- exp(e)
  if (any(!is.finite(ratio)) || !is.finite(shape)) {
    if (gradient) {
      return(rep(0, length(par)))
    }
    return(1e100)
  }
  n <- length(response)
  if (!gradient) {
    ll <- n *
      (shape * log(shape) - lgamma(shape)) -
      sum(log(response)) +
      shape * sum(e - ratio)
    if (!is.finite(ll)) {
      return(1e100)
    }
    return(-ll)
  }
  slope <- shape * as.vector(crossprod(calc$derivative, ratio - 1))
  shape_score <- shape *
    (n * (log(shape) + 1 - digamma(shape)) + sum(e - ratio))
  out <- c(slope, -shape_score)
  if (any(!is.finite(out))) rep(0, length(par)) else out
}

#' Filter a conditional Gamma GARMA/X model
#'
#' @param fit A `gamma_garma_fit` containing finite coefficients.
#' @param response Positive finite glucose observations, chronologically ordered
#'   within consecutive runs.
#' @param lags Matrix of positive observed glucose lags, newest first. Lags must
#'   not cross participant or recording gaps.
#' @param segment Identifiers of consecutive paired runs. Each gap in supplied
#'   rows must start a new run; residuals before each run are initialized to zero.
#' @param xreg Optional finite matrix of predictors aligned to the response.
#' @return A list of the linear predictor `eta`, conditional `mean`, and linked
#'   residual `innovations = log(response) - eta`. Only filter data available at
#'   the forecast origin.
#' @export
gamma_garma_filter <- function(fit, response, lags, segment, xreg = NULL) {
  if (!inherits(fit, "gamma_garma_fit") || any(!is.finite(fit$coef))) {
    stop("fit must contain finite Gamma GARMA coefficients.", call. = FALSE)
  }
  inputs <- gamma_garma_inputs(response, lags, segment, xreg)
  if (inputs$p != fit$order || inputs$k != fit$n_xreg) {
    stop("lags and xreg must match the fitted model.", call. = FALSE)
  }
  e <- arma_calculate(fit$coef, log(response), inputs, fit$ma_order)
  eta <- log(response) - e
  list(eta = eta, mean = exp(eta), innovations = e)
}

#' Fit pooled conditional Gamma GARMA/X by maximum likelihood
#'
#' @inheritParams gamma_garma_filter
#' @param q Integer MA order from 0 through 3; p + q must be positive.
#' @param stability_policy Whether to exclude or allow fits with AR or MA roots
#'   on or inside the unit circle.
#' @param tolerance Root and design rank tolerance in (0, 1).
#' @param control Optional `optim` control list for L-BFGS-B.
#' @return A `gamma_garma_fit` containing coefficients, shape, full conditional
#'   log likelihood, root and convergence diagnostics, and eligibility.
#' @details The linear predictor is c + sum(phi * log(lagged glucose)) +
#'   sum(theta * lagged linked residuals) + beta' xreg. Given the past,
#'   response follows Gamma with mean exp(eta) and common shape. All rows
#'   contribute to likelihood; supplied lags are conditioned on and each run's
#'   residual state starts at zero. Coefficients and log shape are jointly
#'   optimized, with log shape bounded to `[-12, 12]` for numerical stability.
#'   A boundary shape is flagged as ineligible. The start is least squares on
#'   log response with zero MA coefficients. A single start does not ensure a
#'   global optimum. Root checks are diagnostics for the linear recursion and
#'   do not establish all distributional stationarity conditions.
#' @export
fit_gamma_garma <- function(
  response,
  lags,
  segment,
  xreg = NULL,
  q,
  stability_policy = c("exclude", "allow"),
  tolerance = 1e-10,
  control = list()
) {
  stability_policy <- match.arg(stability_policy)
  inputs <- gamma_garma_inputs(response, lags, segment, xreg)
  p <- inputs$p
  k <- inputs$k
  if (
    length(q) != 1L ||
      !is.numeric(q) ||
      !is.finite(q) ||
      q != floor(q) ||
      q < 0 ||
      q > 3 ||
      p + q == 0
  ) {
    stop(
      "q must be an integer from 0 to 3 and p + q must be positive.",
      call. = FALSE
    )
  }
  if (
    length(tolerance) != 1L ||
      !is.numeric(tolerance) ||
      !is.finite(tolerance) ||
      tolerance <= 0 ||
      tolerance >= 1 ||
      !is.list(control)
  ) {
    stop(
      "tolerance must be in (0, 1) and control must be a list.",
      call. = FALSE
    )
  }
  n <- length(response)
  width <- 1L + p + q + k
  coefs <- stats::setNames(
    rep(NA_real_, width),
    c(
      "intercept",
      if (p) paste0("ar", seq_len(p)),
      if (q) paste0("ma", seq_len(q)),
      if (k) paste0("x", seq_len(k))
    )
  )
  design_qr <- qr(inputs$design, tol = tolerance)
  rank <- design_qr$rank
  reason <- character()
  convergence <- NA_integer_
  shape <- log_likelihood <- ar_radius <- ma_radius <- NA_real_
  stable <- invertible <- FALSE
  boundary <- FALSE
  message <- NULL
  if (rank < ncol(inputs$design) || n <= width + 1L) {
    reason <- "rank_deficient_or_insufficient_observations"
  } else {
    initial <- base::qr.coef(design_qr, log(response))
    resid <- log(response) - as.vector(inputs$design %*% initial)
    initial_shape <- min(exp(11), max(exp(-11), 1 / max(mean(resid^2), 1e-8)))
    start <- c(
      initial[seq_len(p + 1L)],
      rep(0, q),
      initial[p + 1L + seq_len(k)],
      log(initial_shape)
    )
    result <- tryCatch(
      stats::optim(
        start,
        gamma_garma_objective,
        function(par, ...) gamma_garma_objective(par, ..., gradient = TRUE),
        response = response,
        inputs = inputs,
        q = q,
        method = "L-BFGS-B",
        lower = c(rep(-Inf, width), -12),
        upper = c(rep(Inf, width), 12),
        control = control
      ),
      error = identity
    )
    if (inherits(result, "error")) {
      reason <- "optimization_error"
      message <- conditionMessage(result)
    } else {
      coefs[] <- result$par[seq_len(width)]
      shape <- unname(exp(result$par[width + 1L]))
      log_likelihood <- -result$value
      convergence <- result$convergence
      message <- result$message
      boundary <- abs(result$par[width + 1L]) >= 12 - 1e-5
      if (
        convergence != 0L || !is.finite(result$value) || result$value >= 1e100
      ) {
        reason <- c(reason, "optimization_failed")
      }
      if (boundary) {
        reason <- c(reason, "shape_boundary")
      }
      ar_roots <- if (p) polyroot(c(1, -coefs[1L + seq_len(p)])) else complex()
      ma_roots <- if (q) {
        polyroot(c(1, coefs[p + 1L + seq_len(q)]))
      } else {
        complex()
      }
      ar_radius <- if (length(ar_roots)) max(1 / Mod(ar_roots)) else 0
      ma_radius <- if (length(ma_roots)) max(1 / Mod(ma_roots)) else 0
      stable <- is.finite(ar_radius) && ar_radius < 1 - tolerance
      invertible <- is.finite(ma_radius) && ma_radius < 1 - tolerance
      if (stability_policy == "exclude" && !stable) {
        reason <- c(reason, "nonstationary")
      }
      if (stability_policy == "exclude" && !invertible) {
        reason <- c(reason, "noninvertible")
      }
    }
  }
  structure(
    list(
      coef = coefs,
      shape = shape,
      n = n,
      log_likelihood = log_likelihood,
      rank = rank,
      order = p,
      ma_order = q,
      n_xreg = k,
      stable = stable,
      invertible = invertible,
      spectral_radius = ar_radius,
      ma_spectral_radius = ma_radius,
      shape_boundary = boundary,
      convergence = convergence,
      message = message,
      eligible = !length(reason),
      failure_reason = paste(reason, collapse = ";"),
      stability_policy = stability_policy,
      initialization = "zero",
      burn_in = 0L
    ),
    class = "gamma_garma_fit"
  )
}
