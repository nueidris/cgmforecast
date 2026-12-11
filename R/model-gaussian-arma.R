# Conditional innovations for the structural ARMAX recursion. Each contiguous
# run of segment labels has its own zero-initialized innovation history.
arma_inputs <- function(response, lags, segment, xreg = NULL) {
  n <- length(response)
  if (!is.numeric(response) || !n || any(!is.finite(response))) {
    stop("response must be a nonempty finite numeric vector.", call. = FALSE)
  }
  check_ar_matrix(lags, n, "lags")
  if (ncol(lags) > 12L) {
    stop("lags must have at most 12 columns.", call. = FALSE)
  }
  if (is.null(xreg)) {
    xreg <- matrix(numeric(), n, 0L)
  }
  check_ar_matrix(xreg, n, "xreg")
  if (length(segment) != n || anyNA(segment)) {
    stop("segment must identify every consecutive row.", call. = FALSE)
  }
  runs <- split(seq_len(n), cumsum(c(TRUE, segment[-1L] != segment[-n])))
  list(
    design = cbind(intercept = 1, lags, xreg),
    runs = runs,
    p = ncol(lags),
    k = ncol(xreg)
  )
}

arma_filter <- function(values, theta, runs) {
  if (!length(theta)) {
    return(values)
  }
  out <- numeric(length(values))
  for (index in runs) {
    out[index] <- as.numeric(stats::filter(
      values[index],
      -theta,
      method = "recursive",
      init = rep(0, length(theta))
    ))
  }
  out
}

arma_calculate <- function(par, response, inputs, q, gradient = FALSE) {
  p <- inputs$p
  k <- inputs$k
  base_index <- c(seq_len(p + 1L), p + 1L + q + seq_len(k))
  theta <- par[p + 1L + seq_len(q)]
  residual <- response - as.vector(inputs$design %*% par[base_index])
  innovations <- arma_filter(residual, theta, inputs$runs)
  if (!gradient) {
    return(innovations)
  }
  derivative <- matrix(0, length(response), length(par))
  for (j in seq_along(base_index)) {
    derivative[, base_index[j]] <- arma_filter(
      -inputs$design[, j],
      theta,
      inputs$runs
    )
  }
  for (j in seq_len(q)) {
    lagged <- numeric(length(response))
    for (index in inputs$runs) {
      if (length(index) > j) {
        lagged[index[(j + 1L):length(index)]] <- innovations[index[seq_len(
          length(index) - j
        )]]
      }
    }
    derivative[, p + 1L + j] <- arma_filter(-lagged, theta, inputs$runs)
  }
  list(innovations = innovations, derivative = derivative)
}

#' Filter conditional Gaussian ARMA/X innovations
#'
#' @param fit A fitted `gaussian_arma_fit` with finite coefficients.
#' @param response Finite responses in chronological order within each segment.
#' @param lags Matrix of observed glucose lags, ordered 1 through p. It may have
#'   zero columns for p = 0; lags must never cross participant or segment gaps.
#' @param segment Segment identifier for each row. Consecutive runs are filtered
#'   independently, with pre-run innovations set to zero. A gap in the supplied
#'   rows must begin a new run even if the original segment identifier is equal.
#' @param xreg Optional matrix of predictors aligned as `X[t-1]` to response t.
#' @return Numeric innovations in row order. Filter only observations available
#'   by each forecast origin; do not filter validation targets into its state.
#' @export
gaussian_arma_innovations <- function(
  fit,
  response,
  lags,
  segment,
  xreg = NULL
) {
  if (!inherits(fit, "gaussian_arma_fit") || any(!is.finite(fit$coef))) {
    stop("fit must contain finite Gaussian ARMA coefficients.", call. = FALSE)
  }
  inputs <- arma_inputs(response, lags, segment, xreg)
  if (inputs$p != fit$order || inputs$k != fit$n_xreg) {
    stop("lags and xreg must match the fitted model.", call. = FALSE)
  }
  arma_calculate(fit$coef, response, inputs, fit$ma_order)
}

#' Fit pooled conditional Gaussian ARMA/X
#'
#' @inheritParams gaussian_arma_innovations
#' @param q Moving-average order, an integer from 0 to 3. The combination p=q=0
#'   is excluded. Coefficients are ordered intercept, AR, MA, then exogenous.
#' @param stability_policy `"exclude"` marks nonstationary or noninvertible
#'   fits ineligible; `"allow"` reports but does not exclude them.
#' @param tolerance Strict margin used for root diagnostics and QR rank.
#' @param control Optional `optim` control list for BFGS.
#' @return A `gaussian_arma_fit` with coefficients, conditional variance and
#'   likelihood, convergence and eligibility diagnostics, and model dimensions.
#' @details The conditional recursion is c + sum(phi * lagged observations) +
#'   sum(theta * lagged innovations) + beta' `X[t-1]`. This structural model is
#'   different from regression with ARMA errors. Independent innovation states
#'   are reset to zero at each segment boundary. All supplied rows contribute;
#'   no observations are discarded as burn-in. Supplied lags are conditioned on.
#'   Gaussian variance is profiled as RSS/n. BFGS starts at conditional OLS
#'   with zero MA coefficients; the analytic gradient includes the recursive
#'   effect of every coefficient on innovations. Fits are unconstrained, and
#'   stationarity/invertibility are diagnosed after optimization without clipping.
#'   One starting point does not guarantee a global optimum.
#' @export
fit_gaussian_arma <- function(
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
  inputs <- arma_inputs(response, lags, segment, xreg)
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
  names_coef <- c(
    "intercept",
    if (p) paste0("ar", seq_len(p)),
    if (q) paste0("ma", seq_len(q)),
    if (k) paste0("x", seq_len(k))
  )
  width <- 1L + p + q + k
  coefs <- stats::setNames(rep(NA_real_, width), names_coef)
  rank <- qr(inputs$design, tol = tolerance)$rank
  reason <- character()
  convergence <- NA_integer_
  rss <- sigma2 <- log_likelihood <- NA_real_
  ar_radius <- ma_radius <- NA_real_
  stable <- invertible <- FALSE
  message <- NULL
  if (rank < ncol(inputs$design) || n <= width + 1L) {
    reason <- "rank_deficient_or_insufficient_observations"
  } else {
    initial <- base::qr.coef(qr(inputs$design, tol = tolerance), response)
    initial <- c(
      initial[seq_len(p + 1L)],
      rep(0, q),
      initial[p + 1L + seq_len(k)]
    )
    objective <- function(par) {
      e <- arma_calculate(par, response, inputs, q)
      rss <- sum(e^2)
      if (!is.finite(rss) || rss <= 0) {
        return(1e100)
      }
      n / 2 * log(rss / n)
    }
    gradient <- function(par) {
      calc <- arma_calculate(par, response, inputs, q, gradient = TRUE)
      rss <- sum(calc$innovations^2)
      if (!is.finite(rss) || rss <= 0 || any(!is.finite(calc$derivative))) {
        return(rep(0, length(par)))
      }
      as.vector(n * crossprod(calc$derivative, calc$innovations) / rss)
    }
    result <- tryCatch(
      stats::optim(
        initial,
        objective,
        gradient,
        method = "BFGS",
        control = control
      ),
      error = identity
    )
    if (inherits(result, "error")) {
      reason <- "optimization_error"
      message <- conditionMessage(result)
    } else {
      coefs[] <- result$par
      convergence <- result$convergence
      message <- result$message
      e <- arma_calculate(coefs, response, inputs, q)
      rss <- sum(e^2)
      sigma2 <- rss / n
      variance_floor <- 100 *
        .Machine$double.eps^2 *
        mean((response - mean(response))^2)
      if (!is.finite(sigma2) || sigma2 <= variance_floor) {
        reason <- c(reason, "nonpositive_or_unidentified_variance")
      } else {
        log_likelihood <- -n / 2 * (log(2 * pi * sigma2) + 1)
      }
      if (
        convergence != 0L || !is.finite(result$value) || result$value >= 1e100
      ) {
        reason <- c(reason, "optimization_failed")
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
      sigma2 = sigma2,
      rss = rss,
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
      convergence = convergence,
      message = message,
      eligible = !length(reason),
      failure_reason = paste(reason, collapse = ";"),
      stability_policy = stability_policy,
      initialization = "zero",
      burn_in = 0L
    ),
    class = "gaussian_arma_fit"
  )
}
