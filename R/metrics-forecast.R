#' Score Gaussian predictive distributions
#'
#' @param observed,mean,variance Equally sized, nonempty finite numeric vectors;
#'   variance must be positive. Glucose values are in mg/dL.
#' @param levels Distinct central interval probabilities strictly between zero
#'   and one. Defaults to 0.8 and 0.95.
#' @return One row per observation with `nlpd`, `me`, `mae`, `mse`, `gmse`,
#'   `pit`, `brier_low`, `brier_high`, event probabilities, and, for each
#'   level, `lower_*`, `upper_*`, `picp_*`, and `mpiw_*` columns. Level suffixes
#'   are percentages, e.g. `80` and `95`.
#' @export
score_gaussian <- function(observed, mean, variance, levels = c(0.8, 0.95)) {
  suffix <- check_gaussian_scoring(observed, mean, variance, levels)
  sd <- sqrt(variance)
  gaussian_score_rows(
    observed = observed,
    point = mean,
    log_density = stats::dnorm(observed, mean, sd, log = TRUE),
    pit = stats::pnorm(observed, mean, sd),
    low = stats::pnorm(70, mean, sd),
    high = stats::pnorm(180, mean, sd, lower.tail = FALSE),
    bounds = function(z) list(lower = mean - z * sd, upper = mean + z * sd),
    levels = levels,
    suffix = suffix
  )
}

check_gaussian_scoring <- function(observed, mean, variance, levels) {
  values <- list(observed, mean, variance)
  if (
    any(!vapply(values, is.numeric, logical(1))) ||
      !length(observed) ||
      any(lengths(values) != length(observed)) ||
      any(!is.finite(unlist(values))) ||
      any(variance <= 0)
  ) {
    stop(
      "Supply equally sized, nonempty finite vectors with positive variance.",
      call. = FALSE
    )
  }
  if (
    !is.numeric(levels) ||
      !length(levels) ||
      any(!is.finite(levels)) ||
      any(levels <= 0 | levels >= 1) ||
      anyDuplicated(levels)
  ) {
    stop(
      "Interval levels must be distinct probabilities between zero and one.",
      call. = FALSE
    )
  }
  suffix <- format(levels * 100, trim = TRUE, scientific = FALSE)
  if (anyDuplicated(suffix)) {
    stop("Interval level names must be unique.", call. = FALSE)
  }
  suffix
}

gaussian_score_rows <- function(
  observed,
  point,
  log_density,
  pit,
  low,
  high,
  bounds,
  levels,
  suffix
) {
  error <- point - observed
  result <- data.frame(
    nlpd = -log_density,
    me = error,
    mae = abs(error),
    mse = error^2,
    gmse = glucose_squared_error(observed, error),
    pit = pit,
    p_low = low,
    p_high = high,
    brier_low = (low - (observed < 70))^2,
    brier_high = (high - (observed > 180))^2
  )
  for (i in seq_along(levels)) {
    z <- stats::qnorm((1 - levels[i]) / 2, lower.tail = FALSE)
    interval <- bounds(z)
    lower <- interval$lower
    upper <- interval$upper
    result[[paste0("lower_", suffix[i])]] <- lower
    result[[paste0("upper_", suffix[i])]] <- upper
    result[[paste0("picp_", suffix[i])]] <- as.numeric(
      observed >= lower & observed <= upper
    )
    result[[paste0("mpiw_", suffix[i])]] <- upper - lower
  }
  result
}

#' Aggregate row-level forecast scores by horizon
#'
#' @param scores A data frame returned by [score_gaussian()].
#' @param participant_id Identifier for each row; use identifiers unique across
#'   datasets. Each participant has equal weight in the macro average.
#' @param horizon_steps Horizon for each row.
#' @return List containing `micro`, `macro` and `patient` data frames. Each
#'   contains horizon-specific mean scores and `n`; macro means average the
#'   participant-level scores. Raw PIT and bounds remain available in `scores`.
#' @export
aggregate_gaussian_scores <- function(scores, participant_id, horizon_steps) {
  aggregate_lfo_metrics(scores, participant_id, horizon_steps)
}

aggregate_lfo_metrics <- function(
  scores,
  participant_id,
  horizon_steps,
  allow_missing_point = FALSE
) {
  scores <- as.data.frame(scores)
  if (
    !nrow(scores) ||
      length(participant_id) != nrow(scores) ||
      length(horizon_steps) != nrow(scores) ||
      anyNA(participant_id) ||
      anyNA(horizon_steps) ||
      !is.numeric(horizon_steps) ||
      any(
        !is.finite(horizon_steps) |
          horizon_steps <= 0 |
          horizon_steps != floor(horizon_steps)
      )
  ) {
    stop(
      "Supply a participant and positive integer horizon for every score row.",
      call. = FALSE
    )
  }
  metrics <- c(
    "nlpd",
    "me",
    "mae",
    "mse",
    "gmse",
    "brier_low",
    "brier_high",
    grep("^(picp|mpiw)_", names(scores), value = TRUE)
  )
  point <- c("me", "mae", "mse", "gmse")
  required_finite <- if (allow_missing_point) {
    setdiff(metrics, point)
  } else {
    metrics
  }
  if (
    !all(metrics %in% names(scores)) ||
      any(!vapply(scores[metrics], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(scores[required_finite]))) ||
      (allow_missing_point && any(is.infinite(as.matrix(scores[point]))))
  ) {
    stop("Scores must contain finite numeric forecast metrics.", call. = FALSE)
  }
  x_mat <- scores[metrics]
  g_pat <- collapse::GRP(
    list(participant_id = participant_id, horizon_steps = horizon_steps),
    sort = TRUE
  )
  pat_means <- collapse::fmean(x_mat, g = g_pat, use.g.names = FALSE)
  patient <- cbind(
    g_pat$groups,
    pat_means,
    n = g_pat$group.sizes
  )
  rownames(patient) <- NULL

  g_hor <- collapse::GRP(horizon_steps, sort = TRUE)
  micro_means <- collapse::fmean(x_mat, g = g_hor, use.g.names = FALSE)
  micro <- cbind(
    data.frame(horizon_steps = g_hor$groups[[1L]]),
    micro_means,
    n = g_hor$group.sizes
  )
  rownames(micro) <- NULL

  g_mac <- collapse::GRP(patient$horizon_steps, sort = TRUE)
  macro_means <- collapse::fmean(patient[metrics], g = g_mac, use.g.names = FALSE)
  macro <- cbind(
    data.frame(horizon_steps = g_mac$groups[[1L]]),
    macro_means,
    n = g_mac$group.sizes
  )
  rownames(macro) <- NULL

  list(
    micro = as.data.frame(micro),
    macro = as.data.frame(macro),
    patient = as.data.frame(patient)
  )
}

utils::globalVariables(c(".SD", ".N"))

#' Compare horizon-aggregated forecasts against persistence
#'
#' @param model,reference Horizon-specific micro or macro tables from
#'   [aggregate_gaussian_scores()], computed on the same observations.
#' @return List with `horizons` (delta NLPD and ratios of nonnegative point
#'   losses), and `equal_horizon` (unweighted means). Ratios with zero reference
#'   loss are `NA`; their equal-horizon mean is also `NA`. Mean error is never
#'   normalized. Matching observations must be verified by the caller.
#' @export
compare_gaussian_scores <- function(model, reference) {
  compare_lfo_metrics(model, reference)
}

compare_lfo_metrics <- function(model, reference, allow_missing_point = FALSE) {
  metrics <- c("nlpd", "mae", "mse", "gmse")
  check <- function(x, required) {
    is.data.frame(x) &&
      all(c("horizon_steps", metrics) %in% names(x)) &&
      nrow(x) > 0 &&
      !anyNA(x$horizon_steps) &&
      !anyDuplicated(x$horizon_steps) &&
      all(vapply(x[c("horizon_steps", metrics)], is.numeric, logical(1))) &&
      all(is.finite(as.matrix(x[c("horizon_steps", required)])))
  }
  if (
    !check(model, if (allow_missing_point) "nlpd" else metrics) ||
      !check(reference, metrics) ||
      !setequal(model$horizon_steps, reference$horizon_steps)
  ) {
    stop(
      "Model and reference require the same unique horizons and finite metrics.",
      call. = FALSE
    )
  }
  reference <- reference[
    match(model$horizon_steps, reference$horizon_steps),
    ,
    drop = FALSE
  ]
  result <- data.frame(
    horizon_steps = model$horizon_steps,
    delta_nlpd = model$nlpd - reference$nlpd
  )
  for (metric in c("mae", "mse", "gmse")) {
    denominator <- reference[[metric]]
    ratio <- model[[metric]] / denominator
    ratio[denominator == 0] <- NA_real_
    result[[paste0("relative_", metric)]] <- ratio
  }
  list(
    horizons = result,
    equal_horizon = as.data.frame(lapply(result[-1], mean))
  )
}
