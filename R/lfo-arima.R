#' Batched conditional Gaussian ARIMA(p,1,q)/ARIMAX(p,1,q) forecasts on working scale
#'
#' @param fit An eligible `gaussian_arma_fit` fitted on first differences `W_t = Z_t - Z_{t-1}`.
#' @param z_history Numeric matrix (`origins x (p + 1)`) of working-scale glucose levels
#'   `Z_{t0}, Z_{t0-1}, ..., Z_{t0-p}`, newest first.
#' @param innovation_history Numeric matrix (`origins x q`) of causally filtered
#'   differenced-scale innovations, newest first (0 columns when `q == 0L`).
#' @param horizons Distinct positive integer forecast steps.
#' @param future_xreg Causal scenario array (`origins x max(horizons) x n_xreg`), or `NULL`.
#' @return A list with matrices `mean`, `sd`, and `variance` on the working level scale `Z`.
#' @export
forecast_gaussian_arima <- function(
  fit,
  z_history,
  innovation_history,
  horizons = c(3L, 6L, 9L, 12L),
  future_xreg = NULL
) {
  if (!inherits(fit, "gaussian_arma_fit") || !isTRUE(fit$eligible)) {
    stop("fit must be an eligible Gaussian ARIMA difference fit.", call. = FALSE)
  }
  p <- fit$order
  q <- fit$ma_order
  n <- nrow(z_history)
  check_ar_matrix(z_history, n, "z_history")
  if (ncol(z_history) != p + 1L) {
    stop("z_history must have p + 1 columns (Z[t0] .. Z[t0 - p]).", call. = FALSE)
  }

  w_history <- if (p > 0L) {
    z_history[, seq_len(p), drop = FALSE] - z_history[, seq_len(p) + 1L, drop = FALSE]
  } else {
    matrix(numeric(), nrow = n, ncol = 0L)
  }

  steps <- max(horizons)
  w_fc <- forecast_gaussian_arma(
    fit = fit,
    history = w_history,
    innovation_history = innovation_history,
    horizons = seq_len(steps),
    future_xreg = future_xreg
  )

  z_means_all <- matrixStats::rowCumsums(w_fc$mean) + z_history[, 1L]

  phi <- if (p > 0L) fit$coef[1L + seq_len(p)] else numeric()
  theta <- if (q > 0L) fit$coef[1L + p + seq_len(q)] else numeric()
  psi <- numeric(steps)
  psi[1L] <- 1
  if (steps > 1L) {
    for (h in 2L:steps) {
      val <- if (p > 0L) {
        j <- seq_len(min(p, h - 1L))
        sum(phi[j] * psi[h - j])
      } else {
        0
      }
      if (h - 1L <= q) {
        val <- val + theta[h - 1L]
      }
      psi[h] <- val
    }
  }
  cum_psi <- cumsum(psi)
  z_variances <- fit$sigma2 * cumsum(cum_psi^2)

  means <- z_means_all[, horizons, drop = FALSE]
  variance <- matrix(
    rep(z_variances[horizons], each = n),
    nrow = n,
    ncol = length(horizons)
  )
  colnames(means) <- colnames(variance) <- as.character(horizons)
  list(mean = means, sd = sqrt(variance), variance = variance)
}

evaluate_lfo_arima_configuration <- function(specification, context) {
  design <- context$design
  transformation <- specification$transformation
  p <- as.integer(specification$order)
  q <- as.integer(specification$ma_order)
  bolus <- isTRUE(specification$bolus_spline)
  xreg <- if (bolus) design$xreg else NULL

  fit_at <- function(rows, scale) {
    z_resp <- transform_glucose(design$response[rows], transformation, scale)
    z_lags <- transform_glucose(
      design$lags[rows, seq_len(p + 1L), drop = FALSE],
      transformation,
      scale
    )
    w_resp <- z_resp - z_lags[, 1L]
    w_lags <- if (p > 0L) {
      z_lags[, seq_len(p), drop = FALSE] - z_lags[, seq_len(p) + 1L, drop = FALSE]
    } else {
      matrix(numeric(), nrow = length(w_resp), ncol = 0L)
    }
    fitted <- fit_gaussian_arma(
      response = w_resp,
      lags = w_lags,
      segment = context$segment[rows],
      xreg = if (!is.null(xreg)) xreg[rows, , drop = FALSE] else NULL,
      q = q,
      stability_policy = "exclude"
    )
    fitted$scale <- scale
    fitted$latent_log_likelihood <- fitted$log_likelihood
    fitted$log_jacobian <- sum(glucose_log_jacobian(
      design$response[rows],
      transformation,
      scale
    ))
    fitted$log_likelihood <- fitted$latent_log_likelihood + fitted$log_jacobian
    fitted
  }

  profile <- profile_lfo_candidate(
    specification,
    design,
    context$bounds,
    function(initial) {
      profile_softplus_scale(
        design$response[initial],
        function(scale) fit_at(initial, scale),
        bounds = context$bounds,
        grid_size = context$profile_grid_size
      )
    }
  )

  scale <- lfo_scale(transformation, profile$specification$scale)
  z_all_resp <- transform_glucose(design$response, transformation, scale)
  z_all_lags <- transform_glucose(
    design$lags[, seq_len(p + 1L), drop = FALSE],
    transformation,
    scale
  )
  w_all_resp <- z_all_resp - z_all_lags[, 1L]
  w_all_lags <- if (p > 0L) {
    z_all_lags[, seq_len(p), drop = FALSE] - z_all_lags[, seq_len(p) + 1L, drop = FALSE]
  } else {
    matrix(numeric(), nrow = length(w_all_resp), ncol = 0L)
  }

  fits <- lapply(context$stages, function(stage) {
    n <- sum(stage$train)
    diagnostics <- data.frame(
      stage = stage$number,
      model = specification$model,
      order = p,
      diff_order = 1L,
      ma_order = q,
      transformation = transformation,
      scale = profile$specification$scale,
      n_fit = n,
      eligible = FALSE,
      reason = "softplus_profile_failed"
    )
    if (!profile$specification$profile_eligible) {
      return(list(diagnostics = diagnostics, predictions = NULL))
    }

    tr_idx <- which(stage$train)
    fit <- fit_gaussian_arma(
      response = w_all_resp[tr_idx],
      lags = w_all_lags[tr_idx, , drop = FALSE],
      segment = context$segment[tr_idx],
      xreg = if (!is.null(xreg)) xreg[tr_idx, , drop = FALSE] else NULL,
      q = q,
      stability_policy = "exclude"
    )
    fit$scale <- scale
    fit$latent_log_likelihood <- fit$log_likelihood
    fit$log_jacobian <- sum(glucose_log_jacobian(
      design$response[tr_idx],
      transformation,
      scale
    ))
    fit$log_likelihood <- fit$latent_log_likelihood + fit$log_jacobian

    diagnostics$eligible <- fit$eligible
    diagnostics$reason <- if (fit$eligible) NA_character_ else fit$failure_reason
    diagnostics <- cbind(
      diagnostics,
      convergence = fit$convergence,
      stable = fit$stable,
      invertible = fit$invertible,
      sigma2 = fit$sigma2,
      log_likelihood = fit$log_likelihood,
      latent_log_likelihood = fit$latent_log_likelihood,
      log_jacobian = fit$log_jacobian,
      as.list(fit$coef)
    )

    predictions <- NULL
    if (fit$eligible) {
      rows <- stage$rows
      state <- if (q > 0L) {
        lookup <- context$innovation_rows[rows, seq_len(q), drop = FALSE]
        last <- max(c(0L, lookup), na.rm = TRUE)
        usable <- seq_len(last)
        innovations <- if (length(usable)) {
          gaussian_arma_innovations(
            fit,
            w_all_resp[usable],
            w_all_lags[usable, , drop = FALSE],
            segment = context$segment[usable],
            xreg = if (!is.null(xreg)) xreg[usable, , drop = FALSE] else NULL
          )
        } else {
          numeric()
        }
        st_mat <- matrix(innovations[lookup], nrow = length(rows), ncol = q)
        st_mat[is.na(lookup)] <- 0
        st_mat
      } else {
        matrix(numeric(), nrow = length(rows), ncol = 0L)
      }

      fc <- forecast_gaussian_arima(
        fit = fit,
        z_history = transform_glucose(
          context$history[rows, seq_len(p + 1L), drop = FALSE],
          transformation,
          scale
        ),
        innovation_history = state,
        horizons = context$horizons,
        future_xreg = if (bolus) stage$scenario else NULL
      )
      predictions <- data.frame(
        origin_id = rep(context$origin_id[rows], each = length(context$horizons)),
        horizon_steps = rep(context$horizons, times = length(rows)),
        mean = as.vector(t(fc$mean)),
        variance = as.vector(t(fc$variance)),
        model = specification$model,
        transformation = transformation,
        scale = profile$specification$scale
      )
    }
    list(diagnostics = diagnostics, predictions = predictions)
  })

  diagnostics <- data.table::rbindlist(lapply(fits, `[[`, "diagnostics"), fill = TRUE)
  scores <- if (all(diagnostics$eligible)) {
    forecast <- data.table::rbindlist(lapply(fits, `[[`, "predictions"))
    summarize_lfo_forecast(forecast, context$targets, context$patient_id)
  }
  c(profile, list(diagnostics = diagnostics, scores = scores))
}

#' Evaluate pooled conditional Gaussian ARIMA(p,1,q)/ARIMAX(p,1,q) via LFO-CV
#'
#' @param data Canonical data returned by [split_cgm_internal()].
#' @param settings Config list with `ar_orders` (0..12), `ma_orders` (0..3),
#'   `transformations`, and optional `profile_grid_size`.
#' @param replication Cohort config list (`orders`, `insulin_history_steps`, `stride_steps`).
#' @param workers Positive integer worker count (`mirai` when `> 1`).
#' @param block_steps Expanding-prefix validation block size (default `72L`).
#' @return A list matching `evaluate_gaussian_arma_lfo()` with `selection`,
#'   `horizon_scores`, `diagnostics`, `profiles`, `profile_grid`, `origins`, `prefixes`.
#' @export
evaluate_gaussian_arima_lfo <- function(
  data,
  settings,
  replication,
  workers = 1L,
  block_steps = 72L
) {
  check_step_count(workers, "workers", 1L)
  check_step_count(block_steps, "block_steps", 1L)
  if (
    !length(settings$ar_orders) ||
      anyDuplicated(settings$ar_orders) ||
      !all(settings$ar_orders %in% 0:12) ||
      !length(settings$ma_orders) ||
      anyDuplicated(settings$ma_orders) ||
      !all(settings$ma_orders %in% 0:3) ||
      !length(settings$transformations) ||
      anyDuplicated(settings$transformations) ||
      !all(settings$transformations %in% c("identity", "log", "softplus"))
  ) {
    cli::cli_abort("Invalid ARIMA/X orders ({.arg ar_orders} in 0..12, {.arg ma_orders} in 0..3) or transformations.")
  }

  prepared <- prepare_gaussian_lfo(
    data,
    max(replication$orders),
    as.integer(block_steps),
    replication$insulin_history_steps,
    replication$stride_steps,
    TRUE
  )

  grid_pairs <- expand.grid(
    p = sort(as.integer(settings$ar_orders)),
    q = sort(as.integer(settings$ma_orders)),
    stringsAsFactors = FALSE
  )
  grid_pairs <- grid_pairs[grid_pairs$p + grid_pairs$q > 0L, , drop = FALSE]

  specifications <- as.data.frame(data.table::rbindlist(
    lapply(seq_len(nrow(grid_pairs)), function(i) {
      p <- grid_pairs$p[i]
      q <- grid_pairs$q[i]
      x <- prepare_lfo_candidates(p, settings$transformations, TRUE)
      x$model <- sub("AR", "ARIMA", x$model, fixed = TRUE)
      x$model <- paste0(sub(")", "", x$model, fixed = TRUE), ",1,", q, ")")
      x$ma_order <- q
      x
    })
  ))
  rownames(specifications) <- NULL

  max_q <- max(1L, max(settings$ma_orders))
  context <- prepare_lfo_innovation_context(prepared, max_q)
  if (max(settings$ar_orders) >= 12L) {
    idx <- prepared$index
    d_row <- context$design$row
    o_rows <- idx[
      prepared$origins,
      on = c("dataset", "participant_id", "timestamp"),
      which = TRUE
    ]
    stopifnot(
      all(d_row > 13L),
      all(idx$segment_id[d_row - 13L] == idx$segment_id[d_row]),
      all(is.finite(idx$glucose_mg_dl[d_row - 13L])),
      all(o_rows > 12L),
      all(idx$segment_id[o_rows - 12L] == idx$segment_id[o_rows]),
      all(is.finite(idx$glucose_mg_dl[o_rows - 12L]))
    )
    context$design$lags <- cbind(context$design$lags, idx$glucose_mg_dl[d_row - 13L])
    context$history <- cbind(context$history, idx$glucose_mg_dl[o_rows - 12L])
  }
  context$profile_grid_size <- settings$profile_grid_size %||% 9L

  results <- map_lfo_configurations(
    specifications,
    context,
    workers,
    "evaluate_lfo_arima_configuration"
  )
  candidates <- data.table::rbindlist(lapply(results, `[[`, "specification"))
  diagnostics <- data.table::rbindlist(lapply(results, `[[`, "diagnostics"), fill = TRUE)
  summaries <- c(
    prepared$baselines,
    stats::setNames(lapply(results, `[[`, "scores"), candidates$model)
  )
  scores <- combine_lfo_scores(summaries, context$targets, candidates)
  scores$selection$ma_order <- candidates$ma_order[match(
    scores$selection$model,
    candidates$model
  )]
  scores$selection$diff_order <- ifelse(is.na(scores$selection$order), NA_integer_, 1L)

  c(
    scores,
    list(
      origins = prepared$origins,
      prefixes = prepared$prefixes,
      diagnostics = diagnostics,
      profiles = candidates[candidates$transformation == "softplus", ],
      profile_grid = data.table::rbindlist(lapply(results, `[[`, "grid"))
    )
  )
}
