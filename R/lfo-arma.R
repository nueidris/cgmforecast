evaluate_gaussian_arma_lfo <- function(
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
      !all(settings$ma_orders %in% 1:3) ||
      !length(settings$transformations) ||
      anyDuplicated(settings$transformations) ||
      !all(settings$transformations %in% c("identity", "log", "softplus"))
  ) {
    stop("Invalid ARMA/X orders or transformations.")
  }
  prepared <- prepare_gaussian_lfo(
    data,
    max(replication$orders),
    as.integer(block_steps),
    replication$insulin_history_steps,
    replication$stride_steps,
    TRUE
  )
  specifications <- as.data.frame(data.table::rbindlist(
    lapply(settings$ma_orders, function(q) {
      x <- prepare_lfo_candidates(
        settings$ar_orders,
        settings$transformations,
        TRUE
      )
      x$model <- sub("AR", "ARMA", x$model, fixed = TRUE)
      x$model <- paste0(sub(")", "", x$model, fixed = TRUE), ",", q, ")")
      x$ma_order <- q
      x
    })
  ))
  context <- prepare_lfo_innovation_context(prepared, max(settings$ma_orders))
  context$profile_grid_size <- settings$profile_grid_size
  results <- map_lfo_configurations(
    specifications,
    context,
    workers,
    "evaluate_lfo_arma_configuration"
  )
  candidates <- data.table::rbindlist(lapply(results, `[[`, "specification"))
  diagnostics <- data.table::rbindlist(
    lapply(results, `[[`, "diagnostics"),
    fill = TRUE
  )
  summaries <- c(
    prepared$baselines,
    stats::setNames(lapply(results, `[[`, "scores"), candidates$model)
  )
  scores <- combine_lfo_scores(summaries, context$targets, candidates)
  scores$selection$ma_order <- candidates$ma_order[match(
    scores$selection$model,
    candidates$model
  )]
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

prepare_lfo_innovation_context <- function(prepared, max_ma_order) {
  context <- prepared$context
  design <- context$design
  context$segment <- cumsum(c(TRUE, diff(design$row) != 1L))
  origin_rows <- prepared$index[
    prepared$origins,
    on = c("dataset", "participant_id", "timestamp"),
    which = TRUE
  ]
  offsets <- seq_len(max_ma_order) - 1L
  # An origin without a usable fitted response has zero innovation prehistory.
  context$innovation_rows <- matrix(
    match(outer(origin_rows, offsets, "-"), design$row),
    nrow = length(origin_rows)
  )
  for (j in seq_along(offsets)) {
    contiguous <- context$innovation_rows[, 1L] -
      context$innovation_rows[, j] ==
      offsets[j]
    context$innovation_rows[
      which(is.na(contiguous) | !contiguous),
      j
    ] <- NA_integer_
  }
  context
}

evaluate_lfo_arma_configuration <- function(specification, context) {
  design <- context$design
  transformation <- specification$transformation
  q <- specification$ma_order
  lags <- design$lags[, seq_len(specification$order), drop = FALSE]
  xreg <- if (specification$bolus_spline) design$xreg
  fit_at <- function(rows, scale) {
    latent_response <- transform_glucose(
      design$response[rows],
      transformation,
      scale
    )
    fitted <- fit_gaussian_arma(
      latent_response,
      transform_glucose(lags[rows, , drop = FALSE], transformation, scale),
      segment = context$segment[rows],
      xreg = if (!is.null(xreg)) xreg[rows, , drop = FALSE],
      q = q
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
  fits <- lapply(context$stages, function(stage) {
    n <- sum(stage$train)
    diagnostics <- data.frame(
      stage = stage$number,
      model = specification$model,
      order = specification$order,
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
    fit <- fit_at(stage$train, scale)
    diagnostics$eligible <- fit$eligible
    diagnostics$reason <- if (fit$eligible) {
      NA_character_
    } else {
      fit$failure_reason
    }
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
      lookup <- context$innovation_rows[rows, seq_len(q), drop = FALSE]
      last <- max(c(0L, lookup), na.rm = TRUE)
      usable <- seq_len(last)
      innovations <- if (length(usable)) {
        gaussian_arma_innovations(
          fit,
          transform_glucose(design$response[usable], transformation, scale),
          transform_glucose(
            lags[usable, , drop = FALSE],
            transformation,
            scale
          ),
          segment = context$segment[usable],
          xreg = if (!is.null(xreg)) xreg[usable, , drop = FALSE]
        )
      } else {
        numeric()
      }
      state <- matrix(innovations[lookup], nrow = length(rows))
      state[is.na(lookup)] <- 0
      fc <- forecast_gaussian_arma(
        fit,
        transform_glucose(
          context$history[rows, seq_len(specification$order), drop = FALSE],
          transformation,
          scale
        ),
        state,
        context$horizons,
        future_xreg = if (specification$bolus_spline) stage$scenario
      )
      predictions <- data.frame(
        origin_id = rep(
          context$origin_id[rows],
          each = length(context$horizons)
        ),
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
  diagnostics <- data.table::rbindlist(
    lapply(fits, `[[`, "diagnostics"),
    fill = TRUE
  )
  scores <- if (all(diagnostics$eligible)) {
    forecast <- data.table::rbindlist(lapply(fits, `[[`, "predictions"))
    summarize_lfo_forecast(forecast, context$targets, context$patient_id)
  }
  c(profile, list(diagnostics = diagnostics, scores = scores))
}
