evaluate_gamma_garma_lfo <- function(
  data,
  settings,
  replication,
  workers = 1L,
  models = NULL
) {
  check_step_count(workers, "workers", 1L)
  check_step_count(settings$draws, "draws", 1L)
  check_step_count(settings$seed, "seed", 0L)
  if (
    !length(settings$ar_orders) ||
      anyDuplicated(settings$ar_orders) ||
      !all(settings$ar_orders %in% 0:12) ||
      !length(settings$ma_orders) ||
      anyDuplicated(settings$ma_orders) ||
      !all(settings$ma_orders %in% 0:3)
  ) {
    stop("Invalid Gamma-GARMA/X orders.")
  }
  specifications <- expand.grid(
    order = settings$ar_orders,
    ma_order = settings$ma_orders,
    bolus_spline = c(FALSE, TRUE)
  )
  specifications <- specifications[
    specifications$order + specifications$ma_order > 0,
  ]
  specifications$transformation <- "gamma"
  specifications$model <- paste0(
    ifelse(specifications$bolus_spline, "Gamma-GARMAX(", "Gamma-GARMA("),
    specifications$order,
    ",",
    specifications$ma_order,
    ")"
  )
  if (!is.null(models)) {
    if (!all(models %in% specifications$model)) {
      stop("Unknown Gamma candidate.")
    }
    specifications <- specifications[specifications$model %in% models, ]
  }
  if (!nrow(specifications)) {
    stop("Select at least one Gamma-GARMA/X model.")
  }
  prepared <- prepare_gaussian_lfo(
    data,
    max(replication$orders),
    72L,
    replication$insulin_history_steps,
    replication$stride_steps,
    TRUE
  )
  context <- prepare_lfo_innovation_context(
    prepared,
    max(specifications$ma_order)
  )
  context$draws <- settings$draws
  context$seed <- settings$seed
  runs <- map_lfo_configurations(
    specifications,
    context,
    workers,
    "evaluate_lfo_garma_configuration"
  )
  summaries <- c(
    prepared$baselines,
    stats::setNames(lapply(runs, `[[`, "scores"), specifications$model)
  )
  scored <- combine_lfo_scores(
    summaries,
    context$targets,
    specifications,
    allow_missing_point = TRUE
  )
  scored$selection$ma_order <- specifications$ma_order[match(
    scored$selection$model,
    specifications$model
  )]
  c(
    scored,
    list(
      origins = prepared$origins,
      prefixes = prepared$prefixes,
      diagnostics = data.table::rbindlist(
        lapply(runs, `[[`, "diagnostics"),
        fill = TRUE
      )
    )
  )
}

evaluate_lfo_garma_configuration <- function(specification, context) {
  design <- context$design
  order <- specification$order
  q <- specification$ma_order
  lags <- design$lags[, seq_len(order), drop = FALSE]
  xreg <- if (specification$bolus_spline) design$xreg
  horizons <- context$horizons
  n_horizons <- length(horizons)
  stages <- lapply(context$stages, function(stage) {
    train <- stage$train
    fit <- fit_gamma_garma(
      design$response[train],
      lags[train, , drop = FALSE],
      context$segment[train],
      xreg = if (!is.null(xreg)) xreg[train, , drop = FALSE],
      q = q
    )
    diagnostics <- data.frame(
      stage = stage$number,
      model = specification$model,
      order = order,
      ma_order = q,
      n_fit = fit$n,
      shape = fit$shape,
      eligible = fit$eligible,
      reason = if (fit$eligible) NA_character_ else fit$failure_reason,
      convergence = fit$convergence,
      stable = fit$stable,
      invertible = fit$invertible,
      shape_boundary = fit$shape_boundary,
      log_likelihood = fit$log_likelihood,
      as.list(fit$coef)
    )
    if (!fit$eligible) {
      return(list(diagnostics = diagnostics, scored = NULL))
    }

    rows <- stage$rows
    lookup <- context$innovation_rows[rows, seq_len(q), drop = FALSE]
    usable <- seq_len(max(c(0L, lookup), na.rm = TRUE))
    state <- matrix(0, nrow = length(rows), ncol = q)
    if (length(usable)) {
      filtered <- gamma_garma_filter(
        fit,
        design$response[usable],
        lags[usable, , drop = FALSE],
        context$segment[usable],
        if (!is.null(xreg)) xreg[usable, , drop = FALSE]
      )
      available <- !is.na(lookup)
      state[available] <- filtered$innovations[lookup[available]]
    }
    target_rows <- as.vector(t(outer(
      (rows - 1L) * n_horizons,
      seq_len(n_horizons),
      "+"
    )))
    actual <- matrix(
      context$targets$target_glucose_mg_dl[target_rows],
      nrow = length(rows),
      byrow = TRUE
    )
    prediction <- forecast_gamma_garma(
      fit,
      context$history[rows, seq_len(order), drop = FALSE],
      state,
      horizons = horizons,
      observed = actual,
      nsim = context$draws,
      seed = context$seed,
      future_xreg = if (specification$bolus_spline) stage$scenario
    )
    diagnostics$unavailable_means <- sum(!is.finite(prediction$mean))
    if (
      !identical(
        prediction$scores$origin_index,
        rep(seq_along(rows), each = n_horizons)
      ) ||
        !identical(
          prediction$scores$horizon_steps,
          rep(horizons, times = length(rows))
        )
    ) {
      stop("Gamma forecast scores returned a different origin-horizon order.")
    }
    scored <- cbind(target_row = as.integer(target_rows), prediction$scores)
    unavailable <- !as.vector(t(is.finite(prediction$mean)))
    scored[unavailable, c("me", "mae", "mse", "gmse")] <- NA_real_
    list(diagnostics = diagnostics, scored = scored)
  })
  diagnostics <- data.table::rbindlist(
    lapply(stages, `[[`, "diagnostics"),
    fill = TRUE
  )
  summary <- if (all(diagnostics$eligible)) {
    scored <- data.table::rbindlist(lapply(stages, `[[`, "scored"))
    data.table::setorderv(scored, "target_row")
    if (!identical(scored$target_row, seq_len(nrow(context$targets)))) {
      stop("Gamma forecasts did not preserve the common target rows.")
    }
    metrics <- aggregate_lfo_metrics(
      scored,
      context$patient_id,
      context$targets$horizon_steps,
      allow_missing_point = TRUE
    )
    metrics$pit <- scored$pit
    metrics
  }
  list(diagnostics = diagnostics, scores = summary)
}
