#' Evaluate pooled Gaussian AR models on expanding participant prefixes
#'
#' @param data Canonical data returned by \code{\link{split_cgm_internal}}.
#' @param orders Distinct autoregressive orders from 1 through 12.
#' @param block_steps Number of verified validation glucose records per
#'   participant in each expanding-prefix block. Recording gaps still break
#'   histories. Every model is fitted using only blocks before the origin's
#'   block, plus each participant's initial training prefix.
#' @param insulin_history_steps,stride_steps History and evaluation stride
#'   passed to \code{\link{build_forecast_origins}}. Calibration uses stride one.
#' @param transformations Distinct scales from `"identity"`, `"log"` and
#'   `"softplus"`. Candidates share the same forecast targets and conditional
#'   training rows. All scores use the original glucose scale.
#' @param softplus_bounds Optional positive lower and upper bounds for
#'   profiling the softplus scale on the initial prefix.
#' @param bolus_spline Compare AR and ARX on the same training transitions and
#'   origins using four natural cubic lag basis columns. Profile softplus
#'   separately for each order with and without these covariates.
#' @param workers Positive number of local model-configuration workers. More
#'   than one uses the optional mirai backend.
#' @return A list with horizon scores, aggregated selection scores, patient
#'   scores keyed by within-run integer identifiers, individual prefix cutoffs,
#'   tested origins, baseline calibration and fit diagnostics. A candidate
#'   failing at any evaluated stage is ineligible for the comparison.
#' @export
evaluate_gaussian_lfo <- function(
  data,
  orders,
  block_steps,
  insulin_history_steps,
  stride_steps = 1L,
  transformations = "identity",
  softplus_bounds = NULL,
  bolus_spline = FALSE,
  workers = 1L
) {
  if (
    !is.numeric(orders) ||
      !length(orders) ||
      anyNA(orders) ||
      anyDuplicated(orders) ||
      !all(orders %in% seq_len(12L))
  ) {
    stop("Choose distinct AR orders between 1 and 12.")
  }
  if (
    !is.character(transformations) ||
      !length(transformations) ||
      anyDuplicated(transformations) ||
      !all(transformations %in% c("identity", "log", "softplus"))
  ) {
    stop("Choose distinct transformations from identity, log and softplus.")
  }
  orders <- sort(as.integer(orders))
  if (
    !is.logical(bolus_spline) ||
      length(bolus_spline) != 1L ||
      is.na(bolus_spline)
  ) {
    stop("bolus_spline must be TRUE or FALSE.")
  }
  check_step_count(workers, "workers", 1L)
  prepared <- prepare_gaussian_lfo(
    data,
    max(orders),
    block_steps,
    insulin_history_steps,
    stride_steps,
    bolus_spline,
    softplus_bounds
  )
  specifications <- prepare_lfo_candidates(
    orders,
    transformations,
    bolus_spline
  )
  context <- prepared$context
  baselines <- prepared$baselines
  results <- map_lfo_configurations(specifications, context, workers)
  candidates <- data.table::rbindlist(lapply(results, `[[`, "specification"))
  diagnostics <- data.table::rbindlist(
    lapply(results, `[[`, "diagnostics"),
    fill = TRUE
  )
  # Keep the prior stage-major diagnostic order irrespective of scheduling.
  diagnostics <- diagnostics[
    order(
      diagnostics$stage,
      match(diagnostics$model, specifications$model)
    ),
  ]
  summaries <- c(
    baselines,
    stats::setNames(lapply(results, `[[`, "scores"), candidates$model)
  )
  scored <- combine_lfo_scores(summaries, context$targets, candidates)
  c(
    scored,
    list(
      prefixes = prepared$prefixes,
      origins = prepared$origins,
      diagnostics = diagnostics,
      profiles = as.data.frame(candidates)[
        candidates$transformation == "softplus",
      ],
      profile_grid = data.table::rbindlist(lapply(results, `[[`, "grid")),
      calibration = prepared$calibration
    )
  )
}

prepare_gaussian_lfo <- function(
  data,
  max_order,
  block_steps,
  insulin_history_steps,
  stride_steps,
  bolus_spline,
  softplus_bounds = NULL
) {
  index <- lfo_index(data, block_steps)
  evaluation <- build_forecast_origins(
    index,
    insulin_history_steps,
    stride_steps = stride_steps,
    partitions = "validation"
  )
  inputs <- lfo_inputs(evaluation)
  origin_stage <- lfo_origin_rows(index, evaluation$origins)
  stages <- sort(unique(origin_stage))

  # Calibration windows can cross prior internal blocks, provided their
  # longest target has already been observed in the permitted prefix.
  calibration_data <- data.table::copy(index)
  calibration_data$analysis_partition <- "train"
  calibration <- build_forecast_origins(calibration_data, insulin_history_steps)
  last_target <- calibration$targets$horizon_steps == max(inputs$horizons)
  calibration_end <- data.table::copy(calibration$origins)
  calibration_end$timestamp <- calibration$targets$target_timestamp[last_target]
  calibration_stage <- lfo_origin_rows(index, calibration_end)

  design <- conditional_ar_design(index, max_order)
  if (bolus_spline) {
    design <- lfo_bolus_design(index, design, insulin_history_steps)
    dose_columns <- paste0(
      "rapid_insulin_lag_",
      seq_len(insulin_history_steps) - 1L
    )
    inputs$doses <- as.matrix(evaluation$history[, dose_columns, with = FALSE])
  }
  targets <- evaluation$targets
  people <- data.table::rleidv(
    evaluation$origins,
    c("dataset", "participant_id")
  )
  patient_id <- people[match(targets$origin_id, evaluation$origins$origin_id)]
  stages <- lapply(stages, function(stage) {
    rows <- which(origin_stage == stage)
    list(
      number = stage,
      rows = rows,
      train = design$tranche < stage,
      scenario = if (bolus_spline) {
        bolus_spline_scenario(
          inputs$doses[rows, , drop = FALSE],
          max(inputs$horizons)
        )
      }
    )
  })
  references <- lapply(stages, function(stage) {
    evaluate_lfo_baselines(
      stage,
      inputs$horizons,
      evaluation,
      calibration,
      calibration_stage
    )
  })
  baseline_names <- c("persistence", "extrapolation")
  baselines <- stats::setNames(
    lapply(seq_along(baseline_names), function(i) {
      forecast <- data.table::rbindlist(lapply(references, function(stage) {
        stage[[i]]$predictions
      }))
      summarize_lfo_forecast(forecast, targets, patient_id)
    }),
    baseline_names
  )

  context <- list(
    design = design,
    bounds = softplus_bounds,
    stages = stages,
    history = inputs$history,
    origin_id = evaluation$history$origin_id,
    horizons = inputs$horizons,
    targets = targets,
    patient_id = patient_id
  )
  prefixes <- lfo_prefix_manifest(
    index,
    vapply(stages, `[[`, numeric(1), "number")
  )
  list(
    context = context,
    baselines = baselines,
    prefixes = prefixes,
    origins = cbind(evaluation$origins, lfo_stage = origin_stage),
    calibration = data.table::rbindlist(lapply(references, function(stage) {
      data.table::rbindlist(lapply(stage, `[[`, "calibration"))
    })),
    index = index
  )
}

evaluate_lfo_baselines <- function(
  stage,
  horizons,
  evaluation,
  calibration,
  calibration_stage
) {
  history <- evaluation$history[stage$rows, ]
  stage <- stage$number
  calibrated <- calibration$history$origin_id[calibration_stage < stage]
  targets <- calibration$targets[
    calibration$targets$origin_id %in% calibrated,
  ]
  history_train <- calibration$history[
    calibration$history$origin_id %in% calibrated,
  ]
  if (!length(calibrated)) {
    stop(
      "No complete baseline calibration windows before LFO stage ",
      stage,
      "."
    )
  }
  lapply(c("persistence", "extrapolation"), function(method) {
    fit <- fit_baseline(history_train, targets, method)
    out <- predict_baseline(fit, history, horizons)
    out$model <- method
    out$transformation <- "identity"
    out$scale <- NA_real_
    list(
      predictions = out,
      calibration = data.frame(
        stage = stage,
        model = method,
        horizon_steps = as.integer(names(fit$variance)),
        n_origins = length(calibrated),
        variance = as.numeric(fit$variance)
      )
    )
  })
}

evaluate_lfo_configuration <- function(specification, context) {
  profile <- profile_lfo_candidate(
    specification,
    context$design,
    context$bounds
  )
  fits <- lapply(context$stages, function(stage) {
    fit_lfo_stage(profile$specification, stage, context)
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

fit_lfo_stage <- function(specification, stage, context) {
  rows <- stage$rows
  train <- stage$train
  design <- context$design
  horizons <- context$horizons
  order <- specification$order
  lag_columns <- seq_len(order)
  transformation <- specification$transformation
  scale <- specification$scale
  if (!specification$profile_eligible) {
    return(list(
      predictions = NULL,
      diagnostics = data.frame(
        stage = stage$number,
        model = specification$model,
        order = order,
        transformation = transformation,
        scale = scale,
        n_fit = sum(train),
        eligible = FALSE,
        reason = "softplus_profile_failed"
      )
    ))
  }
  lags <- design$lags[train, lag_columns, drop = FALSE]
  response <- design$response[train]
  fit <- fit_transformed_gaussian_ar(
    response,
    lags,
    xreg = if (specification$bolus_spline) design$xreg[train, , drop = FALSE],
    transformation = transformation,
    scale = lfo_scale(transformation, scale)
  )
  diagnostics <- data.frame(
    stage = stage$number,
    model = specification$model,
    order = order,
    transformation = transformation,
    scale = scale,
    n_fit = fit$n,
    eligible = fit$eligible,
    reason = if (fit$eligible) NA_character_ else fit$failure_reason,
    stationary = fit$stable,
    spectral_radius = fit$spectral_radius,
    condition = fit$condition,
    rank = fit$rank,
    sigma2 = fit$sigma2,
    log_likelihood = fit$log_likelihood,
    latent_log_likelihood = fit$latent_log_likelihood,
    log_jacobian = fit$log_jacobian,
    as.list(fit$coef)
  )
  predictions <- NULL
  if (isTRUE(fit$eligible)) {
    fc <- forecast_gaussian_ar(
      fit,
      transform_glucose(
        context$history[rows, lag_columns, drop = FALSE],
        transformation,
        lfo_scale(transformation, scale)
      ),
      horizons,
      future_xreg = if (specification$bolus_spline) stage$scenario
    )
    predictions <- data.frame(
      origin_id = rep(context$origin_id[rows], each = length(horizons)),
      horizon_steps = rep(horizons, times = length(rows)),
      mean = as.vector(t(fc$mean)),
      variance = as.vector(t(fc$variance)),
      model = specification$model,
      transformation = transformation,
      scale = scale
    )
  }
  list(predictions = predictions, diagnostics = diagnostics)
}

summarize_lfo_forecast <- function(forecast, targets, patient_id) {
  data.table::setorderv(forecast, c("origin_id", "horizon_steps"))
  if (
    !identical(forecast$origin_id, targets$origin_id) ||
      !identical(forecast$horizon_steps, targets$horizon_steps)
  ) {
    stop(
      "Every candidate must forecast exactly the same origin and horizon pairs."
    )
  }
  transformation <- forecast$transformation[1L]
  scores <- score_transformed_gaussian(
    targets$target_glucose_mg_dl,
    forecast$mean,
    forecast$variance,
    transformation,
    lfo_scale(transformation, forecast$scale[1L])
  )
  result <- aggregate_gaussian_scores(scores, patient_id, targets$horizon_steps)
  result$pit <- scores$pit
  result
}

combine_lfo_scores <- function(
  summaries,
  targets,
  specifications,
  allow_missing_point = FALSE
) {
  methods <- names(summaries)
  aggregated <- Filter(Negate(is.null), summaries)
  valid <- names(aggregated)

  horizons <- list()
  selection <- list()
  for (weight in c("micro", "macro")) {
    reference <- aggregated[[1L]][[weight]]
    horizons[[weight]] <- data.table::rbindlist(lapply(
      seq_along(valid),
      function(i) {
        scores <- aggregated[[i]][[weight]]
        relative <- compare_lfo_metrics(
          scores,
          reference,
          allow_missing_point
        )$horizons
        group <- specifications$transformation[match(
          valid[i],
          specifications$model
        )]
        cbind(
          model = valid[i],
          transformation = group,
          aggregation = weight,
          scores,
          relative[-1L]
        )
      }
    ))
    selection[[weight]] <- data.table::rbindlist(lapply(
      seq_along(methods),
      function(i) {
        method <- methods[i]
        weight_scores <- horizons[[weight]]
        scores <- weight_scores[weight_scores$model == method, ]
        supported <- nrow(scores) > 0L
        measures <- setdiff(
          names(weight_scores),
          c("model", "transformation", "aggregation", "horizon_steps", "n")
        )
        equal_horizon <- lapply(as.list(scores[, measures, with = FALSE]), mean)
        if (!supported) {
          equal_horizon <- lapply(equal_horizon, function(x) NA_real_)
        }
        data.frame(
          model = method,
          aggregation = weight,
          eligible = supported,
          order = c(NA_integer_, NA_integer_, specifications$order)[i],
          transformation = c(
            NA_character_,
            NA_character_,
            specifications$transformation
          )[i],
          equal_horizon
        )
      }
    ))
  }
  selection <- data.table::rbindlist(selection)
  candidates <- selection[
    which(
      selection$aggregation == "micro" &
        selection$eligible &
        !is.na(selection$order)
    ),
  ]
  best <- candidates[which.min(candidates$delta_nlpd), ]
  best_by_transformation <- data.table::rbindlist(lapply(
    unique(specifications$transformation),
    function(label) {
      group <- candidates[which(candidates$transformation == label), ]
      row <- group[which.min(group$delta_nlpd), ]
      data.frame(
        transformation = label,
        model = if (nrow(row)) row$model else NA_character_,
        order = if (nrow(row)) row$order else NA_integer_,
        delta_nlpd = if (nrow(row)) row$delta_nlpd else NA_real_
      )
    }
  ))
  has_pit <- length(aggregated) > 0L &&
    all(vapply(aggregated, function(x) !is.null(x$pit), logical(1)))
  pit <- if (has_pit) {
    data.table::rbindlist(lapply(seq_along(valid), function(i) {
      data.table::data.table(
        model = valid[i],
        origin_id = targets$origin_id,
        horizon_steps = targets$horizon_steps,
        pit = aggregated[[i]]$pit
      )
    }))
  } else {
    NULL
  }
  list(
    horizon_scores = data.table::rbindlist(horizons),
    patient_scores = data.table::rbindlist(lapply(
      seq_along(valid),
      function(i) {
        cbind(model = valid[i], aggregated[[i]]$patient)
      }
    )),
    selection = selection,
    selected_order = if (nrow(best)) best$order else NA_integer_,
    selected_model = if (nrow(best)) best$model else NA_character_,
    selected_by_transformation = best_by_transformation,
    pit = pit
  )
}
