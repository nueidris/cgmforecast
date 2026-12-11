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
#' @param bolus_spline Compare identity AR and ARX on the same training
#'   transitions and origins using four natural cubic lag basis columns.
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
  bolus_spline = FALSE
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
  if (bolus_spline && !identical(transformations, "identity")) {
    stop("The first spline AR/X comparison uses the identity scale.")
  }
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

  design <- conditional_ar_design(index, max(orders))
  if (bolus_spline) {
    design <- lfo_bolus_design(index, design, insulin_history_steps)
    dose_columns <- paste0(
      "rapid_insulin_lag_",
      seq_len(insulin_history_steps) - 1L
    )
    inputs$doses <- as.matrix(evaluation$history[, dose_columns, with = FALSE])
  }
  prepared <- prepare_lfo_candidates(
    orders,
    transformations,
    design,
    softplus_bounds
  )
  candidates <- prepared$specifications
  candidates$bolus_spline <- FALSE
  if (bolus_spline) {
    arx <- candidates
    arx$bolus_spline <- TRUE
    arx$model <- paste0("ARX(", arx$order, ")")
    candidates <- rbind(candidates, arx)
  }
  results <- lapply(stages, function(stage) {
    evaluate_lfo_stage(
      stage,
      origin_stage,
      inputs,
      evaluation,
      design,
      calibration,
      calibration_stage,
      candidates
    )
  })

  predictions <- data.table::rbindlist(lapply(results, `[[`, "predictions"))
  diagnostics <- data.table::rbindlist(lapply(results, `[[`, "diagnostics"))
  scored <- score_lfo_predictions(
    predictions,
    diagnostics,
    evaluation,
    candidates
  )
  c(
    scored,
    list(
      prefixes = lfo_prefix_manifest(index, stages),
      origins = cbind(evaluation$origins, lfo_stage = origin_stage),
      diagnostics = diagnostics,
      profiles = candidates[candidates$transformation == "softplus", ],
      profile_grid = prepared$grid,
      calibration = data.table::rbindlist(lapply(results, `[[`, "calibration"))
    )
  )
}

evaluate_lfo_stage <- function(
  stage,
  origin_stage,
  inputs,
  evaluation,
  design,
  calibration,
  calibration_stage,
  specifications
) {
  rows <- which(origin_stage == stage)
  history <- evaluation$history[rows, ]
  train <- design$tranche < stage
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
  references <- lapply(c("persistence", "extrapolation"), function(method) {
    fit <- fit_baseline(history_train, targets, method)
    out <- predict_baseline(fit, history, inputs$horizons)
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

  scenario <- if (!is.null(inputs$doses)) {
    bolus_spline_scenario(
      inputs$doses[rows, , drop = FALSE],
      max(inputs$horizons)
    )
  }
  candidates <- lapply(seq_len(nrow(specifications)), function(i) {
    specification <- specifications[i, ]
    order <- specification$order
    lag_columns <- seq_len(order)
    transformation <- specification$transformation
    scale <- specification$scale
    if (!specification$profile_eligible) {
      return(list(
        predictions = NULL,
        diagnostics = data.frame(
          stage = stage,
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
      stage = stage,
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
          inputs$history[rows, lag_columns, drop = FALSE],
          transformation,
          lfo_scale(transformation, scale)
        ),
        inputs$horizons,
        future_xreg = if (specification$bolus_spline) scenario
      )
      predictions <- data.frame(
        origin_id = rep(history$origin_id, each = length(inputs$horizons)),
        horizon_steps = rep(inputs$horizons, times = length(rows)),
        mean = as.vector(t(fc$mean)),
        variance = as.vector(t(fc$variance)),
        model = specification$model,
        transformation = transformation,
        scale = scale
      )
    }
    list(predictions = predictions, diagnostics = diagnostics)
  })
  list(
    predictions = data.table::rbindlist(c(
      lapply(references, `[[`, "predictions"),
      lapply(candidates, `[[`, "predictions")
    )),
    diagnostics = data.table::rbindlist(
      lapply(candidates, `[[`, "diagnostics"),
      fill = TRUE
    ),
    calibration = data.table::rbindlist(lapply(references, `[[`, "calibration"))
  )
}

score_lfo_predictions <- function(
  predictions,
  diagnostics,
  evaluation,
  specifications
) {
  methods <- c("persistence", "extrapolation", specifications$model)
  invalid <- unique(diagnostics$model[!diagnostics$eligible])
  valid <- methods[!methods %in% invalid]
  targets <- evaluation$targets
  people <- data.table::rleidv(
    evaluation$origins,
    c("dataset", "participant_id")
  )
  patient_id <- people[match(targets$origin_id, evaluation$origins$origin_id)]
  raw <- lapply(valid, function(method) {
    forecast <- predictions[predictions$model == method, ]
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
    score_transformed_gaussian(
      targets$target_glucose_mg_dl,
      forecast$mean,
      forecast$variance,
      transformation,
      lfo_scale(transformation, forecast$scale[1L])
    )
  })
  aggregated <- lapply(
    raw,
    aggregate_gaussian_scores,
    participant_id = patient_id,
    horizon_steps = targets$horizon_steps
  )

  horizons <- list()
  selection <- list()
  for (weight in c("micro", "macro")) {
    reference <- aggregated[[1L]][[weight]]
    horizons[[weight]] <- data.table::rbindlist(lapply(
      seq_along(valid),
      function(i) {
        scores <- aggregated[[i]][[weight]]
        relative <- compare_gaussian_scores(scores, reference)$horizons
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
  pit <- data.table::rbindlist(lapply(seq_along(valid), function(i) {
    data.table::data.table(
      model = valid[i],
      origin_id = targets$origin_id,
      horizon_steps = targets$horizon_steps,
      pit = raw[[i]]$pit
    )
  }))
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
