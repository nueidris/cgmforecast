replacebg_window <- function(data, settings) {
  width <- settings$window_days * 86400
  group <- floor(
    as.numeric(difftime(
      data$timestamp,
      min(data$timestamp),
      units = "secs"
    )) /
      width
  )
  history <- settings$insulin_history_steps
  # Both the fit and validation require this many distinct records, so bins
  # in very sparse weeks can be screened before constructing lag matrices.
  minimum <- settings$min_initial_transitions +
    settings$min_validation_origins +
    12L +
    history
  for (week in sort(unique(group))) {
    rows <- which(group == week)
    if (length(rows) < minimum) {
      next
    }
    split <- split_cgm_internal(data[rows, ], settings$train_fraction)
    index <- lfo_index(split, min(settings$block_steps))
    fit_design <- lfo_bolus_design(
      index,
      conditional_ar_design(index, max(settings$orders)),
      history
    )
    initial <- sum(fit_design$tranche == 0)
    if (initial < settings$min_initial_transitions) {
      next
    }
    origins <- build_forecast_origins(
      split,
      history,
      stride_steps = settings$stride_steps,
      partitions = "validation"
    )
    calibration <- build_forecast_origins(split, history, partitions = "train")
    if (
      nrow(origins$origins) >= settings$min_validation_origins &&
        nrow(calibration$origins) > 0L
    ) {
      return(list(
        data = split,
        initial = initial,
        paired_transitions = length(fit_design$row)
      ))
    }
  }
  NULL
}

freeze_replacebg_pilot <- function(records, settings) {
  data <- standardize_cgm(records)
  if (
    !nrow(data) ||
      any(data$official_partition != "train") ||
      any(data$dataset != "ReplaceBG")
  ) {
    stop("The ReplaceBG pilot requires eligible official training records.")
  }
  people <- split(seq_len(nrow(data)), data$participant_id)
  usable <- list()
  checked <- 0L
  for (rows in people) {
    checked <- checked + 1L
    window <- replacebg_window(data[rows, ], settings)
    if (!is.null(window)) {
      usable[[length(usable) + 1L]] <- window
    }
    if (length(usable) == settings$pilot_participants) {
      break
    }
  }
  if (length(usable) != settings$pilot_participants) {
    stop("Only ", length(usable), " qualifying pilot windows were found.")
  }

  frozen <- data.table::rbindlist(lapply(usable, `[[`, "data"))
  frozen <- assign_cgm_segments(frozen)
  origins <- build_forecast_origins(
    frozen,
    settings$insulin_history_steps,
    stride_steps = settings$stride_steps,
    partitions = "validation"
  )
  manifest <- data.frame(
    participants = length(usable),
    participants_screened = checked,
    observations = nrow(frozen),
    initial_observations = sum(frozen$analysis_partition == "train"),
    initial_eligible_transitions = sum(vapply(
      usable,
      `[[`,
      numeric(1),
      "initial"
    )),
    paired_transitions = sum(vapply(
      usable,
      `[[`,
      numeric(1),
      "paired_transitions"
    )),
    origins = nrow(origins$origins),
    targets = nrow(origins$targets),
    cohort_md5 = replacebg_pilot_fingerprint(frozen),
    origin_keys_md5 = replacebg_pilot_fingerprint(replacebg_origin_keys(
      origins$origins
    ))
  )
  list(data = frozen, origins = origins$origins, manifest = manifest)
}

replacebg_origin_keys <- function(origins) {
  as.data.frame(origins)[, c(
    "dataset",
    "participant_id",
    "timestamp",
    "analysis_partition"
  )]
}

replacebg_pilot_fingerprint <- function(data) {
  path <- tempfile()
  on.exit(unlink(path))
  saveRDS(as.data.frame(data), path, version = 3L, compress = FALSE)
  unname(tools::md5sum(path))
}

run_replacebg_cadence <- function(
  frozen,
  settings,
  block_steps,
  transformations = "identity",
  workers = 1L
) {
  timing <- system.time({
    result <- evaluate_gaussian_lfo(
      frozen$data,
      settings$orders,
      block_steps,
      settings$insulin_history_steps,
      settings$stride_steps,
      transformations = transformations,
      bolus_spline = TRUE,
      workers = workers
    )
  })
  if (
    !identical(
      replacebg_origin_keys(result$origins),
      replacebg_origin_keys(frozen$origins)
    )
  ) {
    stop("Refit cadence changed the frozen ReplaceBG origin keys.")
  }
  diagnostics <- result$diagnostics
  if (
    length(unique(diagnostics$model)) !=
      2L * length(settings$orders) * length(transformations) ||
      !all(table(diagnostics$stage, diagnostics$model) == 1L)
  ) {
    stop("A stage did not evaluate the full AR/X candidate grid.")
  }
  paired_n <- tapply(diagnostics$n_fit, diagnostics$stage, function(x) {
    length(unique(x))
  })
  if (any(paired_n != 1L)) {
    stop("AR and ARX did not share their fitted transitions.")
  }
  # Check that each origin is scored strictly after its own participant's
  # last fitted-prefix observation.
  prefixes <- result$prefixes
  origins <- result$origins
  cutoffs <- prefixes[
    origins,
    on = c("dataset", "participant_id", "stage" = "lfo_stage")
  ]
  if (
    nrow(cutoffs) != nrow(origins) ||
      anyNA(cutoffs$prefix_end) ||
      any(cutoffs$prefix_end >= cutoffs$timestamp)
  ) {
    stop("LFO prefix is not strictly before all matched validation origins.")
  }
  measures <- data.frame(
    block_steps = block_steps,
    refit_stages = length(unique(diagnostics$stage)),
    origins = nrow(origins),
    candidate_fits = nrow(diagnostics),
    invalid_fits = sum(!diagnostics$eligible),
    elapsed_seconds = timing[["elapsed"]],
    origin_keys_md5 = frozen$manifest$origin_keys_md5
  )
  list(
    timing = measures,
    selection = result$selection,
    scores = result$horizon_scores,
    patient_scores = result$patient_scores,
    diagnostics = diagnostics,
    profiles = result$profiles,
    profile_grid = result$profile_grid
  )
}

prepare_replacebg_pilot <- function(source_path, train_path, sha256, settings) {
  records <- extract_replacebg_training(
    source_path,
    train_path,
    n_participants = settings$candidate_participants,
    expected_source_sha256 = sha256,
    history_steps = settings$insulin_history_steps
  )
  frozen <- freeze_replacebg_pilot(records, settings)
  frozen$audit <- attr(records, "audit")
  frozen
}

run_replacebg_pilot <- function(
  frozen,
  settings,
  manifest_files,
  workers = 1L
) {
  if (!all(file.exists(manifest_files))) {
    stop("Freeze the ReplaceBG pilot manifest before fitting.")
  }
  fits <- lapply(settings$block_steps, function(steps) {
    run_replacebg_cadence(frozen, settings, steps, workers = workers)
  })
  combine <- function(name) {
    data.table::rbindlist(Map(
      function(fit, steps) {
        cbind(block_steps = steps, fit[[name]])
      },
      fits,
      settings$block_steps
    ))
  }
  timing <- data.table::rbindlist(lapply(fits, `[[`, "timing"))
  selection <- combine("selection")
  scores <- combine("scores")
  diagnostics <- combine("diagnostics")
  first_fits <- diagnostics[diagnostics$stage == min(diagnostics$stage), ]
  if (
    length(unique(first_fits$n_fit)) != 1L ||
      unique(first_fits$n_fit) != frozen$manifest$initial_eligible_transitions
  ) {
    stop("Cadences must start from the same frozen training transitions.")
  }
  micro <- selection[
    selection$aggregation == "micro" & !is.na(selection$order),
  ]
  row_eligible <- split(micro$eligible, micro$model)
  comparable <- names(row_eligible)[vapply(row_eligible, all, logical(1))]
  micro <- micro[micro$model %in% comparable, ]
  micro$family <- ifelse(startsWith(micro$model, "ARX("), "ARX", "AR")
  winners <- lapply(settings$block_steps, function(steps) {
    at_step <- micro[micro$block_steps == steps, ]
    if (!setequal(at_step$family, c("AR", "ARX"))) {
      stop("No common eligible candidates in one of the paired model families.")
    }
    rows <- split(at_step, at_step$family)
    data.table::rbindlist(lapply(rows, function(x) x[which.min(x$nlpd), ]))
  })
  by_cadence <- data.table::rbindlist(winners)
  reference_models <- winners[[which.min(settings$block_steps)]]$model
  fixed_order <- micro[micro$model %in% reference_models, ]
  same_order <- merge(
    micro[micro$family == "AR", c("block_steps", "order", "nlpd")],
    micro[micro$family == "ARX", c("block_steps", "order", "nlpd")],
    by = c("block_steps", "order"),
    suffixes = c("_ar", "_arx")
  )
  same_order$nlpd_arx_minus_ar <- same_order$nlpd_arx - same_order$nlpd_ar
  list(
    cadence_timing = timing,
    selected_by_cadence = by_cadence,
    fixed_order_cadence = fixed_order,
    same_order_comparison = same_order,
    candidate_selection = selection,
    horizon_scores = scores,
    fit_diagnostics = diagnostics
  )
}
