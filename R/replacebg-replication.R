replacebg_replication_window <- function(data, settings) {
  width <- settings$window_days * 86400
  week <- floor(
    (as.numeric(data$timestamp) -
      min(as.numeric(data$timestamp))) /
      width
  )
  windows <- split(seq_len(nrow(data)), week)
  weeks <- sort(as.integer(names(windows)[lengths(windows) >= 500L]))
  for (early in weeks) {
    # Skip at least one whole intervening week to force a segment boundary.
    for (late in weeks[weeks >= early + 2L]) {
      rows <- c(windows[[as.character(early)]], windows[[as.character(late)]])
      series <- split_cgm_internal(data[rows, ], settings$train_fraction)
      index <- lfo_index(series, settings$block_steps[1L])
      design <- lfo_bolus_design(
        index,
        conditional_ar_design(index, max(settings$orders)),
        settings$insulin_history_steps
      )
      if (sum(design$tranche == 0L) < settings$min_initial_transitions) {
        next
      }
      origins <- build_forecast_origins(
        series,
        settings$insulin_history_steps,
        stride_steps = settings$stride_steps,
        partitions = c("train", "validation")
      )$origins
      if (
        any(origins$analysis_partition == "train") &&
          sum(origins$analysis_partition == "validation") >=
            settings$min_validation_origins
      ) {
        return(series)
      }
    }
  }
  NULL
}

summarize_frozen_replication <- function(data, settings, sample) {
  data <- assign_cgm_segments(data)
  history <- settings$insulin_history_steps
  index <- lfo_index(data, settings$block_steps[1L])
  design <- lfo_bolus_design(
    index,
    conditional_ar_design(index, max(settings$orders)),
    history
  )
  origins <- build_forecast_origins(
    index,
    history,
    stride_steps = settings$stride_steps,
    partitions = "validation"
  )
  manifest <- data.frame(
    sample = sample,
    participants = length(unique(data$participant_id)),
    observations = nrow(data),
    initial_observations = sum(data$analysis_partition == "train"),
    initial_eligible_transitions = sum(design$tranche == 0L),
    paired_transitions = length(design$row),
    origins = nrow(origins$origins),
    targets = nrow(origins$targets),
    cohort_md5 = replacebg_pilot_fingerprint(data),
    origin_keys_md5 = replacebg_pilot_fingerprint(replacebg_origin_keys(
      origins$origins
    ))
  )
  list(data = data, origins = origins$origins, manifest = manifest)
}

freeze_replacebg_replication <- function(
  records,
  settings,
  exclude_participants = character()
) {
  if (
    !nrow(records) ||
      any(records$dataset != "ReplaceBG") ||
      any(records$official_partition != "train")
  ) {
    stop("Replication requires only ReplaceBG official training records.")
  }
  if (
    settings$sensitivity_participants < 1L ||
      settings$sensitivity_participants >= settings$participants ||
      !identical(as.integer(settings$block_steps), c(72L, 18L))
  ) {
    stop("Invalid ReplaceBG replication sample or cadence settings.")
  }
  data <- standardize_cgm(records)
  people <- split(seq_len(nrow(data)), data$participant_id)
  people <- people[!names(people) %in% exclude_participants]
  eligible <- list()
  screened <- 0L
  for (rows in people) {
    screened <- screened + 1L
    selected <- replacebg_replication_window(data[rows, ], settings)
    if (!is.null(selected)) {
      eligible[[length(eligible) + 1L]] <- selected
    }
    if (length(eligible) == settings$participants) {
      break
    }
  }
  if (length(eligible) != settings$participants) {
    stop("Only ", length(eligible), " participants qualified for replication.")
  }
  subset_indices <- floor(
    (seq_len(settings$sensitivity_participants) - 0.5) *
      settings$participants /
      settings$sensitivity_participants
  ) +
    1L
  full <- summarize_frozen_replication(
    data.table::rbindlist(eligible),
    settings,
    "full"
  )
  sensitivity <- summarize_frozen_replication(
    data.table::rbindlist(eligible[subset_indices]),
    settings,
    "sensitivity"
  )
  manifest <- rbind(full$manifest, sensitivity$manifest)
  manifest$participants_screened <- screened
  manifest$windows_per_participant <- 2L
  list(full = full, sensitivity = sensitivity, manifest = manifest)
}

run_replacebg_replication <- function(frozen, settings, workers = 1L) {
  jobs <- list(
    list(sample = "full", cadence = 72L),
    list(sample = "sensitivity", cadence = 72L),
    list(sample = "sensitivity", cadence = 18L)
  )
  runs <- lapply(jobs, function(job) {
    cohort <- frozen[[job$sample]]
    result <- run_replacebg_cadence(
      cohort,
      settings,
      job$cadence,
      workers = workers
    )
    first <- result$diagnostics$stage == min(result$diagnostics$stage)
    if (
      any(
        result$diagnostics$n_fit[first] !=
          cohort$manifest$initial_eligible_transitions
      )
    ) {
      stop("The replication fit changed the frozen initial sample.")
    }
    result
  })
  collect <- function(name) {
    data.table::rbindlist(Map(
      function(job, result) {
        cbind(sample = job$sample, cadence = job$cadence, result[[name]])
      },
      jobs,
      runs
    ))
  }
  selection <- as.data.frame(collect("selection"))
  candidates <- selection[selection$eligible & !is.na(selection$order), ]
  candidates$family <- ifelse(startsWith(candidates$model, "ARX("), "ARX", "AR")
  groups <- split(
    candidates,
    list(
      candidates$sample,
      candidates$cadence,
      candidates$aggregation,
      candidates$family
    ),
    drop = TRUE
  )
  selected <- data.table::rbindlist(lapply(groups, function(rows) {
    rows[which.min(rows$nlpd), ]
  }))
  keys <- c("sample", "cadence", "aggregation", "order")
  ar <- candidates[candidates$family == "AR", c(keys, "nlpd")]
  arx <- candidates[candidates$family == "ARX", c(keys, "nlpd")]
  matched <- merge(ar, arx, by = keys, suffixes = c("_ar", "_arx"))
  matched$nlpd_arx_minus_ar <- matched$nlpd_arx - matched$nlpd_ar
  list(
    timing = collect("timing"),
    selected = selected,
    same_order_comparison = matched,
    candidate_selection = selection,
    horizon_scores = collect("scores"),
    patient_scores = collect("patient_scores"),
    fit_diagnostics = collect("diagnostics")
  )
}
