# The tranche measures observations since each person's initial cutoff.
# Tranche zero is the initial prefix. Stage s may use tranches below s.
lfo_index <- function(data, block_steps) {
  check_step_count(block_steps, "block_steps", minimum = 1L)
  require_cgm_columns(
    data,
    c(
      "official_partition",
      "analysis_partition",
      "dataset",
      "participant_id",
      "timestamp",
      "glucose_eligible",
      "glucose_mg_dl"
    )
  )
  training <- data[data$official_partition %in% "train", ]
  training <- assign_cgm_segments(data.table::as.data.table(training))
  if (!all(training$analysis_partition %in% c("train", "validation"))) {
    stop("Official training must have a chronological internal split.")
  }
  group <- data.table::rleidv(training, c("dataset", "participant_id"))
  previous <- data.table::shift(training$analysis_partition)
  same_person <- group == data.table::shift(group, fill = 0L)
  if (
    any(
      same_person &
        previous %in% "validation" &
        training$analysis_partition == "train"
    )
  ) {
    stop("Internal training must precede validation for each participant.")
  }

  observed <- which(!is.na(training$segment_id))
  validation <- observed[training$analysis_partition[observed] == "validation"]
  initial_count <- tabulate(
    group[observed[training$analysis_partition[observed] == "train"]],
    nbins = max(c(group, 0L))
  )
  if (any(initial_count[group[validation]] == 0L)) {
    stop("Every validation trajectory needs a nonempty initial prefix.")
  }
  tranche <- rep(NA_integer_, nrow(training))
  tranche[observed] <- 0L
  tranche[validation] <- ceiling(
    sequence(tabulate(data.table::rleid(group[validation]))) / block_steps
  )
  data.table::set(training, j = "lfo_tranche", value = tranche)
  training
}

conditional_ar_design <- function(index, max_order) {
  row <- seq_len(nrow(index))
  row <- row[row > max_order & !is.na(index$segment_id)]
  same_segment <- index$segment_id[row - max_order] == index$segment_id[row]
  row <- row[which(same_segment)]
  lags <- outer(row, seq_len(max_order), `-`)
  list(
    response = index$glucose_mg_dl[row],
    row = row,
    lags = matrix(
      index$glucose_mg_dl[lags],
      nrow = length(row),
      ncol = max_order
    ),
    tranche = index$lfo_tranche[row]
  )
}

lfo_origin_rows <- function(index, origins) {
  usable <- index[!is.na(index$lfo_tranche), ]
  lookup <- usable[
    origins,
    on = c("dataset", "participant_id", "timestamp"),
    which = TRUE
  ]
  if (anyNA(lookup)) {
    stop(
      "Forecast origins or targets lack a verified timestamp in the LFO index."
    )
  }
  usable$lfo_tranche[lookup]
}

lfo_inputs <- function(origins) {
  ids <- origins$origins$origin_id
  steps <- sort(unique(origins$targets$horizon_steps))
  if (!length(ids)) {
    stop("No paired forecast origins are available.")
  }
  if (
    !identical(ids, origins$history$origin_id) ||
      !identical(origins$targets$origin_id, rep(ids, each = length(steps))) ||
      !identical(origins$targets$horizon_steps, rep(steps, times = length(ids)))
  ) {
    stop("Origin histories and targets must align.")
  }
  k <- seq_len(12L)
  history <- as.matrix(origins$history[,
    paste0("glucose_lag_", k - 1L),
    with = FALSE
  ])
  list(history = history, horizons = steps)
}

lfo_prefix_manifest <- function(index, stages) {
  data.table::rbindlist(lapply(stages, function(stage) {
    available <- index[which(index$lfo_tranche < stage), ]
    cols <- c("dataset", "participant_id")
    group <- data.table::rleidv(available, cols)
    last <- !duplicated(group, fromLast = TRUE)
    manifest <- available[last, cols, with = FALSE]
    manifest$stage <- stage
    manifest$prefix_end <- available$timestamp[last]
    manifest$prefix_observations <- tabulate(group)
    manifest
  }))
}
