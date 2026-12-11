#' Build the common sample of CGM forecast origins
#'
#' @param data A table produced by \code{\link{split_cgm_internal}}.
#' @param insulin_history_steps Positive integer giving the number of
#'   five-minute insulin records required, including the one at the origin.
#' @param ma_history_steps Number of glucose records required for moving-average
#'   initialization, including any presample AR state and the origin. The
#'   default, zero, imposes no additional history requirement.
#' @param stride_steps Positive integer spacing of origins on the underlying
#'   five-minute grid. The stride starts at the beginning of each contiguous
#'   recording segment or internal partition, whichever is later.
#' @param partitions Analysis partitions to include. By default these are
#'   `"train"` and `"validation"`. Supply `"test"` explicitly to include
#'   official test outcomes.
#'
#' @details Origins have at least twelve glucose records (ending at the
#'   origin), an unbroken recording segment spanning the required histories
#'   and targets, and a verified insulin record at every required past step.
#'   Validation histories may use preceding official training observations.
#'   All four targets must occur within the analysis partition of the origin.
#'   Future insulin records never enter either history or eligibility.
#'
#' @return A list of data.tables keyed by `origin_id`. `origins` identifies
#'   dataset, participant, partition, segment, timestamp and velocity regime
#'   for the first forecast step. `history` contains glucose and insulin
#'   columns named `glucose_lag_*` and `rapid_insulin_lag_*`, where lag zero
#'   is the origin. `targets` contains observed glucose and its timestamp at
#'   each of horizons 3, 6, 9 and 12, with one row per origin and horizon.
#' @export
build_forecast_origins <- function(
  data,
  insulin_history_steps,
  ma_history_steps = 0L,
  stride_steps = 1L,
  partitions = c("train", "validation")
) {
  require_cgm_columns(
    data,
    c(
      "dataset",
      "participant_id",
      "official_partition",
      "timestamp",
      "analysis_partition",
      "glucose_eligible",
      "glucose_mg_dl",
      "rapid_insulin_observed",
      "rapid_insulin_units"
    )
  )
  check_step_count(insulin_history_steps, "insulin_history_steps", minimum = 1L)
  check_step_count(ma_history_steps, "ma_history_steps", minimum = 0L)
  check_step_count(stride_steps, "stride_steps", minimum = 1L)
  if (
    !length(partitions) ||
      !all(partitions %in% c("train", "validation", "test"))
  ) {
    stop(
      "Choose analysis partitions from 'train', 'validation', and 'test'.",
      call. = FALSE
    )
  }

  data <- assign_cgm_segments(data.table::as.data.table(data))
  valid_partition <- (data$official_partition == "train" &
    data$analysis_partition %in% c("train", "validation")) |
    (data$official_partition == "test" & data$analysis_partition %in% "test")
  if (!all(valid_partition)) {
    stop(
      "Analysis partitions must preserve official test membership.",
      call. = FALSE
    )
  }

  horizons <- c(3L, 6L, 9L, 12L)
  glucose_width <- max(12L, ma_history_steps)
  history_width <- max(glucose_width, insulin_history_steps)
  if (history_width > nrow(data)) {
    index <- integer()
  } else {
    index <- eligible_origin_rows(
      data,
      history_width,
      insulin_history_steps,
      stride_steps,
      partitions,
      max(horizons)
    )
  }

  origin_id <- seq_along(index)
  velocity <- (data$glucose_mg_dl[index] - data$glucose_mg_dl[index - 3L]) /
    15
  identity_columns <- c(
    "dataset",
    "participant_id",
    "official_partition",
    "analysis_partition",
    "segment_id",
    "timestamp"
  )
  origins <- data[index, identity_columns, with = FALSE]
  data.table::set(origins, j = "origin_id", value = origin_id)
  data.table::set(origins, j = "velocity_mg_dl_min", value = velocity)
  data.table::set(
    origins,
    j = "velocity_regime",
    value = velocity_regime(velocity)
  )
  data.table::setkeyv(origins, "origin_id")

  history <- data.table::data.table(origin_id = origin_id)
  for (lag in seq_len(glucose_width) - 1L) {
    data.table::set(
      history,
      j = paste0("glucose_lag_", lag),
      value = data$glucose_mg_dl[index - lag]
    )
  }
  for (lag in seq_len(insulin_history_steps) - 1L) {
    data.table::set(
      history,
      j = paste0("rapid_insulin_lag_", lag),
      value = data$rapid_insulin_units[index - lag]
    )
  }
  data.table::setkeyv(history, "origin_id")

  target_horizons <- rep(horizons, times = length(index))
  target_rows <- rep(index, each = length(horizons)) + target_horizons
  targets <- data.table::data.table(
    origin_id = rep(origin_id, each = length(horizons)),
    horizon_steps = target_horizons,
    horizon_minutes = 5L * target_horizons,
    target_timestamp = data$timestamp[target_rows],
    target_glucose_mg_dl = data$glucose_mg_dl[target_rows]
  )
  data.table::setkeyv(targets, c("origin_id", "horizon_steps"))
  list(origins = origins, history = history, targets = targets)
}

#' Classify the fixed velocity regimes
#'
#' @param velocity Numeric glucose velocity in mg/dL/min, calculated on the
#'   original scale as `(Y[t] - Y[t - 3]) / 15`.
#' @return Integer regime codes 1 for velocities from -2 to 2 inclusive,
#'   2 below -2, and 3 above 2. Missing velocities retain a missing regime.
#' @export
velocity_regime <- function(velocity) {
  if (!is.numeric(velocity) || any(is.infinite(velocity))) {
    stop("`velocity` must be numeric and finite or missing.", call. = FALSE)
  }
  regime <- rep(NA_integer_, length(velocity))
  regime[!is.na(velocity)] <- 1L
  regime[which(velocity < -2)] <- 2L
  regime[which(velocity > 2)] <- 3L
  regime
}

check_step_count <- function(value, name, minimum) {
  if (
    !is.numeric(value) ||
      length(value) != 1L ||
      !is.finite(value) ||
      value != floor(value) ||
      value < minimum ||
      value > .Machine$integer.max
  ) {
    stop(
      "`",
      name,
      "` must be an integer greater than or equal to ",
      minimum,
      ".",
      call. = FALSE
    )
  }
}

eligible_origin_rows <- function(
  data,
  history_width,
  insulin_width,
  stride_steps,
  partitions,
  max_horizon
) {
  row <- seq_len(nrow(data))
  segment <- data$segment_id
  segment_start <- data.table::rleid(segment)
  analysis_segment <- data.table::rleid(segment, data$analysis_partition)
  position <- sequence(tabulate(segment_start))
  analysis_position <- sequence(tabulate(analysis_segment))
  last_unrecorded <- cummax(replace(row, data$rapid_insulin_observed, 0L))

  # The endpoint check covers intervening rows because segment IDs are runs.
  valid <- which(
    !is.na(segment) &
      position >= history_width &
      data$analysis_partition %in% partitions &
      (analysis_position - 1L) %% stride_steps == 0L &
      last_unrecorded <= row - insulin_width &
      row <= nrow(data) - max_horizon
  )
  valid[analysis_segment[valid] == analysis_segment[valid + max_horizon]]
}
