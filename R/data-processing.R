#' Standardize longitudinal CGM records
#'
#' @param data A data frame with `dataset`, `participant_id`,
#'   `official_partition` (`"train"` or `"test"`), `timestamp` (POSIXct),
#'   and `glucose_mg_dl` (numeric). Optional columns are
#'   `native_cgm_interval_minutes`, `glucose_provenance`,
#'   `rapid_insulin_units`, and `rapid_insulin_provenance`. The data adapter
#'   supplies documented native cadence and assigns insulin to the interval
#'   ending at `timestamp`, using only rapid-acting bolus information known by
#'   that time.
#'
#' @details
#' `glucose_provenance` accepts `"native_observed"`, `"interpolated"`,
#' `"unknown"`, and `"missing"`. CGM is eligible only with a confirmed native
#' five-minute cadence and a native observation. `rapid_insulin_provenance`
#' accepts `"recorded"`, `"unknown"`, and `"missing"`. A recorded zero
#' requires verified recording coverage for that interval. Missing values
#' remain `NA`. Supplied values with absent provenance are labelled `"unknown"`.
#' Duplicate timestamps within an official partition, dataset and participant
#' are retained and flagged. They break segments, as do unusable CGM rows and
#' any interval other than five minutes. The intake audit checks ordering
#' across the official split separately.
#'
#' @return A sorted data.table with timestamps in UTC, provenance and
#'   eligibility flags, and recording segment membership. Ineligible rows
#'   have an `NA` segment ID.
#' @importFrom data.table data.table
#' @export
standardize_cgm <- function(data) {
  required <- c(
    "dataset",
    "participant_id",
    "official_partition",
    "timestamp",
    "glucose_mg_dl"
  )
  require_cgm_columns(data, required)

  dataset <- as.character(data$dataset)
  participant_id <- as.character(data$participant_id)
  if (
    anyNA(dataset) ||
      anyNA(participant_id) ||
      any(!nzchar(dataset)) ||
      any(!nzchar(participant_id))
  ) {
    stop("Dataset and participant IDs must be present.", call. = FALSE)
  }
  official_partition <- as.character(data$official_partition)
  if (!all(official_partition %in% c("train", "test"))) {
    stop("Official partitions must be 'train' or 'test'.", call. = FALSE)
  }
  if (
    !inherits(data$timestamp, "POSIXct") ||
      any(!is.finite(as.numeric(data$timestamp)))
  ) {
    stop("Timestamps must be finite POSIXct values.", call. = FALSE)
  }

  glucose <- verify_cgm_numeric(data, "glucose_mg_dl", positive = TRUE)
  cadence <- verify_cgm_numeric(
    data,
    "native_cgm_interval_minutes",
    positive = TRUE
  )
  rapid_insulin <- verify_cgm_numeric(data, "rapid_insulin_units")
  glucose_provenance <- standardize_provenance(
    data,
    "glucose_provenance",
    glucose,
    observed = "native_observed",
    other = "interpolated"
  )
  rapid_insulin_provenance <- standardize_provenance(
    data,
    "rapid_insulin_provenance",
    rapid_insulin,
    observed = "recorded"
  )

  result <- data.table::data.table(
    dataset = dataset,
    participant_id = participant_id,
    official_partition = official_partition,
    timestamp = as.POSIXct(
      as.numeric(data$timestamp),
      origin = "1970-01-01",
      tz = "UTC"
    ),
    glucose_mg_dl = glucose,
    native_cgm_interval_minutes = cadence,
    glucose_provenance = glucose_provenance,
    glucose_eligible = cadence %in% 5 & glucose_provenance == "native_observed",
    rapid_insulin_units = rapid_insulin,
    rapid_insulin_provenance = rapid_insulin_provenance,
    rapid_insulin_observed = rapid_insulin_provenance == "recorded"
  )
  assign_cgm_segments(result)
}

#' Split each official training trajectory chronologically
#'
#' @param data A table produced by \code{\link{standardize_cgm}}.
#' @param train_fraction Fraction in `[0.5, 1)`. The cutoff is the timestamp
#'   of the ceiling of this fraction times the count of verified native CGM
#'   observations at unique timestamps in each official training trajectory.
#'   If there are no such observations, the group remains labelled `"train"`.
#'
#' @return A new data.table with `analysis_partition` set to `"train"`,
#'   `"validation"`, or `"test"`. The official membership is preserved.
#' @export
split_cgm_internal <- function(data, train_fraction = 0.75) {
  require_cgm_columns(
    data,
    c(
      "dataset",
      "participant_id",
      "official_partition",
      "timestamp",
      "glucose_eligible"
    )
  )
  if (
    !is.numeric(train_fraction) ||
      length(train_fraction) != 1L ||
      !is.finite(train_fraction) ||
      train_fraction < 0.5 ||
      train_fraction >= 1
  ) {
    stop("`train_fraction` must be in [0.5, 1).", call. = FALSE)
  }

  data <- assign_cgm_segments(data.table::as.data.table(data))
  training <- which(data$official_partition == "train")
  group <- data.table::rleidv(data, cols = c("dataset", "participant_id"))
  analysis_partition <- data$official_partition

  for (rows in split(training, group[training])) {
    eligible <- rows[!is.na(data$segment_id[rows])]
    if (length(eligible) > 0L) {
      cutoff <- eligible[ceiling(train_fraction * length(eligible))]
      after_cutoff <- data$timestamp[rows] > data$timestamp[cutoff]
      analysis_partition[rows[after_cutoff]] <- "validation"
    }
  }

  data.table::set(data, j = "analysis_partition", value = analysis_partition)
  data
}

require_cgm_columns <- function(data, columns) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame or data.table.", call. = FALSE)
  }
  missing <- setdiff(columns, names(data))
  if (length(missing) > 0L) {
    stop("Missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}

verify_cgm_numeric <- function(data, column, positive = FALSE) {
  values <- data[[column]]
  if (is.null(values) || (is.logical(values) && all(is.na(values)))) {
    return(rep(NA_real_, nrow(data)))
  }
  if (
    !is.numeric(values) ||
      is.object(values) ||
      !is.null(dim(values)) ||
      any(is.infinite(values)) ||
      any(values < 0, na.rm = TRUE) ||
      (positive && any(values == 0, na.rm = TRUE))
  ) {
    range <- if (positive) "positive" else "nonnegative"
    stop(
      "`",
      column,
      "` must contain finite ",
      range,
      " numbers or missing values.",
      call. = FALSE
    )
  }
  values[is.na(values)] <- NA_real_
  as.numeric(values)
}

standardize_provenance <- function(
  data,
  column,
  values,
  observed,
  other = character()
) {
  provenance <- as.character(data[[column]])
  if (is.null(data[[column]])) {
    provenance <- rep(NA_character_, length(values))
  }
  unset <- is.na(provenance)
  provenance[unset & is.na(values)] <- "missing"
  provenance[unset & !is.na(values)] <- "unknown"
  allowed <- c(observed, other, "missing", "unknown")
  if (
    !all(provenance %in% allowed) ||
      any(is.na(values) & provenance %in% c(observed, other)) ||
      any(!is.na(values) & provenance == "missing")
  ) {
    stop(
      "Inconsistent values or unsupported labels in `",
      column,
      "`.",
      call. = FALSE
    )
  }
  provenance
}

assign_cgm_segments <- function(data) {
  groups <- c("official_partition", "dataset", "participant_id")
  timestamp_key <- c(groups, "timestamp")
  # Sort the development partition first so that holdout row counts cannot
  # change training segment IDs.
  data.table::setorderv(data, timestamp_key, order = c(-1L, 1L, 1L, 1L))
  duplicate_timestamp <- duplicated(data, by = timestamp_key) |
    duplicated(data, by = timestamp_key, fromLast = TRUE)
  usable <- data$glucose_eligible & !duplicate_timestamp
  group <- data.table::rleidv(data, cols = groups)
  seconds <- as.numeric(data$timestamp)
  contiguous <- usable &
    data.table::shift(usable, fill = FALSE) &
    group == data.table::shift(group, fill = 0L) &
    seconds - data.table::shift(seconds, fill = Inf) == 300

  segment_id <- cumsum(!contiguous)
  segment_id[!usable] <- NA_integer_
  data.table::set(data, j = "duplicate_timestamp", value = duplicate_timestamp)
  data.table::set(data, j = "segment_id", value = segment_id)
  data
}
