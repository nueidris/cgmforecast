#' Generate a deterministic longitudinal CGM fixture
#'
#' @param n_participants Number of distinct synthetic participants.
#' @param n_train,n_test Number of measurements per participant in each official
#'   partition. Both partitions use five-minute intervals.
#' @return A data.table in the input format of \code{\link{standardize_cgm}}. The
#'   glucose trajectories and verified rapid-insulin records are generated
#'   from fixed formulae for testing data interfaces.
#' @export
simulate_cgm <- function(n_participants = 2L, n_train = 144L, n_test = 72L) {
  check_step_count(n_participants, "n_participants", minimum = 1L)
  check_step_count(n_train, "n_train", minimum = 1L)
  check_step_count(n_test, "n_test", minimum = 1L)

  n_steps <- n_train + n_test
  participant <- rep(seq_len(n_participants), each = n_steps)
  step <- rep(seq_len(n_steps) - 1L, times = n_participants)
  data.table::data.table(
    dataset = "synthetic",
    participant_id = sprintf("P%03d", participant),
    official_partition = ifelse(step < n_train, "train", "test"),
    timestamp = as.POSIXct("2025-01-01", tz = "UTC") + step * 300,
    glucose_mg_dl = 130 +
      7 * participant +
      58 * sin((step + 3 * participant) * pi / 15) +
      9 * cos((step + 2 * participant) * pi / 37),
    native_cgm_interval_minutes = 5,
    glucose_provenance = "native_observed",
    rapid_insulin_units = ifelse((step + participant) %% 24L == 0L, 2, 0),
    rapid_insulin_provenance = "recorded"
  )
}
