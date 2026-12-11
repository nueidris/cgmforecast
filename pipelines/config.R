read_validation_settings <- function(path) {
  settings <- yaml::read_yaml(path)
  fraction <- settings$train_fraction
  if (
    !is.numeric(fraction) ||
      length(fraction) != 1L ||
      !is.finite(fraction) ||
      fraction < 0.5 ||
      fraction >= 1
  ) {
    stop("train_fraction must be in [0.5, 1).")
  }
  validate_count(settings$stride_steps, "stride_steps", minimum = 1)
  settings
}

validate_count <- function(value, key, minimum) {
  if (
    !is.numeric(value) ||
      length(value) != 1L ||
      !is.finite(value) ||
      value < minimum ||
      value > .Machine$integer.max ||
      value != floor(value)
  ) {
    stop(key, " must be an integer of at least ", minimum, ".")
  }
}

read_smoke_settings <- function(path) {
  settings <- yaml::read_yaml(path)
  validate_count(settings$insulin_history_steps, "insulin_history_steps", 1)
  validate_count(settings$ma_history_steps, "ma_history_steps", 0)
  for (key in c("n_participants", "n_train", "n_test")) {
    validate_count(settings[[key]], key, 1)
  }
  settings
}
