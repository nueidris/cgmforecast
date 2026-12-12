#' @importFrom rlang %||%
check_step_count <- function(
  value,
  name,
  minimum = 1L,
  call = rlang::caller_env()
) {
  if (
    !is.numeric(value) ||
      length(value) != 1L ||
      !is.finite(value) ||
      value != floor(value) ||
      value < minimum ||
      value > .Machine$integer.max
  ) {
    cli::cli_abort(
      "{.arg {name}} must be an integer greater than or equal to {minimum}.",
      call = call
    )
  }
  as.integer(value)
}

check_scalar_int <- function(
  x,
  min = -Inf,
  max = Inf,
  allow_null = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (allow_null && is.null(x)) {
    return(NULL)
  }
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      !is.finite(x) ||
      x != floor(x) ||
      x < min ||
      x > max ||
      abs(x) > .Machine$integer.max
  ) {
    cli::cli_abort(
      "{.arg {arg}} must be a finite integer scalar between {min} and {max}.",
      call = call
    )
  }
  as.integer(x)
}

check_seed <- function(
  seed,
  arg = rlang::caller_arg(seed),
  call = rlang::caller_env()
) {
  if (is.null(seed)) {
    return(NULL)
  }
  if (
    !is.numeric(seed) ||
      length(seed) != 1L ||
      !is.finite(seed) ||
      seed != floor(seed) ||
      abs(seed) > .Machine$integer.max
  ) {
    cli::cli_abort(
      "{.arg {arg}} must be {.code NULL} or a finite integer scalar.",
      call = call
    )
  }
  as.integer(seed)
}

with_local_rng <- function(seed, code) {
  if (!is.null(seed)) {
    withr::local_seed(
      seed,
      .rng_kind = "L'Ecuyer-CMRG",
      .rng_normal_kind = "Inversion",
      .rng_sample_kind = "Rejection"
    )
  }
  force(code)
}

check_positive_scalar <- function(
  x,
  allow_inf = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  valid <- is.numeric(x) &&
    length(x) == 1L &&
    !is.na(x) &&
    (allow_inf || is.finite(x)) &&
    x > 0
  if (!valid) {
    cli::cli_abort(
      "{.arg {arg}} must be a positive {if (allow_inf) '(or Inf) ' else 'finite '}scalar.",
      call = call
    )
  }
  as.numeric(x)
}

check_probability_scalar <- function(
  x,
  closed_right = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  upper_ok <- if (isTRUE(closed_right)) x <= 1 else x < 1
  if (
    !is.numeric(x) ||
      length(x) != 1L ||
      !is.finite(x) ||
      x <= 0 ||
      !upper_ok
  ) {
    bound <- if (isTRUE(closed_right)) "(0, 1]" else "(0, 1)"
    cli::cli_abort(
      "{.arg {arg}} must be a finite probability in {bound}.",
      call = call
    )
  }
  as.numeric(x)
}

check_ar_orders <- function(
  orders,
  min_order = 1L,
  max_order = 12L,
  arg = rlang::caller_arg(orders),
  call = rlang::caller_env()
) {
  if (
    !is.numeric(orders) ||
      !length(orders) ||
      any(!is.finite(orders)) ||
      any(orders != floor(orders)) ||
      anyDuplicated(orders) ||
      any(orders < min_order | orders > max_order)
  ) {
    cli::cli_abort(
      "{.arg {arg}} must contain distinct integer orders between {min_order} and {max_order}.",
      call = call
    )
  }
  sort(as.integer(orders))
}

check_horizons <- function(
  horizons,
  arg = rlang::caller_arg(horizons),
  call = rlang::caller_env()
) {
  if (
    !is.numeric(horizons) ||
      !length(horizons) ||
      any(!is.finite(horizons)) ||
      any(horizons < 1) ||
      any(horizons != floor(horizons)) ||
      any(horizons > .Machine$integer.max) ||
      anyDuplicated(horizons)
  ) {
    cli::cli_abort(
      "{.arg {arg}} must contain distinct positive integer steps.",
      call = call
    )
  }
  as.integer(horizons)
}

check_bayesian_transformation <- function(
  transformation,
  arg = rlang::caller_arg(transformation),
  call = rlang::caller_env()
) {
  if (
    is.character(transformation) &&
      length(transformation) == 1L &&
      identical(transformation, "log")
  ) {
    cli::cli_abort(
      "Log-Gaussian Bayesian inference is excluded by experimental protocol.",
      call = call
    )
  }
  rlang::arg_match(
    transformation,
    c("identity", "softplus"),
    error_arg = arg,
    error_call = call
  )
}

check_probability_weights <- function(
  weights,
  n,
  require_unit_sum = FALSE,
  arg = rlang::caller_arg(weights),
  call = rlang::caller_env()
) {
  if (
    !is.numeric(weights) ||
      length(weights) != n ||
      any(!is.finite(weights)) ||
      any(weights < 0) ||
      sum(weights) <= 0
  ) {
    cli::cli_abort(
      "{.arg {arg}} must be a finite nonnegative numeric vector of length {n} with positive sum.",
      call = call
    )
  }
  w_sum <- sum(weights)
  if (isTRUE(require_unit_sum) && abs(w_sum - 1) > 1e-8) {
    cli::cli_abort(
      "{.arg {arg}} must sum to 1 (within 1e-8 tolerance).",
      call = call
    )
  }
  as.numeric(weights) / w_sum
}
