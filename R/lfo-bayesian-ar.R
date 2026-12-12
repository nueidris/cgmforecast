#' Evaluate conjugate Normal–Inverse-Gamma AR/X models on expanding prefixes
#'
#' @param data Canonical data returned by [split_cgm_internal()].
#' @param settings Configuration list with `orders`, `transformations`
#'   (from `"identity"` and `"softplus"`), `prior`, `draws`, `seed`, and
#'   optional `profile_grid_size`.
#' @param replication Cohort configuration list with `orders`,
#'   `insulin_history_steps`, and `stride_steps`.
#' @param workers Positive integer number of local workers (`mirai` when `> 1`).
#' @param models Optional character vector subset of candidate model names.
#' @param keep_pit Logical; whether to retain stacked `pit` values.
#' @param block_steps Expanding-prefix validation block size (default `72L`).
#' @param softplus_bounds Optional lower and upper bounds for initial-prefix
#'   softplus scale profiling.
#' @return A list matching [evaluate_gaussian_lfo()] with `selection`,
#'   `horizon_scores`, `patient_scores`, `diagnostics`, `profiles`,
#'   `profile_grid`, `origins`, `prefixes`, and optional `pit`.
#' @export
evaluate_bayesian_ar_lfo <- function(
  data,
  settings,
  replication,
  workers = 1L,
  models = NULL,
  keep_pit = FALSE,
  block_steps = 72L,
  softplus_bounds = NULL
) {
  check_step_count(workers, "workers", 1L)
  check_step_count(settings$draws, "draws", 1L)
  check_step_count(settings$seed, "seed", 0L)
  check_step_count(block_steps, "block_steps", 1L)
  grid_size <- if (is.null(settings$profile_grid_size)) {
    25L
  } else {
    as.integer(settings$profile_grid_size)
  }
  check_step_count(grid_size, "profile_grid_size", 3L)

  orders <- settings$orders
  if (
    !is.numeric(orders) ||
      !length(orders) ||
      any(!is.finite(orders)) ||
      any(orders != floor(orders)) ||
      anyDuplicated(orders) ||
      !all(orders %in% seq_len(12L))
  ) {
    stop("Choose distinct AR orders between 1 and 12.", call. = FALSE)
  }
  orders <- sort(as.integer(orders))

  transformations <- settings$transformations
  if (
    !is.character(transformations) ||
      !length(transformations) ||
      anyDuplicated(transformations) ||
      !all(transformations %in% c("identity", "softplus"))
  ) {
    if ("log" %in% transformations) {
      stop(
        "Log-Gaussian Bayesian inference is excluded by experimental protocol.",
        call. = FALSE
      )
    }
    stop(
      "Choose distinct Bayesian transformations from identity and softplus.",
      call. = FALSE
    )
  }

  specifications <- build_bayesian_ar_specifications(orders, transformations)
  if (!is.null(models)) {
    if (!all(models %in% specifications$model)) {
      stop("Unknown Bayesian AR/X candidate in `models`.", call. = FALSE)
    }
    specifications <- specifications[specifications$model %in% models, ]
    rownames(specifications) <- NULL
  }
  if (!nrow(specifications)) {
    stop("Select at least one Bayesian AR/X candidate.", call. = FALSE)
  }

  max_design_order <- max(c(4L, replication$orders, orders))
  prepared <- prepare_gaussian_lfo(
    data,
    max_design_order,
    as.integer(block_steps),
    replication$insulin_history_steps,
    replication$stride_steps,
    TRUE,
    softplus_bounds = softplus_bounds
  )

  context <- prepared$context
  context$prior_spec <- validate_nig_prior_settings(settings$prior)
  context$draws <- as.integer(settings$draws)
  context$seed <- as.integer(settings$seed)
  context$profile_grid_size <- grid_size
  context$keep_pit <- isTRUE(keep_pit)
  context <- attach_bayesian_ar_caches(context, specifications)

  runs <- map_lfo_configurations(
    specifications,
    context,
    workers,
    "evaluate_lfo_bayesian_ar_configuration"
  )
  candidates <- data.table::rbindlist(lapply(runs, `[[`, "specification"))
  diagnostics <- data.table::rbindlist(
    lapply(runs, `[[`, "diagnostics"),
    fill = TRUE
  )
  diagnostics <- diagnostics[
    order(diagnostics$stage, match(diagnostics$model, candidates$model)),
  ]
  summaries <- c(
    prepared$baselines,
    stats::setNames(lapply(runs, `[[`, "scores"), candidates$model)
  )
  scored <- combine_lfo_scores(
    summaries,
    context$targets,
    candidates,
    allow_missing_point = TRUE
  )
  idx_sel <- match(scored$selection$model, candidates$model)
  scored$selection$family <- candidates$family[idx_sel]
  scored$selection$bolus_spline <- candidates$bolus_spline[idx_sel]

  c(
    scored,
    list(
      origins = prepared$origins,
      prefixes = prepared$prefixes,
      diagnostics = diagnostics,
      profiles = as.data.frame(candidates)[
        candidates$transformation == "softplus",
        ,
        drop = FALSE
      ],
      profile_grid = data.table::rbindlist(
        lapply(runs, `[[`, "grid"),
        fill = TRUE
      )
    )
  )
}

validate_nig_prior_settings <- function(prior_cfg) {
  defaults <- list(
    intercept_var = 100,
    ar_var = 10,
    xreg_var = 10,
    a0 = 2,
    b0 = 25
  )
  if (is.null(prior_cfg)) {
    return(defaults)
  }
  for (nm in names(defaults)) {
    if (!is.null(prior_cfg[[nm]])) {
      defaults[[nm]] <- prior_cfg[[nm]]
    }
  }
  nig_prior(
    1L,
    1L,
    intercept_var = defaults$intercept_var,
    ar_var = defaults$ar_var,
    xreg_var = defaults$xreg_var,
    a0 = defaults$a0,
    b0 = defaults$b0
  )
  defaults
}

build_bayesian_prior <- function(order, n_xreg, prior_spec) {
  nig_prior(
    order = order,
    n_xreg = n_xreg,
    intercept_var = prior_spec$intercept_var,
    ar_var = prior_spec$ar_var,
    xreg_var = prior_spec$xreg_var,
    a0 = prior_spec$a0,
    b0 = prior_spec$b0
  )
}

build_bayesian_ar_specifications <- function(orders, transformations) {
  prefix <- c(identity = "Bayes-", softplus = "Bayes-Softplus-")
  specs <- expand.grid(
    order = orders,
    transformation = transformations,
    bolus_spline = c(FALSE, TRUE),
    stringsAsFactors = FALSE
  )
  specs <- specs[
    order(
      match(specs$transformation, transformations),
      specs$bolus_spline,
      specs$order
    ),
    ,
    drop = FALSE
  ]
  rownames(specs) <- NULL
  specs$family <- ifelse(specs$bolus_spline, "ARX", "AR")
  specs$model <- paste0(
    prefix[specs$transformation],
    specs$family,
    "(",
    specs$order,
    ")"
  )
  specs$profile_eligible <- TRUE
  specs$scale <- NA_real_
  specs$scale_lower <- NA_real_
  specs$scale_upper <- NA_real_
  specs$profile_log_likelihood <- NA_real_
  specs$likelihood_range <- NA_real_
  specs$flat <- NA
  specs$boundary <- NA
  specs$profile_converged <- NA
  specs$profile_n <- NA_integer_
  specs$profile_reason <- NA_character_
  specs$boundary_side <- NA_character_
  specs
}

attach_bayesian_ar_caches <- function(context, specifications) {
  design <- context$design
  stages <- context$stages
  tranche <- design$tranche
  max_order <- max(specifications$order)
  delta_stats <- list()
  if ("identity" %in% specifications$transformation) {
    for (bolus in unique(specifications$bolus_spline)) {
      key <- as.character(bolus)
      added <- logical(length(tranche))
      stage_deltas <- vector("list", length(stages))
      for (s_idx in seq_along(stages)) {
        st_num <- stages[[s_idx]]$number
        new_rows <- !added & tranche < st_num
        idx <- which(new_rows)
        stage_deltas[[s_idx]] <- if (length(idx)) {
          gaussian_ar_stats(
            design$response[idx],
            design$lags[idx, seq_len(max_order), drop = FALSE],
            xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
          )
        } else {
          NULL
        }
        added[new_rows] <- TRUE
      }
      delta_stats[[key]] <- stage_deltas
    }
  }
  context$identity_delta_stats <- delta_stats
  context
}

evaluate_lfo_bayesian_ar_configuration <- function(specification, context) {
  design <- context$design
  trans <- specification$transformation
  bolus <- isTRUE(specification$bolus_spline)
  order <- specification$order
  n_xreg <- if (bolus) ncol(design$xreg) else 0L
  horizons <- context$horizons
  n_horizons <- length(horizons)

  profile_grid <- NULL
  if (trans == "softplus") {
    prof_res <- profile_lfo_candidate(
      specification = specification,
      design = design,
      bounds = context$bounds,
      profile_candidate = function(initial) {
        profile_softplus_ar(
          design$response[initial],
          design$lags[initial, seq_len(order), drop = FALSE],
          xreg = if (bolus) design$xreg[initial, , drop = FALSE] else NULL,
          bounds = context$bounds,
          grid_size = context$profile_grid_size
        )
      }
    )
    specification <- prof_res$specification
    profile_grid <- prof_res$grid
  }

  sc <- lfo_scale(trans, specification$scale)
  prior <- build_bayesian_prior(order, n_xreg, context$prior_spec)
  n_stages <- length(context$stages)
  stages_out <- vector("list", n_stages)

  if (trans == "softplus" && specification$profile_eligible) {
    resp_z <- transform_glucose(design$response, "softplus", sc)
    lags_z <- transform_glucose(
      design$lags[, seq_len(order), drop = FALSE],
      "softplus",
      sc
    )
    resp_jac <- glucose_log_jacobian(design$response, "softplus", sc)
  }

  current_post <- prior
  added <- logical(length(design$tranche))
  deltas <- if (trans == "identity") {
    context$identity_delta_stats[[as.character(bolus)]]
  } else {
    NULL
  }

  for (s_idx in seq_len(n_stages)) {
    stage <- context$stages[[s_idx]]
    n_fit <- sum(stage$train)
    if (!specification$profile_eligible) {
      stages_out[[s_idx]] <- list(
        diagnostics = data.frame(
          stage = stage$number,
          model = specification$model,
          order = order,
          family = specification$family,
          transformation = trans,
          scale = specification$scale,
          n_fit = n_fit,
          eligible = FALSE,
          reason = "softplus_profile_failed"
        ),
        scored = NULL
      )
      next
    }

    if (trans == "identity") {
      raw_delta <- deltas[[s_idx]]
      sub_delta <- if (is.null(raw_delta)) {
        NULL
      } else {
        subset_gaussian_ar_stats(raw_delta, order)
      }
      current_post <- nig_posterior_from_stats(
        stats = sub_delta,
        prior = current_post,
        transformation = "identity",
        scale = NULL,
        log_jacobian = 0
      )
    } else {
      new_rows <- !added & design$tranche < stage$number
      idx <- which(new_rows)
      sub_delta <- if (length(idx)) {
        gaussian_ar_stats(
          resp_z[idx],
          lags_z[idx, , drop = FALSE],
          xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
        )
      } else {
        NULL
      }
      jac_delta <- if (length(idx)) sum(resp_jac[idx]) else 0
      added[new_rows] <- TRUE
      current_post <- nig_posterior_from_stats(
        stats = sub_delta,
        prior = current_post,
        transformation = "softplus",
        scale = sc,
        log_jacobian = jac_delta
      )
    }

    diag <- data.frame(
      stage = stage$number,
      model = specification$model,
      order = order,
      family = specification$family,
      transformation = trans,
      scale = specification$scale,
      n_fit = current_post$n,
      df = current_post$df,
      posterior_mean_sigma2 = current_post$posterior_mean_sigma2,
      posterior_sd_sigma2 = current_post$posterior_sd_sigma2,
      posterior_mean_spectral_radius = current_post$posterior_mean_spectral_radius,
      posterior_mean_stable = current_post$posterior_mean_stable,
      log_marginal_likelihood = current_post$log_marginal_likelihood,
      latent_log_marginal_likelihood = current_post$latent_log_marginal_likelihood,
      log_jacobian = current_post$log_jacobian,
      moment_finite_h12 = current_post$df > max(horizons),
      unavailable_means = NA_integer_,
      eligible = current_post$eligible,
      reason = if (current_post$eligible) {
        NA_character_
      } else {
        current_post$failure_reason
      }
    )
    if (!current_post$eligible) {
      stages_out[[s_idx]] <- list(diagnostics = diag, scored = NULL)
      next
    }

    rows <- stage$rows
    target_rows <- as.vector(t(outer(
      (rows - 1L) * n_horizons,
      seq_len(n_horizons),
      "+"
    )))
    actual <- matrix(
      context$targets$target_glucose_mg_dl[target_rows],
      nrow = length(rows),
      byrow = TRUE
    )
    prediction <- forecast_bayesian_ar(
      posterior = current_post,
      history = context$history[rows, seq_len(order), drop = FALSE],
      horizons = horizons,
      future_xreg = if (bolus) stage$scenario else NULL,
      observed = actual,
      nsim = context$draws,
      seed = context$seed
    )
    if (isTRUE(prediction$divergent)) {
      diag$eligible <- FALSE
      diag$reason <- "divergent_simulation"
      stages_out[[s_idx]] <- list(diagnostics = diag, scored = NULL)
      next
    }
    diag$unavailable_means <- sum(!is.finite(prediction$mean))
    if (
      !identical(
        prediction$scores$origin_index,
        rep(seq_along(rows), each = n_horizons)
      ) ||
        !identical(
          prediction$scores$horizon_steps,
          rep(horizons, times = length(rows))
        )
    ) {
      stop(
        "Bayesian AR forecast scores returned an unexpected origin-horizon order."
      )
    }
    scored <- cbind(target_row = as.integer(target_rows), prediction$scores)
    unavailable <- !as.vector(t(is.finite(prediction$mean)))
    if (any(unavailable)) {
      scored[unavailable, c("me", "mae", "mse", "gmse")] <- NA_real_
    }
    stages_out[[s_idx]] <- list(diagnostics = diag, scored = scored)
  }

  diagnostics <- data.table::rbindlist(
    lapply(stages_out, `[[`, "diagnostics"),
    fill = TRUE
  )
  summary <- if (all(diagnostics$eligible)) {
    scored <- data.table::rbindlist(lapply(stages_out, `[[`, "scored"))
    data.table::setorderv(scored, "target_row")
    if (!identical(scored$target_row, seq_len(nrow(context$targets)))) {
      stop("Bayesian AR forecasts did not preserve the common target rows.")
    }
    metrics <- aggregate_lfo_metrics(
      scored,
      context$patient_id,
      context$targets$horizon_steps,
      allow_missing_point = TRUE
    )
    if (isTRUE(context$keep_pit)) {
      metrics$pit <- scored$pit
    }
    metrics
  } else {
    NULL
  }
  list(
    specification = specification,
    grid = profile_grid,
    diagnostics = diagnostics,
    scores = summary
  )
}
