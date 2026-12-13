#' Evaluate pooled velocity-SETAR/X models on expanding participant prefixes
#'
#' @param data Canonical data returned by [split_cgm_internal()].
#' @param settings Configuration list with `r1_orders`, `r2_orders`,
#'   optional `r3_orders` (omit or set `shared_tail_order = TRUE` to tie
#'   `p3 = p2` across declining and rising regimes while retaining independent
#'   regime coefficients), `transformations`, `draws`, `seed`, and optional
#'   `thresholds` (default `c(-2, 2)`), `profile_grid_size`, `stability_policy`,
#'   `tolerance`, `condition_limit`.
#' @param replication Cohort configuration list with `orders`,
#'   `insulin_history_steps`, and `stride_steps`.
#' @param workers Positive integer number of local workers (`mirai` when `> 1`).
#' @param models Optional character vector subset of candidate model names.
#' @param keep_pit Logical; whether to retain the stacked `pit` table across
#'   all evaluated candidates and targets (default `FALSE` to save memory).
#' @param block_steps Expanding-prefix validation block size (default `72L`).
#' @param softplus_bounds Optional lower and upper bounds for softplus scale
#'   profiling on the initial prefix.
#' @return A list matching [evaluate_gaussian_lfo()] with `selection`,
#'   `horizon_scores`, `patient_scores`, `diagnostics`, `profiles`,
#'   `profile_grid`, `origins`, `prefixes`, and optional `pit`.
#' @export
evaluate_velocity_setar_lfo <- function(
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
  stability_policy <- if (is.null(settings$stability_policy)) {
    "allow"
  } else {
    match.arg(settings$stability_policy, c("allow", "exclude"))
  }
  tolerance <- if (is.null(settings$tolerance)) 1e-10 else settings$tolerance
  condition_limit <- if (is.null(settings$condition_limit)) {
    1e10
  } else {
    settings$condition_limit
  }

  shared_tail_order <- isTRUE(settings$shared_tail_order) || is.null(settings$r3_orders)
  order_sets <- list(
    r1 = settings$r1_orders,
    r2 = settings$r2_orders
  )
  if (!shared_tail_order) {
    order_sets$r3 <- settings$r3_orders
  }
  for (nm in names(order_sets)) {
    vals <- order_sets[[nm]]
    if (
      !is.numeric(vals) ||
        !length(vals) ||
        any(!is.finite(vals)) ||
        any(vals != floor(vals)) ||
        anyDuplicated(vals) ||
        !all(vals %in% seq_len(12L))
    ) {
      stop("Invalid SETAR regime order grid for ", nm, ".", call. = FALSE)
    }
    order_sets[[nm]] <- sort(as.integer(vals))
  }
  if (shared_tail_order) {
    order_sets$r3 <- order_sets$r2
  }
  transformations <- settings$transformations
  if (
    !is.character(transformations) ||
      !length(transformations) ||
      anyDuplicated(transformations) ||
      !all(transformations %in% c("identity", "log", "softplus"))
  ) {
    stop("Invalid SETAR transformations.", call. = FALSE)
  }

  specifications <- build_setar_specifications(
    order_sets$r1,
    order_sets$r2,
    order_sets$r3,
    transformations,
    shared_tail_order = shared_tail_order
  )
  if (!is.null(models)) {
    if (!all(models %in% specifications$model)) {
      stop("Unknown velocity-SETAR candidate in `models`.", call. = FALSE)
    }
    specifications <- specifications[specifications$model %in% models, ]
    rownames(specifications) <- NULL
  }
  if (!nrow(specifications)) {
    stop("Select at least one velocity-SETAR/X candidate.", call. = FALSE)
  }

  max_design_order <- max(c(
    4L,
    replication$orders,
    order_sets$r1,
    order_sets$r2,
    order_sets$r3
  ))
  prepared <- prepare_gaussian_lfo(
    data,
    max_design_order,
    as.integer(block_steps),
    replication$insulin_history_steps,
    replication$stride_steps,
    TRUE,
    softplus_bounds = softplus_bounds
  )

  thresholds <- settings$thresholds %||% c(-2, 2)
  context <- prepared$context
  context$thresholds <- as.numeric(thresholds)
  context$regime <- velocity_regime(
    (context$design$lags[, 1L] - context$design$lags[, 4L]) / 15,
    thresholds = thresholds
  )
  context$draws <- as.integer(settings$draws)
  context$seed <- as.integer(settings$seed)
  context$profile_grid_size <- grid_size
  context$stability_policy <- stability_policy
  context$tolerance <- tolerance
  context$condition_limit <- condition_limit
  context$keep_pit <- isTRUE(keep_pit)
  context <- attach_setar_caches(context, specifications)

  runs <- map_lfo_configurations(
    specifications,
    context,
    workers,
    "evaluate_lfo_setar_configuration"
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
  scored$selection$p1 <- candidates$p1[idx_sel]
  scored$selection$p2 <- candidates$p2[idx_sel]
  scored$selection$p3 <- candidates$p3[idx_sel]
  scored$selection$common_order <- candidates$common_order[idx_sel]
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

build_setar_specifications <- function(
  r1,
  r2,
  r3 = NULL,
  transformations,
  shared_tail_order = is.null(r3)
) {
  prefix <- c(identity = "", log = "Log-", softplus = "Softplus-")
  if (isTRUE(shared_tail_order)) {
    specs <- expand.grid(
      p1 = r1,
      p2 = r2,
      transformation = transformations,
      bolus_spline = c(FALSE, TRUE),
      stringsAsFactors = FALSE
    )
    specs$p3 <- specs$p2
  } else {
    specs <- expand.grid(
      p1 = r1,
      p2 = r2,
      p3 = r3,
      transformation = transformations,
      bolus_spline = c(FALSE, TRUE),
      stringsAsFactors = FALSE
    )
  }
  specs <- specs[
    order(
      match(specs$transformation, transformations),
      specs$bolus_spline,
      specs$p1 + specs$p2 + specs$p3,
      specs$p1,
      specs$p2,
      specs$p3
    ),
    ,
    drop = FALSE
  ]
  rownames(specs) <- NULL
  specs$order <- specs$p1 + specs$p2 + specs$p3
  specs$common_order <- if (isTRUE(shared_tail_order)) {
    specs$p1 == specs$p2
  } else {
    specs$p1 == specs$p2 & specs$p2 == specs$p3
  }
  specs$family <- ifelse(specs$bolus_spline, "SETARX", "SETAR")
  specs$model <- if (isTRUE(shared_tail_order)) {
    paste0(
      prefix[specs$transformation],
      specs$family,
      "(",
      specs$p1,
      ",",
      specs$p2,
      ")"
    )
  } else {
    paste0(
      prefix[specs$transformation],
      specs$family,
      "(",
      specs$p1,
      ",",
      specs$p2,
      ",",
      specs$p3,
      ")"
    )
  }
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

attach_setar_caches <- function(context, specifications) {
  design <- context$design
  regime <- context$regime
  stages <- context$stages
  tranche <- design$tranche
  max_by_r <- c(
    max(specifications$p1),
    max(specifications$p2),
    max(specifications$p3)
  )
  needed_orders <- list(
    sort(unique(specifications$p1)),
    sort(unique(specifications$p2)),
    sort(unique(specifications$p3))
  )

  # Precompute reusable stage-by-regime fits for identity and log scales.
  precomputed <- list()
  fixed_scales <- intersect(
    c("identity", "log"),
    unique(specifications$transformation)
  )
  for (trans in fixed_scales) {
    resp_z <- transform_glucose(design$response, trans, NULL)
    lags_z <- transform_glucose(
      design$lags[, seq_len(max(max_by_r)), drop = FALSE],
      trans,
      NULL
    )
    resp_jac <- glucose_log_jacobian(design$response, trans, NULL)
    stage_jac <- vapply(
      stages,
      function(st) sum(resp_jac[st$train]),
      numeric(1)
    )
    for (bolus in unique(specifications$bolus_spline)) {
      key <- paste0(trans, "_", bolus)
      n_xreg <- if (bolus) ncol(design$xreg) else 0L
      cum_stats <- vector("list", 3L)
      added <- logical(length(tranche))
      stage_fits <- vector("list", length(stages))
      for (s_idx in seq_along(stages)) {
        st_num <- stages[[s_idx]]$number
        new_rows <- !added & tranche < st_num
        regime_tables <- vector("list", 3L)
        for (r in 1:3) {
          idx <- which(new_rows & regime == r)
          if (length(idx)) {
            st_new <- gaussian_ar_stats(
              resp_z[idx],
              lags_z[idx, seq_len(max_by_r[r]), drop = FALSE],
              xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
            )
            cum_stats[[r]] <- if (is.null(cum_stats[[r]])) {
              st_new
            } else {
              add_gaussian_ar_stats(cum_stats[[r]], st_new)
            }
          }
          fits_r <- vector("list", max_by_r[r])
          for (p in needed_orders[[r]]) {
            sub_stats <- if (is.null(cum_stats[[r]])) {
              NULL
            } else {
              subset_gaussian_ar_stats(cum_stats[[r]], p)
            }
            fits_r[[p]] <- fit_setar_regime_stats(
              sub_stats,
              order = p,
              n_xreg = n_xreg,
              stability_policy = context$stability_policy,
              tolerance = context$tolerance,
              condition_limit = context$condition_limit
            )
          }
          regime_tables[[r]] <- fits_r
        }
        added[new_rows] <- TRUE
        stage_fits[[s_idx]] <- list(
          regimes = regime_tables,
          log_jacobian = stage_jac[s_idx]
        )
      }
      precomputed[[key]] <- stage_fits
    }
  }
  context$precomputed_fits <- precomputed

  # Precompute shared 25-point profile grid across softplus candidates.
  sp_cache <- list()
  if ("softplus" %in% specifications$transformation) {
    initial <- tranche == 0L
    if (!any(initial)) {
      stop("Softplus profiling requires initial conditional transitions.")
    }
    resp_init <- design$response[initial]
    lags_init <- design$lags[initial, seq_len(max(max_by_r)), drop = FALSE]
    reg_init <- regime[initial]
    reg_idx <- lapply(1:3, function(r) which(reg_init == r))
    bounds <- if (is.null(context$bounds)) {
      stats::median(resp_init) * c(0.01, 10)
    } else {
      context$bounds
    }
    grid_size <- context$profile_grid_size
    log_grid <- seq(log(bounds[1L]), log(bounds[2L]), length.out = grid_size)
    scales <- exp(log_grid)
    scales[c(1L, grid_size)] <- bounds
    log_jac <- vapply(
      scales,
      function(sc) sum(glucose_log_jacobian(resp_init, "softplus", sc)),
      numeric(1)
    )

    sp_specs <- specifications[specifications$transformation == "softplus", ]
    for (bolus in unique(sp_specs$bolus_spline)) {
      n_xreg <- if (bolus) ncol(design$xreg) else 0L
      xreg_init <- if (bolus) design$xreg[initial, , drop = FALSE] else NULL
      ll <- array(NA_real_, c(grid_size, 3L, max(max_by_r)))
      elig <- array(FALSE, c(grid_size, 3L, max(max_by_r)))
      reason <- array("", c(grid_size, 3L, max(max_by_r)))
      for (g in seq_len(grid_size)) {
        sc <- scales[g]
        resp_z <- transform_glucose(resp_init, "softplus", sc)
        lags_z <- transform_glucose(lags_init, "softplus", sc)
        for (r in 1:3) {
          idx <- reg_idx[[r]]
          base_stats <- if (length(idx)) {
            gaussian_ar_stats(
              resp_z[idx],
              lags_z[idx, seq_len(max_by_r[r]), drop = FALSE],
              xreg = if (bolus) xreg_init[idx, , drop = FALSE] else NULL
            )
          } else {
            NULL
          }
          for (p in needed_orders[[r]]) {
            sub_stats <- if (is.null(base_stats)) {
              NULL
            } else {
              subset_gaussian_ar_stats(base_stats, p)
            }
            fit_rp <- fit_setar_regime_stats(
              sub_stats,
              order = p,
              n_xreg = n_xreg,
              stability_policy = context$stability_policy,
              tolerance = context$tolerance,
              condition_limit = context$condition_limit
            )
            ll[g, r, p] <- fit_rp$log_likelihood
            elig[g, r, p] <- fit_rp$eligible
            reason[g, r, p] <- fit_rp$failure_reason
          }
        }
      }
      sp_cache[[as.character(bolus)]] <- list(
        bounds = bounds,
        scales = scales,
        log_jac = log_jac,
        ll = ll,
        elig = elig,
        reason = reason
      )
    }
  }
  context$softplus_grid_cache <- sp_cache
  context
}

evaluate_lfo_setar_configuration <- function(specification, context) {
  design <- context$design
  regime <- context$regime
  trans <- specification$transformation
  bolus <- isTRUE(specification$bolus_spline)
  orders <- c(specification$p1, specification$p2, specification$p3)
  n_xreg <- if (bolus) ncol(design$xreg) else 0L
  horizons <- context$horizons
  n_horizons <- length(horizons)

  profile_grid <- NULL
  if (trans == "softplus") {
    cache <- context$softplus_grid_cache[[as.character(bolus)]]
    initial <- design$tranche == 0L
    resp_init <- design$response[initial]
    lags_init <- design$lags[initial, seq_len(max(4L, orders)), drop = FALSE]
    reg_idx <- lapply(1:3, function(r) which(regime[initial] == r))
    xreg_init <- if (bolus) design$xreg[initial, , drop = FALSE] else NULL
    g_n <- length(cache$scales)
    g_elig <- cache$elig[, 1L, orders[1L]] &
      cache$elig[, 2L, orders[2L]] &
      cache$elig[, 3L, orders[3L]]
    g_ll <- ifelse(
      g_elig,
      cache$ll[, 1L, orders[1L]] +
        cache$ll[, 2L, orders[2L]] +
        cache$ll[, 3L, orders[3L]] +
        cache$log_jac,
      NA_real_
    )
    g_reason <- vapply(
      seq_len(g_n),
      function(g) {
        if (g_elig[g]) {
          return("")
        }
        parts <- character()
        for (r in 1:3) {
          if (!cache$elig[g, r, orders[r]]) {
            parts <- c(
              parts,
              paste0("r", r, ":", cache$reason[g, r, orders[r]])
            )
          }
        }
        paste(parts, collapse = ";")
      },
      character(1)
    )
    prof <- profile_softplus_setar_from_grid(
      response = resp_init,
      lags = lags_init,
      regime_idx = reg_idx,
      orders = orders,
      xreg = xreg_init,
      grid_scales = cache$scales,
      grid_ll = g_ll,
      grid_eligible = g_elig,
      grid_reason = g_reason,
      bounds = cache$bounds,
      stability_policy = context$stability_policy,
      tolerance = context$tolerance,
      condition_limit = context$condition_limit,
      thresholds = context$thresholds
    )
    specification$scale <- prof$scale
    specification$scale_lower <- prof$bounds[1L]
    specification$scale_upper <- prof$bounds[2L]
    specification$profile_log_likelihood <- prof$log_likelihood
    specification$likelihood_range <- prof$likelihood_range
    specification$flat <- prof$flat
    specification$boundary <- prof$boundary
    specification$profile_converged <- prof$converged
    specification$profile_n <- prof$n
    specification$profile_eligible <- prof$eligible
    specification$profile_reason <- if (prof$eligible) {
      NA_character_
    } else {
      prof$failure_reason
    }
    specification$boundary_side <- prof$boundary_side
    profile_grid <- cbind(model = specification$model, prof$grid)
  }

  # Fit or retrieve stage fits, tracking cumulative stats cleanly for softplus.
  n_stages <- length(context$stages)
  stage_fits <- vector("list", n_stages)
  if (trans == "softplus") {
    if (specification$profile_eligible) {
      sc <- specification$scale
      resp_z <- transform_glucose(design$response, "softplus", sc)
      lags_z <- transform_glucose(
        design$lags[, seq_len(max(orders)), drop = FALSE],
        "softplus",
        sc
      )
      resp_jac <- glucose_log_jacobian(design$response, "softplus", sc)
      cum_stats <- vector("list", 3L)
      added <- logical(length(design$tranche))
      for (s_idx in seq_len(n_stages)) {
        st_num <- context$stages[[s_idx]]$number
        new_rows <- !added & design$tranche < st_num
        regime_fits <- vector("list", 3L)
        for (r in 1:3) {
          idx <- which(new_rows & regime == r)
          if (length(idx)) {
            st_new <- gaussian_ar_stats(
              resp_z[idx],
              lags_z[idx, seq_len(orders[r]), drop = FALSE],
              xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
            )
            cum_stats[[r]] <- if (is.null(cum_stats[[r]])) {
              st_new
            } else {
              add_gaussian_ar_stats(cum_stats[[r]], st_new)
            }
          }
          regime_fits[[r]] <- fit_setar_regime_stats(
            cum_stats[[r]],
            order = orders[r],
            n_xreg = n_xreg,
            stability_policy = context$stability_policy,
            tolerance = context$tolerance,
            condition_limit = context$condition_limit
          )
        }
        added[new_rows] <- TRUE
        stage_fits[[s_idx]] <- assemble_velocity_setar_fit(
          regime_fits = regime_fits,
          orders = orders,
          n_xreg = n_xreg,
          transformation = "softplus",
          scale = sc,
          log_jacobian = sum(resp_jac[design$tranche < st_num]),
          stability_policy = context$stability_policy,
          condition_limit = context$condition_limit,
          thresholds = context$thresholds
        )
      }
    }
  } else {
    pre <- context$precomputed_fits[[paste0(trans, "_", bolus)]]
    for (s_idx in seq_len(n_stages)) {
      entry <- pre[[s_idx]]
      regime_fits <- list(
        entry$regimes[[1L]][[orders[1L]]],
        entry$regimes[[2L]][[orders[2L]]],
        entry$regimes[[3L]][[orders[3L]]]
      )
      stage_fits[[s_idx]] <- assemble_velocity_setar_fit(
        regime_fits = regime_fits,
        orders = orders,
        n_xreg = n_xreg,
        transformation = trans,
        scale = NULL,
        log_jacobian = entry$log_jacobian,
        stability_policy = context$stability_policy,
        condition_limit = context$condition_limit,
        thresholds = context$thresholds
      )
    }
  }

  req_hist <- max(4L, orders)
  stages_out <- lapply(seq_len(n_stages), function(s_idx) {
    stage <- context$stages[[s_idx]]
    n_fit <- sum(stage$train)
    if (!specification$profile_eligible) {
      diag <- data.frame(
        stage = stage$number,
        model = specification$model,
        p1 = orders[1L],
        p2 = orders[2L],
        p3 = orders[3L],
        order = specification$order,
        common_order = specification$common_order,
        family = specification$family,
        transformation = trans,
        scale = specification$scale,
        n_fit = n_fit,
        eligible = FALSE,
        reason = "softplus_profile_failed"
      )
      return(list(diagnostics = diag, scored = NULL))
    }
    fit <- stage_fits[[s_idx]]
    r1 <- fit$regimes[[1L]]
    r2 <- fit$regimes[[2L]]
    r3 <- fit$regimes[[3L]]
    diag <- data.frame(
      stage = stage$number,
      model = specification$model,
      p1 = orders[1L],
      p2 = orders[2L],
      p3 = orders[3L],
      order = specification$order,
      common_order = specification$common_order,
      family = specification$family,
      transformation = trans,
      scale = specification$scale,
      n_fit = fit$n,
      n_r1 = r1$n,
      n_r2 = r2$n,
      n_r3 = r3$n,
      eligible = fit$eligible,
      reason = if (fit$eligible) NA_character_ else fit$failure_reason,
      rank_r1 = r1$rank,
      rank_r2 = r2$rank,
      rank_r3 = r3$rank,
      condition_r1 = r1$condition,
      condition_r2 = r2$condition,
      condition_r3 = r3$condition,
      spectral_radius_r1 = r1$spectral_radius,
      spectral_radius_r2 = r2$spectral_radius,
      spectral_radius_r3 = r3$spectral_radius,
      stable_r1 = r1$stable,
      stable_r2 = r2$stable,
      stable_r3 = r3$stable,
      sigma2_r1 = r1$sigma2,
      sigma2_r2 = r2$sigma2,
      sigma2_r3 = r3$sigma2,
      log_likelihood = fit$log_likelihood,
      latent_log_likelihood = fit$latent_log_likelihood,
      log_jacobian = fit$log_jacobian,
      unavailable_means = NA_integer_
    )
    if (!fit$eligible) {
      return(list(diagnostics = diag, scored = NULL))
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
    prediction <- forecast_velocity_setar(
      fit = fit,
      history = context$history[rows, seq_len(req_hist), drop = FALSE],
      horizons = horizons,
      future_xreg = if (bolus) stage$scenario else NULL,
      observed = actual,
      nsim = context$draws,
      seed = context$seed
    )
    if (isTRUE(prediction$divergent)) {
      diag$eligible <- FALSE
      diag$reason <- "divergent_simulation"
      return(list(diagnostics = diag, scored = NULL))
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
      stop("SETAR forecast scores returned an unexpected origin-horizon order.")
    }
    scored <- cbind(target_row = as.integer(target_rows), prediction$scores)
    unavailable <- !as.vector(t(is.finite(prediction$mean)))
    if (any(unavailable)) {
      scored[unavailable, c("me", "mae", "mse", "gmse")] <- NA_real_
    }
    list(diagnostics = diag, scored = scored)
  })

  diagnostics <- data.table::rbindlist(
    lapply(stages_out, `[[`, "diagnostics"),
    fill = TRUE
  )
  summary <- if (all(diagnostics$eligible)) {
    scored <- data.table::rbindlist(lapply(stages_out, `[[`, "scored"))
    data.table::setorderv(scored, "target_row")
    if (!identical(scored$target_row, seq_len(nrow(context$targets)))) {
      stop("SETAR forecasts did not preserve the common target rows.")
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
