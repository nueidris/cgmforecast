#' Evaluate conjugate Normal–Inverse-Gamma velocity-SETAR/X models via LFO-CV
#'
#' @param data Canonical data returned by [split_cgm_internal()].
#' @param settings Configuration list with `r1_orders`, `r2_orders`,
#'   `r3_orders`, `transformations` (from `"identity"` and `"softplus"`),
#'   `prior`, `draws`, `seed`, and optional `profile_grid_size`,
#'   `stability_policy`, `tolerance`, `condition_limit`.
#' @param replication Cohort configuration list with `orders`,
#'   `insulin_history_steps`, and `stride_steps`.
#' @param workers Positive integer number of local workers (`mirai` when `> 1`).
#' @param models Optional character vector subset of candidate model names.
#' @param keep_pit Logical; whether to retain stacked `pit` values (default
#'   `FALSE` to avoid large memory overhead).
#' @param block_steps Expanding-prefix validation block size (default `72L`).
#' @param softplus_bounds Optional lower and upper bounds for initial-prefix
#'   softplus scale profiling.
#' @return A list matching [evaluate_gaussian_lfo()] with `selection`,
#'   `horizon_scores`, `patient_scores`, `diagnostics`, `profiles`,
#'   `profile_grid`, `origins`, `prefixes`, and optional `pit`.
#' @export
evaluate_bayesian_setar_lfo <- function(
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

  order_sets <- list(
    r1 = settings$r1_orders,
    r2 = settings$r2_orders,
    r3 = settings$r3_orders
  )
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
      stop(
        "Invalid Bayesian SETAR regime order grid for ",
        nm,
        ".",
        call. = FALSE
      )
    }
    order_sets[[nm]] <- sort(as.integer(vals))
  }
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
      "Choose distinct Bayesian SETAR transformations from identity and softplus.",
      call. = FALSE
    )
  }

  specifications <- build_bayesian_setar_specifications(
    order_sets$r1,
    order_sets$r2,
    order_sets$r3,
    transformations
  )
  if (!is.null(models)) {
    if (!all(models %in% specifications$model)) {
      stop("Unknown Bayesian SETAR candidate in `models`.", call. = FALSE)
    }
    specifications <- specifications[specifications$model %in% models, ]
    rownames(specifications) <- NULL
  }
  if (!nrow(specifications)) {
    stop("Select at least one Bayesian SETAR/X candidate.", call. = FALSE)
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

  context <- prepared$context
  context$regime <- velocity_regime(
    (context$design$lags[, 1L] - context$design$lags[, 4L]) / 15
  )
  context$prior_spec <- validate_nig_prior_settings(settings$prior)
  context$draws <- as.integer(settings$draws)
  context$seed <- as.integer(settings$seed)
  context$profile_grid_size <- grid_size
  context$stability_policy <- stability_policy
  context$tolerance <- tolerance
  context$condition_limit <- condition_limit
  context$keep_pit <- isTRUE(keep_pit)
  context <- attach_bayesian_setar_caches(context, specifications)

  runs <- map_lfo_configurations(
    specifications,
    context,
    workers,
    "evaluate_lfo_bayesian_setar_configuration"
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

build_bayesian_setar_specifications <- function(r1, r2, r3, transformations) {
  prefix <- c(identity = "Bayes-", softplus = "Bayes-Softplus-")
  specs <- expand.grid(
    p1 = r1,
    p2 = r2,
    p3 = r3,
    transformation = transformations,
    bolus_spline = c(FALSE, TRUE),
    stringsAsFactors = FALSE
  )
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
  specs$common_order <- specs$p1 == specs$p2 & specs$p2 == specs$p3
  specs$family <- ifelse(specs$bolus_spline, "SETARX", "SETAR")
  specs$model <- paste0(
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

attach_bayesian_setar_caches <- function(context, specifications) {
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

  # Precompute reusable cumulative NIG regime posteriors for identity scale.
  precomputed <- list()
  if ("identity" %in% specifications$transformation) {
    id_specs <- specifications[specifications$transformation == "identity", ]
    for (bolus in unique(id_specs$bolus_spline)) {
      key <- as.character(bolus)
      n_xreg <- if (bolus) ncol(design$xreg) else 0L
      cur_posts <- lapply(1:3, function(r) {
        posts <- vector("list", max_by_r[r])
        for (p in needed_orders[[r]]) {
          posts[[p]] <- build_bayesian_prior(p, n_xreg, context$prior_spec)
        }
        posts
      })
      added <- logical(length(tranche))
      stage_posts <- vector("list", length(stages))
      for (s_idx in seq_along(stages)) {
        st_num <- stages[[s_idx]]$number
        new_rows <- !added & tranche < st_num
        regime_tables <- vector("list", 3L)
        for (r in 1:3) {
          idx <- which(new_rows & regime == r)
          delta_max <- if (length(idx)) {
            gaussian_ar_stats(
              design$response[idx],
              design$lags[idx, seq_len(max_by_r[r]), drop = FALSE],
              xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
            )
          } else {
            NULL
          }
          posts_r <- vector("list", max_by_r[r])
          for (p in needed_orders[[r]]) {
            sub_delta <- if (is.null(delta_max)) {
              NULL
            } else {
              subset_gaussian_ar_stats(delta_max, p)
            }
            cur_posts[[r]][[p]] <- nig_posterior_from_stats(
              stats = sub_delta,
              prior = cur_posts[[r]][[p]],
              transformation = "identity",
              scale = NULL,
              log_jacobian = 0
            )
            posts_r[[p]] <- cur_posts[[r]][[p]]
          }
          regime_tables[[r]] <- posts_r
        }
        added[new_rows] <- TRUE
        stage_posts[[s_idx]] <- regime_tables
      }
      precomputed[[key]] <- stage_posts
    }
  }
  context$bayesian_precomputed_fits <- precomputed

  # Reuse softplus initial-prefix profile grid builder cleanly.
  if ("softplus" %in% specifications$transformation) {
    sp_specs <- specifications[specifications$transformation == "softplus", ]
    sp_context <- attach_setar_caches(context, sp_specs)
    context$softplus_grid_cache <- sp_context$softplus_grid_cache
  } else {
    context$softplus_grid_cache <- list()
  }
  context
}

evaluate_lfo_bayesian_setar_configuration <- function(specification, context) {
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
      condition_limit = context$condition_limit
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

  n_stages <- length(context$stages)
  stage_posts <- vector("list", n_stages)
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
      cur_posts <- lapply(orders, function(p) {
        build_bayesian_prior(p, n_xreg, context$prior_spec)
      })
      added <- logical(length(design$tranche))
      for (s_idx in seq_len(n_stages)) {
        st_num <- context$stages[[s_idx]]$number
        new_rows <- !added & design$tranche < st_num
        for (r in 1:3) {
          idx <- which(new_rows & regime == r)
          st_new <- if (length(idx)) {
            gaussian_ar_stats(
              resp_z[idx],
              lags_z[idx, seq_len(orders[r]), drop = FALSE],
              xreg = if (bolus) design$xreg[idx, , drop = FALSE] else NULL
            )
          } else {
            NULL
          }
          jac_new <- if (length(idx)) sum(resp_jac[idx]) else 0
          cur_posts[[r]] <- nig_posterior_from_stats(
            stats = st_new,
            prior = cur_posts[[r]],
            transformation = "softplus",
            scale = sc,
            log_jacobian = jac_new
          )
        }
        added[new_rows] <- TRUE
        stage_posts[[s_idx]] <- assemble_nig_velocity_setar(
          regime_posteriors = cur_posts,
          orders = orders,
          n_xreg = n_xreg,
          transformation = "softplus",
          scale = sc
        )
      }
    }
  } else {
    pre <- context$bayesian_precomputed_fits[[as.character(bolus)]]
    for (s_idx in seq_len(n_stages)) {
      entry <- pre[[s_idx]]
      regime_posts <- list(
        entry[[1L]][[orders[1L]]],
        entry[[2L]][[orders[2L]]],
        entry[[3L]][[orders[3L]]]
      )
      stage_posts[[s_idx]] <- assemble_nig_velocity_setar(
        regime_posteriors = regime_posts,
        orders = orders,
        n_xreg = n_xreg,
        transformation = "identity",
        scale = NULL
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
    post <- stage_posts[[s_idx]]
    r1 <- post$regimes[[1L]]
    r2 <- post$regimes[[2L]]
    r3 <- post$regimes[[3L]]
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
      n_fit = post$n,
      n_r1 = r1$n,
      n_r2 = r2$n,
      n_r3 = r3$n,
      df_r1 = r1$df,
      df_r2 = r2$df,
      df_r3 = r3$df,
      min_df = post$min_df,
      eligible = post$eligible,
      reason = if (post$eligible) NA_character_ else post$failure_reason,
      spectral_radius_r1 = r1$posterior_mean_spectral_radius,
      spectral_radius_r2 = r2$posterior_mean_spectral_radius,
      spectral_radius_r3 = r3$posterior_mean_spectral_radius,
      stable_r1 = r1$posterior_mean_stable,
      stable_r2 = r2$posterior_mean_stable,
      stable_r3 = r3$posterior_mean_stable,
      posterior_mean_sigma2_r1 = r1$posterior_mean_sigma2,
      posterior_mean_sigma2_r2 = r2$posterior_mean_sigma2,
      posterior_mean_sigma2_r3 = r3$posterior_mean_sigma2,
      log_marginal_likelihood = post$log_marginal_likelihood,
      latent_log_marginal_likelihood = post$latent_log_marginal_likelihood,
      log_jacobian = post$log_jacobian,
      moment_finite_h12 = post$min_df > max(horizons),
      unavailable_means = NA_integer_
    )
    if (!post$eligible) {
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
    prediction <- forecast_bayesian_velocity_setar(
      posterior = post,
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
      stop(
        "Bayesian SETAR forecast scores returned an unexpected origin-horizon order."
      )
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
      stop("Bayesian SETAR forecasts did not preserve the common target rows.")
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
