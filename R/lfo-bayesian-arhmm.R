bayesian_arhmm_stage_seed <- function(
  base_seed,
  order,
  regimes,
  transformation,
  stage
) {
  trans_code <- match(transformation, c("identity", "softplus"))
  val <- as.numeric(base_seed) +
    100000 * as.numeric(order) +
    10000 * as.numeric(regimes) +
    1000 * as.numeric(trans_code) +
    as.numeric(stage)
  as.integer(val %% 2147483647)
}

#' Build Bayesian AR-HMM model specification table
#'
#' @param orders Integer AR orders (e.g. `1:12`).
#' @param regimes Integer regime counts (e.g. `c(2L, 3L, 4L)`).
#' @param transformations Character scales (`"identity"`, `"softplus"`).
#' @param frozen_scales Optional data frame containing `order`, `transformation`,
#'   and `scale` (e.g. Stage-A `ar_profiles.csv`).
#' @return A data frame describing all candidate AR-HMM models.
#' @export
build_bayesian_arhmm_specifications <- function(
  orders = 1:12,
  regimes = c(2L, 3L, 4L),
  transformations = c("identity", "softplus"),
  frozen_scales = NULL
) {
  orders <- sort(as.integer(orders))
  regimes <- sort(as.integer(regimes))
  transformations <- as.character(transformations)
  prefix <- c(identity = "", softplus = "Softplus-")

  specs <- expand.grid(
    order = orders,
    regimes = regimes,
    transformation = transformations,
    stringsAsFactors = FALSE
  )
  specs$bolus_spline <- FALSE
  specs$model <- paste0(
    prefix[specs$transformation],
    "AR-HMM(",
    specs$order,
    ",",
    specs$regimes,
    ")"
  )
  specs$scale <- NA_real_
  specs$profile_eligible <- TRUE
  specs$profile_reason <- NA_character_

  if (!is.null(frozen_scales)) {
    fs <- as.data.frame(frozen_scales)
    if ("bolus_spline" %in% names(fs)) {
      fs <- fs[!as.logical(fs$bolus_spline), , drop = FALSE]
    }
    if ("transformation" %in% names(fs)) {
      fs <- fs[fs$transformation == "softplus", , drop = FALSE]
    }
    sp_idx <- which(specs$transformation == "softplus")
    if (length(sp_idx)) {
      m <- match(specs$order[sp_idx], fs$order)
      specs$scale[sp_idx] <- fs$scale[m]
      if ("profile_eligible" %in% names(fs)) {
        specs$profile_eligible[sp_idx] <- as.logical(fs$profile_eligible[m])
      }
      bad <- is.na(specs$scale[sp_idx]) | !is.finite(specs$scale[sp_idx]) | specs$scale[sp_idx] <= 0
      if (any(bad)) {
        specs$profile_eligible[sp_idx[bad]] <- FALSE
        specs$profile_reason[sp_idx[bad]] <- "missing_frozen_softplus_scale"
      }
    }
  }

  rownames(specs) <- NULL
  specs
}

prepare_lfo_arhmm_context <- function(
  data,
  max_order,
  block_steps,
  insulin_history_steps,
  stride_steps,
  settings = list(),
  softplus_bounds = NULL
) {
  prepared <- prepare_gaussian_lfo(
    data = data,
    max_order = max_order,
    block_steps = as.integer(block_steps),
    insulin_history_steps = as.integer(insulin_history_steps),
    stride_steps = as.integer(stride_steps),
    bolus_spline = FALSE,
    softplus_bounds = softplus_bounds
  )
  context <- prepare_lfo_innovation_context(prepared, 1L)
  context$origin_design_row <- as.integer(context$innovation_rows[, 1L])
  context$arhmm <- settings
  list(prepared = prepared, context = context)
}

evaluate_lfo_bayesian_arhmm_configuration <- function(specification, context) {
  design <- context$design
  p <- as.integer(specification$order)
  k <- as.integer(specification$regimes)
  transformation <- specification$transformation
  ar_cfg <- context$arhmm

  profile_grid <- NULL
  if (
    identical(transformation, "softplus") &&
      (is.na(specification$scale) || !is.finite(specification$scale))
  ) {
    prof <- profile_lfo_candidate(
      specification,
      design,
      context$bounds
    )
    specification <- prof$specification
    profile_grid <- prof$grid
  }

  scale <- lfo_scale(transformation, specification$scale)
  profile_ok <- isTRUE(specification$profile_eligible)
  horizons <- as.integer(context$horizons)
  n_horizons <- length(horizons)
  n_stages <- length(context$stages)

  if (!profile_ok) {
    diag_fail <- data.table::rbindlist(lapply(seq_len(n_stages), function(s_idx) {
      st <- context$stages[[s_idx]]
      data.frame(
        stage = st$number,
        model = specification$model,
        order = p,
        regimes = k,
        transformation = transformation,
        scale = specification$scale,
        n_fit = sum(st$train),
        eligible = FALSE,
        reason = if (!is.na(specification$profile_reason)) {
          specification$profile_reason
        } else {
          "softplus_profile_failed"
        },
        stringsAsFactors = FALSE
      )
    }), fill = TRUE)
    return(list(
      specification = specification,
      grid = profile_grid,
      diagnostics = as.data.frame(diag_fail),
      scores = NULL
    ))
  }

  lags_all <- design$lags[, seq_len(p), drop = FALSE]
  latent_response_all <- transform_glucose(design$response, transformation, scale)
  latent_lags_all <- transform_glucose(lags_all, transformation, scale)
  log_jac_all <- glucose_log_jacobian(design$response, transformation, scale)

  target_key <- data.table::data.table(
    origin_id = context$targets$origin_id,
    horizon_steps = context$targets$horizon_steps,
    idx = seq_len(nrow(context$targets))
  )

  n_targets <- nrow(context$targets)
  scored_all <- NULL
  stages_diag <- vector("list", n_stages)

  k_thresh <- if (!is.null(ar_cfg$k_threshold)) as.numeric(ar_cfg$k_threshold) else 0.7
  base_seed <- if (!is.null(ar_cfg$seed)) as.integer(ar_cfg$seed) else 20260420L
  mem_mib <- if (!is.null(ar_cfg$gpu_memory_limit_mib)) {
    as.integer(ar_cfg$gpu_memory_limit_mib)
  } else {
    1350L
  }

  s1_settings <- ar_cfg
  if (!is.null(ar_cfg$map_restarts_stage1)) {
    s1_settings$map_restarts <- as.integer(ar_cfg$map_restarts_stage1)
  }

  state <- NULL
  prev_train <- rep(FALSE, length(design$response))

  for (s_idx in seq_len(n_stages)) {
    st <- context$stages[[s_idx]]
    train_mask <- st$train
    train_rows <- which(train_mask)
    new_rows <- which(train_mask & !prev_train)
    prev_train <- train_mask

    stage_seed <- bayesian_arhmm_stage_seed(
      base_seed = base_seed,
      order = p,
      regimes = k,
      transformation = transformation,
      stage = st$number
    )

    if (s_idx == 1L) {
      fit <- fit_bayesian_arhmm_dispatch(
        response = latent_response_all[train_rows],
        lags = latent_lags_all[train_rows, , drop = FALSE],
        segment = context$segment[train_rows],
        regimes = k,
        log_jacobian = sum(log_jac_all[train_rows]),
        settings = s1_settings,
        init_free = NULL,
        seed = stage_seed
      )
      ll_seconds <- unname(system.time({
        tail_fit <- filter_arhmm_draws_fp64(
          response = latent_response_all,
          lags = latent_lags_all,
          segment = context$segment,
          rows = train_rows,
          draws = fit$draws,
          log_jac = log_jac_all,
          eval_rows = NULL,
          init_tail = NULL,
          memory_limit_mib = mem_mib
        )
      })[["elapsed"]])
      state <- psis_arhmm_init(
        draws = fit$draws,
        chain_id = fit$chain_id,
        train_tail = tail_fit$tail,
        x_map = fit$x_map,
        fit_diag = fit$diagnostics
      )
      refreshed <- TRUE
      pareto_k <- 0
      r_eff <- 1
      raw_ess <- state$nsim
      psis_n_eff <- state$nsim
      ess_eval <- state$nsim
      refresh_seconds <- fit$diagnostics$fit_seconds
    } else {
      upd <- psis_arhmm_update_stage(
        state = state,
        response = latent_response_all,
        lags = latent_lags_all,
        segment = context$segment,
        log_jac = log_jac_all,
        new_rows = new_rows,
        train_rows = train_rows,
        regimes = k,
        settings = ar_cfg,
        stage_number = st$number,
        stage_seed = stage_seed,
        k_threshold = k_thresh
      )
      state <- upd$state
      refreshed <- upd$refreshed
      pareto_k <- upd$pareto_k_trigger
      r_eff <- upd$r_eff
      raw_ess <- upd$raw_ess
      psis_n_eff <- upd$psis_n_eff
      ess_eval <- upd$ess_evaluated
      ll_seconds <- upd$ll_seconds
      refresh_seconds <- upd$refresh_seconds
    }

    origin_ids <- context$origin_id[st$rows]
    target_idx <- target_key[
      list(
        origin_id = rep(origin_ids, times = n_horizons),
        horizon_steps = rep(horizons, each = length(origin_ids))
      ),
      on = c("origin_id", "horizon_steps"),
      idx
    ]
    actual <- matrix(
      context$targets$target_glucose_mg_dl[target_idx],
      nrow = length(origin_ids),
      ncol = n_horizons
    )

    pred_seconds <- unname(system.time({
      origin_fp <- extract_arhmm_origin_filt_probs(
        response = latent_response_all,
        lags = latent_lags_all,
        segment = context$segment,
        origin_design_rows = context$origin_design_row[st$rows],
        draws = state$draws,
        train_tail = state$train_tail,
        log_jac = log_jac_all,
        memory_limit_mib = mem_mib
      )
      fc <- forecast_weighted_bayesian_arhmm(
        draws = state$draws,
        weights = state$weights,
        history = context$history[st$rows, , drop = FALSE],
        filt_probs = origin_fp,
        horizons = horizons,
        observed = actual,
        transformation = transformation,
        scale = scale
      )
    })[["elapsed"]])

    ok <- !isTRUE(fc$divergent) && !is.null(fc$scores)
    if (ok) {
      if (is.null(scored_all)) {
        scored_all <- fc$scores[rep(1L, n_targets), , drop = FALSE]
        for (nm in names(scored_all)) {
          scored_all[[nm]][] <- NA
        }
      }
      scored_all[target_idx, ] <- fc$scores
    }

    fd <- state$fit_diag
    rss_mib <- as.numeric(tryCatch(process_memory_mib(), error = function(e) NA_real_))[1L]
    if (isTRUE(ar_cfg$verbose)) {
      cat(sprintf(
        "[stage %02d/%02d %s] n=%d | k=%.3f | refit=%s | map=%.1fs hess=%.1fs hmc=%.1fs | ll=%.2fs pred=%.2fs | med_rhat=%.4f min_ess=%.0f\n",
        st$number, n_stages, specification$model, length(train_rows),
        pareto_k, as.character(refreshed),
        if (refreshed) fd$map_seconds else 0,
        if (refreshed) fd$hess_seconds else 0,
        if (refreshed) fd$hmc_seconds else 0,
        ll_seconds, pred_seconds,
        fd$median_rhat, fd$min_bulk_ess
      ))
      flush.console()
    }
    stages_diag[[s_idx]] <- data.frame(
      stage = st$number,
      model = specification$model,
      order = p,
      regimes = k,
      transformation = transformation,
      scale = if (is.null(scale)) NA_real_ else as.numeric(scale),
      n_fit = length(train_rows),
      n_origins = length(origin_ids),
      eligible = ok,
      reason = if (ok) NA_character_ else "forecast_divergent",
      refreshed = refreshed,
      n_refreshes_cum = state$n_refreshes,
      pareto_k_trigger = pareto_k,
      r_eff = r_eff,
      raw_ess = raw_ess,
      psis_n_eff = psis_n_eff,
      ess_evaluated = ess_eval,
      map_converged = fd$map_converged,
      map_seconds = if (refreshed) fd$map_seconds else 0,
      hess_seconds = if (refreshed) fd$hess_seconds else 0,
      hmc_seconds = if (refreshed) fd$hmc_seconds else 0,
      accept_rate = fd$accept_rate,
      final_step_size = fd$final_step_size,
      n_divergent = fd$n_divergent,
      median_rhat = fd$median_rhat,
      max_rhat = fd$max_rhat,
      median_bulk_ess = fd$median_bulk_ess,
      min_bulk_ess = fd$min_bulk_ess,
      min_tail_ess = fd$min_tail_ess,
      hess_asym_rel = fd$hess_asym_rel,
      min_hess_eig = fd$min_hess_eig,
      ll_seconds = ll_seconds,
      refresh_seconds = refresh_seconds,
      prediction_seconds = pred_seconds,
      worker_peak_rss_mib = rss_mib,
      stringsAsFactors = FALSE
    )
  }

  diagnostics <- as.data.frame(data.table::rbindlist(stages_diag, fill = TRUE))
  scores <- if (all(diagnostics$eligible) && !is.null(scored_all)) {
    aggregate_lfo_metrics(
      scored_all,
      context$patient_id,
      context$targets$horizon_steps,
      allow_missing_point = TRUE
    )
  } else {
    NULL
  }

  output <- list(
    specification = specification,
    grid = profile_grid,
    diagnostics = diagnostics,
    scores = scores
  )
  if (isTRUE(context$keep_origin_scores) && !is.null(scores)) {
    output$origin_scores <- cbind(
      context$targets,
      scored_all[, setdiff(names(scored_all), c("origin_index", "horizon_steps")), drop = FALSE]
    )
  }
  output
}

#' Evaluate Bayesian AR-HMM models with GPU greta HMC and PSIS-LFO-CV
#'
#' @param data Preprocessed CGM dataset with insulin coverage and partition labels.
#' @param settings List of AR-HMM, GPU/HMC, and PSIS settings.
#' @param replication Cohort/LFO settings (`orders`, `block_steps`, `stride_steps`,
#'   `insulin_history_steps`).
#' @param frozen_scales Optional Stage-A `ar_profiles.csv` table supplying frozen
#'   softplus scales per order.
#' @param models Optional subset of model names to evaluate.
#' @return Combined Micro/Macro horizon scores, selection table, diagnostics, and summary.
#' @export
evaluate_bayesian_arhmm_lfo <- function(
  data,
  settings,
  replication,
  frozen_scales = NULL,
  models = NULL
) {
  call <- rlang::caller_env()
  orders <- if (!is.null(settings$orders)) {
    as.integer(settings$orders)
  } else {
    as.integer(replication$orders)
  }
  regimes <- if (!is.null(settings$regimes)) {
    as.integer(settings$regimes)
  } else {
    c(2L, 3L, 4L)
  }
  transformations <- if (!is.null(settings$transformations)) {
    as.character(settings$transformations)
  } else {
    c("identity", "softplus")
  }
  specifications <- build_bayesian_arhmm_specifications(
    orders = orders,
    regimes = regimes,
    transformations = transformations,
    frozen_scales = frozen_scales
  )
  if (!is.null(models)) {
    specifications <- specifications[specifications$model %in% models, , drop = FALSE]
    rownames(specifications) <- NULL
    if (!nrow(specifications)) {
      cli::cli_abort("No Bayesian AR-HMM models matched {.arg models}.", call = call)
    }
  }

  prep <- prepare_lfo_arhmm_context(
    data = data,
    max_order = max(replication$orders),
    block_steps = replication$block_steps,
    insulin_history_steps = replication$insulin_history_steps,
    stride_steps = replication$stride_steps,
    settings = settings
  )
  results <- lapply(seq_len(nrow(specifications)), function(i) {
    evaluate_lfo_bayesian_arhmm_configuration(
      specifications[i, , drop = FALSE],
      prep$context
    )
  })
  candidates <- as.data.frame(data.table::rbindlist(lapply(results, `[[`, "specification")))
  diagnostics <- as.data.frame(data.table::rbindlist(lapply(results, `[[`, "diagnostics"), fill = TRUE))
  summaries <- c(
    prep$prepared$baselines,
    stats::setNames(lapply(results, `[[`, "scores"), candidates$model)
  )
  combined <- combine_lfo_scores(
    summaries = summaries,
    targets = prep$context$targets,
    specifications = candidates,
    allow_missing_point = TRUE
  )
  combined$selection$regimes <- candidates$regimes[match(
    combined$selection$model,
    candidates$model
  )]
  combined$horizon_scores$regimes <- candidates$regimes[match(
    combined$horizon_scores$model,
    candidates$model
  )]

  c(
    combined,
    list(
      origins = prep$prepared$origins,
      prefixes = prep$prepared$prefixes,
      diagnostics = diagnostics
    )
  )
}
