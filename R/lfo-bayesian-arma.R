bayesian_arma_stage_seed <- function(
  base_seed,
  order,
  ma_order,
  bolus_spline,
  transformation,
  stage
) {
  trans_code <- if (identical(transformation, "softplus")) 1L else 0L
  bol_code <- if (isTRUE(bolus_spline)) 1L else 0L
  offset <- (abs(as.integer(base_seed)) +
    as.integer(order) * 100003 +
    as.integer(ma_order) * 10007 +
    bol_code * 2003 +
    trans_code * 503 +
    as.integer(stage) * 101) %%
    (.Machine$integer.max - 1L)
  as.integer(offset + 1L)
}

build_bayesian_arma_specifications <- function(
  ar_orders,
  ma_orders,
  transformations,
  bolus_spline = TRUE
) {
  call <- rlang::caller_env()
  ar_orders <- check_ar_orders(
    ar_orders,
    min_order = 0L,
    max_order = 12L,
    call = call
  )
  ma_orders <- check_ar_orders(
    ma_orders,
    min_order = 1L,
    max_order = 3L,
    call = call
  )
  if (
    !is.character(transformations) ||
      !length(transformations) ||
      anyDuplicated(transformations)
  ) {
    cli::cli_abort(
      "{.arg transformations} must be non-empty distinct strings.",
      call = call
    )
  }
  transformations <- purrr::map_chr(
    transformations,
    \(tr) check_bayesian_transformation(tr, call = call)
  )

  specs <- purrr::map(ma_orders, function(q) {
    tbl <- prepare_lfo_candidates(ar_orders, transformations, bolus_spline)
    prefix <- ifelse(
      tbl$transformation == "softplus",
      "Bayes-Softplus-",
      "Bayes-"
    )
    fam <- ifelse(tbl$bolus_spline, "ARMAX", "ARMA")
    tbl$model <- paste0(prefix, fam, "(", tbl$order, ",", q, ")")
    tbl$ma_order <- as.integer(q)
    tbl$family <- fam
    tbl
  }) |>
    data.table::rbindlist() |>
    as.data.frame()

  specs <- specs[!(specs$order == 0L & specs$ma_order == 0L), , drop = FALSE]
  ord <- order(
    -specs$ma_order,
    -specs$order,
    -as.integer(specs$bolus_spline),
    specs$transformation != "softplus"
  )
  rownames(specs) <- NULL
  specs <- specs[ord, , drop = FALSE]
  rownames(specs) <- NULL
  specs
}

validate_bayesian_arma_settings <- function(
  settings,
  call = rlang::caller_env()
) {
  ar_orders <- check_ar_orders(
    settings$ar_orders %||% 0:12,
    min_order = 0L,
    max_order = 12L,
    call = call
  )
  ma_orders <- check_ar_orders(
    settings$ma_orders %||% 1:2,
    min_order = 1L,
    max_order = 3L,
    call = call
  )
  transformations <- settings$transformations %||% c("identity", "softplus")
  if (
    !is.character(transformations) ||
      !length(transformations) ||
      anyDuplicated(transformations)
  ) {
    cli::cli_abort(
      "{.arg transformations} must be non-empty distinct strings.",
      call = call
    )
  }
  transformations <- purrr::map_chr(
    transformations,
    \(tr) check_bayesian_transformation(tr, call = call)
  )
  bolus_spline <- if (is.null(settings$bolus_spline)) {
    TRUE
  } else {
    isTRUE(settings$bolus_spline)
  }
  profile_grid_size <- check_step_count(
    settings$profile_grid_size %||% 9L,
    "profile_grid_size",
    3L,
    call = call
  )

  chains <- check_scalar_int(settings$chains %||% 4L, min = 1L, call = call)
  warmup <- check_scalar_int(settings$warmup %||% 250L, min = 1L, call = call)
  iter <- check_scalar_int(
    settings$iter %||% 762L,
    min = warmup + 1L,
    call = call
  )
  adapt_delta <- check_probability_scalar(
    settings$adapt_delta %||% 0.8,
    call = call
  )
  max_treedepth <- check_scalar_int(
    settings$max_treedepth %||% 10L,
    min = 1L,
    call = call
  )
  metric_choice <- settings$metric %||% "dense_e"
  metric <- rlang::arg_match(
    metric_choice,
    c("dense_e", "diag_e"),
    error_arg = "metric",
    error_call = call
  )

  k_threshold <- check_positive_scalar(
    settings$k_threshold %||% 0.7,
    call = call
  )
  batch_size <- check_step_count(
    settings$batch_size %||% 128L,
    "batch_size",
    1L,
    call = call
  )
  particle_chunk <- check_step_count(
    settings$particle_chunk %||% 256L,
    "particle_chunk",
    1L,
    call = call
  )
  seed <- check_seed(settings$seed %||% 20260412L, call = call) %||% 20260412L

  prior_cfg <- settings$prior %||% list()
  prior <- bayesian_arma_prior(
    intercept_var = prior_cfg$intercept_var %||% 100,
    ar_var = prior_cfg$ar_var %||% 10,
    xreg_var = prior_cfg$xreg_var %||% 10,
    ma_sd = prior_cfg$ma_sd %||% 1.0,
    a0 = prior_cfg$a0 %||% 2,
    b0 = prior_cfg$b0 %||% 25
  )

  list(
    ar_orders = ar_orders,
    ma_orders = ma_orders,
    transformations = transformations,
    bolus_spline = bolus_spline,
    profile_grid_size = profile_grid_size,
    stan = list(
      chains = chains,
      warmup = warmup,
      iter = iter,
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      metric = metric
    ),
    k_threshold = k_threshold,
    batch_size = batch_size,
    particle_chunk = particle_chunk,
    seed = seed,
    prior = prior
  )
}

evaluate_lfo_bayesian_arma_configuration <- function(specification, context) {
  design <- context$design
  transformation <- specification$transformation
  p <- as.integer(specification$order)
  q <- as.integer(specification$ma_order)
  bolus <- isTRUE(specification$bolus_spline)
  lags_all <- if (p > 0L) {
    design$lags[, seq_len(p), drop = FALSE]
  } else {
    matrix(numeric(), nrow = length(design$response), ncol = 0L)
  }
  xreg_all <- if (bolus) design$xreg else NULL

  fit_at <- function(rows, scale) {
    latent_response <- transform_glucose(
      design$response[rows],
      transformation,
      scale
    )
    latent_lags <- if (p > 0L) {
      transform_glucose(lags_all[rows, , drop = FALSE], transformation, scale)
    } else {
      matrix(numeric(), nrow = length(latent_response), ncol = 0L)
    }
    fitted <- fit_gaussian_arma(
      response = latent_response,
      lags = latent_lags,
      segment = context$segment[rows],
      xreg = if (!is.null(xreg_all)) xreg_all[rows, , drop = FALSE],
      q = q
    )
    fitted$scale <- scale
    fitted$latent_log_likelihood <- fitted$log_likelihood
    fitted$log_jacobian <- sum(glucose_log_jacobian(
      design$response[rows],
      transformation,
      scale
    ))
    fitted$log_likelihood <- fitted$latent_log_likelihood + fitted$log_jacobian
    fitted
  }

  profile <- profile_lfo_candidate(
    specification,
    design,
    context$bounds,
    function(initial) {
      profile_softplus_scale(
        design$response[initial],
        function(scale) fit_at(initial, scale),
        bounds = context$bounds,
        grid_size = context$profile_grid_size
      )
    }
  )
  specification <- profile$specification
  scale <- lfo_scale(transformation, specification$scale)
  profile_ok <- isTRUE(specification$profile_eligible)

  horizons <- context$horizons
  n_horizons <- length(horizons)
  n_stages <- length(context$stages)
  stages_out <- vector("list", n_stages)

  if (!profile_ok) {
    for (s_idx in seq_len(n_stages)) {
      st <- context$stages[[s_idx]]
      stages_out[[s_idx]] <- list(
        diagnostics = data.frame(
          stage = st$number,
          model = specification$model,
          order = p,
          ma_order = q,
          family = specification$family,
          transformation = transformation,
          scale = specification$scale,
          n_fit = sum(st$train),
          eligible = FALSE,
          reason = "softplus_profile_failed"
        ),
        scored = NULL
      )
    }
  } else {
    latent_response_all <- transform_glucose(
      design$response,
      transformation,
      scale
    )
    latent_lags_all <- if (p > 0L) {
      transform_glucose(lags_all, transformation, scale)
    } else {
      matrix(numeric(), nrow = length(latent_response_all), ncol = 0L)
    }

    state <- NULL
    prev_train <- rep(FALSE, length(design$response))

    for (s_idx in seq_len(n_stages)) {
      st <- context$stages[[s_idx]]
      train_mask <- st$train
      train_rows <- which(train_mask)
      new_rows <- which(train_mask & !prev_train)
      prev_train <- train_mask

      stage_seed <- bayesian_arma_stage_seed(
        base_seed = context$seed,
        order = p,
        ma_order = q,
        bolus_spline = bolus,
        transformation = transformation,
        stage = st$number
      )

      if (s_idx == 1L) {
        fit <- fit_bayesian_arma_stan(
          response = latent_response_all[train_rows],
          lags = latent_lags_all[train_rows, , drop = FALSE],
          segment = context$segment[train_rows],
          xreg = if (!is.null(xreg_all)) xreg_all[train_rows, , drop = FALSE],
          q = q,
          prior = context$prior,
          stan_model_path = context$stan_model_path,
          chains = context$stan$chains,
          warmup = context$stan$warmup,
          iter = context$stan$iter,
          adapt_delta = context$stan$adapt_delta,
          max_treedepth = context$stan$max_treedepth,
          metric = context$stan$metric,
          seed = stage_seed,
          cores = 1L
        )
        ll_seconds <- unname(system.time({
          tail_fit <- filter_arma_draws_segments(
            response = latent_response_all,
            lags = latent_lags_all,
            xreg = xreg_all,
            segment = context$segment,
            rows = train_rows,
            draws = fit$draws,
            q = q,
            init_tail = NULL,
            keep_values = FALSE,
            particle_chunk = context$particle_chunk
          )
        })[["elapsed"]])
        state <- psis_arma_init(
          draws = fit$draws,
          chain_id = fit$chain_id,
          train_tail = tail_fit$tail,
          stan_diag = fit$diagnostics
        )
        psis_diag <- list(
          refreshed = TRUE,
          pareto_k_trigger = 0,
          pareto_k_evaluated = 0,
          psis_n_eff = as.numeric(state$nsim),
          raw_ess = as.numeric(state$nsim),
          ess_evaluated = as.numeric(state$nsim),
          r_eff = 1,
          ll_seconds = ll_seconds,
          refresh_seconds = fit$diagnostics$stan_seconds
        )
      } else {
        upd <- psis_arma_update_stage(
          state = state,
          response = latent_response_all,
          lags = latent_lags_all,
          xreg = xreg_all,
          segment = context$segment,
          new_rows = new_rows,
          train_rows = train_rows,
          q = q,
          prior = context$prior,
          stan_model_path = context$stan_model_path,
          stan_settings = context$stan,
          stage_number = st$number,
          stage_seed = stage_seed,
          k_threshold = context$k_threshold,
          particle_chunk = context$particle_chunk
        )
        state <- upd$state
        psis_diag <- upd$diagnostics
      }

      stan_diag <- state$stan_diag
      rows <- st$rows
      stage_design_rows <- which(design$tranche == st$number)
      pred_seconds <- 0
      divergent_pred <- FALSE
      unavailable_means <- 0L
      scored <- NULL

      if (length(rows)) {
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
        hist_slice <- if (p > 0L) {
          context$history[rows, seq_len(p), drop = FALSE]
        } else {
          matrix(numeric(), nrow = length(rows), ncol = 0L)
        }
        pred_seconds <- unname(system.time({
          lookup <- context$innovation_rows[rows, seq_len(q), drop = FALSE]
          innov_arr <- extract_stage_arma_innovations(
            response = latent_response_all,
            lags = latent_lags_all,
            xreg = xreg_all,
            segment = context$segment,
            stage_design_rows = stage_design_rows,
            lookup = lookup,
            draws = state$draws,
            q = q,
            train_tail = state$train_tail,
            particle_chunk = context$particle_chunk
          )
          prediction <- forecast_weighted_gaussian_arma(
            draws = state$draws,
            weights = state$weights,
            history = hist_slice,
            innovation_history = innov_arr,
            horizons = horizons,
            future_xreg = if (bolus) st$scenario else NULL,
            observed = actual,
            transformation = transformation,
            scale = scale,
            batch_size = context$batch_size
          )
        })[["elapsed"]])

        if (isTRUE(prediction$divergent)) {
          divergent_pred <- TRUE
        } else {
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
            cli::cli_abort(
              "Bayesian ARMA/X forecast scores returned an unexpected origin-horizon order."
            )
          }
          unavailable_means <- sum(!is.finite(prediction$mean))
          scored <- cbind(
            target_row = as.integer(target_rows),
            prediction$scores
          )
          unavailable <- !as.vector(t(is.finite(prediction$mean)))
          if (any(unavailable)) {
            scored[unavailable, c("me", "mae", "mse", "gmse")] <- NA_real_
          }
        }
      }

      mem <- process_memory_mib()
      diag_row <- data.frame(
        stage = st$number,
        model = specification$model,
        order = p,
        ma_order = q,
        family = specification$family,
        transformation = transformation,
        scale = specification$scale,
        n_fit = length(train_rows),
        n_new = if (s_idx == 1L) length(train_rows) else length(new_rows),
        eligible = !divergent_pred,
        reason = if (divergent_pred) "divergent_simulation" else NA_character_,
        refreshed = isTRUE(psis_diag$refreshed),
        pareto_k_trigger = psis_diag$pareto_k_trigger,
        pareto_k_evaluated = psis_diag$pareto_k_evaluated,
        psis_n_eff = psis_diag$psis_n_eff,
        raw_ess = psis_diag$raw_ess,
        ess_evaluated = psis_diag$ess_evaluated,
        r_eff = psis_diag$r_eff,
        unique_particles = sum(state$weights > 0),
        max_rhat = stan_diag$max_rhat,
        min_bulk_ess = stan_diag$min_bulk_ess,
        min_tail_ess = stan_diag$min_tail_ess,
        n_divergent = stan_diag$n_divergent,
        max_treedepth_observed = stan_diag$max_treedepth_observed,
        max_treedepth_hit = stan_diag$max_treedepth_hit,
        frac_stationary = stan_diag$frac_stationary,
        frac_invertible = stan_diag$frac_invertible,
        mle_init_used = stan_diag$mle_init_used,
        unavailable_means = unavailable_means,
        ll_seconds = psis_diag$ll_seconds,
        refresh_seconds = psis_diag$refresh_seconds,
        prediction_seconds = pred_seconds,
        worker_rss_mib = unname(mem["rss_mib"]),
        worker_peak_rss_mib = unname(mem["peak_rss_mib"]),
        stringsAsFactors = FALSE
      )
      stages_out[[s_idx]] <- list(diagnostics = diag_row, scored = scored)
    }
  }

  diagnostics <- data.table::rbindlist(
    purrr::map(stages_out, "diagnostics"),
    fill = TRUE
  )
  scores <- if (all(diagnostics$eligible)) {
    scored_all <- data.table::rbindlist(purrr::map(stages_out, "scored"))
    data.table::setorderv(scored_all, "target_row")
    if (!identical(scored_all$target_row, seq_len(nrow(context$targets)))) {
      cli::cli_abort(
        "Bayesian ARMA/X forecasts did not preserve the common target rows."
      )
    }
    aggregate_lfo_metrics(
      scored_all,
      context$patient_id,
      context$targets$horizon_steps,
      allow_missing_point = TRUE
    )
  } else {
    NULL
  }

  c(
    profile,
    list(diagnostics = diagnostics, scores = scores)
  )
}

#' Evaluate Bayesian Gaussian and Softplus ARMA/X models with Stan and PSIS-LFO-CV
#'
#' @param data Preprocessed CGM dataset with insulin coverage and partition labels.
#' @param settings List of ARMA/X, Stan, PSIS, and prior settings.
#' @param replication Replication cohort settings (`orders`, `insulin_history_steps`,
#'   `stride_steps`, etc.).
#' @param workers Positive integer count of parallel `mirai` workers (`1L` runs sequentially).
#' @param cache_dir Directory storing the compiled Stan `.rds` artifact.
#' @param models Optional character subset of model names to run.
#' @return A list containing `patient_scores`, `horizon_scores`, `selection`,
#'   `origins`, `prefixes`, `diagnostics`, `profiles`, `profile_grid`, and `stan_summary`.
#' @export
evaluate_bayesian_arma_lfo <- function(
  data,
  settings,
  replication,
  workers = 1L,
  cache_dir = file.path(tempdir(), "cgmforecast-stan"),
  models = NULL
) {
  call <- rlang::caller_env()
  workers <- check_step_count(workers, "workers", 1L, call = call)
  cfg <- validate_bayesian_arma_settings(settings, call = call)
  if (!requireNamespace("rstan", quietly = TRUE)) {
    cli::cli_abort(
      "Package {.pkg rstan} is required for {.fn evaluate_bayesian_arma_lfo}.",
      call = call
    )
  }

  prepared <- prepare_gaussian_lfo(
    data = data,
    max_order = max(replication$orders),
    block_steps = 72L,
    insulin_history_steps = replication$insulin_history_steps,
    stride_steps = replication$stride_steps,
    bolus_spline = TRUE
  )
  specifications <- build_bayesian_arma_specifications(
    ar_orders = cfg$ar_orders,
    ma_orders = cfg$ma_orders,
    transformations = cfg$transformations,
    bolus_spline = cfg$bolus_spline
  )
  if (!is.null(models)) {
    specifications <- specifications[
      specifications$model %in% models,
      ,
      drop = FALSE
    ]
    rownames(specifications) <- NULL
    if (!nrow(specifications)) {
      cli::cli_abort(
        "No Bayesian ARMA/X models matched {.arg models}.",
        call = call
      )
    }
  }

  stan_model_path <- compile_bayesian_arma_stan_model(cache_dir = cache_dir)
  context <- prepare_lfo_innovation_context(prepared, max(cfg$ma_orders))
  context$profile_grid_size <- cfg$profile_grid_size
  context$stan_model_path <- stan_model_path
  context$prior <- cfg$prior
  context$stan <- cfg$stan
  context$k_threshold <- cfg$k_threshold
  context$batch_size <- cfg$batch_size
  context$particle_chunk <- cfg$particle_chunk
  context$seed <- cfg$seed

  results <- map_lfo_configurations(
    specifications = specifications,
    context = context,
    workers = workers,
    evaluator = "evaluate_lfo_bayesian_arma_configuration",
    seed = cfg$seed
  )

  candidates <- data.table::rbindlist(purrr::map(results, "specification"))
  diagnostics <- data.table::rbindlist(
    purrr::map(results, "diagnostics"),
    fill = TRUE
  )
  summaries <- c(
    prepared$baselines,
    stats::setNames(purrr::map(results, "scores"), candidates$model)
  )
  combined <- combine_lfo_scores(
    summaries = summaries,
    targets = context$targets,
    specifications = candidates,
    allow_missing_point = TRUE
  )
  combined$selection$ma_order <- candidates$ma_order[match(
    combined$selection$model,
    candidates$model
  )]
  combined$selection$family <- candidates$family[match(
    combined$selection$model,
    candidates$model
  )]

  stan_summary <- summarize_bayesian_arma_diagnostics(diagnostics)

  c(
    combined,
    list(
      origins = prepared$origins,
      prefixes = prepared$prefixes,
      diagnostics = diagnostics,
      stan_summary = stan_summary,
      profiles = candidates[candidates$transformation == "softplus", ],
      profile_grid = data.table::rbindlist(purrr::map(results, "grid"))
    )
  )
}

summarize_bayesian_arma_diagnostics <- function(diagnostics) {
  diag_df <- as.data.frame(diagnostics)
  if (!nrow(diag_df)) {
    return(data.frame())
  }
  split(diag_df, diag_df$model) |>
    purrr::map(function(df) {
      data.frame(
        model = df$model[1L],
        order = df$order[1L],
        ma_order = df$ma_order[1L],
        family = df$family[1L],
        transformation = df$transformation[1L],
        stages = nrow(df),
        eligible = all(df$eligible),
        n_refreshes = sum(df$refreshed, na.rm = TRUE),
        max_pareto_k_trigger = max(df$pareto_k_trigger, na.rm = TRUE),
        mean_ess_evaluated = mean(df$ess_evaluated, na.rm = TRUE),
        min_ess_evaluated = min(df$ess_evaluated, na.rm = TRUE),
        max_rhat = max(df$max_rhat, na.rm = TRUE),
        min_bulk_ess = min(df$min_bulk_ess, na.rm = TRUE),
        min_tail_ess = min(df$min_tail_ess, na.rm = TRUE),
        total_divergent = sum(df$n_divergent, na.rm = TRUE),
        max_treedepth_observed = max(df$max_treedepth_observed, na.rm = TRUE),
        min_frac_stationary = min(df$frac_stationary, na.rm = TRUE),
        min_frac_invertible = min(df$frac_invertible, na.rm = TRUE),
        ll_seconds = sum(df$ll_seconds, na.rm = TRUE),
        refresh_seconds = sum(df$refresh_seconds, na.rm = TRUE),
        prediction_seconds = sum(df$prediction_seconds, na.rm = TRUE),
        total_model_seconds = sum(
          df$ll_seconds + df$refresh_seconds + df$prediction_seconds,
          na.rm = TRUE
        ),
        worker_peak_rss_mib = max(df$worker_peak_rss_mib, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }) |>
    data.table::rbindlist() |>
    as.data.frame()
}
