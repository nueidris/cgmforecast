psis_smc_stage_seed <- function(base_seed, order, stage, offset = 0L) {
  raw <- (as.double(abs(base_seed)) +
    as.double(order) * 100003 +
    as.double(stage) * 1009 +
    as.double(offset) * 97) %%
    (.Machine$integer.max - 1L)
  as.integer(raw) + 1L
}

validate_psis_smc_settings <- function(settings) {
  if (!is.list(settings)) {
    stop("settings must be a list.", call. = FALSE)
  }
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

  allowed_methods <- c("exact", "psis", "smc_conjugate", "smc_mh")
  methods <- settings$methods
  if (
    !is.character(methods) ||
      !length(methods) ||
      anyDuplicated(methods) ||
      !all(methods %in% allowed_methods)
  ) {
    stop(
      "methods must be distinct entries from exact, psis, smc_conjugate, smc_mh.",
      call. = FALSE
    )
  }

  budgets <- settings$budgets
  if (
    !is.numeric(budgets) ||
      !length(budgets) ||
      any(!is.finite(budgets)) ||
      any(budgets < 1) ||
      any(budgets != floor(budgets)) ||
      anyDuplicated(budgets)
  ) {
    stop("budgets must be distinct positive integers.", call. = FALSE)
  }
  budgets <- sort(as.integer(budgets))

  seeds <- settings$seeds
  if (
    !is.numeric(seeds) ||
      !length(seeds) ||
      any(!is.finite(seeds)) ||
      any(seeds != floor(seeds)) ||
      any(abs(seeds) > .Machine$integer.max) ||
      anyDuplicated(seeds)
  ) {
    stop("seeds must be distinct finite integers.", call. = FALSE)
  }
  seeds <- as.integer(seeds)

  ref_draws <- if (is.null(settings$reference_draws)) {
    4096L
  } else {
    settings$reference_draws
  }
  check_step_count(ref_draws, "reference_draws", 1L)
  ref_draws <- as.integer(ref_draws)

  ref_seed <- if (is.null(settings$reference_seed)) {
    20260405L
  } else {
    settings$reference_seed
  }
  if (
    !is.numeric(ref_seed) ||
      length(ref_seed) != 1L ||
      !is.finite(ref_seed) ||
      ref_seed != floor(ref_seed) ||
      abs(ref_seed) > .Machine$integer.max
  ) {
    stop("reference_seed must be a finite integer.", call. = FALSE)
  }
  ref_seed <- as.integer(ref_seed)

  k_thr <- if (is.null(settings$psis_k_threshold)) {
    0.7
  } else {
    settings$psis_k_threshold
  }
  if (
    !is.numeric(k_thr) || length(k_thr) != 1L || !is.finite(k_thr) || k_thr <= 0
  ) {
    stop("psis_k_threshold must be a positive finite scalar.", call. = FALSE)
  }

  ess_frac <- if (is.null(settings$smc_ess_fraction)) {
    0.5
  } else {
    settings$smc_ess_fraction
  }
  if (
    !is.numeric(ess_frac) ||
      length(ess_frac) != 1L ||
      !is.finite(ess_frac) ||
      ess_frac <= 0 ||
      ess_frac > 1
  ) {
    stop("smc_ess_fraction must lie in (0, 1].", call. = FALSE)
  }

  mh_steps <- if (is.null(settings$smc_mh_steps)) {
    10L
  } else {
    settings$smc_mh_steps
  }
  check_step_count(mh_steps, "smc_mh_steps", 1L)
  mh_steps <- as.integer(mh_steps)

  prior_spec <- validate_nig_prior_settings(settings$prior)

  list(
    orders = orders,
    methods = methods,
    budgets = budgets,
    seeds = seeds,
    reference_draws = ref_draws,
    reference_seed = ref_seed,
    psis_k_threshold = as.numeric(k_thr),
    smc_ess_fraction = as.numeric(ess_frac),
    smc_mh_steps = mh_steps,
    prior = prior_spec
  )
}

attach_psis_smc_reference <- function(context, orders, prior_spec) {
  design <- context$design
  stages <- context$stages
  tranche <- design$tranche
  n_stages <- length(stages)
  max_order <- max(orders)

  stage_new_idx <- vector("list", n_stages)
  stage_hist_idx <- vector("list", n_stages)
  delta_stats <- vector("list", n_stages)
  added <- logical(length(tranche))

  for (s_idx in seq_len(n_stages)) {
    st_num <- stages[[s_idx]]$number
    new_rows <- !added & tranche < st_num
    n_idx <- which(new_rows)
    stage_new_idx[[s_idx]] <- n_idx
    stage_hist_idx[[s_idx]] <- which(tranche < st_num)
    delta_stats[[s_idx]] <- if (length(n_idx)) {
      gaussian_ar_stats(
        design$response[n_idx],
        design$lags[n_idx, seq_len(max_order), drop = FALSE],
        xreg = NULL
      )
    } else {
      NULL
    }
    added[new_rows] <- TRUE
  }

  order_keys <- as.character(orders)
  exact_posteriors <- stats::setNames(
    vector("list", length(orders)),
    order_keys
  )
  exact_summaries <- stats::setNames(vector("list", length(orders)), order_keys)
  priors <- stats::setNames(vector("list", length(orders)), order_keys)

  for (pos in seq_along(orders)) {
    p <- orders[pos]
    key <- order_keys[pos]
    pr <- build_bayesian_prior(p, 0L, prior_spec)
    priors[[key]] <- pr
    cur <- pr
    posts_p <- vector("list", n_stages)
    sums_p <- vector("list", n_stages)
    for (s_idx in seq_len(n_stages)) {
      raw_delta <- delta_stats[[s_idx]]
      sub_delta <- if (is.null(raw_delta)) {
        NULL
      } else {
        subset_gaussian_ar_stats(raw_delta, p)
      }
      cur <- nig_posterior_from_stats(
        stats = sub_delta,
        prior = cur,
        transformation = "identity",
        scale = NULL,
        log_jacobian = 0
      )
      if (!isTRUE(cur$eligible)) {
        stop(
          "Exact conjugate posterior became ineligible at order ",
          p,
          " stage ",
          stages[[s_idx]]$number,
          call. = FALSE
        )
      }
      posts_p[[s_idx]] <- cur
      sums_p[[s_idx]] <- nig_posterior_exact_summary(cur)
    }
    exact_posteriors[[key]] <- posts_p
    exact_summaries[[key]] <- sums_p
  }

  context$stage_new_idx <- stage_new_idx
  context$stage_hist_idx <- stage_hist_idx
  context$priors <- priors
  context$exact_posteriors <- exact_posteriors
  context$exact_summaries <- exact_summaries
  context$stage_actual <- lapply(stages, function(st) {
    rows <- st$rows
    n_h <- length(context$horizons)
    target_rows <- as.vector(t(outer((rows - 1L) * n_h, seq_len(n_h), "+")))
    list(
      target_rows = as.integer(target_rows),
      actual = matrix(
        context$targets$target_glucose_mg_dl[target_rows],
        nrow = length(rows),
        byrow = TRUE
      )
    )
  })
  context
}

build_psis_smc_jobs <- function(cfg) {
  ref_jobs <- data.frame(
    method = "exact_ref",
    budget = cfg$reference_draws,
    seed = cfg$reference_seed,
    order = cfg$orders,
    is_reference = TRUE,
    stringsAsFactors = FALSE
  )
  bench_jobs <- expand.grid(
    order = cfg$orders,
    seed = cfg$seeds,
    budget = cfg$budgets,
    method = cfg$methods,
    stringsAsFactors = FALSE
  )
  bench_jobs <- bench_jobs[,
    c("method", "budget", "seed", "order"),
    drop = FALSE
  ]
  bench_jobs$is_reference <- FALSE
  jobs <- rbind(ref_jobs, bench_jobs)
  # Longest-first ordering prevents worker tail stragglers from large smc_mh runs.
  cost_rank <- match(
    jobs$method,
    c("smc_mh", "psis", "smc_conjugate", "exact_ref", "exact")
  )
  jobs <- jobs[
    order(cost_rank, -jobs$budget, -jobs$order, jobs$seed),
    ,
    drop = FALSE
  ]
  rownames(jobs) <- NULL
  jobs$job_id <- paste0(
    jobs$method,
    "_S",
    jobs$budget,
    "_seed",
    jobs$seed,
    "_AR",
    jobs$order
  )
  jobs
}

evaluate_psis_smc_job <- function(specification, context) {
  t_job_start <- proc.time()[["elapsed"]]
  method <- specification$method
  budget <- as.integer(specification$budget)
  seed <- as.integer(specification$seed)
  p <- as.integer(specification$order)
  key <- as.character(p)
  is_ref <- isTRUE(specification$is_reference)

  design <- context$design
  stages <- context$stages
  horizons <- context$horizons
  n_horizons <- length(horizons)
  n_stages <- length(stages)
  prior_p <- context$priors[[key]]
  exact_posts <- context$exact_posteriors[[key]]
  exact_sums <- context$exact_summaries[[key]]

  stages_diag <- vector("list", n_stages)
  stages_scored <- vector("list", n_stages)

  state <- NULL
  for (s_idx in seq_len(n_stages)) {
    stage <- stages[[s_idx]]
    st_num <- stage$number
    post_s <- exact_posts[[s_idx]]
    ex_sum_s <- exact_sums[[s_idx]]
    st_seed0 <- psis_smc_stage_seed(seed, p, st_num, 0L)
    st_seed1 <- psis_smc_stage_seed(seed, p, st_num, 1L)

    if (s_idx == 1L) {
      t0 <- proc.time()[["elapsed"]]
      if (method %in% c("exact", "exact_ref")) {
        cur_draws <- draw_nig_posterior(post_s, nsim = budget, seed = st_seed0)
        cur_weights <- rep(1 / budget, budget)
        ll_sec <- 0
        ref_sec <- proc.time()[["elapsed"]] - t0
        rej_sec <- 0
        hist_ll_sec <- 0
      } else if (method == "psis") {
        state <- psis_init(post_s, nsim = budget, seed = st_seed0)
        cur_draws <- state$draws
        cur_weights <- state$weights
        ll_sec <- 0
        ref_sec <- proc.time()[["elapsed"]] - t0
        rej_sec <- 0
        hist_ll_sec <- 0
      } else {
        state <- smc_init(post_s, n_particles = budget, seed = st_seed0)
        cur_draws <- state$draws
        cur_weights <- state$weights
        ll_sec <- 0
        ref_sec <- proc.time()[["elapsed"]] - t0
        rej_sec <- 0
        hist_ll_sec <- 0
      }
      st_diag <- data.frame(
        job_id = specification$job_id,
        method = method,
        budget = budget,
        seed = seed,
        order = p,
        is_reference = is_ref,
        stage = st_num,
        n_fit = post_s$n,
        n_new = post_s$n,
        pareto_k_trigger = if (method == "psis") 0 else NA_real_,
        pareto_k_evaluated = if (method == "psis") 0 else NA_real_,
        psis_n_eff = if (method == "psis") as.numeric(budget) else NA_real_,
        ess_pre = as.numeric(budget),
        ess_evaluated = as.numeric(budget),
        refreshed = FALSE,
        resampled = FALSE,
        rejuvenated = FALSE,
        acceptance_rate = NA_real_,
        unique_particles = budget,
        historical_likelihood_evals = 0,
        ll_seconds = ll_sec,
        refresh_seconds = ref_sec,
        rejuvenation_seconds = rej_sec,
        historical_likelihood_seconds = hist_ll_sec
      )
    } else {
      new_idx <- context$stage_new_idx[[s_idx]]
      resp_new <- design$response[new_idx]
      lags_new <- design$lags[new_idx, seq_len(p), drop = FALSE]
      n_new <- length(new_idx)

      if (method %in% c("exact", "exact_ref")) {
        t0 <- proc.time()[["elapsed"]]
        cur_draws <- draw_nig_posterior(post_s, nsim = budget, seed = st_seed1)
        cur_weights <- rep(1 / budget, budget)
        ref_sec <- proc.time()[["elapsed"]] - t0
        st_diag <- data.frame(
          job_id = specification$job_id,
          method = method,
          budget = budget,
          seed = seed,
          order = p,
          is_reference = is_ref,
          stage = st_num,
          n_fit = post_s$n,
          n_new = n_new,
          pareto_k_trigger = NA_real_,
          pareto_k_evaluated = NA_real_,
          psis_n_eff = NA_real_,
          ess_pre = NA_real_,
          ess_evaluated = as.numeric(budget),
          refreshed = TRUE,
          resampled = FALSE,
          rejuvenated = FALSE,
          acceptance_rate = NA_real_,
          unique_particles = budget,
          historical_likelihood_evals = 0,
          ll_seconds = 0,
          refresh_seconds = ref_sec,
          rejuvenation_seconds = 0,
          historical_likelihood_seconds = 0
        )
      } else if (method == "psis") {
        upd <- psis_update_stage(
          state = state,
          response_new = resp_new,
          lags_new = lags_new,
          exact_posterior = post_s,
          k_threshold = context$psis_k_threshold,
          seed = st_seed1
        )
        state <- upd$state
        cur_draws <- state$draws
        cur_weights <- state$weights
        dg <- upd$diagnostics
        st_diag <- data.frame(
          job_id = specification$job_id,
          method = method,
          budget = budget,
          seed = seed,
          order = p,
          is_reference = is_ref,
          stage = st_num,
          n_fit = post_s$n,
          n_new = n_new,
          pareto_k_trigger = dg$pareto_k_trigger,
          pareto_k_evaluated = dg$pareto_k_evaluated,
          psis_n_eff = dg$psis_n_eff,
          ess_pre = dg$raw_ess,
          ess_evaluated = dg$ess_evaluated,
          refreshed = dg$refreshed,
          resampled = FALSE,
          rejuvenated = FALSE,
          acceptance_rate = NA_real_,
          unique_particles = sum(cur_weights > 0),
          historical_likelihood_evals = 0,
          ll_seconds = dg$ll_seconds,
          refresh_seconds = dg$refresh_seconds,
          rejuvenation_seconds = 0,
          historical_likelihood_seconds = 0
        )
      } else {
        rej_kind <- if (method == "smc_conjugate") "conjugate" else "mh"
        hist_idx <- if (rej_kind == "mh") {
          context$stage_hist_idx[[s_idx]]
        } else {
          NULL
        }
        upd <- smc_update_stage(
          state = state,
          response_new = resp_new,
          lags_new = lags_new,
          response_hist = if (rej_kind == "mh") {
            design$response[hist_idx]
          } else {
            NULL
          },
          lags_hist = if (rej_kind == "mh") {
            design$lags[hist_idx, seq_len(p), drop = FALSE]
          } else {
            NULL
          },
          prior = prior_p,
          exact_posterior = if (rej_kind == "conjugate") post_s else NULL,
          rejuvenation = rej_kind,
          ess_fraction = context$smc_ess_fraction,
          n_mh_steps = context$smc_mh_steps,
          seed = st_seed1
        )
        state <- upd$state
        cur_draws <- state$draws
        cur_weights <- state$weights
        dg <- upd$diagnostics
        st_diag <- data.frame(
          job_id = specification$job_id,
          method = method,
          budget = budget,
          seed = seed,
          order = p,
          is_reference = is_ref,
          stage = st_num,
          n_fit = post_s$n,
          n_new = n_new,
          pareto_k_trigger = NA_real_,
          pareto_k_evaluated = NA_real_,
          psis_n_eff = NA_real_,
          ess_pre = dg$ess_pre,
          ess_evaluated = dg$ess_post,
          refreshed = FALSE,
          resampled = dg$resampled,
          rejuvenated = dg$rejuvenated,
          acceptance_rate = dg$acceptance_rate,
          unique_particles = dg$unique_particles,
          historical_likelihood_evals = dg$historical_likelihood_evals,
          ll_seconds = dg$ll_seconds,
          refresh_seconds = 0,
          rejuvenation_seconds = dg$rejuvenation_seconds,
          historical_likelihood_seconds = dg$historical_likelihood_seconds
        )
      }
    }

    approx_sum <- weighted_posterior_summary(
      cur_draws$beta,
      cur_draws$sigma2,
      weights = cur_weights
    )
    post_err <- compare_posterior_summaries(approx_sum, ex_sum_s)

    act_s <- context$stage_actual[[s_idx]]
    t_pred <- proc.time()[["elapsed"]]
    fc <- forecast_weighted_gaussian_ar(
      draws = cur_draws,
      weights = cur_weights,
      history = context$history[stage$rows, seq_len(p), drop = FALSE],
      horizons = horizons,
      future_xreg = NULL,
      observed = act_s$actual,
      transformation = "identity",
      scale = NULL,
      df = post_s$df
    )
    pred_sec <- proc.time()[["elapsed"]] - t_pred

    if (isTRUE(fc$divergent)) {
      st_diag$eligible <- FALSE
      st_diag$reason <- "divergent_simulation"
      st_diag$prediction_seconds <- pred_sec
      st_diag <- cbind(st_diag, post_err)
      stages_diag[[s_idx]] <- st_diag
      stages_scored[[s_idx]] <- NULL
      next
    }

    scored <- cbind(target_row = act_s$target_rows, fc$scores)
    unavailable <- !as.vector(t(is.finite(fc$mean)))
    if (any(unavailable)) {
      scored[unavailable, c("me", "mae", "mse", "gmse")] <- NA_real_
    }
    st_diag$eligible <- TRUE
    st_diag$reason <- NA_character_
    st_diag$prediction_seconds <- pred_sec
    st_diag <- cbind(st_diag, post_err)
    stages_diag[[s_idx]] <- st_diag
    stages_scored[[s_idx]] <- scored
  }

  diag_df <- as.data.frame(data.table::rbindlist(stages_diag, fill = TRUE))
  eligible <- all(diag_df$eligible)
  mem <- process_memory_mib()
  total_elapsed <- proc.time()[["elapsed"]] - t_job_start

  post_stages <- diag_df[diag_df$stage > min(diag_df$stage), , drop = FALSE]
  acc_vals <- post_stages$acceptance_rate[is.finite(
    post_stages$acceptance_rate
  )]
  pk_vals <- diag_df$pareto_k_trigger[is.finite(diag_df$pareto_k_trigger)]
  job_summary <- data.frame(
    job_id = specification$job_id,
    method = method,
    budget = budget,
    seed = seed,
    order = p,
    is_reference = is_ref,
    eligible = eligible,
    n_stages = n_stages,
    n_refreshes = sum(post_stages$refreshed),
    n_resamples = sum(post_stages$resampled),
    n_rejuvenations = sum(post_stages$rejuvenated),
    max_pareto_k_trigger = if (length(pk_vals)) max(pk_vals) else NA_real_,
    mean_ess = mean(diag_df$ess_evaluated),
    min_ess = min(diag_df$ess_evaluated),
    mean_acceptance_rate = if (length(acc_vals)) mean(acc_vals) else NA_real_,
    min_unique_particles = min(diag_df$unique_particles),
    total_hist_ll_evals = sum(diag_df$historical_likelihood_evals),
    mean_std_mean_err_beta = mean(diag_df$max_std_mean_err_beta),
    final_std_mean_err_beta = diag_df$max_std_mean_err_beta[n_stages],
    mean_std_mean_err_sigma2 = mean(diag_df$std_mean_err_sigma2),
    final_std_mean_err_sigma2 = diag_df$std_mean_err_sigma2[n_stages],
    mean_rel_sd_err_beta = mean(diag_df$max_rel_sd_err_beta),
    mean_rel_sd_err_sigma2 = mean(diag_df$rel_sd_err_sigma2),
    mean_std_q_err_beta = mean(diag_df$max_std_q_err_beta),
    mean_std_q_err_sigma2 = mean(diag_df$max_std_q_err_sigma2),
    ll_seconds = sum(diag_df$ll_seconds),
    refresh_seconds = sum(diag_df$refresh_seconds),
    rejuvenation_seconds = sum(diag_df$rejuvenation_seconds),
    historical_likelihood_seconds = sum(diag_df$historical_likelihood_seconds),
    inference_seconds = sum(diag_df$ll_seconds) +
      sum(diag_df$refresh_seconds) +
      sum(diag_df$rejuvenation_seconds),
    prediction_seconds = sum(diag_df$prediction_seconds),
    elapsed_seconds = total_elapsed,
    worker_rss_mib = mem[["rss_mib"]],
    worker_peak_rss_mib = mem[["peak_rss_mib"]]
  )

  metrics <- if (eligible) {
    scored_all <- data.table::rbindlist(stages_scored)
    data.table::setorderv(scored_all, "target_row")
    if (!identical(scored_all$target_row, seq_len(nrow(context$targets)))) {
      stop("PSIS/SMC job did not preserve common validation target rows.")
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

  list(
    job_summary = job_summary,
    stage_diagnostics = diag_df,
    metrics = metrics
  )
}

score_psis_smc_run_vs_persistence <- function(
  run_row,
  run_metrics,
  baselines
) {
  out_h <- vector("list", 2L)
  out_sel <- vector("list", 2L)
  rownames(run_row) <- NULL
  head_cols <- c(
    "job_id",
    "method",
    "budget",
    "seed",
    "order",
    "is_reference",
    "eligible"
  )
  run_head <- run_row[, head_cols, drop = FALSE]
  aggs <- c("micro", "macro")
  for (a_idx in seq_along(aggs)) {
    agg <- aggs[a_idx]
    sc <- run_metrics[[agg]]
    rownames(sc) <- NULL
    ref <- baselines[["persistence"]][[agg]]
    rel <- compare_lfo_metrics(sc, ref, allow_missing_point = TRUE)$horizons
    rownames(rel) <- NULL
    h_df <- cbind(
      run_head[rep(1L, nrow(sc)), , drop = FALSE],
      aggregation = agg,
      sc,
      rel[, setdiff(names(rel), "horizon_steps"), drop = FALSE]
    )
    rownames(h_df) <- NULL
    measures <- c(
      "nlpd",
      "delta_nlpd",
      "me",
      "mae",
      "mse",
      "gmse",
      "relative_mae",
      "relative_mse",
      "relative_gmse",
      "brier_low",
      "brier_high",
      "picp_80",
      "mpiw_80",
      "picp_95",
      "mpiw_95"
    )
    agg_vals <- lapply(h_df[, measures, drop = FALSE], mean)
    sel_df <- cbind(
      run_row,
      data.frame(aggregation = agg, stringsAsFactors = FALSE),
      as.data.frame(agg_vals, stringsAsFactors = FALSE)
    )
    out_h[[a_idx]] <- h_df
    out_sel[[a_idx]] <- sel_df
  }
  list(
    horizon_scores = as.data.frame(data.table::rbindlist(out_h)),
    selection_scores = as.data.frame(data.table::rbindlist(out_sel))
  )
}

attach_exact_reference_errors <- function(run_tbl, ref_tbl, by_cols) {
  metric_cols <- c(
    "nlpd",
    "delta_nlpd",
    "mae",
    "mse",
    "gmse",
    "brier_low",
    "brier_high",
    "picp_80",
    "mpiw_80",
    "picp_95",
    "mpiw_95"
  )
  ref_sub <- ref_tbl[, c(by_cols, metric_cols), drop = FALSE]
  names(ref_sub)[match(metric_cols, names(ref_sub))] <- paste0(
    metric_cols,
    "_exact_ref"
  )
  merged <- merge(run_tbl, ref_sub, by = by_cols, all.x = TRUE, sort = FALSE)
  for (m in metric_cols) {
    err <- merged[[m]] - merged[[paste0(m, "_exact_ref")]]
    merged[[paste0(m, "_err")]] <- err
    merged[[paste0("abs_", m, "_err")]] <- abs(err)
  }
  merged
}

compute_selection_regret_tables <- function(bench_sel, ref_sel) {
  aggs <- unique(ref_sel$aggregation)
  regret_rows <- list()
  for (agg in aggs) {
    ref_agg <- ref_sel[ref_sel$aggregation == agg, , drop = FALSE]
    ref_agg <- ref_agg[order(ref_agg$order), , drop = FALSE]
    exact_best_nlpd <- min(ref_agg$nlpd)
    exact_best_mse <- min(ref_agg$mse)
    exact_best_gmse <- min(ref_agg$gmse)
    exact_order_nlpd <- ref_agg$order[which.min(ref_agg$nlpd)]
    exact_order_mse <- ref_agg$order[which.min(ref_agg$mse)]
    exact_order_gmse <- ref_agg$order[which.min(ref_agg$gmse)]

    sub_agg <- bench_sel[bench_sel$aggregation == agg, , drop = FALSE]
    groups <- split(
      sub_agg,
      list(sub_agg$method, sub_agg$budget, sub_agg$seed),
      drop = TRUE
    )
    for (g_df in groups) {
      g_df <- g_df[order(g_df$order), , drop = FALSE]
      idx_best <- which.min(g_df$nlpd)
      sel_order <- g_df$order[idx_best]
      ref_match <- match(sel_order, ref_agg$order)
      ref_at_sel_nlpd <- ref_agg$nlpd[ref_match]
      ref_at_sel_mse <- ref_agg$mse[ref_match]
      ref_at_sel_gmse <- ref_agg$gmse[ref_match]

      order_match <- match(g_df$order, ref_agg$order)
      spearman <- if (nrow(g_df) >= 2L) {
        suppressWarnings(stats::cor(
          g_df$nlpd,
          ref_agg$nlpd[order_match],
          method = "spearman"
        ))
      } else {
        NA_real_
      }
      kendall <- if (nrow(g_df) >= 2L) {
        suppressWarnings(stats::cor(
          g_df$nlpd,
          ref_agg$nlpd[order_match],
          method = "kendall"
        ))
      } else {
        NA_real_
      }

      regret_rows[[length(regret_rows) + 1L]] <- data.frame(
        method = g_df$method[1L],
        budget = g_df$budget[1L],
        seed = g_df$seed[1L],
        aggregation = agg,
        selected_order = sel_order,
        exact_selected_order = exact_order_nlpd,
        order_agreed = (sel_order == exact_order_nlpd),
        approx_selected_nlpd = g_df$nlpd[idx_best],
        exact_nlpd_at_selected = ref_at_sel_nlpd,
        exact_best_nlpd = exact_best_nlpd,
        nlpd_regret = ref_at_sel_nlpd - exact_best_nlpd,
        exact_mse_at_selected = ref_at_sel_mse,
        exact_best_mse = exact_best_mse,
        mse_diff_from_mse_best = ref_at_sel_mse - exact_best_mse,
        exact_order_mse = exact_order_mse,
        exact_gmse_at_selected = ref_at_sel_gmse,
        exact_best_gmse = exact_best_gmse,
        gmse_diff_from_gmse_best = ref_at_sel_gmse - exact_best_gmse,
        exact_order_gmse = exact_order_gmse,
        spearman_order_cor = spearman,
        kendall_order_cor = kendall,
        stringsAsFactors = FALSE
      )
    }
  }
  regret_df <- as.data.frame(data.table::rbindlist(regret_rows))

  groups_sum <- split(
    regret_df,
    list(regret_df$method, regret_df$budget, regret_df$aggregation),
    drop = TRUE
  )
  sum_rows <- lapply(groups_sum, function(g_df) {
    data.frame(
      method = g_df$method[1L],
      budget = g_df$budget[1L],
      aggregation = g_df$aggregation[1L],
      n_seeds = nrow(g_df),
      exact_selected_order = g_df$exact_selected_order[1L],
      exact_best_nlpd = g_df$exact_best_nlpd[1L],
      order_agreement_rate = mean(g_df$order_agreed),
      mean_nlpd_regret = mean(g_df$nlpd_regret),
      sd_nlpd_regret = if (nrow(g_df) > 1L) stats::sd(g_df$nlpd_regret) else 0,
      max_nlpd_regret = max(g_df$nlpd_regret),
      mean_mse_diff_from_best = mean(g_df$mse_diff_from_mse_best),
      mean_gmse_diff_from_best = mean(g_df$gmse_diff_from_gmse_best),
      mean_spearman_cor = mean(g_df$spearman_order_cor),
      sd_spearman_cor = if (nrow(g_df) > 1L) {
        stats::sd(g_df$spearman_order_cor)
      } else {
        0
      },
      mean_kendall_cor = mean(g_df$kendall_order_cor),
      stringsAsFactors = FALSE
    )
  })
  list(
    selection_regret = regret_df,
    selection_regret_summary = as.data.frame(data.table::rbindlist(sum_rows))
  )
}

summarize_group_mean_sd <- function(df, group_cols, metric_cols) {
  groups <- split(df, df[group_cols], drop = TRUE)
  rows <- lapply(groups, function(g_df) {
    head_row <- g_df[1L, group_cols, drop = FALSE]
    rownames(head_row) <- NULL
    stats_cols <- list(n = nrow(g_df))
    for (m in metric_cols) {
      vals <- g_df[[m]]
      fin <- vals[is.finite(vals)]
      stats_cols[[paste0("mean_", m)]] <- if (length(fin)) {
        mean(fin)
      } else {
        NA_real_
      }
      stats_cols[[paste0("sd_", m)]] <- if (length(fin) > 1L) {
        stats::sd(fin)
      } else if (length(fin) == 1L) {
        0
      } else {
        NA_real_
      }
    }
    cbind(head_row, as.data.frame(stats_cols, stringsAsFactors = FALSE))
  })
  out <- as.data.frame(data.table::rbindlist(rows))
  rownames(out) <- NULL
  out
}

#' Benchmark PSIS-LFO-CV vs. SMC-IBIS on ordinary Gaussian AR(1-12)
#'
#' @param data Canonical data returned by [split_cgm_internal()].
#' @param settings Configuration list specifying `orders`, `methods`,
#'   `budgets`, `seeds`, `reference_draws`, `reference_seed`, `psis_k_threshold`,
#'   `smc_ess_fraction`, `smc_mh_steps`, and `prior`.
#' @param replication Cohort configuration list with `orders`,
#'   `insulin_history_steps`, and `stride_steps`.
#' @param workers Positive integer number of local workers (`mirai` when `> 1`).
#' @param block_steps Expanding-prefix validation block size (default `72L`).
#' @param expected_initial_n Optional positive integer pre-flight check for
#'   stage-1 training transition count before launching parallel jobs.
#' @return A list of comparative tables against the exact NIG conjugate
#'   reference across predictive scores, posterior summaries, diagnostics,
#'   runtime/memory, and selection regret.
#' @export
evaluate_psis_smc_lfo <- function(
  data,
  settings,
  replication,
  workers = 1L,
  block_steps = 72L,
  expected_initial_n = NULL
) {
  check_step_count(workers, "workers", 1L)
  check_step_count(block_steps, "block_steps", 1L)
  if (!is.null(expected_initial_n)) {
    check_step_count(expected_initial_n, "expected_initial_n", 1L)
    expected_initial_n <- as.integer(expected_initial_n)
  }
  workers <- as.integer(workers)
  block_steps <- as.integer(block_steps)
  cfg <- validate_psis_smc_settings(settings)

  max_design_order <- max(c(4L, replication$orders, cfg$orders))
  # Build the shared paired-transition sample used across all ReplaceBG benchmarks,
  # then strip exogenous covariates so PSIS/SMC fits strictly pure Gaussian AR(1-12).
  prepared <- prepare_gaussian_lfo(
    data = data,
    max_order = max_design_order,
    block_steps = block_steps,
    insulin_history_steps = replication$insulin_history_steps,
    stride_steps = replication$stride_steps,
    bolus_spline = TRUE
  )

  context <- prepared$context
  context$design$xreg <- NULL
  for (s_idx in seq_along(context$stages)) {
    context$stages[[s_idx]]$scenario <- NULL
  }
  if (
    !is.null(expected_initial_n) &&
      sum(context$stages[[1L]]$train) != expected_initial_n
  ) {
    stop(
      "PSIS/SMC benchmark initial transitions do not match expected_initial_n.",
      call. = FALSE
    )
  }
  context$psis_k_threshold <- cfg$psis_k_threshold
  context$smc_ess_fraction <- cfg$smc_ess_fraction
  context$smc_mh_steps <- cfg$smc_mh_steps
  context <- attach_psis_smc_reference(context, cfg$orders, cfg$prior)

  jobs <- build_psis_smc_jobs(cfg)
  total_wall <- system.time({
    runs <- map_lfo_configurations(
      specifications = jobs,
      context = context,
      workers = workers,
      evaluator = "evaluate_psis_smc_job"
    )
  })[["elapsed"]]

  all_summaries <- as.data.frame(data.table::rbindlist(
    lapply(runs, `[[`, "job_summary"),
    fill = TRUE
  ))
  all_diags <- as.data.frame(data.table::rbindlist(
    lapply(runs, `[[`, "stage_diagnostics"),
    fill = TRUE
  ))

  if (any(!all_summaries$eligible)) {
    bad <- all_summaries$job_id[!all_summaries$eligible]
    stop(
      "PSIS/SMC evaluation produced ineligible runs: ",
      paste(utils::head(bad, 5L), collapse = ", "),
      call. = FALSE
    )
  }

  scored_list <- lapply(seq_len(nrow(all_summaries)), function(i) {
    score_psis_smc_run_vs_persistence(
      all_summaries[i, , drop = FALSE],
      runs[[i]]$metrics,
      prepared$baselines
    )
  })
  horizon_all <- as.data.frame(data.table::rbindlist(lapply(
    scored_list,
    `[[`,
    "horizon_scores"
  )))
  selection_all <- as.data.frame(data.table::rbindlist(lapply(
    scored_list,
    `[[`,
    "selection_scores"
  )))

  ref_h <- horizon_all[horizon_all$is_reference, , drop = FALSE]
  ref_sel <- selection_all[selection_all$is_reference, , drop = FALSE]
  bench_h <- horizon_all[!horizon_all$is_reference, , drop = FALSE]
  bench_sel <- selection_all[!selection_all$is_reference, , drop = FALSE]

  bench_h_err <- attach_exact_reference_errors(
    bench_h,
    ref_h,
    c("order", "aggregation", "horizon_steps")
  )
  bench_sel_err <- attach_exact_reference_errors(
    bench_sel,
    ref_sel,
    c("order", "aggregation")
  )

  regret_res <- compute_selection_regret_tables(bench_sel_err, ref_sel)

  summary_metrics <- c(
    "nlpd",
    "nlpd_err",
    "abs_nlpd_err",
    "delta_nlpd",
    "delta_nlpd_err",
    "mse",
    "mse_err",
    "abs_mse_err",
    "gmse",
    "gmse_err",
    "abs_gmse_err",
    "mae",
    "abs_mae_err",
    "brier_low_err",
    "brier_high_err",
    "picp_80_err",
    "mpiw_80_err",
    "picp_95_err",
    "mpiw_95_err",
    "mean_std_mean_err_beta",
    "final_std_mean_err_beta",
    "mean_std_mean_err_sigma2",
    "final_std_mean_err_sigma2",
    "mean_rel_sd_err_beta",
    "mean_rel_sd_err_sigma2",
    "mean_std_q_err_beta",
    "mean_std_q_err_sigma2",
    "n_refreshes",
    "n_resamples",
    "n_rejuvenations",
    "max_pareto_k_trigger",
    "mean_ess",
    "min_ess",
    "mean_acceptance_rate",
    "min_unique_particles",
    "total_hist_ll_evals",
    "ll_seconds",
    "refresh_seconds",
    "rejuvenation_seconds",
    "historical_likelihood_seconds",
    "inference_seconds",
    "prediction_seconds",
    "elapsed_seconds",
    "worker_peak_rss_mib"
  )

  order_summary <- summarize_group_mean_sd(
    bench_sel_err,
    c("method", "budget", "order", "aggregation"),
    summary_metrics
  )
  method_summary <- summarize_group_mean_sd(
    bench_sel_err,
    c("method", "budget", "aggregation"),
    summary_metrics
  )

  timing <- data.frame(
    workers = workers,
    block_steps = block_steps,
    n_jobs = nrow(jobs),
    n_reference_jobs = sum(jobs$is_reference),
    n_benchmark_jobs = sum(!jobs$is_reference),
    n_stages = length(context$stages),
    stage_evaluations = nrow(all_diags),
    invalid_stage_evaluations = sum(!all_diags$eligible),
    wall_seconds = total_wall,
    sum_job_seconds = sum(all_summaries$elapsed_seconds),
    max_worker_peak_rss_mib = max(
      all_summaries$worker_peak_rss_mib,
      na.rm = TRUE
    ),
    stringsAsFactors = FALSE
  )

  list(
    timing = timing,
    exact_reference_selection = ref_sel,
    exact_reference_horizon_scores = ref_h,
    run_selection_scores = bench_sel_err,
    run_horizon_scores = bench_h_err,
    order_summary = order_summary,
    method_summary = method_summary,
    selection_regret = regret_res$selection_regret,
    selection_regret_summary = regret_res$selection_regret_summary,
    stage_diagnostics = all_diags,
    prefixes = prepared$prefixes,
    origins = prepared$origins
  )
}

#' Run the frozen ReplaceBG PSIS-LFO-CV vs. SMC-IBIS AR(1-12) benchmark
#'
#' @param frozen Frozen ReplaceBG cohort list returned by the replication
#'   pipeline.
#' @param replication Replication configuration list.
#' @param settings PSIS/SMC configuration list from YAML.
#' @param manifest Path to `cohort_manifest.csv`.
#' @param workers Positive integer number of local workers (`mirai` when `> 1`).
#' @return A named list of tabular benchmark outputs suitable for
#'   [write_replacebg_psis_smc_outputs()].
#' @export
run_replacebg_psis_smc <- function(
  frozen,
  replication,
  settings,
  manifest,
  workers = 1L
) {
  reference <- utils::read.csv(manifest)
  reference <- reference[reference$sample == "full", ]
  cohort <- frozen$full
  hash <- replacebg_pilot_fingerprint(replacebg_origin_keys(cohort$origins))
  if (
    nrow(reference) != 1L ||
      !identical(
        reference$cohort_md5,
        replacebg_pilot_fingerprint(cohort$data)
      ) ||
      !identical(reference$origin_keys_md5, hash)
  ) {
    stop("PSIS/SMC benchmark requires the frozen ReplaceBG replication sample.")
  }

  res <- evaluate_psis_smc_lfo(
    data = cohort$data,
    settings = settings,
    replication = replication,
    workers = workers,
    expected_initial_n = reference$initial_eligible_transitions
  )

  prefixes <- res$prefixes[
    res$origins,
    on = c("dataset", "participant_id", "stage" = "lfo_stage")
  ]
  diag <- res$stage_diagnostics
  first <- diag$stage == min(diag$stage)
  if (
    !identical(
      replacebg_origin_keys(res$origins),
      replacebg_origin_keys(cohort$origins)
    ) ||
      anyNA(prefixes$prefix_end) ||
      any(prefixes$prefix_end >= prefixes$timestamp) ||
      any(diag$n_fit[first] != reference$initial_eligible_transitions)
  ) {
    stop(
      "PSIS/SMC benchmark violated frozen cohort or LFO prefix cutoffs.",
      call. = FALSE
    )
  }

  list(
    cohort = reference,
    timing = res$timing,
    exact_reference_selection = res$exact_reference_selection,
    exact_reference_horizon_scores = res$exact_reference_horizon_scores,
    run_selection_scores = res$run_selection_scores,
    run_horizon_scores = res$run_horizon_scores,
    order_summary = res$order_summary,
    method_summary = res$method_summary,
    selection_regret = res$selection_regret,
    selection_regret_summary = res$selection_regret_summary,
    stage_diagnostics = res$stage_diagnostics
  )
}

#' Write PSIS vs. SMC benchmark tables to CSV files
#'
#' @param result List returned by [run_replacebg_psis_smc()].
#' @param output_dir Output directory path.
#' @return Character vector of written CSV file paths.
#' @export
write_replacebg_psis_smc_outputs <- function(result, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(output_dir, paste0(names(result), ".csv"))
  for (i in seq_along(paths)) {
    data.table::fwrite(result[[i]], paths[i])
  }
  paths
}
