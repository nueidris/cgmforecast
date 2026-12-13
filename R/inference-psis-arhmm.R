arhmm_build_row_runs <- function(rows, segment, all_seg_starts) {
  if (!length(rows)) {
    return(list(
      run_segs = integer(),
      run_start_rows = integer(),
      run_end_rows = integer()
    ))
  }
  ord <- order(rows)
  rows_s <- as.integer(rows[ord])
  seg_s <- as.integer(segment[rows_s])
  n <- length(rows_s)
  is_break <- if (n > 1L) {
    c(TRUE, diff(rows_s) != 1L | diff(seg_s) != 0L)
  } else {
    TRUE
  }
  starts_idx <- which(is_break)
  ends_idx <- c(starts_idx[-1L] - 1L, n)
  list(
    run_segs = as.integer(seg_s[starts_idx] - 1L),
    run_start_rows = as.integer(rows_s[starts_idx] - 1L),
    run_end_rows = as.integer(rows_s[ends_idx] - 1L)
  )
}

filter_arhmm_draws_fp64 <- function(
  response,
  lags,
  segment,
  rows,
  draws,
  log_jac = NULL,
  eval_rows = NULL,
  init_tail = NULL,
  memory_limit_mib = 1350L
) {
  seg_int <- as.integer(segment)
  all_runs <- arhmm_segment_runs_zero(seg_int)
  n_segs <- length(all_runs$seg_starts)
  n_draws <- dim(draws$beta)[1L]
  k_states <- dim(draws$beta)[3L]

  x_mat <- cbind(1, lags)
  storage.mode(x_mat) <- "double"
  y_vec <- as.numeric(response)
  jac_vec <- if (is.null(log_jac)) numeric(length(y_vec)) else as.numeric(log_jac)

  row_runs <- arhmm_build_row_runs(rows, seg_int, all_runs$seg_starts)
  has_init <- !is.null(init_tail)
  init_la_flat <- if (has_init) {
    as.numeric(aperm(init_tail$log_alpha, c(3L, 2L, 1L)))
  } else {
    numeric(0L)
  }
  eval_rows_0 <- if (!is.null(eval_rows) && length(eval_rows)) {
    as.integer(eval_rows) - 1L
  } else {
    integer(0L)
  }

  beta_flat <- as.numeric(aperm(draws$beta, c(2L, 3L, 1L)))
  sig_flat <- as.numeric(t(draws$sigma))
  p_flat <- as.numeric(aperm(draws$P, c(3L, 2L, 1L)))
  pi0_flat <- as.numeric(t(draws$pi0))

  res <- cpp_arhmm_filter_fp64(
    y = y_vec,
    x = x_mat,
    log_jac = jac_vec,
    beta = beta_flat,
    sigma = sig_flat,
    p_trans = p_flat,
    pi0 = pi0_flat,
    n_draws = n_draws,
    k_states = k_states,
    seg_starts = all_runs$seg_starts,
    run_segs = row_runs$run_segs,
    run_start_rows = row_runs$run_start_rows,
    run_end_rows = row_runs$run_end_rows,
    eval_rows = eval_rows_0,
    has_init = has_init,
    init_log_alpha = init_la_flat
  )

  last_row <- if (has_init) {
    init_tail$last_row
  } else {
    rep(NA_integer_, n_segs)
  }
  if (length(row_runs$run_segs)) {
    for (r in seq_along(row_runs$run_segs)) {
      sid_1 <- row_runs$run_segs[r] + 1L
      last_row[sid_1] <- row_runs$run_end_rows[r] + 1L
    }
  }

  eval_fp <- if (length(eval_rows_0)) {
    aperm(
      array(as.numeric(res$eval_filt_probs), dim = c(k_states, n_draws, length(eval_rows_0))),
      c(3L, 2L, 1L)
    )
  } else {
    array(numeric(), dim = c(0L, n_draws, k_states))
  }

  tail_la <- aperm(
    array(as.numeric(res$tail_log_alpha), dim = c(k_states, n_draws, n_segs)),
    c(3L, 2L, 1L)
  )

  list(
    step_rows = as.integer(res$step_rows) + 1L,
    step_log_lik = res$step_log_lik,
    loglik = as.numeric(res$loglik),
    eval_filt_probs = eval_fp,
    tail = list(
      log_alpha = tail_la,
      last_row = last_row
    )
  )
}

extract_arhmm_origin_filt_probs <- function(
  response,
  lags,
  segment,
  origin_design_rows,
  draws,
  train_tail,
  log_jac = NULL,
  memory_limit_mib = 1350L
) {
  n_origins <- length(origin_design_rows)
  n_draws <- dim(draws$beta)[1L]
  k_states <- dim(draws$beta)[3L]
  out <- array(NA_real_, dim = c(n_origins, n_draws, k_states))

  valid_idx <- which(!is.na(origin_design_rows))
  if (length(valid_idx)) {
    v_rows <- as.integer(origin_design_rows[valid_idx])
    seg_int <- as.integer(segment)
    all_runs <- arhmm_segment_runs_zero(seg_int)

    need_rows <- integer()
    need_init <- train_tail
    seg_ids <- unique(seg_int[v_rows])

    # Partition into segments continuing cleanly from train_tail vs fallback prefix
    for (sid in seg_ids) {
      max_r <- max(v_rows[seg_int[v_rows] == sid])
      min_r <- min(v_rows[seg_int[v_rows] == sid])
      seg_s0 <- all_runs$seg_starts[sid] + 1L
      last_tr <- train_tail$last_row[sid]

      if (!is.na(last_tr) && min_r > last_tr) {
        need_rows <- c(need_rows, seq.int(last_tr + 1L, max_r))
      } else if (is.na(last_tr)) {
        need_rows <- c(need_rows, seq.int(seg_s0, max_r))
      } else {
        # Exact fallback for any origin falling within or at last_tr
        need_init <- NULL
        need_rows <- c(need_rows, seq.int(seg_s0, max_r))
      }
    }

    if (is.null(need_init)) {
      # Re-build complete prefix rows across all requested segments cleanly
      need_rows <- unlist(lapply(seg_ids, function(sid) {
        seg_s0 <- all_runs$seg_starts[sid] + 1L
        max_r <- max(v_rows[seg_int[v_rows] == sid])
        seq.int(seg_s0, max_r)
      }), use.names = FALSE)
    }

    uniq_eval_rows <- sort(unique(v_rows))
    filt_res <- filter_arhmm_draws_fp64(
      response = response,
      lags = lags,
      segment = seg_int,
      rows = need_rows,
      draws = draws,
      log_jac = log_jac,
      eval_rows = uniq_eval_rows,
      init_tail = need_init,
      memory_limit_mib = memory_limit_mib
    )
    pos <- match(v_rows, uniq_eval_rows)
    out[valid_idx, , ] <- filt_res$eval_filt_probs[pos, , , drop = FALSE]
  }

  invalid_idx <- which(is.na(origin_design_rows))
  if (length(invalid_idx)) {
    for (idx in invalid_idx) {
      out[idx, , ] <- draws$pi0
    }
  }

  out
}

psis_arhmm_init <- function(draws, chain_id, train_tail, x_map, fit_diag) {
  nsim <- dim(draws$beta)[1L]
  list(
    draws = draws,
    chain_id = as.integer(chain_id),
    train_tail = train_tail,
    x_map = x_map,
    fit_diag = fit_diag,
    log_ratios = numeric(nsim),
    weights = rep(1 / nsim, nsim),
    nsim = nsim,
    n_refreshes = 0L,
    last_refresh_stage = 1L
  )
}

psis_arhmm_update_stage <- function(
  state,
  response,
  lags,
  segment,
  log_jac,
  new_rows,
  train_rows,
  regimes,
  settings,
  stage_number,
  stage_seed,
  k_threshold = 0.7
) {
  mem_mib <- if (!is.null(settings$gpu_memory_limit_mib)) {
    as.integer(settings$gpu_memory_limit_mib)
  } else {
    1350L
  }
  ll_seconds <- unname(system.time({
    inc <- filter_arhmm_draws_fp64(
      response = response,
      lags = lags,
      segment = segment,
      rows = new_rows,
      draws = state$draws,
      log_jac = log_jac,
      eval_rows = NULL,
      init_tail = state$train_tail,
      memory_limit_mib = mem_mib
    )
    ll_new <- inc$loglik
  })[["elapsed"]])

  log_ratios <- state$log_ratios + ll_new
  w_raw <- exp(log_ratios - max(log_ratios))
  w_raw <- w_raw / sum(w_raw)
  raw_ess <- 1 / sum(w_raw^2)

  r_eff <- compute_chain_r_eff(log_ratios, state$chain_id)
  psis_obj <- suppressWarnings(loo::psis(log_ratios, r_eff = r_eff))
  pareto_k <- as.numeric(psis_obj$diagnostics$pareto_k[1L])
  psis_n_eff <- as.numeric(psis_obj$diagnostics$n_eff[1L])
  need_refresh <- !is.finite(pareto_k) || pareto_k > k_threshold

  refresh_seconds <- 0
  if (need_refresh) {
    refit_settings <- settings
    if (!is.null(settings$map_restarts_refit)) {
      refit_settings$map_restarts <- as.integer(settings$map_restarts_refit)
    }
    fit <- fit_bayesian_arhmm_dispatch(
      response = response[train_rows],
      lags = lags[train_rows, , drop = FALSE],
      segment = segment[train_rows],
      regimes = regimes,
      log_jacobian = sum(log_jac[train_rows]),
      settings = refit_settings,
      init_free = state$x_map,
      seed = stage_seed
    )
    tail_t <- unname(system.time({
      tail_fit <- filter_arhmm_draws_fp64(
        response = response,
        lags = lags,
        segment = segment,
        rows = train_rows,
        draws = fit$draws,
        log_jac = log_jac,
        eval_rows = NULL,
        init_tail = NULL,
        memory_limit_mib = mem_mib
      )
    })[["elapsed"]])
    refresh_seconds <- fit$diagnostics$fit_seconds
    ll_seconds <- ll_seconds + tail_t

    state$draws <- fit$draws
    state$chain_id <- fit$chain_id
    state$train_tail <- tail_fit$tail
    state$x_map <- fit$x_map
    state$fit_diag <- fit$diagnostics
    state$log_ratios <- numeric(state$nsim)
    state$weights <- rep(1 / state$nsim, state$nsim)
    state$n_refreshes <- state$n_refreshes + 1L
    state$last_refresh_stage <- as.integer(stage_number)
    ess_eval <- state$nsim
  } else {
    state$train_tail <- inc$tail
    state$log_ratios <- log_ratios
    w_psis <- as.numeric(weights(psis_obj, normalize = TRUE, log = FALSE))
    state$weights <- w_psis
    ess_eval <- if (is.finite(psis_n_eff) && psis_n_eff > 0) {
      psis_n_eff
    } else {
      1 / sum(w_psis^2)
    }
  }

  list(
    state = state,
    refreshed = need_refresh,
    pareto_k_trigger = pareto_k,
    r_eff = r_eff,
    raw_ess = raw_ess,
    psis_n_eff = psis_n_eff,
    ess_evaluated = ess_eval,
    ll_seconds = ll_seconds,
    refresh_seconds = refresh_seconds
  )
}
