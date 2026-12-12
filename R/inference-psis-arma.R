arma_segment_runs <- function(segment, rows) {
  rows <- as.integer(rows)
  n <- length(rows)
  if (!n) {
    return(list(
      seg_id = integer(),
      start_row = integer(),
      start_pos = integer(),
      end_pos = integer(),
      len = integer()
    ))
  }
  seg_r <- segment[rows]
  is_new <- if (n == 1L) {
    TRUE
  } else {
    c(TRUE, diff(rows) != 1L | seg_r[-1L] != seg_r[-n])
  }
  starts <- which(is_new)
  ends <- c(starts[-1L] - 1L, n)
  list(
    seg_id = as.integer(seg_r[starts]),
    start_row = as.integer(rows[starts]),
    start_pos = as.integer(starts),
    end_pos = as.integer(ends),
    len = as.integer(ends - starts + 1L)
  )
}

arma_tail_state <- function(max_seg, q, nsim) {
  list(
    last_row = rep(NA_integer_, max_seg),
    e_tail = array(0, dim = c(max_seg, q, nsim))
  )
}

arma_tail_seed_matrix <- function(
  runs,
  init_tail,
  q,
  cc,
  nc
) {
  n_runs <- length(runs$seg_id)
  hist_mat <- array(0, dim = c(n_runs, q, nc))
  if (is.null(init_tail)) {
    return(hist_mat)
  }
  for (r_idx in seq_len(n_runs)) {
    sid <- runs$seg_id[r_idx]
    prev_end <- init_tail$last_row[sid]
    if (!is.na(prev_end) && prev_end == runs$start_row[r_idx] - 1L) {
      hist_mat[r_idx, , ] <- init_tail$e_tail[sid, , cc, drop = FALSE]
    }
  }
  hist_mat
}

filter_arma_draws_segments <- function(
  response,
  lags,
  xreg = NULL,
  segment,
  rows,
  draws,
  q,
  init_tail = NULL,
  keep_values = FALSE,
  particle_chunk = 256L
) {
  rows <- as.integer(rows)
  n_rows <- length(rows)
  nsim <- length(draws$sigma2)
  p <- draws$p
  k <- draws$k
  max_seg <- max(c(1L, as.integer(segment)))

  if (!n_rows) {
    empty_tail <- if (!is.null(init_tail)) {
      init_tail
    } else {
      arma_tail_state(max_seg, q, nsim)
    }
    return(list(
      loglik = numeric(nsim),
      tail = empty_tail,
      values = if (isTRUE(keep_values)) matrix(numeric(), 0L, nsim) else NULL
    ))
  }

  design_rows <- cbind(
    rep(1, n_rows),
    if (p > 0L) lags[rows, seq_len(p), drop = FALSE],
    if (k > 0L) xreg[rows, seq_len(k), drop = FALSE]
  )
  z_rows <- as.numeric(response[rows])
  runs <- arma_segment_runs(segment, rows)
  n_runs <- length(runs$seg_id)
  max_len <- max(runs$len)

  tail_out <- if (!is.null(init_tail)) {
    list(
      last_row = init_tail$last_row,
      e_tail = init_tail$e_tail
    )
  } else {
    arma_tail_state(max_seg, q, nsim)
  }
  values <- if (isTRUE(keep_values)) {
    matrix(NA_real_, nrow = n_rows, ncol = nsim)
  } else {
    NULL
  }
  ss_total <- numeric(nsim)

  chunks <- split(seq_len(nsim), ceiling(seq_len(nsim) / particle_chunk))
  for (cc in chunks) {
    nc <- length(cc)
    r_mat <- z_rows - design_rows %*% t(draws$alpha[cc, , drop = FALSE])
    hist_seed <- arma_tail_seed_matrix(runs, init_tail, q, cc, nc)
    # Column 1 holds lag 1 (most recent prior innovation), col q holds lag q.
    e_prev <- hist_seed
    theta_cc <- draws$theta[cc, , drop = FALSE]
    ss_cc <- numeric(nc)

    for (step in seq_len(max_len)) {
      act <- which(runs$len >= step)
      n_act <- length(act)
      pos_cur <- runs$start_pos[act] + step - 1L
      e_cur <- r_mat[pos_cur, , drop = FALSE]
      for (j in seq_len(q)) {
        th_j <- theta_cc[, j]
        slice <- e_prev[act, j, , drop = FALSE]
        dim(slice) <- c(n_act, nc)
        e_cur <- e_cur - slice * rep(th_j, each = n_act)
      }
      ss_cc <- ss_cc + colSums(e_cur^2)
      if (isTRUE(keep_values)) {
        values[pos_cur, cc] <- e_cur
      }
      if (q > 1L) {
        for (j in seq.int(q, 2L, by = -1L)) {
          e_prev[act, j, ] <- e_prev[act, j - 1L, ]
        }
      }
      e_prev[act, 1L, ] <- e_cur
    }

    ss_total[cc] <- ss_cc
    for (r_idx in seq_len(n_runs)) {
      sid <- runs$seg_id[r_idx]
      tail_out$e_tail[sid, , cc] <- e_prev[r_idx, , , drop = FALSE]
    }
  }

  tail_out$last_row[runs$seg_id] <- rows[runs$end_pos]
  loglik <- -0.5 *
    n_rows *
    log(2 * pi * draws$sigma2) -
    0.5 * ss_total / draws$sigma2
  list(loglik = loglik, tail = tail_out, values = values)
}

extract_stage_arma_innovations <- function(
  response,
  lags,
  xreg,
  segment,
  stage_design_rows,
  lookup,
  draws,
  q,
  train_tail,
  particle_chunk = 256L
) {
  n_origins <- nrow(lookup)
  nsim <- length(draws$sigma2)
  out <- array(0, dim = c(n_origins, q, nsim))
  if (!n_origins || !any(!is.na(lookup))) {
    return(out)
  }

  stage_fit <- filter_arma_draws_segments(
    response = response,
    lags = lags,
    xreg = xreg,
    segment = segment,
    rows = stage_design_rows,
    draws = draws,
    q = q,
    init_tail = train_tail,
    keep_values = TRUE,
    particle_chunk = particle_chunk
  )

  # Pre-compute segment tail row lookup for rows inside train_tail (< stage).
  missing_rows <- integer()

  for (j in seq_len(q)) {
    req <- lookup[, j]
    valid <- which(!is.na(req))
    if (!length(valid)) {
      next
    }
    req_rows <- req[valid]
    stage_pos <- match(req_rows, stage_design_rows)
    in_stage <- !is.na(stage_pos)
    if (any(in_stage)) {
      out[valid[in_stage], j, ] <- stage_fit$values[
        stage_pos[in_stage],
        ,
        drop = FALSE
      ]
    }
    if (any(!in_stage)) {
      rem <- valid[!in_stage]
      rem_rows <- req_rows[!in_stage]
      for (idx in seq_along(rem)) {
        r_row <- rem_rows[idx]
        sid <- segment[r_row]
        last_tr <- train_tail$last_row[sid]
        lag_in_tail <- if (!is.na(last_tr)) {
          last_tr - r_row + 1L
        } else {
          NA_integer_
        }
        if (!is.na(lag_in_tail) && lag_in_tail >= 1L && lag_in_tail <= q) {
          out[rem[idx], j, ] <- train_tail$e_tail[sid, lag_in_tail, ]
        } else {
          missing_rows <- c(missing_rows, r_row)
        }
      }
    }
  }

  # Exact fallback if any origin lag precedes train_tail's q-step window.
  if (length(missing_rows)) {
    need_segs <- unique(segment[missing_rows])
    for (sid in need_segs) {
      seg_rows <- which(segment == sid)
      max_need <- max(missing_rows[segment[missing_rows] == sid])
      prefix_rows <- seg_rows[seg_rows <= max_need]
      prefix_fit <- filter_arma_draws_segments(
        response = response,
        lags = lags,
        xreg = xreg,
        segment = segment,
        rows = prefix_rows,
        draws = draws,
        q = q,
        init_tail = NULL,
        keep_values = TRUE,
        particle_chunk = particle_chunk
      )
      for (j in seq_len(q)) {
        req <- lookup[, j]
        valid <- which(!is.na(req) & segment[req] == sid)
        pos <- match(req[valid], prefix_rows)
        ok <- !is.na(pos)
        if (any(ok)) {
          out[valid[ok], j, ] <- prefix_fit$values[pos[ok], , drop = FALSE]
        }
      }
    }
  }

  out
}

psis_arma_init <- function(draws, chain_id, train_tail, stan_diag) {
  nsim <- length(draws$sigma2)
  list(
    draws = draws,
    chain_id = as.integer(chain_id),
    train_tail = train_tail,
    stan_diag = stan_diag,
    log_ratios = numeric(nsim),
    weights = rep(1 / nsim, nsim),
    nsim = nsim,
    n_refreshes = 0L,
    last_refresh_stage = 1L
  )
}

compute_chain_r_eff <- function(log_ratios, chain_id) {
  if (length(unique(chain_id)) <= 1L || all(log_ratios == log_ratios[1L])) {
    return(1)
  }
  ratios <- exp(log_ratios - max(log_ratios))
  r_eff <- tryCatch(
    suppressWarnings(as.numeric(loo::relative_eff(ratios, chain_id = chain_id))[
      1L
    ]),
    error = function(e) 1
  )
  if (!is.finite(r_eff) || r_eff <= 0) 1 else r_eff
}

psis_arma_update_stage <- function(
  state,
  response,
  lags,
  xreg,
  segment,
  new_rows,
  train_rows,
  q,
  prior,
  stan_model_path,
  stan_settings,
  stage_number,
  stage_seed,
  k_threshold = 0.7,
  particle_chunk = 256L
) {
  ll_seconds <- unname(system.time({
    inc <- filter_arma_draws_segments(
      response = response,
      lags = lags,
      xreg = xreg,
      segment = segment,
      rows = new_rows,
      draws = state$draws,
      q = q,
      init_tail = state$train_tail,
      keep_values = FALSE,
      particle_chunk = particle_chunk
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
    fit <- fit_bayesian_arma_stan(
      response = response[train_rows],
      lags = lags[train_rows, , drop = FALSE],
      segment = segment[train_rows],
      xreg = if (!is.null(xreg)) xreg[train_rows, , drop = FALSE],
      q = q,
      prior = prior,
      stan_model_path = stan_model_path,
      chains = stan_settings$chains,
      warmup = stan_settings$warmup,
      iter = stan_settings$iter,
      adapt_delta = stan_settings$adapt_delta,
      max_treedepth = stan_settings$max_treedepth,
      metric = stan_settings$metric,
      seed = stage_seed,
      cores = 1L
    )
    tail_fit <- filter_arma_draws_segments(
      response = response,
      lags = lags,
      xreg = xreg,
      segment = segment,
      rows = train_rows,
      draws = fit$draws,
      q = q,
      init_tail = NULL,
      keep_values = FALSE,
      particle_chunk = particle_chunk
    )
    refresh_seconds <- fit$diagnostics$stan_seconds
    state$draws <- fit$draws
    state$chain_id <- fit$chain_id
    state$train_tail <- tail_fit$tail
    state$stan_diag <- fit$diagnostics
    state$log_ratios <- numeric(state$nsim)
    state$weights <- rep(1 / state$nsim, state$nsim)
    state$n_refreshes <- state$n_refreshes + 1L
    state$last_refresh_stage <- as.integer(stage_number)
    pareto_k_evaluated <- 0
    ess_evaluated <- as.numeric(state$nsim)
  } else {
    w_psis <- check_probability_weights(
      as.numeric(stats::weights(psis_obj, normalize = TRUE, log = FALSE)),
      n = state$nsim,
      require_unit_sum = FALSE
    )
    state$log_ratios <- log_ratios
    state$weights <- w_psis
    state$train_tail <- inc$tail
    pareto_k_evaluated <- pareto_k
    ess_evaluated <- 1 / sum(w_psis^2)
  }

  list(
    state = state,
    diagnostics = list(
      refreshed = need_refresh,
      pareto_k_trigger = pareto_k,
      pareto_k_evaluated = pareto_k_evaluated,
      psis_n_eff = psis_n_eff,
      raw_ess = raw_ess,
      ess_evaluated = ess_evaluated,
      r_eff = r_eff,
      ll_seconds = ll_seconds,
      refresh_seconds = refresh_seconds
    )
  )
}
