Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
suppressPackageStartupMessages(library(ggplot2))

parse_plot_mode <- function(args) {
  if (!length(args)) {
    return("multihorizon")
  }
  idx <- match("--mode", args)
  if (!is.na(idx) && idx < length(args)) {
    mode <- args[idx + 1L]
  } else {
    eq <- args[startsWith(args, "--mode=")]
    mode <- if (length(eq)) sub("^--mode=", "", eq[1L]) else "multihorizon"
  }
  if (!mode %in% c("multihorizon", "msap")) {
    stop("--mode must be 'multihorizon' or 'msap'.", call. = FALSE)
  }
  mode
}

plot_mode <- parse_plot_mode(commandArgs(trailingOnly = TRUE))

out_dir <- "outputs/plots"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

frozen <- targets::tar_read(replacebg_replication_frozen)
repl <- targets::tar_read(replacebg_replication_config)
ar_cfg <- yaml::read_yaml("configs/replacebg-bayesian-ar.yml")
setar_cfg <- yaml::read_yaml("configs/replacebg-bayesian-setar.yml")

prepared <- prepare_gaussian_lfo(
  data = frozen$full$data,
  max_order = max(repl$orders),
  block_steps = 72L,
  insulin_history_steps = repl$insulin_history_steps,
  stride_steps = repl$stride_steps,
  bolus_spline = TRUE
)
ctx <- prepare_lfo_innovation_context(prepared, max_ma_order = 2L)
st1 <- ctx$stages[[1L]]
d <- ctx$design
tr1 <- which(st1$train)
rows1 <- st1$rows
orig1 <- prepared$origins[rows1, ]

# Select 4 verified Stage-1 daytime cases from Participant 138 activating all velocity regimes:
# 758 = Stable (19:10 UTC), 743 = Falling (17:55 UTC), 727 = Rising (16:35 UTC), 719 = All 3 Regimes (15:55 UTC).
sel_k <- c(758L, 743L, 727L, 719L)
expected_reg0 <- c(1L, 2L, 3L, 2L)
case_short_levels <- c(
  "Stable Regime\n(19:10 UTC)",
  "Falling Regime\n(17:55 UTC)",
  "Rising Regime\n(16:35 UTC)",
  "All 3 Regimes\n(15:55 UTC)"
)
case_title_labels <- c(
  "Stable Regime — Origin 19:10 UTC (V0 = +0.40 mg/dL/min; 12/12 Stable)",
  "Falling Regime — Origin 17:55 UTC (V0 = -4.07 mg/dL/min; 5 Falling, 7 Stable)",
  "Rising Regime — Origin 16:35 UTC (V0 = +2.80 mg/dL/min; 10 Rising, 2 Stable)",
  "All 3 Regimes (Reversal) — Origin 15:55 UTC (V0 = -4.07 mg/dL/min; 4 Falling, 4 Stable, 4 Rising)"
)

sel_rows <- rows1[sel_k]
sel_orig <- orig1[sel_k, ]
scen_sel <- st1$scenario[sel_k, , , drop = FALSE]

stopifnot(
  length(sel_k) == 4L,
  all(sel_orig$participant_id == "138")
)

hist_mat <- ctx$history[sel_rows, 1:4, drop = FALSE]
v0_vec <- (hist_mat[, 1L] - hist_mat[, 4L]) / 15
reg0_vec <- velocity_regime(v0_vec)
stopifnot(identical(as.integer(reg0_vec), expected_reg0))

dt <- data.table::as.data.table(frozen$full$data)
data.table::setkey(dt, participant_id, timestamp)

horizons <- 1:12
n_h <- length(horizons)
obs_future <- matrix(NA_real_, nrow = length(sel_k), ncol = n_h)
for (i in seq_along(sel_k)) {
  fut_ts <- sel_orig$timestamp[i] + horizons * 300
  obs_future[i, ] <- dt[.(sel_orig$participant_id[i], fut_ts), glucose_mg_dl]
}
stopifnot(all(is.finite(obs_future)))

regime_levels <- c(
  "Falling (V < -2)",
  "Stable (-2 <= V <= 2)",
  "Rising (V > 2)"
)
map_regime_label <- function(r) {
  c(
    "Stable (-2 <= V <= 2)",
    "Falling (V < -2)",
    "Rising (V > 2)"
  )[r]
}

obs_rows <- vector("list", length(sel_k))
band_rows <- vector("list", length(sel_k))
for (i in seq_along(sel_k)) {
  pre_y <- rev(as.numeric(hist_mat[i, 1:4]))
  full_y <- c(pre_y, obs_future[i, ])
  obs_rows[[i]] <- data.frame(
    case_idx = i,
    case_short = case_short_levels[i],
    case_label = case_title_labels[i],
    minute_offset = seq.int(-15L, 60L, by = 5L),
    observed = full_y,
    stringsAsFactors = FALSE
  )
  v_seq <- (full_y[4:15] - full_y[1:12]) / 15
  r_seq <- velocity_regime(v_seq)
  band_rows[[i]] <- data.frame(
    case_idx = i,
    case_short = case_short_levels[i],
    case_label = case_title_labels[i],
    xmin = 5 * (horizons - 1L),
    xmax = 5 * horizons,
    regime = factor(map_regime_label(r_seq), levels = regime_levels),
    stringsAsFactors = FALSE
  )
}
obs_df <- as.data.frame(data.table::rbindlist(obs_rows))
band_df <- as.data.frame(data.table::rbindlist(band_rows))
obs_df$case_short <- factor(obs_df$case_short, levels = case_short_levels)
obs_df$case_label <- factor(obs_df$case_label, levels = case_title_labels)
band_df$case_short <- factor(band_df$case_short, levels = case_short_levels)
band_df$case_label <- factor(band_df$case_label, levels = case_title_labels)

get_scale <- function(csv_path, model_name) {
  tbl <- as.data.frame(data.table::fread(csv_path))
  val <- tbl$scale[match(model_name, tbl$model)]
  if (!is.finite(val)) stop("Missing scale for ", model_name, " in ", csv_path)
  as.numeric(val)
}

pack_1h_forecast <- function(model_label, paradigm, family, has_insulin, means_mat) {
  stopifnot(nrow(means_mat) == length(sel_k), ncol(means_mat) == n_h, all(is.finite(means_mat)))
  rows <- vector("list", length(sel_k))
  rmse_rows <- vector("list", length(sel_k))
  for (i in seq_along(sel_k)) {
    y0 <- as.numeric(hist_mat[i, 1L])
    preds <- as.numeric(means_mat[i, ])
    rmse_val <- sqrt(mean((preds - obs_future[i, ])^2))
    rows[[i]] <- data.frame(
      case_idx = i,
      case_short = case_short_levels[i],
      case_label = case_title_labels[i],
      model = model_label,
      paradigm = paradigm,
      family = family,
      has_insulin = has_insulin,
      minute_offset = c(0L, 5L * horizons),
      pred_mean = c(y0, preds),
      stringsAsFactors = FALSE
    )
    rmse_rows[[i]] <- data.frame(
      case_idx = i,
      case_short = case_short_levels[i],
      case_label = case_title_labels[i],
      model = model_label,
      paradigm = paradigm,
      family = family,
      has_insulin = has_insulin,
      rmse_1h = rmse_val,
      rmse_label = sprintf("RMSE: %.1f", rmse_val),
      stringsAsFactors = FALSE
    )
  }
  list(
    pred = as.data.frame(data.table::rbindlist(rows)),
    rmse = as.data.frame(data.table::rbindlist(rmse_rows))
  )
}

# --- Classical AR / ARX ---
run_classical_ar <- function(p, use_xreg, trans, sc, label, fam) {
  sc_arg <- lfo_scale(trans, sc)
  z <- transform_glucose(d$response[tr1], trans, sc_arg)
  l <- transform_glucose(d$lags[tr1, seq_len(p), drop = FALSE], trans, sc_arg)
  xr <- if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL
  fit <- fit_gaussian_ar(z, l, xreg = xr)
  fc <- forecast_gaussian_ar(
    fit,
    transform_glucose(ctx$history[sel_rows, seq_len(p), drop = FALSE], trans, sc_arg),
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL
  )
  means <- matrix(
    transformed_gaussian_mean(
      as.vector(t(fc$mean)),
      as.vector(t(fc$variance)),
      trans,
      sc_arg
    ),
    nrow = length(sel_rows),
    byrow = TRUE
  )
  pack_1h_forecast(label, "Classical", fam, use_xreg, means)
}

# --- Classical ARMA / ARMAX ---
run_classical_arma <- function(p, q, use_xreg, trans, sc, label, fam) {
  sc_arg <- lfo_scale(trans, sc)
  lookup_q <- ctx$innovation_rows[sel_rows, seq_len(q), drop = FALSE]
  last_u <- max(c(0L, lookup_q), na.rm = TRUE)
  usable <- seq_len(last_u)

  z <- transform_glucose(d$response[tr1], trans, sc_arg)
  l <- if (p > 0L) {
    transform_glucose(d$lags[tr1, seq_len(p), drop = FALSE], trans, sc_arg)
  } else {
    matrix(numeric(), nrow = length(tr1), ncol = 0L)
  }
  xr <- if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL
  fit <- fit_gaussian_arma(z, l, segment = ctx$segment[tr1], xreg = xr, q = q)

  l_usable <- if (p > 0L) {
    transform_glucose(d$lags[usable, seq_len(p), drop = FALSE], trans, sc_arg)
  } else {
    matrix(numeric(), nrow = length(usable), ncol = 0L)
  }
  innov <- gaussian_arma_innovations(
    fit,
    transform_glucose(d$response[usable], trans, sc_arg),
    l_usable,
    segment = ctx$segment[usable],
    xreg = if (use_xreg) d$xreg[usable, , drop = FALSE] else NULL
  )
  state <- matrix(innov[lookup_q], nrow = length(sel_rows), ncol = q)
  state[is.na(lookup_q)] <- 0

  h_hist <- if (p > 0L) {
    transform_glucose(ctx$history[sel_rows, seq_len(p), drop = FALSE], trans, sc_arg)
  } else {
    matrix(numeric(), nrow = length(sel_rows), ncol = 0L)
  }
  fc <- forecast_gaussian_arma(
    fit,
    h_hist,
    state,
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL
  )
  means <- matrix(
    transformed_gaussian_mean(
      as.vector(t(fc$mean)),
      as.vector(t(fc$variance)),
      trans,
      sc_arg
    ),
    nrow = length(sel_rows),
    byrow = TRUE
  )
  pack_1h_forecast(label, "Classical", fam, use_xreg, means)
}

# --- Classical SETAR / SETARX ---
run_classical_setar <- function(orders, use_xreg, trans, sc, label, fam) {
  sc_arg <- lfo_scale(trans, sc)
  max_p <- max(4L, orders)
  fit <- fit_velocity_setar(
    response = d$response[tr1],
    lags = d$lags[tr1, seq_len(max_p), drop = FALSE],
    orders = orders,
    xreg = if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL,
    transformation = trans,
    scale = sc_arg,
    stability_policy = "allow"
  )
  fc <- forecast_velocity_setar(
    fit,
    history = ctx$history[sel_rows, seq_len(max_p), drop = FALSE],
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL,
    observed = NULL,
    nsim = 2048L,
    seed = 20261211L
  )
  if (isTRUE(fc$divergent) || is.null(fc$mean)) {
    stop("Divergent forecast for ", label)
  }
  pack_1h_forecast(label, "Classical", fam, use_xreg, fc$mean)
}

# --- Bayesian NIG AR / ARX ---
pr_ar_spec <- validate_nig_prior_settings(ar_cfg$prior)
run_bayesian_ar <- function(p, use_xreg, trans, sc, label, fam) {
  sc_arg <- lfo_scale(trans, sc)
  pr <- build_bayesian_prior(p, if (use_xreg) 4L else 0L, pr_ar_spec)
  post <- fit_nig_ar(
    response = d$response[tr1],
    lags = d$lags[tr1, seq_len(p), drop = FALSE],
    prior = pr,
    xreg = if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL,
    transformation = trans,
    scale = sc_arg
  )
  fc <- forecast_bayesian_ar(
    posterior = post,
    history = ctx$history[sel_rows, seq_len(p), drop = FALSE],
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL,
    observed = NULL,
    nsim = 2048L,
    seed = 20261211L
  )
  if (isTRUE(fc$divergent) || is.null(fc$mean)) {
    stop("Divergent forecast for ", label)
  }
  pack_1h_forecast(label, "Bayesian", fam, use_xreg, fc$mean)
}

# --- Bayesian NIG SETAR / SETARX ---
pr_setar_spec <- validate_nig_prior_settings(setar_cfg$prior)
run_bayesian_setar <- function(orders, use_xreg, trans, sc, label, fam) {
  sc_arg <- lfo_scale(trans, sc)
  max_p <- max(4L, orders)
  k_x <- if (use_xreg) 4L else 0L
  priors <- purrr::map(orders, \(ord) build_bayesian_prior(ord, k_x, pr_setar_spec))
  post <- fit_nig_velocity_setar(
    response = d$response[tr1],
    lags = d$lags[tr1, seq_len(max_p), drop = FALSE],
    orders = orders,
    priors = priors,
    xreg = if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL,
    transformation = trans,
    scale = sc_arg
  )
  fc <- forecast_bayesian_velocity_setar(
    posterior = post,
    history = ctx$history[sel_rows, seq_len(max_p), drop = FALSE],
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL,
    observed = NULL,
    nsim = 2048L,
    seed = 20261211L
  )
  if (isTRUE(fc$divergent) || is.null(fc$mean)) {
    stop("Divergent forecast for ", label)
  }
  pack_1h_forecast(label, "Bayesian", fam, use_xreg, fc$mean)
}

if (plot_mode == "multihorizon") {
  arma_cfg <- yaml::read_yaml("configs/replacebg-bayesian-arma.yml")
  sc_ar4 <- get_scale("outputs/replacebg-bayesian-ar/profiles.csv", "Bayes-Softplus-AR(4)")
  sc_arx5 <- get_scale("outputs/replacebg-bayesian-ar/profiles.csv", "Bayes-Softplus-ARX(5)")
  sc_arma41 <- get_scale("outputs/replacebg-arma/profiles.csv", "Softplus-ARMA(4,1)")
  sc_armax51 <- get_scale("outputs/replacebg-arma/profiles.csv", "Softplus-ARMAX(5,1)")
  sc_c_setar <- get_scale("outputs/replacebg-setar/profiles.csv", "Softplus-SETAR(2,1,2)")
  sc_c_setarx <- get_scale("outputs/replacebg-setar/profiles.csv", "Softplus-SETARX(3,1,2)")
  sc_b_setar <- get_scale("outputs/replacebg-bayesian-setar/profiles.csv", "Bayes-Softplus-SETAR(3,3,2)")
  sc_b_setarx <- get_scale("outputs/replacebg-bayesian-setar/profiles.csv", "Bayes-Softplus-SETARX(3,1,4)")

  stan_path <- compile_bayesian_arma_stan_model(
    cache_dir = file.path(arma_cfg$output_dir, "stan-cache")
  )
  cfg_arma <- validate_bayesian_arma_settings(arma_cfg)
  lookup_sel <- ctx$innovation_rows[sel_rows, 1L, drop = FALSE]

  run_bayesian_arma <- function(p, use_xreg, sc, label, fam) {
    z_all <- transform_glucose(d$response, "softplus", sc)
    l_all <- transform_glucose(d$lags[, seq_len(p), drop = FALSE], "softplus", sc)
    xr_all <- if (use_xreg) d$xreg else NULL
    fit <- fit_bayesian_arma_stan(
      response = z_all[tr1],
      lags = l_all[tr1, , drop = FALSE],
      segment = ctx$segment[tr1],
      xreg = if (use_xreg) xr_all[tr1, , drop = FALSE] else NULL,
      q = 1L,
      prior = cfg_arma$prior,
      stan_model_path = stan_path,
      chains = 4L,
      warmup = 220L,
      iter = 540L,
      metric = "dense_e",
      seed = bayesian_arma_stage_seed(cfg_arma$seed, p, 1L, use_xreg, "softplus", 1L),
      cores = 4L
    )
    tail_b <- filter_arma_draws_segments(
      response = z_all,
      lags = l_all,
      xreg = xr_all,
      segment = ctx$segment,
      rows = tr1,
      draws = fit$draws,
      q = 1L,
      init_tail = NULL,
      keep_values = FALSE,
      particle_chunk = 256L
    )
    innov_b <- extract_stage_arma_innovations(
      response = z_all,
      lags = l_all,
      xreg = xr_all,
      segment = ctx$segment,
      stage_design_rows = which(d$tranche == 1L),
      lookup = lookup_sel,
      draws = fit$draws,
      q = 1L,
      train_tail = tail_b$tail,
      particle_chunk = 256L
    )
    fc <- forecast_weighted_gaussian_arma(
      draws = fit$draws,
      history = ctx$history[sel_rows, seq_len(p), drop = FALSE],
      innovation_history = innov_b,
      horizons = horizons,
      future_xreg = if (use_xreg) scen_sel else NULL,
      observed = NULL,
      transformation = "softplus",
      scale = sc,
      batch_size = 128L
    )
    if (isTRUE(fc$divergent) || is.null(fc$mean)) {
      stop("Divergent forecast for ", label)
    }
    pack_1h_forecast(label, "Bayesian", fam, use_xreg, fc$mean)
  }

  res_list <- list(
    run_classical_ar(4L, FALSE, "softplus", sc_ar4, "Softplus-AR(4)", "AR"),
    run_classical_arma(4L, 1L, FALSE, "softplus", sc_arma41, "Softplus-ARMA(4,1)", "ARMA"),
    run_classical_setar(c(2L, 1L, 2L), FALSE, "softplus", sc_c_setar, "Softplus-SETAR(2,1,2)", "SETAR"),
    run_bayesian_ar(4L, FALSE, "softplus", sc_ar4, "Bayes-Softplus-AR(4)", "AR"),
    run_bayesian_arma(4L, FALSE, sc_arma41, "Bayes-Softplus-ARMA(4,1)", "ARMA"),
    run_bayesian_setar(c(3L, 3L, 2L), FALSE, "softplus", sc_b_setar, "Bayes-Softplus-SETAR(3,3,2)", "SETAR"),
    run_classical_ar(5L, TRUE, "softplus", sc_arx5, "Softplus-ARX(5)", "ARX"),
    run_classical_arma(5L, 1L, TRUE, "softplus", sc_armax51, "Softplus-ARMAX(5,1)", "ARMAX"),
    run_classical_setar(c(3L, 1L, 2L), TRUE, "softplus", sc_c_setarx, "Softplus-SETARX(3,1,2)", "SETARX"),
    run_bayesian_ar(5L, TRUE, "softplus", sc_arx5, "Bayes-Softplus-ARX(5)", "ARX"),
    run_bayesian_arma(5L, TRUE, sc_armax51, "Bayes-Softplus-ARMAX(5,1)", "ARMAX"),
    run_bayesian_setar(c(3L, 1L, 4L), TRUE, "softplus", sc_b_setarx, "Bayes-Softplus-SETARX(3,1,4)", "SETARX")
  )

  no_ins_levels <- c(
    "Softplus-AR(4)", "Softplus-ARMA(4,1)", "Softplus-SETAR(2,1,2)",
    "Bayes-Softplus-AR(4)", "Bayes-Softplus-ARMA(4,1)", "Bayes-Softplus-SETAR(3,3,2)"
  )
  ins_levels <- c(
    "Softplus-ARX(5)", "Softplus-ARMAX(5,1)", "Softplus-SETARX(3,1,2)",
    "Bayes-Softplus-ARX(5)", "Bayes-Softplus-ARMAX(5,1)", "Bayes-Softplus-SETARX(3,1,4)"
  )
  file_prefix <- "1h_regime_forecasts"
  title_suffix <- ""
  grid_width <- 16
} else {
  sel_tbl <- as.data.frame(data.table::fread("outputs/replacebg-msap-1h/selected.csv"))
  stopifnot(nrow(sel_tbl) == 10L)

  run_msap_row <- function(row) {
    fam <- row$family
    fam_base <- sub("X$", "", fam)
    use_x <- isTRUE(row$has_insulin)
    trans <- row$transformation
    sc <- if (trans == "softplus") as.numeric(row$scale) else NULL
    lbl <- row$model
    if (row$paradigm == "Classical" && fam_base == "AR") {
      run_classical_ar(as.integer(row$p), use_x, trans, sc, lbl, fam)
    } else if (row$paradigm == "Classical" && fam_base == "ARMA") {
      run_classical_arma(as.integer(row$p), as.integer(row$q), use_x, trans, sc, lbl, fam)
    } else if (row$paradigm == "Classical" && fam_base == "SETAR") {
      run_classical_setar(c(as.integer(row$p1), as.integer(row$p2), as.integer(row$p3)), use_x, trans, sc, lbl, fam)
    } else if (row$paradigm == "Bayesian" && fam_base == "AR") {
      run_bayesian_ar(as.integer(row$p), use_x, trans, sc, lbl, fam)
    } else if (row$paradigm == "Bayesian" && fam_base == "SETAR") {
      run_bayesian_setar(c(as.integer(row$p1), as.integer(row$p2), as.integer(row$p3)), use_x, trans, sc, lbl, fam)
    } else {
      stop("Unsupported winner in selected.csv: ", row$paradigm, " / ", lbl, call. = FALSE)
    }
  }

  res_list <- lapply(seq_len(nrow(sel_tbl)), function(i) run_msap_row(sel_tbl[i, , drop = FALSE]))

  order_panels <- function(df_sub, fam_order) {
    df_sub <- df_sub[
      order(
        match(df_sub$paradigm, c("Classical", "Bayesian")),
        match(df_sub$family, fam_order)
      ),
      ,
      drop = FALSE
    ]
    df_sub$model
  }
  no_ins_levels <- order_panels(sel_tbl[!sel_tbl$has_insulin, ], c("AR", "ARMA", "SETAR"))
  ins_levels <- order_panels(sel_tbl[sel_tbl$has_insulin, ], c("ARX", "ARMAX", "SETARX"))
  file_prefix <- "1h_regime_forecasts_msap"
  title_suffix <- " (M=12-SAP 1-Hour LFO Selection)"
  grid_width <- 14.5
}

pred_df <- as.data.frame(data.table::rbindlist(lapply(res_list, `[[`, "pred")))
rmse_df <- as.data.frame(data.table::rbindlist(lapply(res_list, `[[`, "rmse")))

pred_df$case_short <- factor(pred_df$case_short, levels = case_short_levels)
pred_df$case_label <- factor(pred_df$case_label, levels = case_title_labels)
pred_df$paradigm <- factor(pred_df$paradigm, levels = c("Classical", "Bayesian"))

rmse_df$case_short <- factor(rmse_df$case_short, levels = case_short_levels)
rmse_df$case_label <- factor(rmse_df$case_label, levels = case_title_labels)
rmse_df$paradigm <- factor(rmse_df$paradigm, levels = c("Classical", "Bayesian"))

regime_pal <- c(
  "Falling (V < -2)" = "#dbeafe",
  "Stable (-2 <= V <= 2)" = "#f5f5f5",
  "Rising (V > 2)" = "#ffedd5"
)

render_regime_suite <- function(use_xreg, group_tag, group_title, panel_levels, fam_pal) {
  sub_pred <- pred_df[pred_df$has_insulin == use_xreg, ]
  sub_rmse <- rmse_df[rmse_df$has_insulin == use_xreg, ]
  sub_pred$model <- factor(sub_pred$model, levels = panel_levels)
  sub_rmse$model <- factor(sub_rmse$model, levels = panel_levels)

  # 1) 2x2 overlay plot comparing all winners simultaneously (no PIs)
  p_overlay <- ggplot() +
    geom_rect(
      data = band_df,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = regime),
      alpha = 0.65,
      inherit.aes = FALSE
    ) +
    geom_hline(yintercept = c(70, 180), color = "#9e9e9e", linetype = "dotted", linewidth = 0.5) +
    geom_vline(xintercept = 0, color = "#424242", linetype = "dashed", linewidth = 0.55) +
    geom_line(
      data = obs_df,
      aes(x = minute_offset, y = observed),
      color = "black",
      linewidth = 1.0
    ) +
    geom_line(
      data = sub_pred,
      aes(x = minute_offset, y = pred_mean, color = family, linetype = paradigm),
      linewidth = 0.78,
      alpha = 0.92
    ) +
    facet_wrap(~case_label, ncol = 2L, scales = "free_y") +
    scale_fill_manual(values = regime_pal, name = "Realized regime") +
    scale_color_manual(values = fam_pal, name = "Model class") +
    scale_linetype_manual(values = c(Classical = "solid", Bayesian = "dashed"), name = "Inference") +
    scale_x_continuous(breaks = c(-15, 0, 15, 30, 45, 60)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.10))) +
    labs(
      title = sprintf("Participant 138: 1-Hour Forecasts Across Velocity Regimes — %s%s", group_title, title_suffix),
      subtitle = "Black: observed CGM (-15 to +60 min) | Vertical line: origin (0 min) | Dotted lines: 70 & 180 mg/dL | No PIs shown",
      x = "Minutes from forecast origin",
      y = "Glucose (mg/dL)"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.margin = margin(t = 2, b = 2),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", size = 9.5)
    ) +
    guides(
      fill = guide_legend(order = 1, nrow = 1),
      color = guide_legend(order = 2, nrow = 1),
      linetype = guide_legend(order = 3, nrow = 1)
    )

  ggsave(
    file.path(out_dir, sprintf("%s_%s.png", file_prefix, group_tag)),
    p_overlay,
    width = 13,
    height = 8.4,
    dpi = 300,
    bg = "white"
  )

  # 2) Small-multiples grid comparing each individual winner against observed CGM
  p_grid <- ggplot() +
    geom_rect(
      data = band_df,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = regime),
      alpha = 0.65,
      inherit.aes = FALSE
    ) +
    geom_hline(yintercept = c(70, 180), color = "#9e9e9e", linetype = "dotted", linewidth = 0.4) +
    geom_vline(xintercept = 0, color = "#424242", linetype = "dashed", linewidth = 0.45) +
    geom_line(
      data = obs_df,
      aes(x = minute_offset, y = observed),
      color = "black",
      linewidth = 0.78
    ) +
    geom_line(
      data = sub_pred,
      aes(x = minute_offset, y = pred_mean, color = family),
      linewidth = 0.78
    ) +
    geom_text(
      data = sub_rmse,
      aes(x = 3, y = Inf, label = rmse_label),
      hjust = 0,
      vjust = 1.3,
      size = 2.9,
      fontface = "bold",
      color = "#212121",
      inherit.aes = FALSE
    ) +
    facet_grid(case_short ~ model, scales = "free_y") +
    scale_fill_manual(values = regime_pal, name = "Realized regime") +
    scale_color_manual(values = fam_pal, guide = "none") +
    scale_x_continuous(breaks = c(-15, 0, 15, 30, 45, 60)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.16))) +
    labs(
      title = sprintf("Participant 138: Per-Model 1-Hour Forecasts Across Velocity Regimes — %s%s", group_title, title_suffix),
      subtitle = "Black: observed CGM | Colored: point forecast (mean) | Vertical line: origin (0 min) | Dotted: 70 & 180 mg/dL | No PIs shown",
      x = "Minutes from forecast origin",
      y = "Glucose (mg/dL)"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", size = 8.5),
      axis.text.x = element_text(size = 7.5)
    )

  ggsave(
    file.path(out_dir, sprintf("%s_by_model_%s.png", file_prefix, group_tag)),
    p_grid,
    width = grid_width,
    height = 9.2,
    dpi = 300,
    bg = "white"
  )
}

render_regime_suite(
  use_xreg = FALSE,
  group_tag = "no_insulin",
  group_title = "AR / ARMA / SETAR (No Insulin)",
  panel_levels = no_ins_levels,
  fam_pal = c(AR = "#1b9e77", ARMA = "#7570b3", SETAR = "#d95f02")
)

render_regime_suite(
  use_xreg = TRUE,
  group_tag = "insulin",
  group_title = "ARX / ARMAX / SETARX (With Bolus Splines)",
  panel_levels = ins_levels,
  fam_pal = c(ARX = "#1b9e77", ARMAX = "#7570b3", SETARX = "#d95f02")
)

cat(sprintf("Plot mode: %s (%s)\n", plot_mode, file_prefix))
cat("Selected Stage-1 cases (Participant 138, 2015-01-09 UTC):\n")
for (i in seq_along(sel_k)) {
  cat(sprintf(
    "  k=%d | %s | y0=%.1f mg/dL | V0=%+.2f mg/dL/min | obs[+5..+60] range=[%.1f, %.1f] | y60=%.1f\n",
    sel_k[i],
    format(sel_orig$timestamp[i], "%H:%M", tz = "UTC"),
    hist_mat[i, 1L],
    v0_vec[i],
    min(obs_future[i, ]),
    max(obs_future[i, ]),
    obs_future[i, 12L]
  ))
}

cat("\n1-Hour Trajectory RMSE (mg/dL, h = 1..12):\n")
rmse_wide <- reshape(
  rmse_df[, c("model", "case_idx", "rmse_1h")],
  idvar = "model",
  timevar = "case_idx",
  direction = "wide"
)
names(rmse_wide) <- c("Model", "Stable", "Falling", "Rising", "All3_Reversal")
rmse_wide[, 2:5] <- round(rmse_wide[, 2:5], 2)
print(rmse_wide, row.names = FALSE)
