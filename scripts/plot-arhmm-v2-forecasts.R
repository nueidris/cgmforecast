sys_libs <- Sys.getenv("SYS_LIBS")
if (nzchar(sys_libs)) {
  .libPaths(unique(c(.libPaths(), strsplit(sys_libs, ":", fixed = TRUE)[[1L]])))
}
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)
suppressPackageStartupMessages(library(ggplot2))

out_dir <- "outputs/plots"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- yaml::read_yaml("configs/replacebg-arhmm-v2.yml")
sel_all <- data.table::fread("outputs/replacebg-v2-arhmm/arhmm_selection_micro.csv")
prep_rds <- "outputs/replacebg-v2-arhmm/cache/arhmm_lfo_prep.rds"

if (file.exists(prep_rds)) {
  prep <- readRDS(prep_rds)
} else {
  fv2 <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
  rcfg <- fv2$config
  frozen_scales <- data.table::fread("outputs/replacebg-v2-classical/ar_profiles.csv")
  prep <- prepare_lfo_arhmm_context(
    data = fv2$data,
    max_order = max(as.integer(rcfg$orders)),
    block_steps = as.integer(rcfg$block_steps),
    insulin_history_steps = as.integer(rcfg$insulin_history_steps),
    stride_steps = as.integer(rcfg$stride_steps),
    settings = cfg,
    softplus_bounds = NULL
  )
  prep$specifications <- build_bayesian_arhmm_specifications(
    orders = as.integer(cfg$orders),
    regimes = as.integer(cfg$regimes),
    transformations = as.character(cfg$transformations),
    frozen_scales = frozen_scales
  )
}

ctx <- prep$context
design <- ctx$design
specs <- prep$specifications
st1 <- ctx$stages[[1L]]
index_dt <- prep$prepared$index
origins_dt <- prep$prepared$origins

# 1) Plot Stage D Micro NLPD overview across (K, scale, order)
cands <- as.data.frame(sel_all[sel_all$eligible & !is.na(sel_all$order), ])
cands$scale_label <- ifelse(cands$transformation == "softplus", "Softplus", "Identity")
cands$regimes_label <- paste0("K = ", cands$regimes)

ar_sel <- data.table::fread("outputs/replacebg-v2-classical/arma_selection_micro.csv")
setar_sel <- data.table::fread("outputs/replacebg-v2-classical/setar_selection_micro.csv")
best_arma_nlpd <- min(ar_sel$nlpd[ar_sel$eligible & !is.na(ar_sel$order)])
best_setar_nlpd <- min(setar_sel$nlpd[setar_sel$eligible & !is.na(setar_sel$p1)])

p_sel <- ggplot(
  cands,
  aes(x = order, y = nlpd, color = regimes_label, group = regimes_label)
) +
  geom_hline(yintercept = best_arma_nlpd, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_hline(yintercept = best_setar_nlpd, linetype = "dotted", color = "grey50", linewidth = 0.6) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.2) +
  facet_wrap(~scale_label, nrow = 1L) +
  scale_x_continuous(breaks = 1:12) +
  scale_color_manual(
    values = c("K = 2" = "#1b9e77", "K = 3" = "#d95f02", "K = 4" = "#7570b3"),
    name = "Regimes"
  ) +
  labs(
    title = "Stage D Bayesian AR-HMM Selection on ReplaceBG Cohort v2 (Micro NLPD)",
    subtitle = sprintf(
      "Best overall: Softplus-AR-HMM(9,4) NLPD = %.4f | Dashed = Softplus-ARMA(2,2) (%.4f) | Dotted = SETAR(3,4) (%.4f)",
      min(cands$nlpd), best_arma_nlpd, best_setar_nlpd
    ),
    x = "Autoregressive order (p)",
    y = "Micro NLPD (lower is better)"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(
  filename = file.path(out_dir, "arhmm_v2_selection_nlpd.png"),
  plot = p_sel,
  width = 10.5,
  height = 4.8,
  dpi = 180
)

# 2) Extract 6 winning AR-HMM models (K in {2,3,4} x {identity, softplus})
cands_dt <- data.table::as.data.table(cands)
win_models_dt <- cands_dt[, .SD[which.min(nlpd)], by = .(regimes, transformation)][order(regimes, transformation)]
win_specs <- specs[match(win_models_dt$model, specs$model), , drop = FALSE]
cat("Selected 6 Stage D winners:\n")
print(win_models_dt[, .(model, regimes, transformation, order, nlpd, delta_nlpd)])

# 3) Select 4 Stage-1 validation moments: Stable, Rising, Declining, Reversal
rows1 <- st1$rows
orig1 <- origins_dt[rows1, ]
orig_data_idx <- index_dt[orig1, on = c("dataset", "participant_id", "timestamp"), which = TRUE]
stopifnot(length(orig_data_idx) == length(rows1), all(!is.na(orig_data_idx)))

metrics_1h <- lapply(seq_along(rows1), function(i) {
  d_i <- orig_data_idx[i]
  y0 <- index_dt$glucose_mg_dl[d_i]
  y_fut <- index_dt$glucose_mg_dl[d_i + 1:12]
  v0 <- (y0 - index_dt$glucose_mg_dl[d_i - 3L]) / 15
  v_fut <- (index_dt$glucose_mg_dl[d_i + 1:12] - index_dt$glucose_mg_dl[d_i + (1:12) - 3L]) / 15
  trough <- min(y_fut)
  peak <- max(y_fut)
  trough_pos <- which.min(y_fut)
  peak_pos <- which.max(y_fut)
  data.table::data.table(
    local_idx = i,
    origin_pos = rows1[i],
    data_idx = d_i,
    participant_id = orig1$participant_id[i],
    timestamp = orig1$timestamp[i],
    y0 = y0,
    y12 = y_fut[12L],
    v0 = v0,
    v_min = min(v_fut),
    v_max = max(v_fut),
    range_1h = peak - trough,
    net_1h = y_fut[12L] - y0,
    trough = trough,
    trough_pos = trough_pos,
    rebound_after_trough = max(y_fut[trough_pos:12L]) - trough,
    drop_after_peak = peak - min(y_fut[peak_pos:12L])
  )
})
m1 <- data.table::rbindlist(metrics_1h)

pick_best <- function(dt, score_expr, asc = TRUE) {
  if (!nrow(dt)) return(NULL)
  sc <- eval(substitute(score_expr), envir = dt)
  dt[if (asc) which.min(sc) else which.max(sc)]
}

# Candidate pools per situation
cand_stable <- m1[abs(v0) <= 0.6 & v_max <= 0.8 & v_min >= -0.8 & range_1h <= 20 & y0 >= 95 & y0 <= 165]
cand_rising <- m1[v0 >= 1.5 & net_1h >= 45 & v_min >= -0.2]
cand_declin <- m1[v0 <= -1.5 & net_1h <= -45 & v_max <= 0.2]
cand_revers <- m1[v0 <= -1.5 & trough_pos >= 3L & trough_pos <= 9L & rebound_after_trough >= 20 & v_max >= 0.8]

# Try to choose a participant present in as many situations as possible
common_pids <- Reduce(intersect, list(
  cand_stable$participant_id,
  cand_rising$participant_id,
  cand_declin$participant_id,
  cand_revers$participant_id
))

if (length(common_pids)) {
  pid_choice <- common_pids[1L]
  case_stable <- pick_best(cand_stable[participant_id == pid_choice], range_1h + abs(y0 - 125) * 0.2, asc = TRUE)
  case_rising <- pick_best(cand_rising[participant_id == pid_choice], net_1h, asc = FALSE)
  case_declin <- pick_best(cand_declin[participant_id == pid_choice], net_1h, asc = TRUE)
  case_revers <- pick_best(cand_revers[participant_id == pid_choice], rebound_after_trough + abs(v0) * 10, asc = FALSE)
} else {
  case_stable <- pick_best(cand_stable, range_1h + abs(y0 - 125) * 0.2, asc = TRUE)
  case_rising <- pick_best(cand_rising, net_1h, asc = FALSE)
  case_declin <- pick_best(cand_declin, net_1h, asc = TRUE)
  case_revers <- pick_best(cand_revers, rebound_after_trough + abs(v0) * 10, asc = FALSE)
}

selected_cases <- data.table::rbindlist(list(
  cbind(situation = "Stable", case_stable),
  cbind(situation = "Rising", case_rising),
  cbind(situation = "Declining", case_declin),
  cbind(situation = "Reversal", case_revers)
))
stopifnot(nrow(selected_cases) == 4L)
cat("Selected Stage-1 validation moments:\n")
print(selected_cases[, .(situation, participant_id, timestamp, y0, y12, v0, net_1h, range_1h, rebound_after_trough)])

sel_rows <- selected_cases$origin_pos
train_rows1 <- which(st1$train)
fit_cfg <- cfg
fit_cfg$map_restarts <- as.integer(cfg$map_restarts_stage1)
fit_cfg$isolate_gpu_fit <- TRUE
fit_cfg$verbose <- FALSE

# 4) Fit Stage-1 GPU models for the 6 winners and forecast h = 1..12 (5..60 min)
fc_rows <- list()
for (i in seq_len(nrow(win_specs))) {
  sp <- win_specs[i, , drop = FALSE]
  p_ord <- as.integer(sp$order)
  k_reg <- as.integer(sp$regimes)
  trans <- as.character(sp$transformation)
  sc <- lfo_scale(trans, sp$scale)

  cat(sprintf("[%d/%d] Fitting Stage 1 for %s...\n", i, nrow(win_specs), sp$model))
  flush.console()

  lags_all <- design$lags[, seq_len(p_ord), drop = FALSE]
  lat_resp <- transform_glucose(design$response, trans, sc)
  lat_lags <- transform_glucose(lags_all, trans, sc)
  log_jac <- glucose_log_jacobian(design$response, trans, sc)
  stage_seed <- bayesian_arhmm_stage_seed(cfg$seed, p_ord, k_reg, trans, 1L)

  fit <- fit_bayesian_arhmm_dispatch(
    response = lat_resp[train_rows1],
    lags = lat_lags[train_rows1, , drop = FALSE],
    segment = ctx$segment[train_rows1],
    regimes = k_reg,
    log_jacobian = sum(log_jac[train_rows1]),
    settings = fit_cfg,
    init_free = NULL,
    seed = stage_seed
  )
  tail_fit <- filter_arhmm_draws_fp64(
    response = lat_resp,
    lags = lat_lags,
    segment = ctx$segment,
    rows = train_rows1,
    draws = fit$draws,
    log_jac = log_jac,
    eval_rows = NULL,
    init_tail = NULL
  )
  origin_fp <- extract_arhmm_origin_filt_probs(
    response = lat_resp,
    lags = lat_lags,
    segment = ctx$segment,
    origin_design_rows = ctx$origin_design_row[sel_rows],
    draws = fit$draws,
    train_tail = tail_fit$tail,
    log_jac = log_jac
  )
  fc <- forecast_weighted_bayesian_arhmm(
    draws = fit$draws,
    weights = NULL,
    history = ctx$history[sel_rows, , drop = FALSE],
    filt_probs = origin_fp,
    horizons = 1:12,
    observed = NULL,
    transformation = trans,
    scale = sc
  )

  for (c_idx in seq_len(nrow(selected_cases))) {
    fc_rows[[length(fc_rows) + 1L]] <- data.frame(
      situation = selected_cases$situation[c_idx],
      model = sp$model,
      regimes = paste0("K = ", k_reg),
      scale_label = ifelse(trans == "softplus", "Softplus", "Identity"),
      minutes = c(0, (1:12) * 5),
      glucose = c(selected_cases$y0[c_idx], as.numeric(fc$mean[c_idx, ])),
      stringsAsFactors = FALSE
    )
  }
}

fc_df <- as.data.frame(data.table::rbindlist(fc_rows))

obs_rows <- lapply(seq_len(nrow(selected_cases)), function(c_idx) {
  d_i <- selected_cases$data_idx[c_idx]
  offs <- -6:12
  data.frame(
    situation = selected_cases$situation[c_idx],
    minutes = offs * 5,
    glucose = index_dt$glucose_mg_dl[d_i + offs],
    window = ifelse(offs <= 0L, "History", "Realized"),
    stringsAsFactors = FALSE
  )
})
obs_df <- as.data.frame(data.table::rbindlist(obs_rows))

sit_labels <- setNames(
  sprintf(
    "%s — Subject %s (%s UTC | V0 = %+.2f mg/dL/min)",
    selected_cases$situation,
    selected_cases$participant_id,
    format(selected_cases$timestamp, "%m-%d %H:%M", tz = "UTC"),
    selected_cases$v0
  ),
  selected_cases$situation
)
fc_df$situation_label <- factor(sit_labels[fc_df$situation], levels = unname(sit_labels))
obs_df$situation_label <- factor(sit_labels[obs_df$situation], levels = unname(sit_labels))

p_fc <- ggplot() +
  geom_hline(yintercept = c(70, 180), linetype = "dotted", color = "grey65", linewidth = 0.5) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_line(
    data = obs_df,
    aes(x = minutes, y = glucose),
    color = "black",
    linewidth = 1.0
  ) +
  geom_point(
    data = obs_df[obs_df$minutes >= 0, ],
    aes(x = minutes, y = glucose),
    color = "black",
    size = 1.6
  ) +
  geom_line(
    data = fc_df,
    aes(x = minutes, y = glucose, color = regimes, linetype = scale_label, group = model),
    linewidth = 0.85,
    alpha = 0.92
  ) +
  facet_wrap(~situation_label, scales = "free_y", ncol = 2L) +
  scale_x_continuous(breaks = seq(-30, 60, by = 15)) +
  scale_color_manual(
    values = c("K = 2" = "#1b9e77", "K = 3" = "#d95f02", "K = 4" = "#7570b3"),
    name = "Regimes"
  ) +
  scale_linetype_manual(
    values = c("Softplus" = "solid", "Identity" = "22"),
    name = "Scale"
  ) +
  labs(
    title = "Stage D Bayesian AR-HMM 1-Hour Forecasts Across Clinical Dynamics",
    subtitle = paste(
      "Black = observed CGM (-30 to +60 min); colors = best Micro NLPD model per K in {2,3,4} & scale",
      paste(win_models_dt$model, collapse = " | "),
      sep = "\n"
    ),
    x = "Minutes relative to forecast origin",
    y = "Glucose (mg/dL)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    strip.text = element_text(size = 9.5, face = "bold"),
    plot.subtitle = element_text(size = 8.5)
  )

out_fc_png <- file.path(out_dir, "arhmm_v2_1h_regime_forecasts.png")
ggsave(
  filename = out_fc_png,
  plot = p_fc,
  width = 11.5,
  height = 8.0,
  dpi = 180
)
cat("Saved plots:", file.path(out_dir, "arhmm_v2_selection_nlpd.png"), "and", out_fc_png, "\n")
