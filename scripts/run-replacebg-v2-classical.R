Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)

t_total0 <- proc.time()[["elapsed"]]
out_dir <- "outputs/replacebg-v2-classical"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fv2 <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
cfg <- fv2$config
arma_cfg <- yaml::read_yaml("configs/replacebg-arma.yml")
setar_cfg <- yaml::read_yaml("configs/replacebg-setar-v2.yml")

workers <- 20L
bs <- as.integer(cfg$block_steps)
stride <- as.integer(cfg$stride_steps)
hist_steps <- as.integer(cfg$insulin_history_steps)
orders <- as.integer(cfg$orders)

cat(sprintf(
  "Starting v2 Classical suite on %s (P=%d, obs=%d, block=%d, stride=%d, workers=%d)\n",
  fv2$manifest$cohort_name, fv2$manifest$participants, fv2$manifest$observations,
  bs, stride, workers
))

# --- Stage A: Classical AR / ARX (72 models) ---
t_a0 <- proc.time()[["elapsed"]]
res_ar <- evaluate_gaussian_lfo(
  data = fv2$data,
  orders = orders,
  block_steps = bs,
  insulin_history_steps = hist_steps,
  stride_steps = stride,
  transformations = c("identity", "log", "softplus"),
  bolus_spline = TRUE,
  workers = workers
)
t_a <- proc.time()[["elapsed"]] - t_a0

ar_sel <- as.data.frame(res_ar$selection)
ar_sel_micro <- ar_sel[ar_sel$aggregation == "micro", , drop = FALSE]
ar_hor_micro <- as.data.frame(res_ar$horizon_scores)
ar_hor_micro <- ar_hor_micro[ar_hor_micro$aggregation == "micro", , drop = FALSE]

data.table::fwrite(ar_sel_micro, file.path(out_dir, "ar_selection_micro.csv"))
data.table::fwrite(ar_hor_micro, file.path(out_dir, "ar_horizon_scores_micro.csv"))
data.table::fwrite(res_ar$profiles, file.path(out_dir, "ar_profiles.csv"))
data.table::fwrite(res_ar$diagnostics, file.path(out_dir, "ar_diagnostics.csv"))
cat(sprintf("Stage A (AR/X): %.2fs | invalid fits: %d / %d\n",
            t_a, sum(!res_ar$diagnostics$eligible), nrow(res_ar$diagnostics)))

# --- Stage B: Classical ARMA / ARMAX (156 models) ---
t_b0 <- proc.time()[["elapsed"]]
res_arma <- evaluate_gaussian_arma_lfo(
  data = fv2$data,
  settings = arma_cfg,
  replication = cfg,
  workers = workers,
  block_steps = bs
)
t_b <- proc.time()[["elapsed"]] - t_b0

arma_sel <- as.data.frame(res_arma$selection)
arma_sel_micro <- arma_sel[arma_sel$aggregation == "micro", , drop = FALSE]
arma_hor_micro <- as.data.frame(res_arma$horizon_scores)
arma_hor_micro <- arma_hor_micro[arma_hor_micro$aggregation == "micro", , drop = FALSE]

data.table::fwrite(arma_sel_micro, file.path(out_dir, "arma_selection_micro.csv"))
data.table::fwrite(arma_hor_micro, file.path(out_dir, "arma_horizon_scores_micro.csv"))
data.table::fwrite(res_arma$profiles, file.path(out_dir, "arma_profiles.csv"))
data.table::fwrite(res_arma$diagnostics, file.path(out_dir, "arma_diagnostics.csv"))
cat(sprintf("Stage B (ARMA/X): %.2fs | invalid fits: %d / %d\n",
            t_b, sum(!res_arma$diagnostics$eligible), nrow(res_arma$diagnostics)))

# --- Stage C: Classical Velocity-SETAR / SETARX (288 models + draw sensitivity) ---
t_c0 <- proc.time()[["elapsed"]]
res_setar <- evaluate_velocity_setar_lfo(
  data = fv2$data,
  settings = setar_cfg,
  replication = cfg,
  workers = workers,
  keep_pit = FALSE,
  block_steps = bs
)
t_c <- proc.time()[["elapsed"]] - t_c0

setar_sel <- as.data.frame(res_setar$selection)
setar_sel_micro <- setar_sel[setar_sel$aggregation == "micro", , drop = FALSE]
setar_hor_micro <- as.data.frame(res_setar$horizon_scores)
setar_hor_micro <- setar_hor_micro[setar_hor_micro$aggregation == "micro", , drop = FALSE]

data.table::fwrite(setar_sel_micro, file.path(out_dir, "setar_selection_micro.csv"))
data.table::fwrite(setar_hor_micro, file.path(out_dir, "setar_horizon_scores_micro.csv"))
data.table::fwrite(res_setar$profiles, file.path(out_dir, "setar_profiles.csv"))
data.table::fwrite(res_setar$diagnostics, file.path(out_dir, "setar_diagnostics.csv"))
cat(sprintf("Stage C1 (SETAR/X nsim=%d): %.2fs | invalid fits: %d / %d\n",
            setar_cfg$draws, t_c, sum(!res_setar$diagnostics$eligible), nrow(res_setar$diagnostics)))

# Select Micro winners per (transformation, family) for sensitivity check
setar_cand <- setar_sel_micro[setar_sel_micro$eligible & !is.na(setar_sel_micro$p1), , drop = FALSE]
setar_cand$family <- ifelse(grepl("SETARX", setar_cand$model), "SETARX", "SETAR")
grp_tf <- split(seq_len(nrow(setar_cand)), paste(setar_cand$transformation, setar_cand$family, sep = "|"))
setar_winners_tf <- as.data.frame(data.table::rbindlist(lapply(grp_tf, function(idx) {
  sub <- setar_cand[idx, , drop = FALSE]
  sub[which.min(sub$nlpd), , drop = FALSE]
})))
win_models <- unique(as.character(setar_winners_tf$model))

t_cs0 <- proc.time()[["elapsed"]]
sens_rows <- list(
  transform(
    setar_sel_micro[setar_sel_micro$model %in% win_models,
                    c("model", "transformation", "nlpd", "mse", "gmse", "mae", "picp_80", "picp_95")],
    draws = as.integer(setar_cfg$draws)
  )
)
for (d_val in as.integer(setar_cfg$reference_draws)) {
  opts <- setar_cfg
  opts$draws <- d_val
  r_d <- evaluate_velocity_setar_lfo(
    data = fv2$data,
    settings = opts,
    replication = cfg,
    workers = min(workers, length(win_models)),
    models = win_models,
    keep_pit = FALSE,
    block_steps = bs
  )
  s_d <- as.data.frame(r_d$selection)
  s_d <- s_d[s_d$aggregation == "micro" & s_d$model %in% win_models,
             c("model", "transformation", "nlpd", "mse", "gmse", "mae", "picp_80", "picp_95"),
             drop = FALSE]
  s_d$draws <- d_val
  sens_rows[[length(sens_rows) + 1L]] <- s_d
}
t_cs <- proc.time()[["elapsed"]] - t_cs0

sens_df <- as.data.frame(data.table::rbindlist(sens_rows))
base_nlpd <- sens_df$nlpd[sens_df$draws == as.integer(setar_cfg$draws)][
  match(sens_df$model, sens_df$model[sens_df$draws == as.integer(setar_cfg$draws)])
]
sens_df$delta_vs_512_nlpd <- sens_df$nlpd - base_nlpd
sens_df <- sens_df[order(sens_df$model, sens_df$draws), , drop = FALSE]
data.table::fwrite(sens_df, file.path(out_dir, "setar_sensitivity.csv"))
cat(sprintf("Stage C2 (SETAR/X 2048/4096 draw sensitivity on %d winners): %.2fs\n",
            length(win_models), t_cs))

# --- Stage D: Classical Exact M = 12-SAP (516 models) ---
res_msap <- evaluate_replacebg_msap_1h(
  frozen_data = fv2$data,
  repl_cfg = cfg,
  workers = workers,
  block_steps = bs,
  include_bayesian = FALSE,
  profile_files = list(
    ar = file.path(out_dir, "ar_profiles.csv"),
    arma = file.path(out_dir, "arma_profiles.csv"),
    csetar = file.path(out_dir, "setar_profiles.csv")
  ),
  M = 12L,
  setar_thresholds = setar_cfg$thresholds,
  setar_shared_tail_order = isTRUE(setar_cfg$shared_tail_order)
)
t_d <- res_msap$elapsed_seconds

# Strip macro columns for Micro-only reporting
drop_macro_cols <- function(df) {
  df[, !grepl("macro", names(df), fixed = TRUE), drop = FALSE]
}
msap_sel_micro <- drop_macro_cols(res_msap$selection)
msap_selected_micro <- drop_macro_cols(res_msap$selected)

data.table::fwrite(msap_sel_micro, file.path(out_dir, "msap_selection_micro.csv"))
data.table::fwrite(msap_selected_micro, file.path(out_dir, "msap_selected_micro.csv"))
cat(sprintf("Stage D (M=12-SAP across %d classical models): %.2fs | invalid: %d / %d\n",
            nrow(msap_sel_micro), t_d, sum(!msap_sel_micro$eligible), nrow(msap_sel_micro)))

# --- Combined Micro Summary across all 6 Classical families + Persistence baseline ---
pick_best <- function(df, fam_name, is_x, order_col) {
  sub <- df[df$eligible & !is.na(df[[order_col]]), , drop = FALSE]
  sub_fam <- sub[grepl("X\\(", sub$model) == is_x, , drop = FALSE]
  best <- sub_fam[which.min(sub_fam$nlpd), , drop = FALSE]
  data.frame(
    family = fam_name,
    has_insulin = is_x,
    mh_winner = best$model[1L],
    mh_trans = best$transformation[1L],
    mh_nlpd = best$nlpd[1L],
    mh_mse = best$mse[1L],
    mh_gmse = best$gmse[1L],
    mh_mae = best$mae[1L],
    mh_brier_low = best$brier_low[1L],
    mh_brier_high = best$brier_high[1L],
    mh_picp_80 = best$picp_80[1L],
    mh_picp_95 = best$picp_95[1L],
    mh_mpiw_80 = best$mpiw_80[1L],
    mh_mpiw_95 = best$mpiw_95[1L],
    stringsAsFactors = FALSE
  )
}

mh_winners <- rbind(
  pick_best(ar_sel_micro, "AR", FALSE, "order"),
  pick_best(arma_sel_micro, "ARMA", FALSE, "ma_order"),
  pick_best(setar_sel_micro, "SETAR", FALSE, "p1"),
  pick_best(ar_sel_micro, "ARX", TRUE, "order"),
  pick_best(arma_sel_micro, "ARMAX", TRUE, "ma_order"),
  pick_best(setar_sel_micro, "SETARX", TRUE, "p1")
)

msap_small <- msap_selected_micro[, c(
  "family", "has_insulin", "model", "transformation",
  "micro_elpd_msap", "micro_nlpd_msap", "micro_nlpd_per_step"
)]
names(msap_small)[3:4] <- c("msap_winner", "msap_trans")

combined <- merge(mh_winners, msap_small, by = c("family", "has_insulin"), sort = FALSE)
combined <- combined[order(combined$has_insulin, match(combined$family, c("AR", "ARMA", "SETAR", "ARX", "ARMAX", "SETARX"))), , drop = FALSE]
data.table::fwrite(combined, file.path(out_dir, "classical_v2_summary_micro.csv"))

pers_row <- ar_sel_micro[ar_sel_micro$model == "persistence", , drop = FALSE]
timing_df <- data.frame(
  stage = c("AR/X (72)", "ARMA/X (156)", "SETAR/X (288, nsim=512)", "SETAR/X sensitivity (2048/4096)", "M=12-SAP (516)", "Total"),
  elapsed_seconds = round(c(t_a, t_b, t_c, t_cs, t_d, proc.time()[["elapsed"]] - t_total0), 2),
  stringsAsFactors = FALSE
)
data.table::fwrite(timing_df, file.path(out_dir, "timing.csv"))

cat("\n=== Timing Summary ===\n")
print(timing_df, row.names = FALSE)

cat("\n=== Persistence Baseline (Micro) ===\n")
print(pers_row[, c("model", "nlpd", "mse", "gmse", "mae", "picp_80", "picp_95")], row.names = FALSE)

cat("\n=== Classical v2 Micro-NLPD Winners: Multi-Horizon {15,30,45,60}m & M=12-SAP ===\n")
print(
  transform(
    combined,
    mh_nlpd = round(mh_nlpd, 4),
    mh_rmse = round(sqrt(mh_mse), 2),
    mh_gmse = round(mh_gmse, 2),
    mh_picp_80 = round(mh_picp_80, 3),
    mh_picp_95 = round(mh_picp_95, 3),
    micro_elpd_msap = round(micro_elpd_msap, 1),
    micro_nlpd_msap = round(micro_nlpd_msap, 4)
  )[, c("family", "mh_winner", "mh_nlpd", "mh_rmse", "mh_gmse", "mh_picp_80", "mh_picp_95",
        "msap_winner", "micro_elpd_msap", "micro_nlpd_msap")],
  row.names = FALSE
)
