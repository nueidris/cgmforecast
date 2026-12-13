Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)

t_total0 <- proc.time()[["elapsed"]]
out_dir <- "outputs/replacebg-v2-classical"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fv2 <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
cfg <- fv2$config
setar_cfg <- yaml::read_yaml("configs/replacebg-setar-v2.yml")

workers <- 20L
bs <- as.integer(cfg$block_steps)

cat(sprintf(
  "Starting Stage C (SETAR/X) on %s (P=%d, block=%d, stride=%d, thresholds=[%s], shared_tail_order=%s, workers=%d)\n",
  fv2$manifest$cohort_name,
  fv2$manifest$participants,
  bs,
  as.integer(cfg$stride_steps),
  paste(setar_cfg$thresholds, collapse = ", "),
  as.character(isTRUE(setar_cfg$shared_tail_order)),
  workers
))

# --- Stage C1: Classical Velocity-SETAR / SETARX (288 models at nsim = 512) ---
t_c0 <- proc.time()[["elapsed"]]
res_setar <- evaluate_velocity_setar_lfo(
  data = fv2$data,
  settings = setar_cfg,
  replication = cfg,
  workers = workers,
  keep_pit = FALSE,
  block_steps = bs
)
t_c1 <- proc.time()[["elapsed"]] - t_c0

setar_sel <- as.data.frame(res_setar$selection)
setar_sel_micro <- setar_sel[setar_sel$aggregation == "micro", , drop = FALSE]
setar_hor_micro <- as.data.frame(res_setar$horizon_scores)
setar_hor_micro <- setar_hor_micro[setar_hor_micro$aggregation == "micro", , drop = FALSE]

data.table::fwrite(setar_sel_micro, file.path(out_dir, "setar_selection_micro.csv"))
data.table::fwrite(setar_hor_micro, file.path(out_dir, "setar_horizon_scores_micro.csv"))
data.table::fwrite(res_setar$profiles, file.path(out_dir, "setar_profiles.csv"))
data.table::fwrite(res_setar$diagnostics, file.path(out_dir, "setar_diagnostics.csv"))

setar_cand <- setar_sel_micro[
  setar_sel_micro$eligible & !is.na(setar_sel_micro$p1),
  ,
  drop = FALSE
]
cat(sprintf(
  "Stage C1 (SETAR/X nsim=%d): %.2fs | models=%d (eligible=%d) | stage fits invalid: %d / %d\n",
  as.integer(setar_cfg$draws),
  t_c1,
  nrow(setar_sel_micro[!is.na(setar_sel_micro$p1), ]),
  nrow(setar_cand),
  sum(!res_setar$diagnostics$eligible),
  nrow(res_setar$diagnostics)
))

# --- Stage C2: Draw sensitivity on the 6 (transformation, family) Micro-NLPD winners ---
setar_cand$family <- ifelse(grepl("SETARX", setar_cand$model), "SETARX", "SETAR")
grp_tf <- split(
  seq_len(nrow(setar_cand)),
  paste(setar_cand$transformation, setar_cand$family, sep = "|")
)
setar_winners_tf <- as.data.frame(data.table::rbindlist(lapply(grp_tf, function(idx) {
  sub <- setar_cand[idx, , drop = FALSE]
  sub[which.min(sub$nlpd), , drop = FALSE]
})))
win_models <- unique(as.character(setar_winners_tf$model))

t_cs0 <- proc.time()[["elapsed"]]
sens_rows <- list(
  transform(
    setar_sel_micro[
      setar_sel_micro$model %in% win_models,
      c("model", "transformation", "nlpd", "mse", "gmse", "mae", "picp_80", "picp_95")
    ],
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
  s_d <- s_d[
    s_d$aggregation == "micro" & s_d$model %in% win_models,
    c("model", "transformation", "nlpd", "mse", "gmse", "mae", "picp_80", "picp_95"),
    drop = FALSE
  ]
  s_d$draws <- d_val
  sens_rows[[length(sens_rows) + 1L]] <- s_d
}
t_c2 <- proc.time()[["elapsed"]] - t_cs0

sens_df <- as.data.frame(data.table::rbindlist(sens_rows))
base_nlpd <- sens_df$nlpd[sens_df$draws == as.integer(setar_cfg$draws)][
  match(sens_df$model, sens_df$model[sens_df$draws == as.integer(setar_cfg$draws)])
]
sens_df$delta_vs_512_nlpd <- sens_df$nlpd - base_nlpd
sens_df <- sens_df[order(sens_df$model, sens_df$draws), , drop = FALSE]
data.table::fwrite(sens_df, file.path(out_dir, "setar_sensitivity.csv"))
cat(sprintf(
  "Stage C2 (SETAR/X 2048/4096 draw sensitivity on %d winners): %.2fs | max |delta_nlpd|=%.6f\n",
  length(win_models),
  t_c2,
  max(abs(sens_df$delta_vs_512_nlpd))
))

cat("\n=== Stage C Micro-NLPD Winners by (Transformation, Family) ===\n")
win_tab <- setar_winners_tf[
  order(setar_winners_tf$family, match(setar_winners_tf$transformation, c("identity", "log", "softplus"))),
  c("family", "transformation", "model", "nlpd", "mse", "gmse", "mae", "picp_80", "picp_95", "mpiw_80", "mpiw_95", "brier_low", "brier_high")
]
win_tab$rmse <- sqrt(win_tab$mse)
print(
  transform(
    win_tab,
    nlpd = round(nlpd, 5),
    mse = round(mse, 2),
    rmse = round(rmse, 2),
    gmse = round(gmse, 2),
    mae = round(mae, 2),
    picp_80 = round(picp_80, 4),
    picp_95 = round(picp_95, 4),
    mpiw_80 = round(mpiw_80, 2),
    mpiw_95 = round(mpiw_95, 2),
    brier_low = round(brier_low, 5),
    brier_high = round(brier_high, 5)
  ),
  row.names = FALSE
)

cat("\n=== Draw Sensitivity (2048 & 4096 vs 512 draws) ===\n")
print(
  transform(
    sens_df,
    nlpd = round(nlpd, 5),
    mse = round(mse, 2),
    gmse = round(gmse, 2),
    delta_vs_512_nlpd = round(delta_vs_512_nlpd, 6)
  )[, c("model", "draws", "nlpd", "delta_vs_512_nlpd", "mse", "gmse")],
  row.names = FALSE
)

cat("\n=== Cross-Family Comparison (v2 Classical Micro Winners + Persistence) ===\n")
pick_best <- function(df, fam_name, is_x, order_col) {
  sub <- df[df$eligible & !is.na(df[[order_col]]), , drop = FALSE]
  sub_fam <- sub[grepl("X\\(", sub$model) == is_x, , drop = FALSE]
  best <- sub_fam[which.min(sub_fam$nlpd), , drop = FALSE]
  data.frame(
    family = fam_name,
    model = best$model[1L],
    nlpd = best$nlpd[1L],
    mse = best$mse[1L],
    rmse = sqrt(best$mse[1L]),
    gmse = best$gmse[1L],
    mae = best$mae[1L],
    picp_80 = best$picp_80[1L],
    picp_95 = best$picp_95[1L],
    brier_low = best$brier_low[1L],
    brier_high = best$brier_high[1L],
    stringsAsFactors = FALSE
  )
}

ar_sel <- as.data.frame(data.table::fread(file.path(out_dir, "ar_selection_micro.csv")))
arma_sel <- as.data.frame(data.table::fread(file.path(out_dir, "arma_selection_micro.csv")))
arima_sel <- as.data.frame(data.table::fread(file.path(out_dir, "arima_selection_micro.csv")))
pers <- ar_sel[ar_sel$model == "persistence", , drop = FALSE]

cmp <- rbind(
  data.frame(
    family = "Baseline",
    model = "persistence",
    nlpd = pers$nlpd[1L],
    mse = pers$mse[1L],
    rmse = sqrt(pers$mse[1L]),
    gmse = pers$gmse[1L],
    mae = pers$mae[1L],
    picp_80 = pers$picp_80[1L],
    picp_95 = pers$picp_95[1L],
    brier_low = pers$brier_low[1L],
    brier_high = pers$brier_high[1L],
    stringsAsFactors = FALSE
  ),
  pick_best(ar_sel, "AR", FALSE, "order"),
  pick_best(ar_sel, "ARX", TRUE, "order"),
  pick_best(arma_sel, "ARMA", FALSE, "ma_order"),
  pick_best(arma_sel, "ARMAX", TRUE, "ma_order"),
  pick_best(arima_sel, "ARIMA(d=1)", FALSE, "ma_order"),
  pick_best(arima_sel, "ARIMAX(d=1)", TRUE, "ma_order"),
  pick_best(setar_sel_micro, "SETAR(p1,p2)", FALSE, "p1"),
  pick_best(setar_sel_micro, "SETARX(p1,p2)", TRUE, "p1")
)
print(
  transform(
    cmp,
    nlpd = round(nlpd, 5),
    mse = round(mse, 2),
    rmse = round(rmse, 2),
    gmse = round(gmse, 2),
    mae = round(mae, 2),
    picp_80 = round(picp_80, 4),
    picp_95 = round(picp_95, 4),
    brier_low = round(brier_low, 5),
    brier_high = round(brier_high, 5)
  ),
  row.names = FALSE
)
cat(sprintf("\nTotal elapsed: %.2fs\n", proc.time()[["elapsed"]] - t_total0))
