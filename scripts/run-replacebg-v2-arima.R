Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)

t0 <- proc.time()[["elapsed"]]
out_dir <- "outputs/replacebg-v2-classical"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fv2 <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
cfg <- fv2$config

settings <- list(
  ar_orders = 0:11,
  ma_orders = 0:2,
  transformations = c("identity", "log", "softplus"),
  profile_grid_size = 9L
)

workers <- 20L
res_arima <- evaluate_gaussian_arima_lfo(
  data = fv2$data,
  settings = settings,
  replication = cfg,
  workers = workers,
  block_steps = as.integer(cfg$block_steps)
)
elapsed <- proc.time()[["elapsed"]] - t0

arima_sel <- as.data.frame(res_arima$selection)
arima_sel_micro <- arima_sel[arima_sel$aggregation == "micro", , drop = FALSE]
arima_hor_micro <- as.data.frame(res_arima$horizon_scores)
arima_hor_micro <- arima_hor_micro[arima_hor_micro$aggregation == "micro", , drop = FALSE]

data.table::fwrite(arima_sel_micro, file.path(out_dir, "arima_selection_micro.csv"))
data.table::fwrite(arima_hor_micro, file.path(out_dir, "arima_horizon_scores_micro.csv"))
data.table::fwrite(res_arima$profiles, file.path(out_dir, "arima_profiles.csv"))
data.table::fwrite(res_arima$diagnostics, file.path(out_dir, "arima_diagnostics.csv"))

cat(sprintf(
  "Completed ARIMA(0..11, 1, 0..2) benchmark (%d models, %d workers) in %.2fs | invalid fits: %d / %d\n\n",
  sum(!is.na(arima_sel_micro$diff_order)),
  workers,
  elapsed,
  sum(!res_arima$diagnostics$eligible),
  nrow(res_arima$diagnostics)
))

# Compare Stage B ARMA/X (d=0) vs ARIMA/X (d=1)
arma_sel_micro <- as.data.frame(data.table::fread(file.path(out_dir, "arma_selection_micro.csv")))
arma_hor_micro <- as.data.frame(data.table::fread(file.path(out_dir, "arma_horizon_scores_micro.csv")))

get_best_by_tf <- function(df, d_val, pat_x, col_check) {
  sub <- df[df$eligible & !is.na(df[[col_check]]), , drop = FALSE]
  sub$has_insulin <- grepl(pat_x, sub$model)
  sub$d <- d_val
  grp <- split(seq_len(nrow(sub)), paste(sub$has_insulin, sub$transformation, sep = "|"))
  as.data.frame(data.table::rbindlist(lapply(grp, function(idx) {
    s <- sub[idx, , drop = FALSE]
    s[which.min(s$nlpd), c("d", "has_insulin", "transformation", "model", "nlpd", "mse", "gmse", "mae", "picp_80", "picp_95"), drop = FALSE]
  })))
}

w_arma <- get_best_by_tf(arma_sel_micro, 0L, "ARMAX\\(", "ma_order")
w_arima <- get_best_by_tf(arima_sel_micro, 1L, "ARIMAX\\(", "diff_order")

cmp <- merge(
  w_arma,
  w_arima,
  by = c("has_insulin", "transformation"),
  suffixes = c("_arma", "_arima")
)
cmp$delta_nlpd_d1_minus_d0 <- cmp$nlpd_arima - cmp$nlpd_arma
cmp <- cmp[order(cmp$has_insulin, cmp$nlpd_arima), , drop = FALSE]

cat("=== Stage B ARMA/X (d=0) vs ARIMA/X (d=1) Winners by Transformation (Micro) ===\n")
print(
  transform(
    cmp,
    nlpd_arma = round(nlpd_arma, 5),
    nlpd_arima = round(nlpd_arima, 5),
    delta_nlpd = round(delta_nlpd_d1_minus_d0, 5),
    rmse_arma = round(sqrt(mse_arma), 2),
    rmse_arima = round(sqrt(mse_arima), 2),
    gmse_arma = round(gmse_arma, 2),
    gmse_arima = round(gmse_arima, 2)
  )[, c("has_insulin", "transformation", "model_arma", "nlpd_arma", "model_arima", "nlpd_arima", "delta_nlpd", "rmse_arma", "rmse_arima", "gmse_arma", "gmse_arima")],
  row.names = FALSE
)

# Per-horizon Micro NLPD comparison for overall softplus winners
top_models <- c(
  w_arma$model[w_arma$transformation == "softplus"],
  w_arima$model[w_arima$transformation == "softplus"]
)
h_arma <- arma_hor_micro[arma_hor_micro$model %in% top_models, c("model", "horizon_steps", "nlpd", "mse")]
h_arima <- arima_hor_micro[arima_hor_micro$model %in% top_models, c("model", "horizon_steps", "nlpd", "mse")]
h_both <- rbind(h_arma, h_arima)
h_both$horizon_min <- h_both$horizon_steps * 5L
h_both$nlpd <- round(h_both$nlpd, 4)
cat("\n=== Per-Horizon Micro NLPD (Softplus Winners: ARMA d=0 vs ARIMA d=1) ===\n")
print(data.table::dcast(data.table::as.data.table(h_both), model ~ horizon_min, value.var = "nlpd"))
