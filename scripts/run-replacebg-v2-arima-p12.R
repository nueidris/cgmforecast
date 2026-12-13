Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)

t0 <- proc.time()[["elapsed"]]
out_dir <- "outputs/replacebg-v2-classical"
fv2 <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
cfg <- fv2$config

settings <- list(
  ar_orders = 12L,
  ma_orders = 0:2,
  transformations = c("identity", "log", "softplus"),
  profile_grid_size = 9L
)

workers <- 18L
res_p12 <- evaluate_gaussian_arima_lfo(
  data = fv2$data,
  settings = settings,
  replication = cfg,
  workers = workers,
  block_steps = as.integer(cfg$block_steps)
)
elapsed <- proc.time()[["elapsed"]] - t0

# Merge with existing arima_*.csv cleanly (removing any prior order == 12 rows first)
sel_old <- as.data.frame(data.table::fread(file.path(out_dir, "arima_selection_micro.csv")))
sel_old <- sel_old[is.na(sel_old$order) | sel_old$order != 12L, , drop = FALSE]
sel_new <- as.data.frame(res_p12$selection)
sel_new <- sel_new[sel_new$aggregation == "micro" & !is.na(sel_new$order), , drop = FALSE]
sel_all <- as.data.frame(data.table::rbindlist(list(sel_old, sel_new), fill = TRUE))

hor_old <- as.data.frame(data.table::fread(file.path(out_dir, "arima_horizon_scores_micro.csv")))
hor_old <- hor_old[!hor_old$model %in% unique(sel_new$model), , drop = FALSE]
hor_new <- as.data.frame(res_p12$horizon_scores)
hor_new <- hor_new[hor_new$aggregation == "micro" & !hor_new$model %in% c("persistence", "extrapolation"), , drop = FALSE]
hor_all <- as.data.frame(data.table::rbindlist(list(hor_old, hor_new), fill = TRUE))

prof_old <- as.data.frame(data.table::fread(file.path(out_dir, "arima_profiles.csv")))
prof_old <- prof_old[prof_old$order != 12L, , drop = FALSE]
prof_all <- as.data.frame(data.table::rbindlist(list(prof_old, as.data.frame(res_p12$profiles)), fill = TRUE))

diag_old <- as.data.frame(data.table::fread(file.path(out_dir, "arima_diagnostics.csv")))
diag_old <- diag_old[diag_old$order != 12L, , drop = FALSE]
diag_all <- as.data.frame(data.table::rbindlist(list(diag_old, as.data.frame(res_p12$diagnostics)), fill = TRUE))

data.table::fwrite(sel_all, file.path(out_dir, "arima_selection_micro.csv"))
data.table::fwrite(hor_all, file.path(out_dir, "arima_horizon_scores_micro.csv"))
data.table::fwrite(prof_all, file.path(out_dir, "arima_profiles.csv"))
data.table::fwrite(diag_all, file.path(out_dir, "arima_diagnostics.csv"))

n_cand <- sum(!is.na(sel_all$diff_order))
stopifnot(n_cand == 228L)

cat(sprintf(
  "Completed 18 remaining p=12 ARIMA/X models on %d workers in %.2fs | p=12 invalid fits: %d / %d\n",
  workers, elapsed, sum(!res_p12$diagnostics$eligible), nrow(res_p12$diagnostics)
))
cat(sprintf(
  "Merged ARIMA(0..12, 1, 0..2) grid: %d models + 2 baselines = %d rows | total invalid fits: %d / %d\n\n",
  n_cand, nrow(sel_all), sum(!diag_all$eligible), nrow(diag_all)
))

# Updated comparison vs Stage B ARMA/X (d=0)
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
w_arima <- get_best_by_tf(sel_all, 1L, "ARIMAX\\(", "diff_order")

cmp <- merge(
  w_arma,
  w_arima,
  by = c("has_insulin", "transformation"),
  suffixes = c("_arma", "_arima")
)
cmp$delta_nlpd_d1_minus_d0 <- cmp$nlpd_arima - cmp$nlpd_arma
cmp <- cmp[order(cmp$has_insulin, cmp$nlpd_arima), , drop = FALSE]

cat("=== Updated Stage B ARMA/X (d=0) vs Complete ARIMA/X (p=0..12, d=1, q=0..2) Winners (Micro) ===\n")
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

cat("\nTop 5 ARIMA(0..12, 1, 0..2) Softplus No-Insulin Models:\n")
sub_no <- sel_all[sel_all$eligible & !is.na(sel_all$diff_order) & sel_all$transformation == "softplus" & !grepl("ARIMAX\\(", sel_all$model), ]
print(head(sub_no[order(sub_no$nlpd), c("model", "nlpd", "mse", "gmse")], 5), row.names = FALSE)

cat("\nTop 5 ARIMAX(0..12, 1, 0..2) Softplus With-Insulin Models:\n")
sub_x <- sel_all[sel_all$eligible & !is.na(sel_all$diff_order) & sel_all$transformation == "softplus" & grepl("ARIMAX\\(", sel_all$model), ]
print(head(sub_x[order(sub_x$nlpd), c("model", "nlpd", "mse", "gmse")], 5), row.names = FALSE)
