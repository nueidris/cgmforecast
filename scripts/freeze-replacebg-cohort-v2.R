Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(4L)

cfg <- yaml::read_yaml("configs/replacebg-cohort-v2.yml")
cfg_rbg <- yaml::read_yaml("configs/replacebg.yml")
out_dir <- cfg$output_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

train_path <- targets::tar_read(training_parquet)
source_zip <- targets::tar_read(replacebg_source_zip)
pilot <- targets::tar_read(replacebg_pilot_frozen)
pilot_ids <- unique(pilot$data$participant_id)

records <- extract_replacebg_training(
  source_zip,
  train_path,
  n_participants = 174L,
  expected_source_sha256 = cfg_rbg$source_sha256,
  history_steps = cfg$insulin_history_steps
)
input_files <- attr(records, "audit")$files

dt <- data.table::as.data.table(standardize_cgm(records))
pids <- sort(setdiff(unique(dt$participant_id), pilot_ids))

win_sec <- as.numeric(cfg$window_days) * 86400
step_sec <- as.numeric(cfg$window_step_days) * 86400
min_wear <- as.integer(cfg$min_wear_obs)
hist_steps <- as.integer(cfg$insulin_history_steps)
max_ord <- max(as.integer(cfg$orders))
bs <- as.integer(cfg$block_steps)
stride <- as.integer(cfg$stride_steps)

# Screen every non-pilot certified subject for their highest-continuity 21-day contiguous window.
cand_windows <- lapply(pids, function(pid) {
  sub <- dt[participant_id == pid]
  t_min <- min(as.numeric(sub$timestamp))
  t_max <- max(as.numeric(sub$timestamp))
  if (t_max - t_min + 300 < win_sec) return(NULL)
  starts <- seq(t_min, t_max - win_sec + 300, by = step_sec)
  best <- NULL
  for (st in starts) {
    w <- sub[as.numeric(timestamp) >= st & as.numeric(timestamp) < st + win_sec]
    n_obs <- nrow(w)
    if (n_obs < min_wear) next
    n_ins <- sum(w$rapid_insulin_observed, na.rm = TRUE)
    if (n_ins < min_wear) next
    if (is.null(best) || n_ins > best$n_ins || (n_ins == best$n_ins && n_obs > best$n_obs)) {
      best <- list(start = st, w = w, n_obs = n_obs, n_ins = n_ins)
    }
  }
  if (is.null(best)) return(NULL)

  w_df <- as.data.frame(best$w)
  series <- split_cgm_internal(w_df, train_fraction = cfg$train_fraction)
  idx <- lfo_index(series, block_steps = bs)
  des <- lfo_bolus_design(idx, conditional_ar_design(idx, max_ord), hist_steps)
  orig <- build_forecast_origins(
    idx,
    hist_steps,
    stride_steps = stride,
    partitions = "validation"
  )$origins
  n_val <- nrow(orig)
  if (n_val < cfg$min_val_origins || n_val > cfg$max_val_origins) return(NULL)
  if (sum(des$tranche == 0L) < 1500L) return(NULL)

  tr_y <- series$glucose_mg_dl[series$analysis_partition == "train"]
  v <- (des$lags[, 1L] - des$lags[, 4L]) / 15
  reg <- velocity_regime(v)
  list(
    meta = data.frame(
      participant_id = pid,
      n_obs = best$n_obs,
      wear_pct = 100 * best$n_obs / (cfg$window_days * 288),
      n_init_trans = sum(des$tranche == 0L),
      n_total_trans = length(des$response),
      n_val_origins = n_val,
      n_falling = sum(reg == 2L),
      n_rising = sum(reg == 3L),
      n_hypo = sum(des$response < 70),
      train_cv = stats::sd(tr_y, na.rm = TRUE) / mean(tr_y, na.rm = TRUE),
      stringsAsFactors = FALSE
    ),
    series = series
  )
})

cand_windows <- purrr::compact(cand_windows)
pool_meta <- as.data.frame(data.table::rbindlist(lapply(cand_windows, `[[`, "meta")))
pool_series <- stats::setNames(lapply(cand_windows, `[[`, "series"), pool_meta$participant_id)

if (nrow(pool_meta) < cfg$participants) {
  stop("Equal-wear-time pool has fewer than ", cfg$participants, " subjects (found ", nrow(pool_meta), ").")
}

# Fixed-seed stratified sampling across initial-training glycemic CV quartiles (zero validation peeking).
k_strata <- as.integer(cfg$cv_strata)
per_stratum <- as.integer(cfg$participants / k_strata)
stopifnot(per_stratum * k_strata == cfg$participants)

pool_meta$cv_stratum <- cut(
  pool_meta$train_cv,
  breaks = stats::quantile(pool_meta$train_cv, probs = seq(0, 1, length.out = k_strata + 1L)),
  include.lowest = TRUE,
  labels = paste0("Q", seq_len(k_strata))
)

set.seed(as.integer(cfg$seed))
chosen_ids <- unlist(lapply(levels(pool_meta$cv_stratum), function(q_lbl) {
  sub_ids <- sort(pool_meta$participant_id[pool_meta$cv_stratum == q_lbl])
  if (length(sub_ids) < per_stratum) stop("Insufficient subjects in stratum ", q_lbl)
  sample(sub_ids, per_stratum)
}), use.names = FALSE)
chosen_ids <- sort(chosen_ids)

chosen_meta <- pool_meta[match(chosen_ids, pool_meta$participant_id), , drop = FALSE]
cohort_data <- as.data.frame(data.table::rbindlist(pool_series[chosen_ids]))
cohort_data <- assign_cgm_segments(cohort_data)

idx_def <- lfo_index(cohort_data, block_steps = bs)
des_def <- lfo_bolus_design(idx_def, conditional_ar_design(idx_def, max_ord), hist_steps)
orig_def <- build_forecast_origins(
  idx_def,
  hist_steps,
  stride_steps = stride,
  partitions = "validation"
)
o_stage <- lfo_origin_rows(idx_def, orig_def$origins)
stages <- sort(unique(o_stage))
val_per_stage <- as.integer(table(factor(o_stage, levels = stages)))
added_per_stage <- vapply(stages, function(s) sum(des_def$tranche == s - 1L), integer(1))

v_all <- (des_def$lags[, 1L] - des_def$lags[, 4L]) / 15
reg_all <- velocity_regime(v_all)
v_tr0 <- v_all[des_def$tranche == 0L]
reg_tr0 <- velocity_regime(v_tr0)

manifest <- data.frame(
  cohort_name = "replacebg_v2_p16_21d",
  participants = length(chosen_ids),
  equal_wear_pool_size = nrow(pool_meta),
  window_days = cfg$window_days,
  train_days = round(cfg$window_days * cfg$train_fraction, 2),
  val_days = round(cfg$window_days * (1 - cfg$train_fraction), 2),
  train_fraction = round(cfg$train_fraction, 6),
  block_steps = bs,
  stride_steps = stride,
  n_stages = length(stages),
  seed = cfg$seed,
  observations = nrow(cohort_data),
  mean_wear_pct = round(mean(chosen_meta$wear_pct), 2),
  min_wear_pct = round(min(chosen_meta$wear_pct), 2),
  initial_eligible_transitions = sum(des_def$tranche == 0L),
  total_paired_transitions = length(des_def$response),
  validation_origins = nrow(orig_def$origins),
  validation_targets_4h = nrow(orig_def$targets),
  min_val_origins_per_subj = min(chosen_meta$n_val_origins),
  max_val_origins_per_subj = max(chosen_meta$n_val_origins),
  val_origin_max_min_ratio = round(max(chosen_meta$n_val_origins) / min(chosen_meta$n_val_origins), 3),
  falling_total = sum(reg_all == 2L),
  falling_init_train = sum(reg_tr0 == 2L),
  rising_total = sum(reg_all == 3L),
  rising_init_train = sum(reg_tr0 == 3L),
  hypo_lt70_total = sum(des_def$response < 70),
  hypo_lt70_init_train = sum(des_def$response[des_def$tranche == 0L] < 70),
  cohort_md5 = replacebg_pilot_fingerprint(cohort_data),
  origin_keys_md5 = replacebg_pilot_fingerprint(replacebg_origin_keys(orig_def$origins)),
  stringsAsFactors = FALSE
)

stage_tbl <- data.frame(
  stage = stages,
  added_train_transitions = added_per_stage,
  cumulative_train_transitions = cumsum(added_per_stage),
  validation_origins = val_per_stage,
  stringsAsFactors = FALSE
)

frozen_v2 <- list(
  config = cfg,
  data = cohort_data,
  origins = orig_def$origins,
  manifest = manifest,
  stages = stage_tbl,
  input_files = input_files
)

saveRDS(frozen_v2, file.path(out_dir, "cohort_v2_frozen.rds"))
data.table::fwrite(manifest, file.path(out_dir, "cohort_manifest.csv"))
data.table::fwrite(stage_tbl, file.path(out_dir, "stage_schedule.csv"))
data.table::fwrite(input_files, file.path(out_dir, "input_files.csv"))

cat("=== Frozen Option B Cohort (P = 16, 21 Contiguous Days: 14d Train + 7d Val) ===\n")
print(t(manifest))
cat("\n=== CV-Quartile Stratum Summary (4 subjects per quartile) ===\n")
stratum_sum <- aggregate(
  cbind(wear_pct, n_total_trans, n_val_origins, n_falling, n_rising, n_hypo, train_cv) ~ cv_stratum,
  data = chosen_meta,
  FUN = mean
)
print(stratum_sum, row.names = FALSE)
cat("\n=== Exact LFO Stage Schedule (block_steps = 144, stride_steps = 3) ===\n")
print(stage_tbl, row.names = FALSE)
