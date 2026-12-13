sys_libs <- Sys.getenv("SYS_LIBS")
if (nzchar(sys_libs)) {
  .libPaths(unique(c(.libPaths(), strsplit(sys_libs, ":", fixed = TRUE)[[1L]])))
}
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  pos <- match(flag, args)
  if (is.na(pos) || pos >= length(args)) return(default)
  args[pos + 1L]
}
has_flag <- function(flag) flag %in% args

config_path <- get_arg("--config", "configs/replacebg-arhmm-v2.yml")
cohort_path <- get_arg("--cohort", "outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
profiles_path <- get_arg("--profiles", "outputs/replacebg-v2-classical/ar_profiles.csv")
out_dir <- get_arg("--out-dir", "outputs/replacebg-v2-arhmm")
limit_arg <- get_arg("--limit", NULL)
workers_arg <- get_arg("--workers", NULL)
resume <- has_flag("--resume")

cfg <- yaml::read_yaml(config_path)
n_workers <- if (!is.null(workers_arg)) as.integer(workers_arg) else as.integer(cfg$gpu_workers)
limit_n <- if (!is.null(limit_arg)) as.integer(limit_arg) else NA_integer_

models_dir <- file.path(out_dir, "models")
logs_dir <- file.path(out_dir, "logs")
cache_dir <- file.path(out_dir, "cache")
dir.create(models_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

fv2 <- readRDS(cohort_path)
rcfg <- fv2$config
frozen_scales <- data.table::fread(profiles_path)

specs <- build_bayesian_arhmm_specifications(
  orders = as.integer(cfg$orders),
  regimes = as.integer(cfg$regimes),
  transformations = as.character(cfg$transformations),
  frozen_scales = frozen_scales
)
if (!is.null(cfg$extra_specs)) {
  extra_list <- lapply(cfg$extra_specs, function(es) {
    build_bayesian_arhmm_specifications(
      orders = as.integer(es$orders),
      regimes = as.integer(es$regimes),
      transformations = as.character(cfg$transformations),
      frozen_scales = frozen_scales
    )
  })
  specs <- as.data.frame(data.table::rbindlist(c(list(specs), extra_list)))
  specs <- specs[!duplicated(specs$model), , drop = FALSE]
}

# Order heaviest-first: highest K, highest p, softplus before identity
ord <- order(
  -specs$regimes,
  -specs$order,
  ifelse(specs$transformation == "softplus", 0L, 1L)
)
specs <- specs[ord, , drop = FALSE]
rownames(specs) <- NULL

prep_rds <- file.path(cache_dir, "arhmm_lfo_prep.rds")
if (!resume || !file.exists(prep_rds)) {
  cat("Preparing shared Stage D LFO context...\n")
  prep <- prepare_lfo_arhmm_context(
    data = fv2$data,
    max_order = max(as.integer(rcfg$orders)),
    block_steps = as.integer(rcfg$block_steps),
    insulin_history_steps = as.integer(rcfg$insulin_history_steps),
    stride_steps = as.integer(rcfg$stride_steps),
    settings = cfg,
    softplus_bounds = NULL
  )
  prep$specifications <- specs
  saveRDS(prep, prep_rds)
} else {
  prep <- readRDS(prep_rds)
  if (!all(specs$model %in% prep$specifications$model)) {
    prep$specifications <- specs
    saveRDS(prep, prep_rds)
  }
}

model_rds_path <- function(m_name) file.path(models_dir, paste0(m_name, ".rds"))
model_log_path <- function(m_name) file.path(logs_dir, paste0(m_name, ".log"))

done_mask <- file.exists(model_rds_path(specs$model))
todo <- if (resume) specs$model[!done_mask] else specs$model
if (!is.na(limit_n) && limit_n < length(todo)) {
  todo <- todo[seq_len(limit_n)]
}

sample_gpu_mem <- function() {
  out <- tryCatch(
    system2("nvidia-smi", c("--query-gpu=memory.used", "--format=csv,noheader,nounits"), stdout = TRUE, stderr = FALSE),
    error = function(e) character()
  )
  val <- suppressWarnings(as.numeric(trimws(out[1L])))
  if (length(val) == 1L && is.finite(val)) val else NA_real_
}

sample_host_mem <- function() {
  out <- tryCatch(system2("free", "-m", stdout = TRUE, stderr = FALSE), error = function(e) character())
  if (length(out) < 3L) return(c(ram_used = NA_real_, swap_used = NA_real_))
  mem_toks <- strsplit(trimws(out[2L]), "\\s+")[[1L]]
  swap_toks <- strsplit(trimws(out[3L]), "\\s+")[[1L]]
  c(
    ram_used = suppressWarnings(as.numeric(mem_toks[3L])),
    swap_used = suppressWarnings(as.numeric(swap_toks[3L]))
  )
}

base_host <- sample_host_mem()
base_vram <- sample_gpu_mem()
peak_vram <- base_vram
peak_ram <- base_host[["ram_used"]]
peak_swap <- base_host[["swap_used"]]

cat(sprintf(
  "Stage D AR-HMM runner | total=%d | already_done=%d | queued=%d | workers=%d | base_vram=%.0fMiB | base_ram=%.0fMiB | base_swap=%.0fMiB\n",
  nrow(specs), sum(done_mask), length(todo), n_workers,
  base_vram, base_host[["ram_used"]], base_host[["swap_used"]]
))

worker_env <- Sys.getenv()
worker_env[["RENV_CONFIG_SANDBOX_ENABLED"]] <- "FALSE"
worker_env[["OMP_NUM_THREADS"]] <- "1"
worker_env[["OPENBLAS_NUM_THREADS"]] <- "1"
worker_env[["TF_FORCE_GPU_ALLOW_GROWTH"]] <- "true"
rscript_bin <- file.path(R.home("bin"), "Rscript")

active <- list()
next_idx <- 1L
failed_models <- character()
t_batch0 <- proc.time()[["elapsed"]]

while (next_idx <= length(todo) || length(active) > 0L) {
  while (length(active) < n_workers && next_idx <= length(todo)) {
    m_name <- todo[next_idx]
    next_idx <- next_idx + 1L
    log_file <- model_log_path(m_name)
    out_rds <- model_rds_path(m_name)
    proc <- processx::process$new(
      command = rscript_bin,
      args = c(
        "scripts/run-single-arhmm-model.R",
        "--model", m_name,
        "--prep-rds", prep_rds,
        "--out-rds", out_rds,
        "--config", config_path
      ),
      stdout = log_file,
      stderr = "2>&1",
      env = worker_env
    )
    active[[m_name]] <- list(
      model = m_name,
      proc = proc,
      started = proc.time()[["elapsed"]],
      log = log_file,
      rds = out_rds
    )
    cat(sprintf("[START] %s (active=%d)\n", m_name, length(active)))
    flush.console()
  }

  Sys.sleep(2.0)

  cur_vram <- sample_gpu_mem()
  cur_host <- sample_host_mem()
  if (is.finite(cur_vram)) peak_vram <- max(peak_vram, cur_vram, na.rm = TRUE)
  if (is.finite(cur_host[["ram_used"]])) peak_ram <- max(peak_ram, cur_host[["ram_used"]], na.rm = TRUE)
  if (is.finite(cur_host[["swap_used"]])) peak_swap <- max(peak_swap, cur_host[["swap_used"]], na.rm = TRUE)

  finished <- character()
  for (m_name in names(active)) {
    w <- active[[m_name]]
    if (!w$proc$is_alive()) {
      exit_code <- w$proc$get_exit_status()
      finished <- c(finished, m_name)
      elapsed_w <- proc.time()[["elapsed"]] - w$started
      if (identical(exit_code, 0L) && file.exists(w$rds)) {
        res <- readRDS(w$rds)
        d <- res$diagnostics
        cat(sprintf(
          "[DONE %d/%d] %s | wall=%.1fs | refits=%d | med_rhat=%.4f | max_rhat=%.4f | min_ess=%.1f | vram_peak=%.0fMiB | swap=%.0fMiB\n",
          sum(file.exists(model_rds_path(specs$model))),
          nrow(specs),
          m_name,
          elapsed_w,
          sum(d$refreshed, na.rm = TRUE),
          stats::median(d$median_rhat, na.rm = TRUE),
          max(d$max_rhat, na.rm = TRUE),
          min(d$min_bulk_ess, na.rm = TRUE),
          peak_vram,
          peak_swap - base_host[["swap_used"]]
        ))
      } else {
        failed_models <- c(failed_models, m_name)
        cat(sprintf("[FAIL] %s (exit=%s) see %s\n", m_name, as.character(exit_code), w$log))
      }
      flush.console()
    }
  }
  if (length(finished)) {
    active[finished] <- NULL
  }
}

t_batch <- proc.time()[["elapsed"]] - t_batch0
cat(sprintf(
  "Batch complete in %.1fs | failed=%d | peak_vram=%.0fMiB | peak_ram=%.0fMiB | new_swap=%.0fMiB\n",
  t_batch, length(failed_models), peak_vram, peak_ram, peak_swap - base_host[["swap_used"]]
))

# Aggregate completed checkpoints into Micro CSVs
done_specs <- specs[file.exists(model_rds_path(specs$model)), , drop = FALSE]
if (nrow(done_specs) > 0L) {
  loaded <- lapply(done_specs$model, function(m_name) readRDS(model_rds_path(m_name)))
  candidates <- as.data.frame(data.table::rbindlist(lapply(loaded, `[[`, "specification"), fill = TRUE))
  diagnostics <- as.data.frame(data.table::rbindlist(lapply(loaded, `[[`, "diagnostics"), fill = TRUE))
  summaries <- c(
    prep$prepared$baselines,
    stats::setNames(lapply(loaded, `[[`, "scores"), candidates$model)
  )
  combined <- combine_lfo_scores(
    summaries = summaries,
    targets = prep$context$targets,
    specifications = candidates,
    allow_missing_point = TRUE
  )
  sel_df <- as.data.frame(combined$selection)
  sel_micro <- sel_df[sel_df$aggregation == "micro", , drop = FALSE]
  sel_micro$regimes <- candidates$regimes[match(sel_micro$model, candidates$model)]
  hor_df <- as.data.frame(combined$horizon_scores)
  hor_micro <- hor_df[hor_df$aggregation == "micro", , drop = FALSE]
  hor_micro$regimes <- candidates$regimes[match(hor_micro$model, candidates$model)]

  timing_df <- as.data.frame(data.table::rbindlist(lapply(seq_along(loaded), function(i) {
    obj <- loaded[[i]]
    d <- obj$diagnostics
    data.frame(
      model = obj$specification$model[1L],
      order = obj$specification$order[1L],
      regimes = obj$specification$regimes[1L],
      transformation = obj$specification$transformation[1L],
      eligible = all(d$eligible),
      wall_seconds = obj$wall_seconds,
      fit_seconds = sum(d$refresh_seconds, na.rm = TRUE),
      ll_seconds = sum(d$ll_seconds, na.rm = TRUE),
      prediction_seconds = sum(d$prediction_seconds, na.rm = TRUE),
      n_refreshes = sum(d$refreshed, na.rm = TRUE),
      max_pareto_k = max(d$pareto_k_trigger, na.rm = TRUE),
      median_rhat = stats::median(d$median_rhat, na.rm = TRUE),
      max_rhat = max(d$max_rhat, na.rm = TRUE),
      median_bulk_ess = stats::median(d$median_bulk_ess, na.rm = TRUE),
      min_bulk_ess = min(d$min_bulk_ess, na.rm = TRUE),
      worker_peak_rss_mib = obj$worker_peak_rss_mib,
      stringsAsFactors = FALSE
    )
  })))

  data.table::fwrite(sel_micro, file.path(out_dir, "arhmm_selection_micro.csv"))
  data.table::fwrite(hor_micro, file.path(out_dir, "arhmm_horizon_scores_micro.csv"))
  data.table::fwrite(diagnostics, file.path(out_dir, "arhmm_diagnostics.csv"))
  data.table::fwrite(timing_df, file.path(out_dir, "arhmm_timing.csv"))
  cat(sprintf(
    "Wrote Micro CSVs for %d completed AR-HMM models (+ persistence & extrapolation baselines) to %s\n",
    nrow(done_specs), out_dir
  ))
}

if (length(failed_models) > 0L) {
  quit(save = "no", status = 1L)
}
