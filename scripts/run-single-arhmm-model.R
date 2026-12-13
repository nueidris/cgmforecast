sys_libs <- Sys.getenv("SYS_LIBS")
if (nzchar(sys_libs)) {
  .libPaths(unique(c(.libPaths(), strsplit(sys_libs, ":", fixed = TRUE)[[1L]])))
}
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  pos <- match(flag, args)
  if (is.na(pos) || pos >= length(args)) return(default)
  args[pos + 1L]
}

model_name <- get_arg("--model")
prep_rds <- get_arg("--prep-rds")
out_rds <- get_arg("--out-rds")
config_path <- get_arg("--config", "configs/replacebg-arhmm-v2.yml")
cohort_path <- get_arg("--cohort", "outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
profiles_path <- get_arg("--profiles", "outputs/replacebg-v2-classical/ar_profiles.csv")

if (is.null(model_name) || !nzchar(model_name) || is.null(out_rds) || !nzchar(out_rds)) {
  stop("Usage: run-single-arhmm-model.R --model <NAME> --out-rds <PATH> [--prep-rds <PATH>]", call. = FALSE)
}

pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)

t0 <- proc.time()[["elapsed"]]
cfg <- yaml::read_yaml(config_path)

if (!is.null(prep_rds) && file.exists(prep_rds)) {
  prep <- readRDS(prep_rds)
} else {
  fv2 <- readRDS(cohort_path)
  rcfg <- fv2$config
  frozen_scales <- if (file.exists(profiles_path)) data.table::fread(profiles_path) else NULL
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

specs <- prep$specifications
row_idx <- match(model_name, specs$model)
if (is.na(row_idx)) {
  stop(sprintf("Unknown AR-HMM model: %s", model_name), call. = FALSE)
}
spec <- specs[row_idx, , drop = FALSE]
prep$context$arhmm <- cfg

res <- evaluate_lfo_bayesian_arhmm_configuration(spec, prep$context)
wall_sec <- proc.time()[["elapsed"]] - t0
peak_rss <- as.numeric(tryCatch(process_memory_mib(), error = function(e) NA_real_))[1L]

payload <- list(
  specification = res$specification,
  diagnostics = res$diagnostics,
  scores = res$scores,
  wall_seconds = unname(wall_sec),
  worker_peak_rss_mib = peak_rss
)

dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
tmp_rds <- paste0(out_rds, ".tmp.", Sys.getpid())
saveRDS(payload, tmp_rds)
if (!file.rename(tmp_rds, out_rds)) {
  unlink(tmp_rds)
  stop("Failed atomic rename of worker output RDS.", call. = FALSE)
}

d <- res$diagnostics
cat(sprintf(
  "DONE %s | wall=%.1fs | eligible=%s | refits=%d | med_rhat=%.4f | max_rhat=%.4f | min_ess=%.1f | rss=%.0fMiB\n",
  model_name,
  wall_sec,
  as.character(all(d$eligible)),
  sum(d$refreshed, na.rm = TRUE),
  stats::median(d$median_rhat, na.rm = TRUE),
  max(d$max_rhat, na.rm = TRUE),
  min(d$min_bulk_ess, na.rm = TRUE),
  peak_rss
))
