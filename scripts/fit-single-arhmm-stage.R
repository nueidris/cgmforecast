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

in_rds <- get_arg("--in-rds")
out_rds <- get_arg("--out-rds")
if (is.null(in_rds) || !file.exists(in_rds) || is.null(out_rds) || !nzchar(out_rds)) {
  stop("Usage: fit-single-arhmm-stage.R --in-rds <PATH> --out-rds <PATH>", call. = FALSE)
}

pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)

req <- readRDS(in_rds)
settings <- req$settings
settings$isolate_gpu_fit <- FALSE

fit <- fit_bayesian_arhmm_greta(
  response = req$response,
  lags = req$lags,
  segment = req$segment,
  regimes = req$regimes,
  log_jacobian = req$log_jacobian,
  settings = settings,
  init_free = req$init_free,
  seed = req$seed
)

dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
tmp_rds <- paste0(out_rds, ".tmp.", Sys.getpid())
saveRDS(fit, tmp_rds)
if (!file.rename(tmp_rds, out_rds)) {
  unlink(tmp_rds)
  stop("Failed atomic rename of stage fit output RDS.", call. = FALSE)
}
