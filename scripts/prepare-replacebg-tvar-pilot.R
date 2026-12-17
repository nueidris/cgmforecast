args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Supply a private working directory.")
}
directory <- args[1L]
dir.create(directory, recursive = TRUE, showWarnings = FALSE, mode = "0700")
pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)
root <- "outputs/replacebg-cohort-v2"
fv2 <- readRDS(file.path(root, "cohort_v2_frozen.rds"))
manifest <- utils::read.csv(file.path(root, "cohort_manifest.csv"))
stopifnot(
  all(fv2$data$official_partition == "train"),
  manifest$block_steps == 144L
)
ref <- prepare_lfo_arhmm_context(
  fv2$data,
  12L,
  fv2$config$block_steps,
  fv2$config$insulin_history_steps,
  fv2$config$stride_steps
)
stopifnot(
  identical(replacebg_pilot_fingerprint(fv2$data), manifest$cohort_md5),
  identical(
    replacebg_pilot_fingerprint(replacebg_origin_keys(ref$prepared$origins)),
    manifest$origin_keys_md5
  )
)
design <- ref$context$design
keep <- design$tranche == 0L
center <- mean(design$response[keep])
spread <- stats::sd(design$response[keep])
initial <- data.frame(
  response = (design$response[keep] - center) / spread,
  reset = c(TRUE, diff(design$row[keep]) != 1L) * 1L,
  (design$lags[keep, 1:6, drop = FALSE] - center) / spread
)
data.table::fwrite(initial, file.path(directory, "initial-design.csv"))
data.table::fwrite(
  data.frame(
    n = nrow(initial),
    center = center,
    scale = spread,
    origins = nrow(ref$prepared$origins),
    origin_keys_md5 = manifest$origin_keys_md5
  ),
  file.path(directory, "design-manifest.csv")
)
