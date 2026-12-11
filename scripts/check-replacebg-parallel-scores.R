arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 2L) {
  stop("Supply the one-worker and multiple-worker RDS paths.")
}
serial <- readRDS(arguments[1L])
parallel <- readRDS(arguments[2L])
stopifnot(identical(names(serial), names(parallel)))
# Timing is the only non-deterministic result field.
serial$timing$elapsed_seconds <- parallel$timing$elapsed_seconds <- NULL
for (name in names(serial)) {
  if (!identical(as.list(serial[[name]]), as.list(parallel[[name]]))) {
    stop("Worker count changed ", name, ".", call. = FALSE)
  }
}
cat("Identical cohort, scores, selections, profiles and fit diagnostics.\n")
