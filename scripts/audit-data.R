#!/usr/bin/env Rscript
# Run from cgmforecast/: Rscript scripts/audit-data.R
if (!requireNamespace("targets", quietly = TRUE)) {
  stop("The targets package is required for the audit pipeline.", call. = FALSE)
}
targets::tar_make(names = "sample_audit")
