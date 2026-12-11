#!/usr/bin/env Rscript
# Run from cgmforecast/: Rscript scripts/audit-azt1d.R
if (!requireNamespace("targets", quietly = TRUE)) {
  stop("The targets package is required for the AZT1D audit.", call. = FALSE)
}
targets::tar_make(names = "azt1d_audit")
