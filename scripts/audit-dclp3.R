#!/usr/bin/env Rscript
# Run from cgmforecast/: Rscript scripts/audit-dclp3.R
if (!requireNamespace("targets", quietly = TRUE)) {
  stop("The targets package is required for the DCLP3 audit.", call. = FALSE)
}
targets::tar_make(names = "dclp3_audit")
