#!/usr/bin/env Rscript
# Run from cgmforecast/: Rscript scripts/audit-replacebg.R
if (!requireNamespace("targets", quietly = TRUE)) {
  stop(
    "The targets package is required for the ReplaceBG audit.",
    call. = FALSE
  )
}
targets::tar_make(names = "replacebg_audit")
