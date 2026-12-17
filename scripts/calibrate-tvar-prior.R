# Run from the repository root. Exports aggregate results only.
pkgload::load_all(".", quiet = TRUE)
frozen <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
manifest <- utils::read.csv("outputs/replacebg-cohort-v2/cohort_manifest.csv")
stopifnot(
  identical(frozen$manifest$cohort_md5, manifest$cohort_md5),
  identical(replacebg_pilot_fingerprint(frozen$data), manifest$cohort_md5),
  identical(
    replacebg_pilot_fingerprint(replacebg_origin_keys(frozen$origins)),
    manifest$origin_keys_md5
  ),
  manifest$participants == 16L,
  manifest$n_stages == 14L,
  manifest$validation_origins == 8808L,
  all(frozen$data$official_partition == "train")
)
cfg <- frozen$config
prep <- prepare_lfo_arhmm_context(
  frozen$data,
  max_order = max(as.integer(cfg$orders)),
  block_steps = cfg$block_steps,
  insulin_history_steps = cfg$insulin_history_steps,
  stride_steps = cfg$stride_steps
)
stopifnot(
  length(prep$context$stages) == 14L,
  sum(prep$context$stages[[1]]$train) == 60912L
)
result <- calibrate_tvar_prior(prep)
out <- "outputs/tvar-prior-calibration"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(result$priors, file.path(out, "priors.csv"), row.names = FALSE)
utils::write.csv(
  result$results,
  file.path(out, "predictive_checks.csv"),
  row.names = FALSE
)
print(result$results)
