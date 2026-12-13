Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)

out_dir <- "outputs/replacebg-msap-1h"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

frozen <- targets::tar_read(replacebg_replication_frozen)
repl <- targets::tar_read(replacebg_replication_config)
ar_cfg <- yaml::read_yaml("configs/replacebg-bayesian-ar.yml")
setar_cfg <- yaml::read_yaml("configs/replacebg-bayesian-setar.yml")

ar_prior_spec <- validate_nig_prior_settings(ar_cfg$prior)
setar_prior_spec <- validate_nig_prior_settings(setar_cfg$prior)

workers <- 20L
res <- evaluate_replacebg_msap_1h(
  frozen_data = frozen$full$data,
  repl_cfg = repl,
  ar_prior_spec = ar_prior_spec,
  setar_prior_spec = setar_prior_spec,
  workers = workers,
  profile_dir = "outputs",
  M = 12L
)

data.table::fwrite(res$selection, file.path(out_dir, "selection.csv"))
data.table::fwrite(res$selected, file.path(out_dir, "selected.csv"))
data.table::fwrite(res$patient_scores, file.path(out_dir, "patient_scores.csv"))

cat(sprintf(
  "Completed M=12-SAP (1-hour LFO) benchmark across %d candidates on %d workers in %.2fs\n",
  nrow(res$selection),
  workers,
  res$elapsed_seconds
))

counts <- aggregate(
  eligible ~ paradigm + family + has_insulin,
  data = res$selection,
  FUN = function(x) sprintf("%d / %d", sum(x), length(x))
)
names(counts)[4L] <- "eligible_total"
cat("\nEligible candidate counts by group:\n")
print(counts, row.names = FALSE)

old_winners <- data.frame(
  paradigm = c(
    "Classical", "Classical", "Classical", "Bayesian", "Bayesian",
    "Classical", "Classical", "Classical", "Bayesian", "Bayesian"
  ),
  family = c("AR", "ARMA", "SETAR", "AR", "SETAR", "ARX", "ARMAX", "SETARX", "ARX", "SETARX"),
  has_insulin = c(rep(FALSE, 5L), rep(TRUE, 5L)),
  old_multihorizon_winner = c(
    "Softplus-AR(4)", "Softplus-ARMA(4,1)", "Softplus-SETAR(2,1,2)",
    "Bayes-Softplus-AR(4)", "Bayes-Softplus-SETAR(3,3,2)",
    "Softplus-ARX(5)", "Softplus-ARMAX(5,1)", "Softplus-SETARX(3,1,2)",
    "Bayes-Softplus-ARX(5)", "Bayes-Softplus-SETARX(3,1,4)"
  ),
  stringsAsFactors = FALSE
)

cmp <- merge(
  old_winners,
  res$selected[, c(
    "paradigm", "family", "has_insulin", "model", "transformation", "scale",
    "micro_elpd_msap", "micro_nlpd_msap", "micro_nlpd_per_step",
    "macro_nlpd_msap", "macro_nlpd_per_step", "macro_winner_model", "macro_winner_same"
  )],
  by = c("paradigm", "family", "has_insulin"),
  sort = FALSE
)
cmp <- cmp[order(cmp$has_insulin, cmp$paradigm, cmp$family), , drop = FALSE]
cmp$changed_from_multihorizon <- cmp$model != cmp$old_multihorizon_winner

cat("\n10 M=12-SAP Winners (Micro-NLPD / Max-ELPD) vs Multi-Horizon {15,30,45,60}m Winners:\n")
print(
  transform(
    cmp,
    scale = round(scale, 3),
    micro_elpd_msap = round(micro_elpd_msap, 1),
    micro_nlpd_msap = round(micro_nlpd_msap, 4),
    micro_nlpd_per_step = round(micro_nlpd_per_step, 4),
    macro_nlpd_msap = round(macro_nlpd_msap, 4)
  ),
  row.names = FALSE
)
