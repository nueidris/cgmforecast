arguments <- commandArgs(trailingOnly = TRUE)
if (length(arguments) != 1L) {
  stop("Supply a private output RDS path.")
}
pkgload::load_all(quiet = TRUE)
data.table::setDTthreads(1L)
frozen <- targets::tar_read(replacebg_replication_frozen)
settings <- targets::tar_read(replacebg_replication_config)
files <- targets::tar_read(replacebg_replication_manifest)
manifest <- files[basename(files) == "cohort_manifest.csv"]
run <- utils::getFromNamespace("run_replacebg_transformations", "cgmforecast")
worker_count <- utils::getFromNamespace(
  "replacebg_benchmark_workers",
  "cgmforecast"
)
saveRDS(run(frozen, settings, manifest, worker_count()), arguments[1L])
