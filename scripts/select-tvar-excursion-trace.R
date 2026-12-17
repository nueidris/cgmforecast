# Run from the package root. Individual traces are written only under ignored outputs/.
umask_old <- Sys.umask("0077")
on.exit(Sys.umask(umask_old), add = TRUE)
pkgload::load_all(".", quiet = TRUE)
data.table::setDTthreads(1L)
frozen <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
manifest <- utils::read.csv("outputs/replacebg-cohort-v2/cohort_manifest.csv")
stopifnot(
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
  max_order = 12L,
  block_steps = cfg$block_steps,
  insulin_history_steps = cfg$insulin_history_steps,
  stride_steps = cfg$stride_steps
)
design <- prep$context$design
keep <- which(design$tranche == 0L)
stopifnot(
  length(keep) == 60912L,
  all(prep$context$stages[[1]]$train == (design$tranche == 0L))
)
rows <- design$row[keep]
time <- frozen$data$timestamp[rows]
glucose <- design$lags[keep, 1L]
change <- glucose - design$lags[keep, 7L]
quiet <- glucose >= 90 & glucose <= 160 & abs(change) <= 10
excursion <- glucose < 70 | glucose > 180 | abs(change) >= 30
stopifnot(
  !any(quiet & excursion),
  all(is.finite(glucose)),
  all(is.finite(change))
)
# A run ends at any design discontinuity or non-five-minute timestamp.
run <- cumsum(c(
  TRUE,
  diff(rows) != 1L | as.numeric(diff(time), units = "mins") != 5
))
run_starts <- which(!duplicated(run))
run_ends <- c(run_starts[-1L] - 1L, length(run))
window <- 864L # 72 hours of five-minute readings; last reading is at 71 h 55 min.
candidates <- lapply(seq_along(run_starts), function(i) {
  first <- run_starts[i]
  last <- run_ends[i]
  if (last - first + 1L < window) {
    return(NULL)
  }
  starts <- seq.int(first, last - window + 1L, by = 12L)
  csum <- c(0L, cumsum(abs(change) >= 30))
  data.frame(start = starts, score = csum[starts + window] - csum[starts])
})
candidates <- data.table::rbindlist(candidates)
stopifnot(nrow(candidates) > 0L)
# First candidate in frozen design order breaks ties reproducibly.
best <- candidates$start[which.max(candidates$score)]
selected <- seq.int(best, length.out = window)
stopifnot(length(unique(run[selected])) == 1L, all(diff(rows[selected]) == 1L))
trace <- data.frame(
  elapsed_minutes = (seq_len(window) - 1L) * 5L,
  glucose_mg_dl = glucose[selected],
  change_30_minutes_mg_dl = change[selected],
  history_class = ifelse(
    quiet[selected],
    "quiet",
    ifelse(excursion[selected], "excursion", "other")
  )
)
summarize <- function(index, label) {
  data.frame(
    sample = label,
    histories = length(index),
    quiet = sum(quiet[index]),
    excursion = sum(excursion[index]),
    other = sum(!quiet[index] & !excursion[index]),
    rapid_change = sum(abs(change[index]) >= 30),
    below_70 = sum(glucose[index] < 70),
    above_180 = sum(glucose[index] > 180)
  )
}
summary <- rbind(
  summarize(seq_along(keep), "initial_design"),
  summarize(selected, "selected_trace")
)
out <- "outputs/tvar-excursion-trace"
dir.create(out, recursive = TRUE, showWarnings = FALSE, mode = "0700")
utils::write.csv(trace, file.path(out, "relative-trace.csv"), row.names = FALSE)
utils::write.csv(
  summary,
  file.path(out, "exposure-summary.csv"),
  row.names = FALSE
)
print(summary, row.names = FALSE)
