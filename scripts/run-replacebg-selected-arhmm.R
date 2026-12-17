# Execute from the cgmforecast package root.
# Usage: Rscript scripts/run-replacebg-selected-arhmm.R {validation-pit|later-test} [--workers N]
sys_libs <- Sys.getenv("SYS_LIBS")
if (nzchar(sys_libs)) {
  .libPaths(unique(c(.libPaths(), strsplit(sys_libs, ":", fixed = TRUE)[[1L]])))
}
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           TF_FORCE_GPU_ALLOW_GROWTH = "true")
args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  "Usage: Rscript scripts/run-replacebg-selected-arhmm.R",
  "{validation-pit|later-test} [--workers N]"
)
if (!length(args) %in% c(1L, 3L) ||
    !args[1L] %in% c("validation-pit", "later-test") ||
    (length(args) == 3L && args[2L] != "--workers")) {
  stop(usage, call. = FALSE)
}
mode <- args[1L]
workers <- if (length(args) == 3L) suppressWarnings(as.numeric(args[3L])) else 1
if (!is.finite(workers) || workers < 1 || workers != floor(workers) || workers > 16) {
  stop("--workers must be an integer from 1 to 16.", call. = FALSE)
}
workers <- as.integer(workers)
if (mode == "validation-pit" && workers > 1L) {
  stop("validation-pit requires one worker because PSIS stages depend on earlier stages.",
       call. = FALSE)
}
if (workers > 1L && .Platform$OS.type != "unix") {
  stop("Parallel participant scoring requires a Unix-like platform.", call. = FALSE)
}
pkgload::load_all(".", quiet = TRUE)
library(data.table)
library(ggplot2)
setDTthreads(4L)

model <- "Softplus-AR-HMM(9,4)"
validation_dir <- "outputs/replacebg-v2-arhmm"
out <- file.path("outputs", paste0("replacebg-arhmm-", mode))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
settings <- yaml::read_yaml("configs/replacebg-arhmm-v2.yml")
if (workers > 1L && !isTRUE(settings$isolate_gpu_fit)) {
  stop("Parallel CPU scoring requires isolate_gpu_fit: true for the GPU fit.",
       call. = FALSE)
}
cohort <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
old <- readRDS(file.path(validation_dir, "models", paste0(model, ".rds")))
spec <- old$specification
stopifnot(identical(as.character(spec$model), model), is.finite(spec$scale), spec$scale > 0)
order_ar <- as.integer(spec$order)
regimes <- as.integer(spec$regimes)
transform <- function(z) transform_glucose(z, "softplus", spec$scale)
cfg <- cohort$config
width <- as.integer(cfg$insulin_history_steps)
max_order <- max(as.integer(cfg$orders))

pit_plot <- function(scores, filename) {
  plot_data <- copy(as.data.table(scores))
  h <- sort(unique(plot_data$horizon_steps))
  plot_data[, horizonte := factor(horizon_steps, h, paste(5 * h, "min"))]
  g <- ggplot(plot_data, aes(pit, after_stat(density))) +
    geom_histogram(breaks = seq(0, 1, 0.1), fill = "#C4E1EB",
                   colour = "#155675", linewidth = 0.25) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3) +
    facet_wrap(vars(horizonte), ncol = if (length(h) == 2L) 2L else 3L) +
    scale_x_continuous(breaks = seq(0, 1, 0.25)) +
    labs(x = "PIT", y = "Densidade") +
    theme_linedraw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey94"),
          strip.text = element_text(colour = "black"))
  ggsave(filename, g, width = 7.15, height = if (length(h) == 2L) 3 else 4.8,
         device = cairo_pdf)
}
write_metrics <- function(scores) {
  summaries <- aggregate_lfo_metrics(
    as.data.frame(scores), scores$participant_id, scores$horizon_steps
  )
  for (name in names(summaries)) {
    result <- as.data.table(summaries[[name]])
    if (name == "macro") {
      individual_rmse <- as.data.table(summaries$patient)[,
        .(rmse = mean(sqrt(mse))), by = horizon_steps]
      result[individual_rmse, rmse := i.rmse, on = "horizon_steps"]
    } else {
      result[, rmse := sqrt(mse)]
    }
    fwrite(result, file.path(out, paste0("metrics-", name, ".csv")))
  }
}

if (mode == "validation-pit") {
  prep <- readRDS(file.path(validation_dir, "cache", "arhmm_lfo_prep.rds"))
  context <- prep$context
  origins <- as.data.table(prep$prepared$origins)
  index <- prep$prepared$index
  rows <- index[origins, on = c("dataset", "participant_id", "timestamp"), which = TRUE]
  stopifnot(length(rows) == 8808L, !anyNA(rows),
            identical(context$origin_id, origins$origin_id))
  context$horizons <- 1:6
  links <- origins[rep(seq_len(.N), each = 6L), .(origin_id, participant_id)]
  links[, horizon_steps := rep(1:6, times = length(rows))]
  target_rows <- rep(rows, each = 6L) + links$horizon_steps
  stopifnot(all(index$segment_id[target_rows] == rep(index$segment_id[rows], each = 6L)))
  links[, `:=`(target_glucose_mg_dl = index$glucose_mg_dl[target_rows],
               target_timestamp = index$timestamp[target_rows])]
  context$targets <- links
  context$patient_id <- links$participant_id
  context$arhmm <- settings
  context$keep_origin_scores <- TRUE
  result <- evaluate_lfo_bayesian_arhmm_configuration(spec, context)
  stopifnot(all(result$diagnostics$eligible), nrow(result$origin_scores) == 52848L,
            all(is.finite(result$origin_scores$pit)))
  saveRDS(result, file.path(out, "validation.rds"))
  fwrite(as.data.table(result$origin_scores)[, .(origin_id, horizon_steps, pit)],
         file.path(out, "pit.csv"))
  pit_plot(result$origin_scores, file.path(out, "pit.pdf"))
  quit(save = "no")
}

classical_dir <- "outputs/replacebg-later-classical"
cutoffs <- fread(file.path(classical_dir, "sample.csv"))
stopifnot(nrow(cutoffs) == 16L)
cutoffs[, participant_id := as.character(participant_id)]
cutoffs[, end := as.POSIXct(end, tz = "UTC")]
source_cfg <- yaml::read_yaml("configs/replacebg.yml")
source_rows <- extract_replacebg_training(
  "../data/raw/Replace-BG Dataset.zip", "../data/raw/train.parquet",
  participant_ids = cutoffs$participant_id,
  expected_source_sha256 = source_cfg$source_sha256,
  history_steps = width
)
series <- as.data.table(standardize_cgm(source_rows))
series[cutoffs, end := i.end, on = "participant_id"]
test <- series[timestamp >= end]
test[, analysis_partition := "train"]
test <- assign_cgm_segments(test)
horizons <- c(3L, 6L)
origin_rows <- eligible_origin_rows(
  test, max(width, max_order), width, as.integer(cfg$stride_steps), "train", max(horizons)
)
stopifnot(length(origin_rows) == sum(cutoffs$origins),
          all(test$timestamp[origin_rows] >= test$end[origin_rows]))
counts <- test[origin_rows, .N, by = participant_id]
stopifnot(nrow(counts) == 16L, all(counts[cutoffs, on = "participant_id", N == i.origins]))

train <- as.data.table(copy(cohort$data))
train[, analysis_partition := "train"]
train_design <- conditional_ar_design(lfo_index(train, as.integer(cfg$block_steps)), max_order)
fit_path <- file.path(out, "fit.rds")
if (file.exists(fit_path)) {
  saved <- readRDS(fit_path)
  stopifnot(identical(saved$specification, spec),
            identical(saved$settings, settings),
            identical(saved$training_manifest, cohort$manifest))
  fit <- saved$fit
} else {
  fit_settings <- settings
  fit_settings$map_restarts <- as.integer(settings$map_restarts_stage1)
  fit <- fit_bayesian_arhmm_dispatch(
    response = transform(train_design$response),
    lags = transform(train_design$lags[, seq_len(order_ar), drop = FALSE]),
    segment = cumsum(c(TRUE, diff(train_design$row) != 1L)),
    regimes = regimes,
    log_jacobian = sum(glucose_log_jacobian(train_design$response, "softplus", spec$scale)),
    settings = fit_settings,
    seed = bayesian_arhmm_stage_seed(settings$seed, order_ar, regimes, "softplus", 1L)
  )
  tmp <- paste0(fit_path, ".tmp")
  saveRDS(list(fit = fit, specification = spec, settings = settings,
               training_manifest = cohort$manifest), tmp)
  stopifnot(file.rename(tmp, fit_path))
}

score_participant <- function(id) {
  message("Filtering and scoring participant ", id)
  person_rows <- which(test$participant_id == id)
  person <- test[person_rows]
  origin <- match(intersect(origin_rows, person_rows), person_rows)
  d <- conditional_ar_design(lfo_index(person, as.integer(cfg$block_steps)), max_order)
  y <- transform(d$response)
  x <- transform(d$lags[, seq_len(order_ar), drop = FALSE])
  segment <- cumsum(c(TRUE, diff(d$row) != 1L))
  lookup <- match(origin, d$row)
  stopifnot(!anyNA(lookup))
  history <- matrix(person$glucose_mg_dl[outer(origin, 0:(order_ar - 1L), "-")],
                    nrow = length(origin))
  observed <- matrix(person$glucose_mg_dl[outer(origin, horizons, "+")],
                     nrow = length(origin))
  tail <- NULL
  parts <- split(seq_len(max(lookup)), (seq_len(max(lookup)) - 1L) %/% 4096L)
  results <- lapply(parts, function(rows) {
    idx <- which(lookup >= rows[1L] & lookup <= rows[length(rows)])
    filtered <- filter_arhmm_draws_fp64(
      y, x, segment, rows, fit$draws, eval_rows = lookup[idx], init_tail = tail
    )
    tail <<- filtered$tail
    if (!length(idx)) return(NULL)
    fc <- forecast_weighted_bayesian_arhmm(
      fit$draws, history = history[idx, , drop = FALSE],
      filt_probs = filtered$eval_filt_probs, horizons = horizons,
      observed = observed[idx, , drop = FALSE], transformation = "softplus",
      scale = spec$scale, levels = c(0.5, 0.8, 0.95)
    )
    stopifnot(!fc$divergent, nrow(fc$scores) == length(horizons) * length(idx))
    z <- as.data.table(fc$scores)
    z[, `:=`(participant_id = id, origin_time = person$timestamp[origin[idx[origin_index]]],
             observed = as.numeric(observed[idx, , drop = FALSE]),
             predicted = as.numeric(fc$mean))]
    z
  })
  rbindlist(results)
}
message("Scoring 16 participants with ", workers, " CPU worker(s).")
if (workers == 1L) {
  participant_scores <- lapply(cutoffs$participant_id, score_participant)
} else {
  # The GPU fit ran in a child process. These workers use only the CPU kernels.
  setDTthreads(1L)
  participant_scores <- parallel::mclapply(
    cutoffs$participant_id, score_participant, mc.cores = workers,
    mc.preschedule = FALSE, mc.set.seed = FALSE
  )
}
failed <- vapply(participant_scores, function(x) !is.data.table(x), logical(1))
if (any(failed)) {
  stop("Scoring failed for participant(s): ",
       paste(cutoffs$participant_id[failed], collapse = ", "), call. = FALSE)
}
scores <- rbindlist(participant_scores)
stopifnot(nrow(scores) == 2L * length(origin_rows), all(is.finite(scores$pit)),
          uniqueN(scores, by = c("participant_id", "origin_time", "horizon_steps")) == nrow(scores))
saveRDS(scores, file.path(out, "scores.rds"))
write_metrics(scores)
pit_plot(scores, file.path(out, "pit.pdf"))
