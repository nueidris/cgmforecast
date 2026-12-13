Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
suppressPackageStartupMessages({
  library(RegimeChange)
  library(ggplot2)
})

out_dir <- "outputs/replacebg-v2-changepoints"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fv2 <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
# Strictly restrict to the 14-day Stage-1 training prefix (zero validation leakage).
tr_dt <- data.table::as.data.table(fv2$data)[analysis_partition == "train"]
data.table::setorder(tr_dt, participant_id, timestamp)

# Helper to extract changepoint integer locations from RegimeChange result objects
extract_cpts <- function(res) {
  cpts <- if (!is.null(res$changepoints)) res$changepoints else integer(0)
  cpts <- as.integer(cpts)
  cpts[is.finite(cpts) & cpts > 0L]
}

# Compute segment means given vector x and sorted changepoint indices
segment_means <- function(x, cpts) {
  n <- length(x)
  cpts <- sort(unique(cpts[cpts >= 1L & cpts < n]))
  starts <- c(1L, cpts + 1L)
  ends <- c(cpts, n)
  mapply(function(a, b) mean(x[a:b]), starts, ends)
}

segment_lengths <- function(n, cpts) {
  cpts <- sort(unique(cpts[cpts >= 1L & cpts < n]))
  starts <- c(1L, cpts + 1L)
  ends <- c(cpts, n)
  ends - starts + 1L
}

series_defs <- list(
  list(name = "Y_orig", k = 0L, label = "Original Glucose Y(t) [mg/dL]"),
  list(name = "V_k1", k = 1L, label = "Velocity k=1 (5 min) [mg/dL/min]"),
  list(name = "V_k2", k = 2L, label = "Velocity k=2 (10 min) [mg/dL/min]"),
  list(name = "V_k3", k = 3L, label = "Velocity k=3 (15 min) [mg/dL/min]"),
  list(name = "V_k4", k = 4L, label = "Velocity k=4 (20 min) [mg/dL/min]")
)

methods_defs <- list(
  list(name = "PELT_both_BIC", fn = \(x) RegimeChange::pelt(x, type = "both", penalty = "BIC", min_segment = 6L)),
  list(name = "PELT_both_MBIC", fn = \(x) RegimeChange::pelt(x, type = "both", penalty = "MBIC", min_segment = 6L)),
  list(name = "PELT_mean_BIC", fn = \(x) RegimeChange::pelt(x, type = "mean", penalty = "BIC", min_segment = 6L)),
  list(name = "CUSUM_mean_t4", fn = \(x) RegimeChange::cusum(x, type = "mean", threshold = 4, mode = "offline"))
)

t0 <- proc.time()[["elapsed"]]
summary_rows <- list()
vel_seg_rows <- list()

# Run within contiguous segments (length >= 36 = 3 hours) to avoid sensor-gap artifacts
segs <- split(tr_dt, by = c("participant_id", "segment_id"), keep.by = TRUE)
segs <- segs[vapply(segs, nrow, integer(1)) >= 36L]
total_days <- sum(vapply(segs, nrow, integer(1))) / 288

for (s_def in series_defs) {
  k <- s_def$k
  for (m_def in methods_defs) {
    n_cpts_total <- 0L
    all_lens <- integer(0)
    all_means <- numeric(0)
    all_jumps <- numeric(0)

    for (seg in segs) {
      y <- seg$glucose_mg_dl
      x <- if (k == 0L) {
        y
      } else {
        (y[(k + 1L):length(y)] - y[seq_len(length(y) - k)]) / (5 * k)
      }
      if (length(x) < 24L || stats::sd(x) < 1e-8) next
      res <- tryCatch(m_def$fn(x), error = function(e) NULL)
      if (is.null(res)) next
      cpts <- extract_cpts(res)
      n_cpts_total <- n_cpts_total + length(cpts)
      lens <- segment_lengths(length(x), cpts)
      mns <- segment_means(x, cpts)
      all_lens <- c(all_lens, lens)
      all_means <- c(all_means, mns)
      if (length(mns) > 1L) {
        all_jumps <- c(all_jumps, abs(diff(mns)))
      }
    }

    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      series = s_def$name,
      method = m_def$name,
      total_cpts = n_cpts_total,
      cpts_per_day = round(n_cpts_total / total_days, 2),
      median_seg_min = round(stats::median(all_lens) * 5, 1),
      mean_abs_jump = if (length(all_jumps)) round(mean(all_jumps), 3) else NA_real_,
      q10_seg_mean = round(stats::quantile(all_means, 0.10, names = FALSE), 3),
      q25_seg_mean = round(stats::quantile(all_means, 0.25, names = FALSE), 3),
      q50_seg_mean = round(stats::quantile(all_means, 0.50, names = FALSE), 3),
      q75_seg_mean = round(stats::quantile(all_means, 0.75, names = FALSE), 3),
      q90_seg_mean = round(stats::quantile(all_means, 0.90, names = FALSE), 3),
      stringsAsFactors = FALSE
    )

    if (k > 0L && m_def$name == "PELT_both_BIC") {
      vel_seg_rows[[length(vel_seg_rows) + 1L]] <- data.frame(
        series = s_def$label,
        seg_mean = all_means,
        stringsAsFactors = FALSE
      )
    }
  }
}

elapsed <- proc.time()[["elapsed"]] - t0
sum_df <- as.data.frame(data.table::rbindlist(summary_rows))
data.table::fwrite(sum_df, file.path(out_dir, "changepoint_summary.csv"))

# Plot 1: Distribution of PELT (both, BIC) segment means across velocity lags k = 1..4
vel_df <- as.data.frame(data.table::rbindlist(vel_seg_rows))
vel_df$series <- factor(vel_df$series, levels = vapply(series_defs[2:5], `[[`, character(1), "label"))

p_vel <- ggplot(vel_df[abs(vel_df$seg_mean) <= 5, ], aes(x = seg_mean)) +
  geom_histogram(bins = 60, fill = "#1b9e77", alpha = 0.72, color = "white", linewidth = 0.15) +
  geom_vline(xintercept = c(-2, 2), color = "#c62828", linetype = "dashed", linewidth = 0.7) +
  geom_vline(xintercept = 0, color = "#424242", linetype = "dotted", linewidth = 0.5) +
  facet_wrap(~series, ncol = 2L, scales = "free_y") +
  labs(
    title = "PELT (Mean + Variance, BIC) Segment-Mean Velocity Distribution (Stage-1 Train, P = 16)",
    subtitle = "Red dashed lines: current ±2 mg/dL/min SETAR thresholds | Within contiguous segments (>= 3h)",
    x = "PELT segment mean velocity (mg/dL/min)",
    y = "Number of detected regimes (segments)"
  ) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))

ggsave(
  file.path(out_dir, "velocity_segment_means_pelt.png"),
  p_vel,
  width = 11.5,
  height = 6.8,
  dpi = 300,
  bg = "white"
)

# Plot 2: 24-hour example from longest contiguous segment showing Y_orig & V_k3 with PELT & CUSUM changepoints
seg_lens <- vapply(segs, nrow, integer(1))
ex_seg <- segs[[which.max(seg_lens)]]
# Take a 288-point (24h) window from the middle of the longest segment
mid_start <- max(1L, as.integer((nrow(ex_seg) - 288L) / 2L))
ex_win <- ex_seg[mid_start:(mid_start + 287L)]
y_ex <- ex_win$glucose_mg_dl
v3_ex <- (y_ex[4:length(y_ex)] - y_ex[1:(length(y_ex) - 3L)]) / 15
ts_y <- ex_win$timestamp
ts_v3 <- ex_win$timestamp[4:length(y_ex)]

cpts_y_pelt <- extract_cpts(RegimeChange::pelt(y_ex, type = "both", penalty = "BIC", min_segment = 6L))
cpts_y_cusum <- extract_cpts(RegimeChange::cusum(y_ex, type = "mean", threshold = 4, mode = "offline"))
cpts_v3_pelt <- extract_cpts(RegimeChange::pelt(v3_ex, type = "both", penalty = "BIC", min_segment = 6L))
cpts_v3_cusum <- extract_cpts(RegimeChange::cusum(v3_ex, type = "mean", threshold = 4, mode = "offline"))

ex_df <- rbind(
  data.frame(panel = "Original Glucose Y(t) [mg/dL]", timestamp = ts_y, value = y_ex),
  data.frame(panel = "Velocity V_k3 (15 min) [mg/dL/min]", timestamp = ts_v3, value = v3_ex)
)
ex_df$panel <- factor(ex_df$panel, levels = c("Original Glucose Y(t) [mg/dL]", "Velocity V_k3 (15 min) [mg/dL/min]"))

cpt_df <- rbind(
  if (length(cpts_y_pelt)) data.frame(panel = "Original Glucose Y(t) [mg/dL]", timestamp = ts_y[cpts_y_pelt], method = "PELT (both, BIC)"),
  if (length(cpts_y_cusum)) data.frame(panel = "Original Glucose Y(t) [mg/dL]", timestamp = ts_y[cpts_y_cusum], method = "CUSUM (mean, t=4)"),
  if (length(cpts_v3_pelt)) data.frame(panel = "Velocity V_k3 (15 min) [mg/dL/min]", timestamp = ts_v3[cpts_v3_pelt], method = "PELT (both, BIC)"),
  if (length(cpts_v3_cusum)) data.frame(panel = "Velocity V_k3 (15 min) [mg/dL/min]", timestamp = ts_v3[cpts_v3_cusum], method = "CUSUM (mean, t=4)")
)
if (!is.null(cpt_df) && nrow(cpt_df)) {
  cpt_df$panel <- factor(cpt_df$panel, levels = levels(ex_df$panel))
}

p_ex <- ggplot(ex_df, aes(x = timestamp, y = value)) +
  geom_line(color = "black", linewidth = 0.7) +
  {
    if (!is.null(cpt_df) && nrow(cpt_df)) {
      geom_vline(data = cpt_df, aes(xintercept = timestamp, color = method, linetype = method), linewidth = 0.65, alpha = 0.85)
    }
  } +
  facet_wrap(~panel, ncol = 1L, scales = "free_y") +
  scale_color_manual(values = c("PELT (both, BIC)" = "#d95f02", "CUSUM (mean, t=4)" = "#7570b3"), name = "Changepoints") +
  scale_linetype_manual(values = c("PELT (both, BIC)" = "dashed", "CUSUM (mean, t=4)" = "dotted"), name = "Changepoints") +
  labs(
    title = sprintf("24-Hour Example (Participant %s, Stage-1 Train): PELT vs. CUSUM Changepoints", ex_win$participant_id[1L]),
    subtitle = "RegimeChange::pelt(type='both', penalty='BIC', min_segment=6) vs. RegimeChange::cusum(type='mean', threshold=4)",
    x = "Timestamp (UTC)",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))

ggsave(
  file.path(out_dir, "example_patient_changepoints.png"),
  p_ex,
  width = 12,
  height = 6.8,
  dpi = 300,
  bg = "white"
)

cat(sprintf(
  "Completed RegimeChange CUSUM + PELT exploration across %d contiguous segments (%.1f patient-days) in %.2fs\n\n",
  length(segs), total_days, elapsed
))
print(sum_df, row.names = FALSE)
