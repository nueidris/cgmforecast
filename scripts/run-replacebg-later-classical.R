# Run from the package root. Evaluate only the frozen 30-minute selections.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
library(data.table)
library(ggplot2)
setDTthreads(4L)

out <- "outputs/replacebg-later-classical"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
frozen <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")
cfg <- frozen$config
setar_cfg <- yaml::read_yaml("configs/replacebg-setar-v2.yml")
source_cfg <- yaml::read_yaml("configs/replacebg.yml")
models <- data.table(
  model = c("Softplus-AR(8)", "Softplus-ARX(8)", "Softplus-ARMA(8,2)",
            "Softplus-ARMAX(8,1)", "SETAR(3,3)", "SETARX(8,3)"),
  family = rep(c("ar", "arma", "setar"), each = 2),
  bolus = rep(c(FALSE, TRUE), 3), p = c(8L, 8L, 8L, 8L, 3L, 8L),
  q = c(0L, 0L, 2L, 1L, 0L, 0L)
)
profiles <- rbindlist(lapply(c("ar", "arma"), function(family) {
  fread(file.path("outputs/replacebg-v2-classical", paste0(family, "_profiles.csv")))[
    , .(model, scale)]
}))
models[profiles, scale := i.scale, on = "model"]
stopifnot(all(is.finite(models[family != "setar", scale])))
fwrite(models, file.path(out, "selection.csv"))

train <- as.data.table(copy(frozen$data))
train[, analysis_partition := "train"]
train <- assign_cgm_segments(train)
cutoffs <- train[, .(start = min(timestamp), last_training = max(timestamp)),
                 by = participant_id]
raw <- extract_replacebg_training(
  "../data/raw/Replace-BG Dataset.zip", "../data/raw/train.parquet",
  participant_ids = cutoffs$participant_id,
  expected_source_sha256 = source_cfg$source_sha256,
  history_steps = cfg$insulin_history_steps
)
series <- as.data.table(standardize_cgm(raw))
cutoffs[series[, .(first = min(timestamp)), by = participant_id],
        first := i.first, on = "participant_id"]
cutoffs[, end := first + (floor(as.numeric(difftime(start, first, units = "days")) /
                                 cfg$window_step_days) * cfg$window_step_days +
                           cfg$window_days) * 86400]
stopifnot(all(cutoffs$last_training < cutoffs$end))
check <- series[cutoffs, on = "participant_id"][timestamp >= start & timestamp < end]
stopifnot(nrow(check) == nrow(train))
check <- check[train, on = .(participant_id, timestamp)]
stopifnot(identical(check$glucose_mg_dl, check$i.glucose_mg_dl),
          identical(check$rapid_insulin_observed, check$i.rapid_insulin_observed))

post_columns <- setdiff(names(train), "analysis_partition")
test <- series[cutoffs, on = "participant_id"][timestamp >= end, ..post_columns]
setorder(test, dataset, participant_id, timestamp)
test[, analysis_partition := "train"]
test <- assign_cgm_segments(test)
horizons <- c(3L, 6L)
width <- cfg$insulin_history_steps
max_order <- max(cfg$orders)

paired_origins <- function(data, stride) {
  eligible_origin_rows(data, max(width, max_order), width, stride,
                       "train", max(horizons))
}
test_rows <- paired_origins(test, cfg$stride_steps)
train_rows <- paired_origins(train, 1L)
stopifnot(length(test_rows) == 112881L, uniqueN(test$participant_id[test_rows]) == 16L)
origin_info <- test[test_rows, .(participant_id, origin_time = timestamp,
                                 origin_glucose = glucose_mg_dl)]
origins <- origin_info[rep(seq_len(.N), each = length(horizons))]
origins[, horizon_steps := rep(horizons, times = length(test_rows))]
origins[, target_row := rep(test_rows, each = length(horizons)) + horizon_steps]
origins[, `:=`(observed = test$glucose_mg_dl[target_row],
               target_time = test$timestamp[target_row])]
origins[, target_row := NULL]
counts <- test[, .(readings = .N, known_bolus = sum(rapid_insulin_observed)), by = participant_id]
counts[origin_info[, .(origins = .N), by = participant_id], origins := i.origins,
       on = "participant_id"]
fwrite(merge(cutoffs, counts, by = "participant_id"), file.path(out, "sample.csv"))

train_index <- lfo_index(train, cfg$block_steps)
test_index <- lfo_index(test, cfg$block_steps)
train_design <- lfo_bolus_design(train_index, conditional_ar_design(train_index, max_order), width)
test_design <- lfo_bolus_design(test_index, conditional_ar_design(test_index, max_order), width)
history <- matrix(test$glucose_mg_dl[outer(test_rows, 0:(max_order - 1L), "-")],
                  nrow = length(test_rows))
doses <- matrix(test$rapid_insulin_units[outer(test_rows, 0:(width - 1L), "-")],
                nrow = length(test_rows))
scenario <- bolus_spline_scenario(doses, max(horizons))
actual <- matrix(origins$observed, ncol = length(horizons), byrow = TRUE)
levels <- c(0.5, 0.8, 0.95)
segment <- function(d) cumsum(c(TRUE, diff(d$row) != 1L))
flat <- function(x) as.vector(t(x))

score_one <- function(spec) {
  message("Fitting and scoring ", spec$model)
  order <- spec$p
  scale <- spec$scale
  xreg <- if (spec$bolus) train_design$xreg else NULL
  future <- if (spec$bolus) scenario else NULL
  lags <- train_design$lags[, seq_len(order), drop = FALSE]
  if (spec$family == "ar") {
    fit <- fit_transformed_gaussian_ar(
      train_design$response, lags, xreg, transformation = "softplus", scale = scale
    )
    fc <- forecast_gaussian_ar(
      fit, transform_glucose(history[, seq_len(order), drop = FALSE], "softplus", scale),
      horizons, future_xreg = future
    )
  } else if (spec$family == "arma") {
    z <- function(y) transform_glucose(y, "softplus", scale)
    fit <- fit_gaussian_arma(z(train_design$response), z(lags),
                           segment = segment(train_design), xreg = xreg, q = spec$q)
    innovations <- gaussian_arma_innovations(
      fit, z(test_design$response), z(test_design$lags[, seq_len(order), drop = FALSE]),
      segment = segment(test_design), xreg = if (spec$bolus) test_design$xreg
    )
    lookup <- matrix(match(outer(test_rows, seq_len(spec$q) - 1L, "-"),
                           test_design$row), nrow = length(test_rows))
    valid <- lookup[, 1L] - lookup == rep(seq_len(spec$q) - 1L, each = length(test_rows))
    lookup[is.na(valid) | !valid] <- NA_integer_
    state <- matrix(innovations[lookup], nrow = length(test_rows))
    state[is.na(lookup)] <- 0
    fc <- forecast_gaussian_arma(fit, z(history[, seq_len(order), drop = FALSE]),
                                 state, horizons, future_xreg = future)
  } else {
    fit <- fit_velocity_setar(train_design$response, train_design$lags,
                              orders = c(order, 3L), xreg = xreg,
                              thresholds = setar_cfg$thresholds)
    fc <- forecast_velocity_setar(
      fit, history[, seq_len(max(4L, order)), drop = FALSE], horizons,
      future_xreg = future, observed = actual, nsim = setar_cfg$draws,
      seed = setar_cfg$seed, levels = levels
    )
    stopifnot(!fc$divergent)
  }
  stopifnot(fit$eligible)
  scores <- if (spec$family == "setar") fc$scores else
    score_transformed_gaussian(origins$observed, flat(fc$mean), flat(fc$variance),
                               "softplus", scale, levels)
  saveRDS(list(specification = spec, fit = fit, forecast = fc),
          file.path(out, paste0(spec$model, ".rds")))
  cbind(model = spec$model, origins, predicted = origins$observed + scores$me,
        as.data.table(scores)[, setdiff(names(scores), c("origin_index", "horizon_steps")),
                              with = FALSE])
}

train_target <- data.table(
  origin_id = rep(seq_along(train_rows), each = length(horizons)),
  horizon_steps = rep(horizons, times = length(train_rows))
)
train_target[, target_glucose_mg_dl :=
  train$glucose_mg_dl[rep(train_rows, each = length(horizons)) + horizon_steps]]
base <- fit_baseline(data.frame(origin_id = seq_along(train_rows),
                               glucose_lag_0 = train$glucose_mg_dl[train_rows]),
                     train_target, "persistence")
base_fc <- predict_baseline(base, data.frame(origin_id = seq_along(test_rows),
                                            glucose_lag_0 = test$glucose_mg_dl[test_rows]),
                            horizons)
bs <- score_gaussian(origins$observed, base_fc$mean, base_fc$variance, levels)
saveRDS(list(fit = base, forecast = base_fc), file.path(out, "Persistencia.rds"))
scores <- rbindlist(c(list(cbind(model = "Persistência", origins,
                                predicted = base_fc$mean, bs)),
                     lapply(seq_len(nrow(models)), function(i) score_one(models[i]))),
                    use.names = TRUE, fill = TRUE)
stopifnot(all(is.finite(scores$nlpd)), all(is.finite(scores$pit)),
          all(scores[, .N, by = .(model, horizon_steps)]$N == length(test_rows)))

summarize <- function(s, by) {
  vars <- c("nlpd", "me", "mae", "mse", "gmse", "brier_low", "brier_high",
            paste0("picp_", c(50, 80, 95)), paste0("mpiw_", c(50, 80, 95)))
  result <- s[, c(list(n = .N), lapply(.SD, mean)), by = by, .SDcols = vars]
  result[, rmse := sqrt(mse)]
  result
}
micro <- summarize(scores, c("model", "horizon_steps"))
patient <- summarize(scores, c("model", "horizon_steps", "participant_id"))
macro <- patient[, lapply(.SD, mean), by = .(model, horizon_steps),
                 .SDcols = setdiff(names(patient), c("model", "horizon_steps", "participant_id"))]
for (a in list(micro, macro, patient)) {
  key <- intersect(c("horizon_steps", "participant_id"), names(a))
  a[a[model == "Persistência"], delta_nlpd := nlpd - i.nlpd, on = key]
}
fwrite(micro, file.path(out, "metrics-micro.csv"))
fwrite(macro, file.path(out, "metrics-macro.csv"))
fwrite(patient, file.path(out, "metrics-participant.csv"))
saveRDS(list(models = models, origins = origins, scores = scores, cutoffs = cutoffs,
             test_counts = counts, horizons = horizons, simulation = setar_cfg,
             session = sessionInfo()), file.path(out, "evaluation.rds"))

scores[, modelo := factor(model, levels = c("Persistência", models$model))]
scores[, horizonte := factor(horizon_steps, horizons, paste(5 * horizons, "min"))]
tema <- theme_linedraw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey94"),
        strip.text = element_text(colour = "black"))
ggsave(file.path(out, "pit.pdf"),
       ggplot(scores, aes(pit, after_stat(density))) +
         geom_histogram(breaks = seq(0, 1, 0.1), fill = "#C4E1EB", colour = "#155675") +
         geom_hline(yintercept = 1, linetype = "dashed") +
         facet_grid(modelo ~ horizonte) + labs(x = "PIT", y = "Densidade") +
         tema + theme(strip.text.y = element_text(angle = 0)),
       width = 7.5, height = 8, device = cairo_pdf)
ggsave(file.path(out, "nlpd.pdf"),
       ggplot(micro, aes(delta_nlpd, reorder(model, -delta_nlpd))) +
         geom_vline(xintercept = 0, linetype = "dashed") +
         geom_point(colour = "#155675") + facet_wrap(~ paste(5 * horizon_steps, "min")) +
         labs(x = "Diferença de NLPD em relação à persistência", y = NULL) + tema,
       width = 7.5, height = 3.4, device = cairo_pdf)
intervals <- melt(micro, id.vars = c("model", "horizon_steps"),
                  measure.vars = patterns("^picp_", "^mpiw_"),
                  value.name = c("coverage", "width"))
intervals[, nivel := as.numeric(c("50", "80", "95")[variable])]
ggsave(file.path(out, "intervalos.pdf"),
       ggplot(intervals, aes(width, coverage * 100, colour = model, shape = factor(nivel))) +
         geom_hline(yintercept = c(50, 80, 95), linetype = "dashed", colour = "grey60") +
         geom_point(size = 2) + facet_wrap(~ paste(5 * horizon_steps, "min")) +
         labs(x = "Largura média (mg/dL)", y = "Cobertura (%)",
              colour = "Modelo", shape = "Nível nominal (%)") + tema,
       width = 8.2, height = 4.5, device = cairo_pdf)
print(micro[order(horizon_steps, nlpd), .(model, horizon_steps, n, nlpd, rmse, gmse)])
