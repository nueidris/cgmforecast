# Run from the package root, after the classical and AR-HMM temporal tests.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
library(data.table)
library(ggplot2)
setDTthreads(4L)

classical_dir <- "outputs/replacebg-later-classical"
arhmm_dir <- "outputs/replacebg-arhmm-later-test"
base_out <- "outputs/replacebg-later-regimes"
out <- file.path(base_out, "limiares-05-2")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(!length(args) || identical(args, "--reuse-scores"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
classical <- readRDS(file.path(classical_dir, "evaluation.rds"))
pred <- classical$scores[horizon_steps == 6L & model != "Persistência",
                        .(participant_id, origin_time, target_time, observed, predicted, model, nlpd, gmse, mse)]
models <- unique(pred$model)
rm(classical)

arhmm <- as.data.table(readRDS(file.path(arhmm_dir, "scores.rds")))[
  horizon_steps == 6L, .(participant_id, origin_time, target_time = origin_time + 1800,
                         observed, predicted, nlpd, gmse, mse, model = "Softplus-AR-HMM(9,4)")]
keys <- c("participant_id", "origin_time", "target_time", "observed")
stopifnot(length(models) == 6L, fsetequal(pred[model == models[1L], ..keys], arhmm[, ..keys]))
pred <- rbindlist(list(pred, arhmm), use.names = TRUE)
stopifnot(all(pred[, .N, by = keys]$N == 7L), all(is.finite(pred$predicted)))

cutoffs <- fread(file.path(classical_dir, "sample.csv"), colClasses = c(participant_id = "character"))
cutoffs[, end := as.POSIXct(end, tz = "UTC")]
source_cfg <- yaml::read_yaml("configs/replacebg.yml")
raw <- extract_replacebg_training(
  "../data/raw/Replace-BG Dataset.zip", "../data/raw/train.parquet",
  participant_ids = cutoffs$participant_id,
  expected_source_sha256 = source_cfg$source_sha256
)
series <- as.data.table(standardize_cgm(raw))
series[cutoffs, end := i.end, on = "participant_id"]
post <- assign_cgm_segments(series[timestamp >= end])
post[, analysis_partition := "train"]
series <- post
series <- series[!is.na(segment_id), .(participant_id, segment_id, timestamp, glucose_mg_dl)]
setorder(series, participant_id, timestamp)
series[, velocity := (glucose_mg_dl - shift(glucose_mg_dl, 3L)) / 15,
       by = segment_id]
observed <- series[, .(participant_id, target_time = timestamp, observed = glucose_mg_dl)]
stopifnot(nrow(arhmm[!observed, on = .(participant_id, target_time, observed)]) == 0L)

# Fix the window rules before inspecting any forecast errors.
regimes <- c("Estável", "Subida com início de hiper", "Queda com início de hipo", "Inversão")
target_keys <- unique(pred[, .(participant_id, target_time)])
series[, has_forecast := FALSE]
series[target_keys, has_forecast := TRUE, on = .(participant_id, timestamp = target_time)]
series[, row := .I]
before <- 30L
after <- 6L
span <- before + after + 1L

candidates <- series[, {
  y <- glucose_mg_dl
  v <- velocity
  lead_y <- shift(y, type = "lead")
  lag_y <- shift(y)
  lead_v <- shift(v, 3L, type = "lead")
  lag_v <- shift(v, 3L)
  mid <- seq_len(.N)
  csum <- c(0L, cumsum(has_forecast))
  eligible <- which(mid > before + 3L & mid + after <= .N)
  eligible <- eligible[csum[eligible + after + 1L] - csum[eligible - before] >= 8L]
  stable <- eligible[frollsum(as.integer(abs(v) >= 0.5), 7L, align = "center")[eligible] == 0 &
                    frollsum(as.integer(y < 70 | y > 180), 7L, align = "center")[eligible] == 0 &
                    frollsum(abs(y - lag_y), 6L, align = "left")[eligible - 2L] <= 18]
  hyper <- which(lag_y <= 180 & y > 180 & lead_y > 180 & v > 1)
  hypo <- which(lag_y >= 70 & y < 70 & lead_y < 70 & v < -1)
  before_turn <- shift(v, 1L)
  after_turn <- shift(v, 2L, type = "lead")
  peak <- y >= lag_y & y >= lead_y & lag_v >= 1 & lead_v <= -1 &
    before_turn > 2 & after_turn < -2
  trough <- y <= lag_y & y <= lead_y & lag_v <= -1 & lead_v >= 1 &
    before_turn < -2 & after_turn > 2
  inversion <- which(peak | trough)
  rbindlist(Map(function(idx, label) {
    take <- intersect(eligible, idx)
    if (!length(take)) return(NULL)
    data.table(row = row[take], timestamp = timestamp[take], regime = label,
               velocity_before_turn = if (label == "Inversão") before_turn[take] else NA_real_,
               velocity_after_turn = if (label == "Inversão") after_turn[take] else NA_real_)
  }, list(stable, hyper, hypo, inversion), regimes))
}, by = participant_id]
stopifnot(setequal(candidates$regime, regimes))
# Use the shared test origins. Require the defining event inside the forecast.
# Rank origin-model pairs by their mean loss across the six marginal targets.
losses <- pred[, lapply(.SD, mean), by = .(participant_id, origin_time),
               .SDcols = c("nlpd", "gmse", "mse")]
pairs <- candidates[rep(seq_len(.N), each = 6L)]
pairs[, origin_time := timestamp - rep(seq_len(6L) * 300, times = nrow(candidates))]
pairs <- losses[pairs, on = .(participant_id, origin_time), nomatch = 0L]
pairs[, event_delay := as.numeric(difftime(timestamp, origin_time, units = "mins"))]
origin_velocity <- series[, .(participant_id, origin_time = timestamp, origin_velocity = velocity)]
pairs[origin_velocity, origin_velocity := i.origin_velocity, on = .(participant_id, origin_time)]
pairs <- pairs[
  (!regime %in% regimes[2:3]) |
    (regime == regimes[2L] & origin_velocity > 2) |
    (regime == regimes[3L] & origin_velocity < -2)
]

stable_origins <- series[, {
  y <- glucose_mg_dl
  v <- velocity
  stable <- which(
    frollsum(as.integer(abs(v) >= 0.5 | y < 70 | y > 180), 7L, align = "left") == 0 &
    frollsum(abs(shift(y, type = "lead") - y), 6L, align = "left") <= 18
  )
  .(origin_time = timestamp[stable])
}, by = .(participant_id, segment_id)]
pairs <- rbindlist(list(
  pairs[regime != "Estável"],
  pairs[regime == "Estável"][stable_origins, on = .(participant_id, origin_time),
                               nomatch = 0L][, names(pairs), with = FALSE]
), use.names = TRUE)
stopifnot(setequal(pairs$regime, regimes))

cfg <- readRDS("outputs/replacebg-cohort-v2/cohort_v2_frozen.rds")$config
setar_cfg <- yaml::read_yaml("configs/replacebg-setar-v2.yml")
horizons <- 1:6
fits <- setNames(lapply(models, function(model) {
  readRDS(file.path(classical_dir, paste0(model, ".rds")))
}), models)
arhmm_fit <- readRDS(file.path(arhmm_dir, "fit.rds"))
draws <- arhmm_fit$fit$draws
hmm_scale <- arhmm_fit$specification$scale
arhmm_model <- "Softplus-AR-HMM(9,4)"

# Compute each marginal score on the frozen fits, sharing the same six targets.
candidate_origins <- unique(pairs[, .(participant_id, origin_time)])
print(pairs[, .(origens = uniqueN(paste(participant_id, origin_time))), by = regime])
fwrite(pairs[, .(participant_id, regime, origin_time, reference_time = timestamp,
                 event_delay, origin_velocity, velocity_before_turn, velocity_after_turn)],
       file.path(out, "candidatos-trajetoria.csv"))
setDTthreads(1L)
contiguous_design <- function(d) cumsum(c(TRUE, diff(d$row) != 1L))
score_paths <- function(id) {
  person <- post[participant_id == id]
  times <- sort(candidate_origins[participant_id == id, origin_time])
  index <- lfo_index(person, as.integer(cfg$block_steps))
  origin <- match(times, index$timestamp)
  stopifnot(!anyNA(origin))
  n <- length(origin)
  stopifnot(all(index$segment_id[origin - 24L] == index$segment_id[origin]),
            all(index$segment_id[origin + 6L] == index$segment_id[origin]))
  actual <- matrix(index$glucose_mg_dl[outer(origin, horizons, "+")], nrow = n)
  history <- matrix(index$glucose_mg_dl[outer(origin, 0:11, "-")], nrow = n)
  width <- cfg$insulin_history_steps
  doses <- matrix(index$rapid_insulin_units[outer(origin, 0:(width - 1L), "-")], nrow = n)
  scenario <- bolus_spline_scenario(doses, max(horizons))
  design <- conditional_ar_design(index, max(cfg$orders))
  paired <- lfo_bolus_design(index, design, width)
  terms <- c("nlpd", "gmse", "mse")
  message("Pontuando ", id, " (", n, " origens)")
  model_losses <- lapply(fits, function(entry) {
    spec <- entry$specification
    p <- spec$p
    fit <- entry$fit
    xreg <- if (spec$bolus) scenario else NULL
    if (spec$family == "setar") {
      fc <- forecast_velocity_setar(fit, history, horizons, future_xreg = xreg,
        observed = actual, nsim = setar_cfg$draws, seed = setar_cfg$seed, levels = numeric(0))
      stopifnot(!fc$divergent)
      return(as.data.table(fc$scores)[, lapply(.SD, sum), by = origin_index, .SDcols = terms])
    }
    z <- function(y) transform_glucose(y, "softplus", spec$scale)
    hist_z <- z(history[, seq_len(p), drop = FALSE])
    if (spec$family == "arma") {
      usable <- which(paired$row <= max(origin))
      innovations <- gaussian_arma_innovations(
        fit, z(paired$response[usable]), z(paired$lags[usable, seq_len(p), drop = FALSE]),
        segment = contiguous_design(paired)[usable],
        xreg = if (spec$bolus) paired$xreg[usable, , drop = FALSE]
      )
      offsets <- seq_len(spec$q) - 1L
      lookup <- matrix(match(outer(origin, offsets, "-"), paired$row[usable]), nrow = n)
      valid <- !is.na(lookup) & !is.na(lookup[, 1L]) &
        lookup[, 1L] - lookup == rep(offsets, each = n)
      state <- matrix(0, nrow = n, ncol = spec$q)
      state[valid] <- innovations[lookup[valid]]
      fc <- forecast_gaussian_arma(fit, hist_z, state, horizons, future_xreg = xreg)
    } else {
      fc <- forecast_gaussian_ar(fit, hist_z, horizons, future_xreg = xreg)
    }
    y <- as.numeric(actual)
    mu <- as.numeric(fc$mean)
    sd <- sqrt(as.numeric(fc$variance))
    error <- softplus_gaussian_mean_vec(mu, sd, spec$scale) - y
    negative_log_density <- -dnorm(z(y), mu, sd, log = TRUE) -
      glucose_log_jacobian(y, "softplus", spec$scale)
    data.table(origin_index = seq_len(n),
               nlpd = rowSums(matrix(negative_log_density, nrow = n)),
               gmse = rowSums(matrix(glucose_squared_error(y, error), nrow = n)),
               mse = rowSums(matrix(error^2, nrow = n)))
  })
  p <- arhmm_fit$specification$order
  z <- function(y) transform_glucose(y, "softplus", hmm_scale)
  y <- z(design$response)
  x <- z(design$lags[, seq_len(p), drop = FALSE])
  segment <- contiguous_design(design)
  lookup <- match(origin, design$row)
  stopifnot(!anyNA(lookup))
  tail <- NULL
  rows <- seq_len(max(lookup))
  batches <- split(rows, (rows - 1L) %/% 4096L)
  model_losses[[arhmm_model]] <- rbindlist(lapply(batches, function(batch) {
    idx <- which(lookup >= batch[1L] & lookup <= batch[length(batch)])
    f <- filter_arhmm_draws_fp64(
      y, x, segment, batch, draws, eval_rows = lookup[idx], init_tail = tail
    )
    tail <<- f$tail
    if (!length(idx)) return(NULL)
    fc <- forecast_weighted_bayesian_arhmm(
      draws, history = history[idx, , drop = FALSE], filt_probs = f$eval_filt_probs,
      horizons = horizons, observed = actual[idx, , drop = FALSE],
      transformation = "softplus", scale = hmm_scale, levels = 0.8
    )
    stopifnot(!fc$divergent)
    as.data.table(fc$scores)[, lapply(.SD, sum), by = .(origin_index = idx[origin_index]),
                            .SDcols = terms]
  }))
  all_losses <- rbindlist(model_losses, idcol = "model")
  stopifnot(nrow(all_losses) == 7L * n,
            all(is.finite(as.matrix(all_losses[, ..terms]))))
  all_losses[, (terms) := lapply(.SD, function(x) x / length(horizons)), .SDcols = terms]
  all_losses[, `:=`(participant_id = id, origin_time = times[origin_index], origin_index = NULL)]
  message("Trajetórias pontuadas para ", id, ": ", n)
  all_losses
}
if (identical(args, "--reuse-scores")) {
  saved <- fread(file.path(base_out, "perdas-trajetoria-candidatas.csv"),
                 colClasses = c(participant_id = "character"))
  full_losses <- saved[candidate_origins, on = .(participant_id, origin_time),
                       nomatch = 0L, allow.cartesian = TRUE]
  stopifnot(all(full_losses[, .N, by = .(participant_id, origin_time)]$N == 7L),
            uniqueN(full_losses, by = c("participant_id", "origin_time", "model")) ==
              nrow(full_losses))
} else {
  ids <- candidate_origins[, .N, by = participant_id][order(-N), participant_id]
  scored <- parallel::mclapply(ids, score_paths, mc.cores = 6L, mc.preschedule = FALSE)
  stopifnot(all(vapply(scored, is.data.table, logical(1))))
  full_losses <- rbindlist(scored)
}
stopifnot(nrow(full_losses) == 7L * nrow(candidate_origins))
fwrite(full_losses, file.path(out, "perdas-trajetoria-candidatas.csv"))
pairs[, c("nlpd", "gmse", "mse") := NULL]
pairs <- full_losses[pairs, on = .(participant_id, origin_time), nomatch = 0L, allow.cartesian = TRUE]


for (metric in c("nlpd", "gmse", "mse")) {
  ranked <- copy(pairs)
  ranked[, criterion := get(metric)]
  setorder(ranked, criterion, participant_id, origin_time, model, event_delay)
  chosen <- ranked[, .SD[1L], by = regime]
  chosen[, regime := factor(regime, levels = regimes)]
  setorder(chosen, regime)
  prefix <- file.path(out, paste0("previsoes-trajetoria-regimes-", metric))
  fwrite(chosen[, .(participant_id, regime, origin_time, reference_time = timestamp,
                    event_delay, origin_velocity, velocity_before_turn, velocity_after_turn,
                    model, criterion, nlpd, gmse, mse)],
         paste0(prefix, "-origens.csv"))
  panels <- lapply(seq_len(nrow(chosen)), function(i) {
    event <- chosen[i]
    person <- post[participant_id == event$participant_id & timestamp <= event$origin_time + 1800]
    index <- lfo_index(person, as.integer(cfg$block_steps))
    origin <- match(event$origin_time, index$timestamp)
    future <- origin + 0:6
    shown <- origin + (-24L:6L)
    stopifnot(!is.na(origin), min(shown) >= 1L,
              all(index$segment_id[shown] == index$segment_id[origin]),
              all(diff(as.numeric(index$timestamp[shown])) == 300))
    actual <- index$glucose_mg_dl[future]
    history <- matrix(index$glucose_mg_dl[origin - 0:11], nrow = 1L)
    doses <- matrix(index$rapid_insulin_units[origin - (seq_len(cfg$insulin_history_steps) - 1L)],
                    nrow = 1L)
    scenario <- bolus_spline_scenario(doses, max(horizons))
    design <- conditional_ar_design(index, max(cfg$orders))
    bolus_design <- lfo_bolus_design(index, design, cfg$insulin_history_steps)
    contiguous_design <- function(d) cumsum(c(TRUE, diff(d$row) != 1L))

    predictions <- lapply(fits, function(entry) {
      spec <- entry$specification
      p <- spec$p
      fit <- entry$fit
      xreg <- if (spec$bolus) scenario else NULL
      if (spec$family == "setar") {
        fc <- forecast_velocity_setar(fit, history, horizons, future_xreg = xreg,
                                      nsim = setar_cfg$draws, seed = setar_cfg$seed)
        stopifnot(!fc$divergent)
        return(as.numeric(fc$mean))
      }
      z <- function(y) transform_glucose(y, "softplus", spec$scale)
      hist_z <- z(history[, seq_len(p), drop = FALSE])
      if (spec$family == "arma") {
        # Match the paired transition design and zero presample innovations used in testing.
        d <- bolus_design
        usable <- which(d$row <= origin)
        innov <- gaussian_arma_innovations(
          fit, z(d$response[usable]), z(d$lags[usable, seq_len(p), drop = FALSE]),
          segment = contiguous_design(d)[usable],
          xreg = if (spec$bolus) d$xreg[usable, , drop = FALSE]
        )
        offsets <- seq_len(spec$q) - 1L
        lookup <- match(origin - offsets, d$row[usable])
        valid <- !is.na(lookup) & !is.na(lookup[1L]) & lookup[1L] - lookup == offsets
        state <- matrix(0, nrow = 1L, ncol = spec$q)
        state[valid] <- innov[lookup[valid]]
        fc <- forecast_gaussian_arma(fit, hist_z, state, horizons, future_xreg = xreg)
      } else {
        fc <- forecast_gaussian_ar(fit, hist_z, horizons, future_xreg = xreg)
      }
      as.numeric(transformed_gaussian_mean(fc$mean, fc$variance, "softplus", spec$scale))
    })

    # Reset the latent chain at the start of the recording segment and filter through t.
    segment <- contiguous_design(design)
    at <- match(origin, design$row)
    filter_rows <- which(segment == segment[at] & design$row <= origin)
    p <- arhmm_fit$specification$order
    filtered <- filter_arhmm_draws_fp64(
      transform_glucose(design$response, "softplus", hmm_scale),
      transform_glucose(design$lags[, seq_len(p), drop = FALSE], "softplus", hmm_scale),
      segment, filter_rows, draws, eval_rows = at
    )
    fc <- forecast_weighted_bayesian_arhmm(
      draws, history = history, filt_probs = filtered$eval_filt_probs,
      horizons = horizons, transformation = "softplus", scale = hmm_scale
    )
    stopifnot(!fc$divergent)
    predictions[[arhmm_model]] <- as.numeric(fc$mean)
    list(
      curves = rbindlist(lapply(names(predictions), function(model) {
        data.table(regime = event$regime, minutes = 5 * 0:6, model = model,
                   predicted = c(actual[1L], predictions[[model]]))
      })),
      truth = data.table(regime = event$regime, minutes = 5 * (-24:6),
                         glucose_mg_dl = index$glucose_mg_dl[shown]),
      reference = data.table(regime = event$regime,
                             reference_min = as.numeric(difftime(event$timestamp,
                                                                event$origin_time, units = "mins")))
    )
  })
  curves <- rbindlist(lapply(panels, `[[`, "curves"))
  truth <- rbindlist(lapply(panels, `[[`, "truth"))
  refs <- rbindlist(lapply(panels, `[[`, "reference"))
  stopifnot(nrow(curves) == 4L * 7L * 7L, all(is.finite(curves$predicted)))
  fwrite(curves, paste0(prefix, "-trajetorias.csv"))
  fwrite(truth, paste0(prefix, "-observado.csv"))

  model_levels <- c(models, arhmm_model)
  class_labels <- c("AR", "ARX", "ARMA", "ARMAX", "SETAR", "SETARX", "AR-HMM")
  curves[, model := factor(model, levels = model_levels, labels = class_labels)]
  legend_levels <- c("CGM observado", class_labels)
  bounds <- data.table(regime = factor(regimes[2:3], levels = regimes), y = c(180, 70))
  colours <- c("#0072B2", "#56B4E9", "#009E73", "#7463AB", "#D55E00", "#B76D00", "#AD386B")
  g <- ggplot(curves, aes(minutes, predicted, colour = model, linetype = model)) +
    geom_hline(data = bounds, aes(yintercept = y),
               colour = "grey60", linewidth = 0.35, linetype = "dashed") +
    geom_vline(xintercept = 0, colour = "grey35", linewidth = 0.45, linetype = "dashed") +
    geom_vline(data = refs, aes(xintercept = reference_min),
               colour = "grey65", linewidth = 0.35, linetype = "dotted") +
    geom_line(linewidth = 0.62) +
    geom_point(data = curves[minutes > 0], size = 1.35) +
    geom_line(data = truth[minutes <= 0], aes(minutes, glucose_mg_dl,
                                              colour = "CGM observado", linetype = "CGM observado"),
              inherit.aes = FALSE, linewidth = 0.92) +
    geom_line(data = truth[minutes >= 0], aes(minutes, glucose_mg_dl),
              inherit.aes = FALSE, colour = "black", linetype = "dashed",
              linewidth = 0.92, show.legend = FALSE) +
    facet_wrap(vars(regime), ncol = 1) +
    scale_y_continuous(breaks = seq(50, 300, 50), expand = expansion(mult = 0)) +
    expand_limits(y = c(50, 300)) +
    scale_x_continuous(breaks = seq(-120, 30, 30)) +
    scale_colour_manual(values = c("CGM observado" = "black", setNames(colours, class_labels)),
                        breaks = legend_levels) +
    scale_linetype_manual(values = c("CGM observado" = "solid",
                                      setNames(c("solid", "dashed", "longdash", "dotdash",
                                                 "twodash", "dotted", "solid"), class_labels)),
                            breaks = legend_levels) +
    labs(x = "Minutos após a origem da previsão", y = "Glicose (mg/dL)",
         colour = NULL, linetype = NULL) +
    guides(colour = guide_legend(ncol = 1)) +
    theme_linedraw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey90", linewidth = 0.25),
          legend.position = "right",
          strip.background = element_rect(fill = "grey94", colour = "black"),
          strip.text = element_text(colour = "black"))
  ggsave(paste0(prefix, ".pdf"), g, width = 8.5, height = 9.2,
         device = cairo_pdf)
  ggsave(paste0(prefix, ".png"), g, width = 8.5, height = 9.2,
         dpi = 180)
  print(chosen[, .(metrica = metric, participant_id, regime, origin_time, timestamp, model, criterion)])
}
