Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
suppressPackageStartupMessages(library(ggplot2))

out_dir <- "outputs/plots"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

frozen <- targets::tar_read(replacebg_replication_frozen)
repl <- targets::tar_read(replacebg_replication_config)
arma_cfg <- yaml::read_yaml("configs/replacebg-bayesian-arma.yml")
ar_cfg <- yaml::read_yaml("configs/replacebg-bayesian-ar.yml")
setar_cfg <- yaml::read_yaml("configs/replacebg-bayesian-setar.yml")

prepared <- prepare_gaussian_lfo(
  data = frozen$full$data,
  max_order = max(repl$orders),
  block_steps = 72L,
  insulin_history_steps = repl$insulin_history_steps,
  stride_steps = repl$stride_steps,
  bolus_spline = TRUE
)
ctx <- prepare_lfo_innovation_context(prepared, max_ma_order = 2L)
st1 <- ctx$stages[[1L]]
d <- ctx$design
tr1 <- which(st1$train)
rows1 <- st1$rows
orig1 <- prepared$origins[rows1, ]

# Screen for a daytime (08:00-20:00 UTC) Stage-1 validation window with a clear hypoglycemic event (< 70 mg/dL).
horizons <- c(3L, 6L, 9L, 12L)
n_h <- length(horizons)

daytime_candidates <- split(seq_along(rows1), orig1$participant_id) |>
  purrr::map(\(idx) {
    ts <- orig1$timestamp[idx]
    hrs <- as.integer(format(ts, "%H", tz = "UTC"))
    day_idx <- idx[hrs >= 8L & hrs < 20L]
    if (length(day_idx) < 36L) {
      return(NULL)
    }
    # Evaluate 15-min target glucose (horizon index 1) for hypoglycemia screening.
    t1_rows <- (rows1[day_idx] - 1L) * n_h + 1L
    y_day <- ctx$targets$target_glucose_mg_dl[t1_rows]
    n_hypo <- sum(y_day < 70, na.rm = TRUE)
    if (n_hypo < 3L) {
      return(NULL)
    }
    data.frame(
      participant_id = orig1$participant_id[idx[1L]],
      n_day_origins = length(day_idx),
      n_hypo = n_hypo,
      min_glucose = min(y_day, na.rm = TRUE),
      max_glucose = max(y_day, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }) |>
  purrr::compact() |>
  data.table::rbindlist() |>
  as.data.frame()

if (!nrow(daytime_candidates)) {
  stop("No daytime hypoglycemic window found in Stage 1 validation origins.")
}

# Pick a clear daytime hypoglycemic excursion (min < 65 mg/dL, plenty of daytime origins).
daytime_candidates <- daytime_candidates[
  order(-daytime_candidates$n_hypo, daytime_candidates$min_glucose),
  ,
  drop = FALSE
]
chosen_pid <- daytime_candidates$participant_id[1L]

pid_idx <- which(orig1$participant_id == chosen_pid)
hrs_pid <- as.integer(format(orig1$timestamp[pid_idx], "%H", tz = "UTC"))
day_idx <- pid_idx[hrs_pid >= 8L & hrs_pid < 20L]
# Center up to 54 contiguous daytime origins (~4.5 hours) around the hypoglycemic nadir.
t1_day <- (rows1[day_idx] - 1L) * n_h + 1L
y_day <- ctx$targets$target_glucose_mg_dl[t1_day]
nadir_pos <- which.min(y_day)
win_len <- min(54L, length(day_idx))
start_pos <- max(1L, min(nadir_pos - as.integer(win_len / 2L), length(day_idx) - win_len + 1L))
sel_in_st1 <- day_idx[seq.int(start_pos, start_pos + win_len - 1L)]
sel_rows <- rows1[sel_in_st1]
sel_orig <- orig1[sel_in_st1, ]

target_rows <- as.vector(t(outer((sel_rows - 1L) * n_h, seq_len(n_h), "+")))
obs_mat <- matrix(
  ctx$targets$target_glucose_mg_dl[target_rows],
  nrow = length(sel_rows),
  byrow = TRUE
)
target_ts <- matrix(
  ctx$targets$target_timestamp[target_rows],
  nrow = length(sel_rows),
  byrow = TRUE
)
scen_sel <- st1$scenario[sel_in_st1, , , drop = FALSE]

get_scale <- function(csv_path, model_name) {
  tbl <- as.data.frame(data.table::fread(csv_path))
  val <- tbl$scale[match(model_name, tbl$model)]
  if (!is.finite(val)) stop("Missing scale for ", model_name, " in ", csv_path)
  as.numeric(val)
}

# Exact frozen profiled softplus scales for all 12 Micro-NLPD winners:
sc_ar4 <- get_scale("outputs/replacebg-bayesian-ar/profiles.csv", "Bayes-Softplus-AR(4)")
sc_arx5 <- get_scale("outputs/replacebg-bayesian-ar/profiles.csv", "Bayes-Softplus-ARX(5)")
sc_arma41 <- get_scale("outputs/replacebg-arma/profiles.csv", "Softplus-ARMA(4,1)")
sc_armax51 <- get_scale("outputs/replacebg-arma/profiles.csv", "Softplus-ARMAX(5,1)")
sc_c_setar <- get_scale("outputs/replacebg-setar/profiles.csv", "Softplus-SETAR(2,1,2)")
sc_c_setarx <- get_scale("outputs/replacebg-setar/profiles.csv", "Softplus-SETARX(3,1,2)")
sc_b_setar <- get_scale("outputs/replacebg-bayesian-setar/profiles.csv", "Bayes-Softplus-SETAR(3,3,2)")
sc_b_setarx <- get_scale("outputs/replacebg-bayesian-setar/profiles.csv", "Bayes-Softplus-SETARX(3,1,4)")

pack_predictions <- function(model_label, paradigm, family, has_insulin, scores_df, means_mat) {
  data.frame(
    model = model_label,
    paradigm = paradigm,
    family = family,
    has_insulin = has_insulin,
    origin_index = scores_df$origin_index,
    horizon_steps = scores_df$horizon_steps,
    horizon_min = scores_df$horizon_steps * 5L,
    target_timestamp = as.POSIXct(
      as.vector(t(target_ts)),
      origin = "1970-01-01",
      tz = "UTC"
    ),
    observed = as.vector(t(obs_mat)),
    pred_mean = as.vector(t(means_mat)),
    lower_80 = scores_df$lower_80,
    upper_80 = scores_df$upper_80,
    lower_95 = scores_df$lower_95,
    upper_95 = scores_df$upper_95,
    stringsAsFactors = FALSE
  )
}

# --- Helper: Classical AR / ARX ---
run_classical_ar <- function(p, use_xreg, sc, label, fam) {
  z <- transform_glucose(d$response[tr1], "softplus", sc)
  l <- transform_glucose(d$lags[tr1, seq_len(p), drop = FALSE], "softplus", sc)
  xr <- if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL
  fit <- fit_gaussian_ar(z, l, xreg = xr)
  fc <- forecast_gaussian_ar(
    fit,
    transform_glucose(ctx$history[sel_rows, seq_len(p), drop = FALSE], "softplus", sc),
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL
  )
  sc_df <- score_transformed_gaussian(
    observed = as.vector(t(obs_mat)),
    latent_mean = as.vector(t(fc$mean)),
    latent_variance = as.vector(t(fc$variance)),
    transformation = "softplus",
    scale = sc
  )
  sc_df$origin_index <- rep(seq_along(sel_rows), each = n_h)
  sc_df$horizon_steps <- rep(horizons, times = length(sel_rows))
  means <- matrix(
    transformed_gaussian_mean(
      as.vector(t(fc$mean)),
      as.vector(t(fc$variance)),
      "softplus",
      sc
    ),
    nrow = length(sel_rows),
    byrow = TRUE
  )
  pack_predictions(label, "Classical", fam, use_xreg, sc_df, means)
}

# --- Helper: Classical ARMA / ARMAX ---
lookup_sel <- ctx$innovation_rows[sel_rows, 1L, drop = FALSE]
last_u <- max(c(0L, lookup_sel), na.rm = TRUE)
usable <- seq_len(last_u)

run_classical_arma <- function(p, use_xreg, sc, label, fam) {
  z <- transform_glucose(d$response[tr1], "softplus", sc)
  l <- transform_glucose(d$lags[tr1, seq_len(p), drop = FALSE], "softplus", sc)
  xr <- if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL
  fit <- fit_gaussian_arma(z, l, segment = ctx$segment[tr1], xreg = xr, q = 1L)
  innov <- gaussian_arma_innovations(
    fit,
    transform_glucose(d$response[usable], "softplus", sc),
    transform_glucose(d$lags[usable, seq_len(p), drop = FALSE], "softplus", sc),
    segment = ctx$segment[usable],
    xreg = if (use_xreg) d$xreg[usable, , drop = FALSE] else NULL
  )
  state <- matrix(innov[lookup_sel], nrow = length(sel_rows))
  state[is.na(lookup_sel)] <- 0
  fc <- forecast_gaussian_arma(
    fit,
    transform_glucose(ctx$history[sel_rows, seq_len(p), drop = FALSE], "softplus", sc),
    state,
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL
  )
  sc_df <- score_transformed_gaussian(
    observed = as.vector(t(obs_mat)),
    latent_mean = as.vector(t(fc$mean)),
    latent_variance = as.vector(t(fc$variance)),
    transformation = "softplus",
    scale = sc
  )
  sc_df$origin_index <- rep(seq_along(sel_rows), each = n_h)
  sc_df$horizon_steps <- rep(horizons, times = length(sel_rows))
  means <- matrix(
    transformed_gaussian_mean(
      as.vector(t(fc$mean)),
      as.vector(t(fc$variance)),
      "softplus",
      sc
    ),
    nrow = length(sel_rows),
    byrow = TRUE
  )
  pack_predictions(label, "Classical", fam, use_xreg, sc_df, means)
}

# --- Helper: Classical SETAR / SETARX ---
run_classical_setar <- function(orders, use_xreg, sc, label, fam) {
  max_p <- max(4L, orders)
  fit <- fit_velocity_setar(
    response = d$response[tr1],
    lags = d$lags[tr1, seq_len(max_p), drop = FALSE],
    orders = orders,
    xreg = if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL,
    transformation = "softplus",
    scale = sc,
    stability_policy = "allow"
  )
  fc <- forecast_velocity_setar(
    fit,
    history = ctx$history[sel_rows, seq_len(max_p), drop = FALSE],
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL,
    observed = obs_mat,
    nsim = 2048L,
    seed = 20261211L
  )
  pack_predictions(label, "Classical", fam, use_xreg, fc$scores, fc$mean)
}

# --- Helper: Bayesian NIG AR / ARX ---
pr_ar_spec <- validate_nig_prior_settings(ar_cfg$prior)
run_bayesian_ar <- function(p, use_xreg, sc, label, fam) {
  pr <- build_bayesian_prior(p, if (use_xreg) 4L else 0L, pr_ar_spec)
  post <- fit_nig_ar(
    response = d$response[tr1],
    lags = d$lags[tr1, seq_len(p), drop = FALSE],
    prior = pr,
    xreg = if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL,
    transformation = "softplus",
    scale = sc
  )
  fc <- forecast_bayesian_ar(
    posterior = post,
    history = ctx$history[sel_rows, seq_len(p), drop = FALSE],
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL,
    observed = obs_mat,
    nsim = 2048L,
    seed = 20261211L
  )
  pack_predictions(label, "Bayesian", fam, use_xreg, fc$scores, fc$mean)
}

# --- Helper: Bayesian NIG SETAR / SETARX ---
pr_setar_spec <- validate_nig_prior_settings(setar_cfg$prior)
run_bayesian_setar <- function(orders, use_xreg, sc, label, fam) {
  max_p <- max(4L, orders)
  k_x <- if (use_xreg) 4L else 0L
  priors <- purrr::map(orders, \(ord) build_bayesian_prior(ord, k_x, pr_setar_spec))
  post <- fit_nig_velocity_setar(
    response = d$response[tr1],
    lags = d$lags[tr1, seq_len(max_p), drop = FALSE],
    orders = orders,
    priors = priors,
    xreg = if (use_xreg) d$xreg[tr1, , drop = FALSE] else NULL,
    transformation = "softplus",
    scale = sc
  )
  fc <- forecast_bayesian_velocity_setar(
    posterior = post,
    history = ctx$history[sel_rows, seq_len(max_p), drop = FALSE],
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL,
    observed = obs_mat,
    nsim = 2048L,
    seed = 20261211L
  )
  pack_predictions(label, "Bayesian", fam, use_xreg, fc$scores, fc$mean)
}

# --- Helper: Bayesian Stan ARMA / ARMAX ---
stan_path <- compile_bayesian_arma_stan_model(
  cache_dir = file.path(arma_cfg$output_dir, "stan-cache")
)
cfg_arma <- validate_bayesian_arma_settings(arma_cfg)

run_bayesian_arma <- function(p, use_xreg, sc, label, fam) {
  z_all <- transform_glucose(d$response, "softplus", sc)
  l_all <- transform_glucose(d$lags[, seq_len(p), drop = FALSE], "softplus", sc)
  xr_all <- if (use_xreg) d$xreg else NULL
  fit <- fit_bayesian_arma_stan(
    response = z_all[tr1],
    lags = l_all[tr1, , drop = FALSE],
    segment = ctx$segment[tr1],
    xreg = if (use_xreg) xr_all[tr1, , drop = FALSE] else NULL,
    q = 1L,
    prior = cfg_arma$prior,
    stan_model_path = stan_path,
    chains = 4L,
    warmup = 220L,
    iter = 540L,
    metric = "dense_e",
    seed = bayesian_arma_stage_seed(cfg_arma$seed, p, 1L, use_xreg, "softplus", 1L),
    cores = 1L
  )
  tail_b <- filter_arma_draws_segments(
    response = z_all,
    lags = l_all,
    xreg = xr_all,
    segment = ctx$segment,
    rows = tr1,
    draws = fit$draws,
    q = 1L,
    init_tail = NULL,
    keep_values = FALSE,
    particle_chunk = 256L
  )
  innov_b <- extract_stage_arma_innovations(
    response = z_all,
    lags = l_all,
    xreg = xr_all,
    segment = ctx$segment,
    stage_design_rows = which(d$tranche == 1L),
    lookup = lookup_sel,
    draws = fit$draws,
    q = 1L,
    train_tail = tail_b$tail,
    particle_chunk = 256L
  )
  fc <- forecast_weighted_gaussian_arma(
    draws = fit$draws,
    history = ctx$history[sel_rows, seq_len(p), drop = FALSE],
    innovation_history = innov_b,
    horizons = horizons,
    future_xreg = if (use_xreg) scen_sel else NULL,
    observed = obs_mat,
    transformation = "softplus",
    scale = sc,
    batch_size = 128L
  )
  pack_predictions(label, "Bayesian", fam, use_xreg, fc$scores, fc$mean)
}

# Fit and forecast all 12 Micro-NLPD winners (6 no-insulin, 6 with insulin):
all_df <- data.table::rbindlist(list(
  run_classical_ar(4L, FALSE, sc_ar4, "Softplus-AR(4)", "AR"),
  run_classical_arma(4L, FALSE, sc_arma41, "Softplus-ARMA(4,1)", "ARMA"),
  run_classical_setar(c(2L, 1L, 2L), FALSE, sc_c_setar, "Softplus-SETAR(2,1,2)", "SETAR"),
  run_bayesian_ar(4L, FALSE, sc_ar4, "Bayes-Softplus-AR(4)", "AR"),
  run_bayesian_arma(4L, FALSE, sc_arma41, "Bayes-Softplus-ARMA(4,1)", "ARMA"),
  run_bayesian_setar(c(3L, 3L, 2L), FALSE, sc_b_setar, "Bayes-Softplus-SETAR(3,3,2)", "SETAR"),
  run_classical_ar(5L, TRUE, sc_arx5, "Softplus-ARX(5)", "ARX"),
  run_classical_arma(5L, TRUE, sc_armax51, "Softplus-ARMAX(5,1)", "ARMAX"),
  run_classical_setar(c(3L, 1L, 2L), TRUE, sc_c_setarx, "Softplus-SETARX(3,1,2)", "SETARX"),
  run_bayesian_ar(5L, TRUE, sc_arx5, "Bayes-Softplus-ARX(5)", "ARX"),
  run_bayesian_arma(5L, TRUE, sc_armax51, "Bayes-Softplus-ARMAX(5,1)", "ARMAX"),
  run_bayesian_setar(c(3L, 1L, 4L), TRUE, sc_b_setarx, "Bayes-Softplus-SETARX(3,1,4)", "SETARX")
)) |>
  as.data.frame()

all_df$paradigm <- factor(all_df$paradigm, levels = c("Classical", "Bayesian"))
all_df$horizon_label <- factor(
  paste0(all_df$horizon_min, "-minute horizon"),
  levels = paste0(c(15L, 30L, 45L, 60L), "-minute horizon")
)

render_group <- function(sub_all, group_tag, group_title, panel_levels, fam_pal, ribbon_model) {
  obs_df <- unique(sub_all[, c("horizon_label", "target_timestamp", "observed")])
  best_rib <- sub_all[sub_all$model == ribbon_model, ]

  p_all <- ggplot(sub_all, aes(x = target_timestamp)) +
    annotate("rect", xmin = as.POSIXct(-Inf, origin = "1970-01-01", tz = "UTC"),
             xmax = as.POSIXct(Inf, origin = "1970-01-01", tz = "UTC"),
             ymin = -Inf, ymax = 70, fill = "#ffebee", alpha = 0.55) +
    annotate("rect", xmin = as.POSIXct(-Inf, origin = "1970-01-01", tz = "UTC"),
             xmax = as.POSIXct(Inf, origin = "1970-01-01", tz = "UTC"),
             ymin = 70, ymax = 180, fill = "#e8f5e9", alpha = 0.40) +
    geom_hline(yintercept = 70, color = "#c62828", linetype = "dotted", linewidth = 0.65) +
    geom_ribbon(data = best_rib, aes(ymin = lower_95, ymax = upper_95), fill = "#d95f02", alpha = 0.14) +
    geom_line(data = obs_df, aes(y = observed), color = "black", linewidth = 0.85) +
    geom_line(aes(y = pred_mean, color = family, linetype = paradigm), linewidth = 0.65, alpha = 0.9) +
    facet_wrap(~horizon_label, ncol = 2L, scales = "free_x") +
    scale_color_manual(values = fam_pal, name = "Model class") +
    scale_linetype_manual(values = c(Classical = "solid", Bayesian = "dashed"), name = "Inference") +
    labs(
      title = sprintf("Participant %s (Daytime Hypoglycemia): %s Winners (15–60 min)", chosen_pid, group_title),
      subtitle = sprintf("Black: observed CGM | Red dotted: 70 mg/dL hypoglycemia | Orange band: %s 95%% PI", ribbon_model),
      x = "Target timestamp (UTC)",
      y = "Glucose (mg/dL)"
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))

  ggsave(
    file.path(out_dir, sprintf("patient_hypo_%s_all_horizons.png", group_tag)),
    p_all,
    width = 12,
    height = 7.5,
    dpi = 300,
    bg = "white"
  )

  for (h_min in c(15L, 30L, 45L, 60L)) {
    sub <- sub_all[sub_all$horizon_min == h_min, ]
    sub$panel <- factor(sub$model, levels = panel_levels)
    p_h <- ggplot(sub, aes(x = target_timestamp)) +
      annotate("rect", xmin = as.POSIXct(-Inf, origin = "1970-01-01", tz = "UTC"),
               xmax = as.POSIXct(Inf, origin = "1970-01-01", tz = "UTC"),
               ymin = -Inf, ymax = 70, fill = "#ffebee", alpha = 0.55) +
      annotate("rect", xmin = as.POSIXct(-Inf, origin = "1970-01-01", tz = "UTC"),
               xmax = as.POSIXct(Inf, origin = "1970-01-01", tz = "UTC"),
               ymin = 70, ymax = 180, fill = "#e8f5e9", alpha = 0.40) +
      geom_hline(yintercept = 70, color = "#c62828", linetype = "dotted", linewidth = 0.6) +
      geom_ribbon(aes(ymin = lower_95, ymax = upper_95, fill = family), alpha = 0.16) +
      geom_ribbon(aes(ymin = lower_80, ymax = upper_80, fill = family), alpha = 0.28) +
      geom_line(aes(y = observed), color = "black", linewidth = 0.75) +
      geom_line(aes(y = pred_mean, color = family), linewidth = 0.75) +
      facet_wrap(~panel, ncol = 3L) +
      scale_color_manual(values = fam_pal, guide = "none") +
      scale_fill_manual(values = fam_pal, guide = "none") +
      labs(
        title = sprintf("Participant %s (Daytime Hypoglycemia): %s — %d-Minute Horizon", chosen_pid, group_title, h_min),
        subtitle = "Black: observed CGM | Red dotted: 70 mg/dL | Colored line: predictive mean | Ribbons: 80% & 95% PIs",
        x = "Target timestamp (UTC)",
        y = "Glucose (mg/dL)"
      ) +
      theme_minimal(base_size = 11) +
      theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", size = 9.5))

    ggsave(
      file.path(out_dir, sprintf("patient_hypo_%s_%dmin.png", group_tag, h_min)),
      p_h,
      width = 13,
      height = 7.2,
      dpi = 300,
      bg = "white"
    )
  }
}

render_group(
  all_df[!all_df$has_insulin, ],
  group_tag = "no_insulin",
  group_title = "AR / ARMA / SETAR (No Insulin)",
  panel_levels = c(
    "Softplus-AR(4)", "Softplus-ARMA(4,1)", "Softplus-SETAR(2,1,2)",
    "Bayes-Softplus-AR(4)", "Bayes-Softplus-ARMA(4,1)", "Bayes-Softplus-SETAR(3,3,2)"
  ),
  fam_pal = c(AR = "#1b9e77", ARMA = "#7570b3", SETAR = "#d95f02"),
  ribbon_model = "Bayes-Softplus-SETAR(3,3,2)"
)

render_group(
  all_df[all_df$has_insulin, ],
  group_tag = "insulin",
  group_title = "ARX / ARMAX / SETARX (With Bolus Splines)",
  panel_levels = c(
    "Softplus-ARX(5)", "Softplus-ARMAX(5,1)", "Softplus-SETARX(3,1,2)",
    "Bayes-Softplus-ARX(5)", "Bayes-Softplus-ARMAX(5,1)", "Bayes-Softplus-SETARX(3,1,4)"
  ),
  fam_pal = c(ARX = "#1b9e77", ARMAX = "#7570b3", SETARX = "#d95f02"),
  ribbon_model = "Bayes-Softplus-SETARX(3,1,4)"
)

cat(sprintf(
  "Generated 10 daytime-hypoglycemia plots for participant %s (%d origins, min=%.1f mg/dL, %s to %s UTC) in %s\n",
  chosen_pid,
  length(sel_rows),
  min(obs_mat),
  format(min(sel_orig$timestamp), "%H:%M", tz = "UTC"),
  format(max(sel_orig$timestamp), "%H:%M", tz = "UTC"),
  out_dir
))
