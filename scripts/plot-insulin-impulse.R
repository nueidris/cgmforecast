Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
pkgload::load_all(".", quiet = TRUE)
suppressPackageStartupMessages(library(ggplot2))

out_dir <- "outputs/plots"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

repl <- targets::tar_read(replacebg_replication_config)
frozen <- targets::tar_read(replacebg_replication_frozen)
H <- as.integer(repl$insulin_history_steps) # 60 five-minute bins (5 hours)
dose_ui <- 8

# 1) Exact spline basis representation of an 8 UI impulse at t = 0
doses <- matrix(0, nrow = 1L, ncol = H)
doses[1L, 1L] <- dose_ui
# Project over 60 future steps (0..295 min) plus 0 at 300 min to show full support
scen <- bolus_spline_scenario(doses, steps = H)
basis_mat <- scen[1L, , ] # 60 x 4
basis_obj <- bolus_spline_basis(H)
knots_min <- as.numeric(attr(basis_obj, "knots")) * 5

time_min <- c((seq_len(H) - 1L) * 5, H * 5)
basis_full <- rbind(basis_mat, rep(0, ncol(basis_mat)))

basis_df <- data.frame(
  minute = rep(time_min, times = 4L),
  basis = factor(
    rep(paste0("Spline Basis ", 1:4), each = length(time_min)),
    levels = paste0("Spline Basis ", 1:4)
  ),
  value = as.vector(basis_full),
  stringsAsFactors = FALSE
)

# 2) Fitted Stage-1 Softplus-ARX(4) (M=12-SAP winner) & Softplus-ARX(5) (Multi-horizon winner)
prepared <- prepare_gaussian_lfo(
  data = frozen$full$data,
  max_order = max(repl$orders),
  block_steps = 72L,
  insulin_history_steps = H,
  stride_steps = repl$stride_steps,
  bolus_spline = TRUE
)
st1 <- prepared$context$stages[[1L]]
d <- prepared$context$design
tr1 <- which(st1$train)

prof_ar <- as.data.frame(data.table::fread("outputs/replacebg-bayesian-ar/profiles.csv"))
sc_arx4 <- prof_ar$scale[match("Bayes-Softplus-ARX(4)", prof_ar$model)]
sc_arx5 <- prof_ar$scale[match("Bayes-Softplus-ARX(5)", prof_ar$model)]

fit_arx_impulse <- function(p, sc, label, y_base = 150) {
  z <- transform_glucose(d$response[tr1], "softplus", sc)
  l <- transform_glucose(d$lags[tr1, seq_len(p), drop = FALSE], "softplus", sc)
  fit <- fit_gaussian_ar(z, l, xreg = d$xreg[tr1, , drop = FALSE])
  beta <- fit$coef[1L + p + seq_len(4L)]
  step_effect <- as.vector(basis_full %*% beta)

  # Deterministic IRF: forecast 60 steps from flat baseline with 8 UI vs 0 UI
  hist0 <- matrix(transform_glucose(y_base, "softplus", sc), nrow = 1L, ncol = p)
  scen0 <- array(0, dim = c(1L, H, 4L))
  fc_8u <- forecast_gaussian_ar(fit, hist0, horizons = seq_len(H), future_xreg = scen)
  fc_0u <- forecast_gaussian_ar(fit, hist0, horizons = seq_len(H), future_xreg = scen0)
  y_8u <- transformed_gaussian_mean(as.vector(fc_8u$mean), as.vector(fc_8u$variance), "softplus", sc)
  y_0u <- transformed_gaussian_mean(as.vector(fc_0u$mean), as.vector(fc_0u$variance), "softplus", sc)
  delta_y <- c(0, y_8u - y_0u)

  data.frame(
    minute = time_min,
    model = label,
    step_effect = step_effect,
    delta_glucose = delta_y,
    stringsAsFactors = FALSE
  )
}

irf_df <- rbind(
  fit_arx_impulse(4L, sc_arx4, "Softplus-ARX(4) [M=12-SAP]"),
  fit_arx_impulse(5L, sc_arx5, "Softplus-ARX(5) [Multi-horizon]")
)

# Panel A: 4 spline basis curves for an 8 UI bolus
p_basis <- ggplot(basis_df, aes(x = minute, y = value, color = basis)) +
  geom_vline(xintercept = knots_min, linetype = "dotted", color = "#757575", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "#bdbdbd", linewidth = 0.4) +
  geom_line(linewidth = 0.95) +
  scale_color_manual(
    values = c("#1b9e77", "#d95f02", "#7570b3", "#e7298a"),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(0, 300, by = 30)) +
  labs(
    title = "A. Natural Cubic Spline Basis Representation of an 8 UI Rapid-Acting Insulin Impulse",
    subtitle = sprintf(
      "60 five-minute bins (5 h support), df = 4 with intercept | Interior knots at %.1f & %.1f min (dotted)",
      knots_min[1L],
      knots_min[2L]
    ),
    x = "Minutes since 8 UI bolus",
    y = "Regressor value (8 * B_k)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 11)
  )

# Panel B: Fitted 1-step latent effect & cumulative glucose IRF
p_irf <- ggplot(irf_df, aes(x = minute, y = delta_glucose, color = model, linetype = model)) +
  geom_vline(xintercept = knots_min, linetype = "dotted", color = "#757575", linewidth = 0.5) +
  geom_hline(yintercept = 0, color = "#bdbdbd", linewidth = 0.4) +
  geom_line(linewidth = 0.95) +
  scale_color_manual(
    values = c(
      "Softplus-ARX(4) [M=12-SAP]" = "#1b9e77",
      "Softplus-ARX(5) [Multi-horizon]" = "#7570b3"
    ),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c(
      "Softplus-ARX(4) [M=12-SAP]" = "solid",
      "Softplus-ARX(5) [Multi-horizon]" = "dashed"
    ),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(0, 300, by = 30)) +
  labs(
    title = "B. Implied Glucose Impulse Response to 8 UI Bolus (vs. 0 UI from 150 mg/dL Baseline)",
    subtitle = "Recursive forecast difference E[Y(t) | 8 UI] - E[Y(t) | 0 UI] under Stage-1 fitted Softplus-ARX models",
    x = "Minutes since 8 UI bolus",
    y = "Delta glucose (mg/dL)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 11)
  )

# Save both individual basis plot and combined 2-panel figure
ggsave(
  file.path(out_dir, "insulin_impulse_8ui_basis.png"),
  p_basis,
  width = 10.5,
  height = 4.6,
  dpi = 300,
  bg = "white"
)

# Combine vertically using gridExtra/grid (base grid viewport works without extra deps)
png(
  file.path(out_dir, "insulin_impulse_8ui.png"),
  width = 10.5,
  height = 8.4,
  units = "in",
  res = 300,
  bg = "white"
)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2L, 1L)))
print(p_basis, vp = grid::viewport(layout.pos.row = 1L, layout.pos.col = 1L))
print(p_irf, vp = grid::viewport(layout.pos.row = 2L, layout.pos.col = 1L))
dev.off()

cat(sprintf(
  "8 UI impulse summary (H=%d bins = %d min, interior knots at %.1f and %.1f min):\n",
  H, H * 5L, knots_min[1L], knots_min[2L]
))
for (m in unique(irf_df$model)) {
  sub <- irf_df[irf_df$model == m, ]
  i_min <- which.min(sub$delta_glucose)
  cat(sprintf(
    "  %s: peak glucose drop = %.2f mg/dL at %d min (300 min = %.2f mg/dL)\n",
    m, sub$delta_glucose[i_min], sub$minute[i_min], sub$delta_glucose[nrow(sub)]
  ))
}
