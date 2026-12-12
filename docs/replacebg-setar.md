# Classical velocity-SETAR/X on frozen ReplaceBG training data

The benchmark uses the [frozen ReplaceBG replication cohort](replacebg-replication.md)
with 24 participants, 11,403 common validation origins, 30,680 initial paired
fitting transitions (42,954 across all 14 stages), four forecast horizons (15,
30, 45, and 60 minutes), and a 72-observation person-relative expanding-prefix
refit cadence. All candidate selection and fitting use official training data
only and the audited recorded-normal-bolus definition with zero-new-bolus
forecast scenarios.

## Regimes, order grid, and estimation

At each transition $t$, 15-minute glucose velocity is computed strictly on the
**original mg/dL scale** across all transformations (`identity`, `log`, and
`softplus`):

$$
V_{i,t} = \frac{Y_{i,t-1} - Y_{i,t-4}}{15} \quad (\text{mg/dL/min}),
$$

assigning Regime 1 (reference) for $-2 \le V_{i,t} \le 2$, Regime 2
(decreasing) for $V_{i,t} < -2$, and Regime 3 (increasing) for $V_{i,t} > 2$.
Conditional on the active regime $s \in \{1, 2, 3\}$, the working-scale
response $Z_{i,t} = T(Y_{i,t})$ follows:

$$
Z_{i,t} = c_s + \sum_{j=1}^{p_s} \phi_{s,j} Z_{i,t-j}
          + \beta_s^\mathsf{T} X_{i,t-1} + \varepsilon_{i,t},
\qquad \varepsilon_{i,t} \mid S_{i,t} = s \sim \mathcal{N}(0, \sigma_s^2),
$$

where $X_{i,t-1}$ holds the four natural cubic bolus spline basis features for
`SETARX` and is omitted for `SETAR`.

- **Search space:** Independent per-regime AR orders $p_1 \in \{1, \ldots, 12\}$,
  $p_2 \in \{1, \ldots, 4\}$, and $p_3 \in \{1, \ldots, 4\}$ yield
  $12 \times 4 \times 4 = 192$ distinct order triples per transformation
  and covariate specification (**1,152 configurations**, **16,128 fits** across
  14 LFO stages). The four common-order configurations
  ($p_1 = p_2 = p_3 \in \{1, 2, 3, 4\}$) are reused directly from the joint
  search without redundant re-estimation.
- **Reusable centered-QR estimation:** Centered square-root sufficient
  statistics (`gaussian_ar_stats`) are accumulated incrementally per tranche and
  subsetted across orders via `subset_gaussian_ar_stats()`. For `softplus`, a
  25-point log-spaced profile grid (plus local `stats::optimize()` refinement)
  maximizes the initial-prefix original-scale log-likelihood (including the
  change-of-variables Jacobian) per candidate and freezes that scale across all
  14 LFO refits.
- **Stability & diagnostics policy:** Local high-velocity regimes may exhibit
  companion spectral radius $\ge 1$ even when switching trajectories remain
  ergodic; fits therefore use `stability_policy = "allow"` while recording
  per-regime rank, 2-norm condition number (`condition_limit = 1e10`), minimum
  regime sample size, local spectral radius, and trajectory overflow
  (`divergent_simulation`) without parameter or forecast clipping.

## Recursive switching and Rao–Blackwellized scoring

At each horizon step $h = 1, \ldots, 12$, each simulated trajectory recomputes
velocity $V_{i,t+h-1}^{(m)}$ on the inverse-transformed **original mg/dL
scale** and dynamically selects its active regime $s \in \{1, 2, 3\}$. At the
four terminal horizons $h \in \{3, 6, 9, 12\}$, the final innovation is
integrated out analytically across the simulated mixture (**Rao–Blackwellization**)
for log predictive density (with transformation Jacobian in log-sum-exp space),
PIT, hypoglycemia ($< 70$ mg/dL) and hyperglycemia ($> 180$ mg/dL) event
probabilities, original-scale predictive means (analytical for `identity`/`log`,
split-interval Gauss–Hermite/Gauss–Legendre quadrature for `softplus`), and
central 80%/95% predictive intervals. Primary search uses `nsim = 512` nested
antithetic `L'Ecuyer-CMRG` normal trajectories (`seed = 20261211`); selected
winners are re-evaluated on identical nested streams at `2,048` and `4,096`
paths.

```sh
CGMFORECAST_WORKERS=22 Rscript scripts/run-replacebg-setar.R
```

Outputs in `cgmforecast/outputs/replacebg-setar/` include `cohort.csv`,
`timing.csv`, `selected.csv`, `selected_common_order.csv`,
`candidate_selection.csv`, `horizon_scores.csv`, `patient_scores.csv`,
`fit_diagnostics.csv`, `profiles.csv`, `profile_grid.csv`,
`simulation_sensitivity.csv`, and `simulation_sensitivity_summary.csv`.

## Training-validation results

### Distinct-order winners (selected across all 192 triples at 512 draws)

#### Micro-averaged winners (equal weight across origins and horizons)

| Scale | Family | Selected model | Micro NLPD (512) | Micro NLPD (2,048) | Micro NLPD (4,096) | Micro ΔNLPD (512) | Micro MSE | Micro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Identity | SETAR | SETAR(3,1,2) | 4.544686 | 4.518666 | 4.510676 | −0.118734 | 669.60 | 936.54 |
| Identity | SETARX | SETARX(3,1,4) | 4.546329 | 4.520751 | 4.511993 | −0.117091 | 675.12 | 940.44 |
| Log | SETAR | Log-SETAR(3,1,1) | 4.769999 | 4.698984 | 4.642320 | +0.106579 | 687.08 | 975.19 |
| Log | SETARX | Log-SETARX(10,3,1) | 4.791701 | 4.716338 | 4.651838 | +0.128281 | 686.29 | 972.83 |
| Softplus | SETAR | Softplus-SETAR(2,1,2) | 4.538233 | 4.513000 | 4.505188 | −0.125186 | 686.88 | 960.56 |
| Softplus | SETARX | Softplus-SETARX(3,1,2) | 4.542880 | 4.515168 | 4.505898 | −0.120540 | 671.86 | 938.52 |

#### Macro-averaged winners (equal weight across participants and horizons)

| Scale | Family | Selected model | Macro NLPD (512) | Macro NLPD (2,048) | Macro NLPD (4,096) | Macro ΔNLPD (512) | Macro MSE | Macro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Identity | SETAR | SETAR(2,1,2) | 4.544642 | 4.515151 | 4.507755 | −0.092971 | 657.44 | 933.54 |
| Identity | SETARX | SETARX(3,1,4) | 4.542164 | 4.513637 | 4.504964 | −0.095450 | 640.82 | 909.62 |
| Log | SETAR | Log-SETAR(3,1,1) | 4.760072 | 4.686832 | 4.632853 | +0.122458 | 658.45 | 950.46 |
| Log | SETARX | Log-SETARX(10,3,2) | 4.775861 | 4.697850 | 4.639693 | +0.138247 | 650.15 | 934.66 |
| Softplus | SETAR | Softplus-SETAR(2,1,2) | 4.534477 | 4.505669 | 4.498068 | −0.103137 | 657.21 | 934.87 |
| Softplus | SETARX | Softplus-SETARX(3,1,2) | 4.534461 | 4.504999 | 4.496034 | −0.103153 | 638.98 | 909.07 |

### Common-order winners ($p_1 = p_2 = p_3 \in \{1, 2, 3, 4\}$, reused without refit)

#### Micro-averaged common-order winners

| Scale | Family | Selected model | Micro NLPD (512) | Micro NLPD (2,048) | Micro NLPD (4,096) | Micro ΔNLPD (512) | Micro MSE | Micro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Identity | SETAR | SETAR(3,3,3) | 4.545939 | 4.519336 | 4.510414 | −0.117481 | 669.33 | 935.79 |
| Identity | SETARX | SETARX(3,3,3) | 4.547994 | 4.521500 | 4.511947 | −0.115426 | 674.90 | 939.73 |
| Log | SETAR | Log-SETAR(3,3,3) | 4.773612 | 4.701271 | 4.646293 | +0.110193 | 684.18 | 969.73 |
| Log | SETARX | Log-SETARX(3,3,3) | 4.798593 | 4.721551 | 4.659483 | +0.135174 | 687.15 | 970.08 |
| Softplus | SETAR | Softplus-SETAR(3,3,3) | 4.539707 | 4.512891 | 4.504131 | −0.123713 | 669.77 | 938.11 |
| Softplus | SETARX | Softplus-SETARX(3,3,3) | 4.544429 | 4.515794 | 4.505781 | −0.118991 | 671.75 | 938.22 |

#### Macro-averaged common-order winners

| Scale | Family | Selected model | Macro NLPD (512) | Macro ΔNLPD (512) | Macro MSE | Macro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Identity | SETAR | SETAR(3,3,3) | 4.545541 | −0.092072 | 640.99 | 911.89 |
| Identity | SETARX | SETARX(3,3,3) | 4.543539 | −0.094074 | 640.53 | 908.83 |
| Log | SETAR | Log-SETAR(3,3,3) | 4.763736 | +0.126122 | 655.29 | 944.72 |
| Log | SETARX | Log-SETARX(3,3,3) | 4.779094 | +0.141480 | 651.66 | 934.91 |
| Softplus | SETAR | Softplus-SETAR(3,3,3) | 4.535439 | −0.102174 | 641.61 | 914.53 |
| Softplus | SETARX | Softplus-SETARX(2,2,2) | 4.535412 | −0.102202 | 653.02 | 927.11 |

Evaluated at 4,096 paths, `Softplus-SETARX(3,3,3)` reaches macro NLPD
**4.495951** (macro MSE **638.72**, macro gMSE **908.58**), and
`Softplus-SETAR(3,3,3)` reaches micro NLPD **4.504131** (micro MSE **669.77**,
micro gMSE **938.11**), improving on both `Softplus-AR(4)` (micro NLPD
4.516030, micro MSE 669.62, micro gMSE 938.19) and `Softplus-ARMAX(12,1)` (macro
NLPD 4.500322, macro MSE 638.05, macro gMSE 909.58). Across the full 1,152-model
search space sorted directly by point loss, **`SETAR(11,2,4)`** achieved the
lowest micro MSE (**660.96**) and micro gMSE (**922.13**), **`Softplus-SETARX(12,2,4)`**
achieved the lowest macro MSE (**631.90**, macro gMSE 898.26), and **`SETARX(12,2,4)`**
achieved the lowest macro gMSE (**897.37**, macro MSE 633.07) — every one of them
improving substantially on all non-threshold linear AR/X, ARMA/X, and
Gamma-GARMA/X baselines. Micro NLPD still favored `SETAR` over `SETARX`,
whereas macro averages favored `SETARX` over `SETAR` on identity and softplus
scales.

## Rao–Blackwellized Monte Carlo precision sensitivity

- **Identity and Softplus SETAR/X:** Increasing path counts from 512 to 2,048
  lowered equal-horizon NLPD by 0.025–0.030 (max single-horizon shift
  0.065), and from 2,048 to 4,096 by only **0.0074–0.0100** (overall
  4,096 − 512 shift −0.033 to −0.040, max single-horizon shift 0.067). Notably,
  within the top near-tied cluster (~0.0015 NLPD apart), 4,096-draw precision
  nudged `Softplus-SETAR(3,3,3)` (4.504131 micro / 4.497820 macro) ahead of
  `Softplus-SETAR(2,1,2)` (4.505188 / 4.498068), and `Softplus-SETARX(3,3,3)`
  (4.505781 / 4.495951) ahead of `Softplus-SETARX(3,1,2)` (4.505898 / 4.496034).
- **Log SETAR/X:** Because 51.8% of Log-SETAR/X stage fits exhibited local
  spectral radius $\rho_2 \in (1.00, 1.019)$ in the decreasing velocity regime,
  NLPD remained more Monte Carlo sensitive (`shift_2048_minus_512` −0.071 to
  −0.079; `shift_4096_minus_512` −0.127 to −0.140; max single-horizon shift
  0.179), while remaining clearly inferior (+0.13 to +0.16 NLPD worse) to
  identity and softplus at all draw counts.

## Diagnostics, profiles, and runtime

- **Eligibility & stability:** All **16,128 fits** across all **1,152
  configurations** and 14 stages were eligible (`0` invalid fits, `0`
  divergent simulations). Across stages, regime occupancy spanned 29,279–40,850
  (Regime 1), 494–705 (Regime 2), and 907–1,226 (Regime 3). Identity and
  softplus fits were 100% locally stationary across all three regimes (max
  $\rho \le 0.9975$); log fits were 100% locally stationary in Regimes 1 and 3
  and 48.2% in Regime 2 (max $\rho_2 = 1.0191$). Maximum condition numbers
  stayed well within limits (max 350.6).
- **Softplus profiles:** All 384 profiles converged cleanly to interior
  solutions (`0` boundary, `0` flat), with scales in `44.49–49.54` mg/dL
  (median `48.17` for SETAR, `48.12` for SETARX).
- **Runtime (22 `mirai` workers):** Main 1,152-model search (`512` draws,
  16,128 fits) completed in **2,749.44 seconds** (~45m 49s); `2,048`-path
  sensitivity (`14` models, 196 fits) took **157.96 seconds**; `4,096`-path
  sensitivity (`14` models, 196 fits) took **279.15 seconds** (total target
  wall time **53m 07s**).
