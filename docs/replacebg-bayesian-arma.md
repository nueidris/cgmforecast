# Stage 8: Bayesian Gaussian and Softplus ARMA/ARMAX on ReplaceBG (Stan + PSIS-LFO-CV)

This report documents Stage 8 nonconjugate Bayesian inference for structural
Gaussian (`identity`) and frozen-scale `softplus` **ARMA/ARMAX** models on the
[frozen ReplaceBG replication cohort](replacebg-replication.md) (`24`
participants, `30,680` initial paired transitions, `42,954` total paired
transitions across `14` LFO stages, `11,403` validation origins, `72`-observation
expanding-prefix refit cadence, and causal zero-new-bolus forecast scenarios).
Per the [experimental protocol](experimental_protocol.md) and
[methodology decision log](methodology_decisions.md), **log-Gaussian Bayesian
models are excluded**, and **Bayesian Gamma-GARMA/X was pruned** prior to MCMC
execution following its classical ReplaceBG deficit (~`0.28–0.30` nats worse
than Softplus AR/SETAR and `+0.227` ΔNLPD worse than persistence; see
[Gamma-GARMA/X report](replacebg-garma.md)).

## Model specification, Stan reparameterization, and PSIS-LFO-CV

Conditional on working-scale glucose $Z_{i,t} = T(Y_{i,t})$ (`identity` or
`softplus` with initial-training profiled scale $a^\star$ held fixed across all
14 stages), contiguous run boundaries $s(t)$, and the 4 natural cubic
bolus-lag spline covariates $X_{t-1}$, each contiguous segment follows:

$$
\mu_t = c + \sum_{j=1}^p \phi_j Z_{t-j} + \beta^\top X_{t-1} + \sum_{j=1}^q \theta_j e_{t-j},
\qquad e_t = Z_t - \mu_t \sim \mathcal{N}(0, \sigma^2),
$$

with pre-run innovations initialized to zero at every segment start. The grid
covers $p \in \{0, \ldots, 12\}$ and $q \in \{1, 2\}$ across `identity` and
`softplus` with and without bolus covariates — **104 configurations** (`1,456`
stage evaluations; $q = 0$ AR/X is already exact in Stage 6).

- **Stan HMC parameterization (`inst/stan/arma_gaussian.stan`):**
  - **Scaled thin-QR linear block:** The linear design matrix $D$ (`1`, lags
    $1\ldots p$, optional bolus splines) is orthogonalized via scaled thin QR
    ($Q^* = \sqrt{N-1}\,Q$, $R^* = R / \sqrt{N-1}$), sampling $\gamma = R^*\alpha$
    and recovering $\alpha = (R^*)^{-1}\gamma$.
  - **Durbin–Levinson invertibility bijection:** Partial-correlation parameters
    $\kappa \in (-1, 1)^q$ map bijectively onto the open invertibility region
    $\mathcal{I}_q$ with exact log-Jacobian adjustment ($0$ for $q = 1$,
    $\log(1 - \kappa_2)$ for $q = 2$).
  - **Priors:** Match Stage 6 NIG on $(\alpha, \sigma^2)$ ($\sigma^2 \sim
    \mathrm{InvGamma}(2, 25)$, $\alpha \mid \sigma^2 \sim \mathcal{N}(0,
    \sigma^2 C_0)$ with `intercept_var = 100`, `ar_var = 10`, `xreg_var = 10`)
    paired with $\theta \sim \mathcal{N}(0, 1^2 I_q)\mathbf{1}_{\mathcal{I}_q}$.
  - **Sampler & optimization:** Compiled via `rstan 2.32.7` (Stan `2.39.0`,
    GCC `16.2.0` `-std=gnu++20`) using `-O3 -march=native -mtune=native` and a
    scalar `fma` residual-sum accumulator, `metric = "dense_e"`, and MLE
    warm-starts from `fit_gaussian_arma()`.
- **Segment-aware PSIS-LFO-CV (`R/inference-psis-arma.R`):** Stage 1 draws
  from Stan HMC. Each subsequent stage ($s = 2, \ldots, 14$) evaluates exact
  conditional log-likelihood increments on newly revealed prefix rows while
  propagating each contiguous segment's trailing $q$-step innovation state
  across tranches, applies `loo::psis()` with chain-aware `r_eff`
  (`loo::relative_eff()`), and triggers a fresh Stan refit only when Pareto
  $\hat{k} > 0.7$.
- **Draw budget & sensitivity:** The full 104-configuration search uses `4`
  chains × `540` total iterations (`220` warmup = `1,280` draws), followed by
  `2,048`-draw verification (`250` warmup, `762` iterations) on all eight
  Micro/Macro NLPD winners.
- **Rao–Blackwellized scoring:** Multi-step forecasts hold static parameter
  draws fixed across $h = 1, \ldots, 12$, propagate causally filtered origin
  innovations, use exact ARMA($\infty$) impulse-response variances
  $\sigma^2 \sum_{k=0}^{h-1} \psi_k^2$, and score original-scale mixtures in
  log-sum-exp space via `matrixStats::rowLogSumExps()`.

Run the worker memory profiler and full benchmark from the package root:

```sh
Rscript scripts/benchmark-bayesian-arma-workers.R
CGMFORECAST_WORKERS=16 Rscript scripts/run-replacebg-bayesian-arma.R
```

Outputs are written to `cgmforecast/outputs/replacebg-bayesian-arma/`.

## Empirical worker RAM and swap profile

To maximize CPU utilization without swapping on the 20-thread / 31 GiB RAM
host, `scripts/benchmark-bayesian-arma-workers.R` benchmarked concurrent Stan
HMC sampling (`N = 42,954`, `chains = 4`, `warmup = 150`, `iter = 350`) plus
segment filtering and forecasting across the `W` heaviest `(p = 12..9, q = 2)`
models:

| Workers ($W$) | Wall (s) | Throughput (`jobs/min`) | Peak Tree RSS (GiB) | Max Worker Peak (MiB) | Min Available RAM (GiB) | Peak Swap Delta (MiB) | Recommended |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| 8 | 291.78 | 1.645 | 5.83 | 801.5 | 18.64 | 0.0 | No |
| 12 | 431.50 | 1.669 | 8.61 | 802.1 | 15.77 | 0.0 | No |
| **16** | **574.94** | **1.670** | **11.33** | **802.1** | **12.85** | **0.0** | **Yes** |
| 18 | 655.37 | 1.648 | 12.64 | 801.7 | 11.46 | 0.0 | No |
| 20 | 752.21 | 1.595 | 14.00 | 801.4 | 10.26 | 0.0 | No |

Per-worker RSS remained ~`802 MiB` with `0.0 MiB` swap growth up to all `20`
threads (`14.00 GiB` tree RSS); **`W = 16`** achieved peak throughput (`1.670
jobs/min` on worst-case Stage-14 `q = 2` models) and was selected for the full
run.

## Training-validation results

All **104 configurations** (`1,456` stage evaluations) and all **52 softplus
profiles** (`boundary = 0`, `flat = 0`, scales `53.68–57.17` mg/dL for $p \ge 1$
and `136.97–149.79` mg/dL for $p = 0$) completed with **zero invalid fits**.
Baselines: `persistence` Micro NLPD `4.663420` (MSE `848.11`, gMSE `1141.53`),
Macro NLPD `4.637614` (MSE `796.97`, gMSE `1086.20`).

### Micro-averaged winners (equal weight across origins and horizons)

| Scale | Family | Selected model | Micro NLPD (1,280) | Micro NLPD (2,048) | ΔNLPD (1,280) | Micro MSE (1,280) | Micro gMSE (1,280) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Identity | ARMA | `Bayes-ARMA(5,1)` | 4.525940 | 4.525935 | −0.137480 | 670.95 | 935.96 |
| Identity | ARMAX | `Bayes-ARMAX(5,1)` | 4.527123 | 4.527244 | −0.136297 | 673.85 | 938.71 |
| Softplus | ARMA | `Bayes-Softplus-ARMA(4,1)` | **4.516225** | **4.516323** | **−0.147195** | **669.46** | **937.14** |
| Softplus | ARMAX | `Bayes-Softplus-ARMAX(5,1)` | 4.517540 | 4.517572 | −0.145879 | 670.26 | 937.71 |

### Macro-averaged winners (equal weight across 24 participants and horizons)

| Scale | Family | Selected model | Macro NLPD (1,280) | Macro NLPD (2,048) | ΔNLPD (1,280) | Macro MSE (1,280) | Macro gMSE (1,280) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Identity | ARMA | `Bayes-ARMA(12,1)` | 4.513210 | 4.513263 | −0.124404 | 642.80 | 912.92 |
| Identity | ARMAX | `Bayes-ARMAX(11,1)` | 4.511537 | 4.511497 | −0.126077 | 641.15 | 910.24 |
| Softplus | ARMA | `Bayes-Softplus-ARMA(12,1)` | 4.501476 | 4.501608 | −0.136138 | 641.01 | 913.90 |
| Softplus | ARMAX | `Bayes-Softplus-ARMAX(12,1)` | **4.500107** | **4.500063** | **−0.137507** | **638.10** | **909.75** |

Across the full 104-model grid sorted directly by point losses,
`Bayes-Softplus-ARMA(5,1)` minimized micro MSE (`669.30`, gMSE `936.64`),
`Bayes-ARMA(7,1)` minimized micro gMSE (`935.94`, MSE `671.32`),
`Bayes-Softplus-ARMAX(12,1)` minimized macro MSE (`638.10`), and
`Bayes-Softplus-ARMAX(10,1)` minimized macro gMSE (`909.70`, MSE `638.34`).

### Comparison with classical ARMA/X and Stage 6 Bayesian conjugate models

1. **Bayesian vs. classical ARMA/X:** Bayesian Stan+PSIS matched or improved
   upon [classical MLE ARMA/X](replacebg-arma.md) in macro NLPD
   (`Bayes-Softplus-ARMAX(12,1)` `4.500107` / `4.500063` vs. classical `4.500322`;
   `Bayes-ARMAX(11,1)` `4.511537` vs. `4.511771`; `Bayes-ARMA(12,1)` `4.513210`
   vs. `4.513370`) and closely mirrored micro NLPD (`Bayes-Softplus-ARMA(4,1)`
   `4.516225` vs. classical `4.516150`, within `7.5e-5` nats).
2. **Comparison with Stage 6 NIG AR/X and SETAR/X:** On the linear/softplus
   regression class without velocity switching, `Bayes-Softplus-ARMAX(12,1)`
   (`4.500063` macro NLPD at `2,048` draws) nearly tied Stage 6
   `Bayes-Softplus-ARX(12)` (`4.500055`), confirming that on `30,680–42,954`
   five-minute transitions linear $q = 1, 2$ MA structure adds negligible gain
   over long AR(12) + 4-spline bolus lags. In contrast, Stage 6 threshold
   nonlinearity ([velocity-SETAR/X](replacebg-bayesian-conjugate.md)) remains
   substantially stronger on both macro NLPD (`Bayes-Softplus-SETARX(3,3,3)`
   `4.495449`) and micro NLPD (`Bayes-Softplus-SETAR(3,3,3)` `4.503864`).
3. **Draw-count stability:** Across all 8 Micro/Macro NLPD winners, increasing
   draws from `1,280` to `2,048` shifted NLPD by at most `1.32e-4` nats
   (`-9.1e-5` to `+1.32e-4`).

## Convergence, stability, and PSIS-LFO-CV operational diagnostics

- **HMC convergence & stability (`1,456` main fits):** `0` divergent
  transitions (`total_divergent = 0`), worst-case $\hat{R} = 1.0190$ across all
  `104` models (`1.0093` across `2,048`-draw winner fits), minimum bulk ESS
  `= 572.5` (`1,778.3` at `2,048` draws), minimum tail ESS `= 451.2`, max
  treedepth observed `= 5`, and `100%` of draws stationary and invertible across
  every model and stage (`min_frac_stationary = 1.000000`, `min_frac_invertible
  = 1.000000`).
- **PSIS refresh savings & runtime:** Across `104 × 14 = 1,456` stage
  evaluations, PSIS-LFO-CV required only **`382` Stan fits** (`2–8` per model,
  mean **`3.67` refreshes/model** — a **73.8% reduction** in MCMC fits vs. naive
  per-stage refitting). Per-model worker timing averaged `7.96s` for
  incremental log-likelihood filtering, `1,070.55s` for Stan Stage-1 + refresh
  sampling, and `154.78s` for Rao–Blackwellized multi-step scoring; max worker
  peak RSS was `954.7 MiB`. Total wall-clock on `16` workers was **`9,441.1s`**
  (`2h 37m 21s`) for the 104-model main grid plus **`685.6s`** (`11m 26s`) for
  the `2,048`-draw sensitivity run (`2h 48m 47s` total pipeline dispatch).
