# PSIS-LFO-CV vs. SMC-IBIS on Gaussian AR(1–12) on ReplaceBG

This report documents the empirical comparison of **Pareto-smoothed importance sampling leave-future-out cross-validation (PSIS-LFO-CV)** and **sequential Monte Carlo iterated batch importance sampling (SMC-IBIS)** against the **exact Normal–Inverse-Gamma (NIG) conjugate posterior sequence** for ordinary untransformed (`identity`) Gaussian `AR(1..12)` models (`n_xreg = 0`, no insulin covariates). All runs use the [frozen ReplaceBG training cohort](replacebg-replication.md) (`24` participants, `30,680` initial paired transitions growing to `42,781` at stage 14, `11,403` common validation origins, `45,612` origin–horizon targets, and `14` expanding-prefix stages at a `72`-observation refit cadence).

## Experimental design and algorithms

- **Scope & prior:** Restricted strictly to ordinary Gaussian `AR(p)` for `p ∈ {1, ..., 12}` under the same NIG conjugate prior as the [Bayesian conjugate benchmark](replacebg-bayesian-conjugate.md): `m0 = 0`, diagonal `C0` (`intercept_var = 100`, `ar_var = 10`), `a0 = 2`, `b0 = 25` ($\nu_0 = 4$).
- **Evaluated methods across particle/draw budgets `S ∈ {512, 2,048}` and `5` independent seeds (`20260501..20260505`):**
  1. `exact`: Exact NIG conjugate posterior draws (`draw_nig_posterior()`) refreshed from scratch at all 14 stages (stage-wise unbiased Monte Carlo comparator at budget `S`).
  2. `psis`: Expanding-window PSIS-LFO-CV (`psis_init()`, `psis_update_stage()`) initialized from exact stage-1 draws and updated via `loo::psis(log_ratios, r_eff = 1)` at stages `2..14`. When Pareto $\hat{k} > 0.7$, an exact conjugate refresh is triggered and cumulative log-ratios reset to `0`.
  3. `smc_conjugate`: Chopin (2002) IBIS (`smc_init()`, `smc_update_stage()`) reweighting particles by incremental batch log-likelihoods and triggering systematic resampling + exact conjugate refresh whenever $\mathrm{ESS} < 0.5 S$ (zero-rejuvenation-error IBIS reference).
  4. `smc_mh`: Practical nonconjugate-extensible Chopin IBIS using systematic resampling + `10` Random-Walk Metropolis–Hastings steps (`smc_rejuvenate_mh()`) in unconstrained $(\beta, \log \sigma^2)$ coordinates targeting the **full historical log-posterior** (`gaussian_ar_loglik_rows()` + `nig_log_prior_unconstrained()`), with empirical weighted Cholesky covariance scaling $2.38 / \sqrt{d + 1}$ and explicit accounting of historical likelihood evaluations.
- **High-precision exact reference (`exact_ref`):** Evaluated at `S = 4,096` exact conjugate draws (`seed = 20260405`) for every order `p ∈ {1, ..., 12}`. All weighted predictive densities, PITs, excursions, point means, and intervals share `forecast_weighted_gaussian_ar()` with exact analytical conditional-Gaussian innovation integration.

Reproduce worker profiling and the full benchmark from `cgmforecast/`:

```sh
Rscript scripts/benchmark-psis-smc-workers.R
CGMFORECAST_WORKERS=20 Rscript scripts/run-replacebg-psis-smc.R
```

Outputs are written to `cgmforecast/outputs/replacebg-psis-smc/`.

## Parallel worker memory and swap scaling

Before running the full `492`-job benchmark (`12` `exact_ref` + `4 methods × 2 budgets × 5 seeds × 12 orders`), host memory, swap delta, detached `mirai::daemon` RSS, and throughput were profiled across `{4, 8, 12, 16, 18, 20}` workers on a `36`-job representative subset (`AR(1, 4, 8, 12)`, all 4 methods, budgets `512` & `2,048`, `1` seed, `reference_draws = 2,048`) on the `31 GiB` RAM / `20`-logical-CPU host:

| Workers | Active Daemons | Wall Time (s) | Jobs / min | Speedup vs. 4w | Peak Process-Tree RSS (GiB) | Max Worker Peak RSS (MiB) | Min Available RAM (GiB) | Swap Delta (MiB) | Safe (`No Swap`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 4 | 4 | 259.34 | 8.33 | 1.00x | 2.03 | 397.2 | 24.68 | 0.0 | TRUE |
| 8 | 8 | 167.63 | 12.89 | 1.55x | 3.25 | 382.2 | 23.60 | 0.0 | TRUE |
| 12 | 12 | 158.94 | 13.59 | 1.63x | 4.38 | 395.6 | 22.57 | 0.0 | TRUE |
| 16 | 16 | 153.74 | 14.05 | 1.69x | 5.50 | 376.1 | 21.59 | 0.0 | TRUE |
| 18 | 18 | 155.28 | 13.91 | 1.67x | 6.07 | 395.0 | 21.04 | 0.0 | TRUE |
| **20** | **20** | **150.12** | **14.39** | **1.73x** | **6.60** | **385.0** | **20.59** | **0.0** | **TRUE (`recommended`)** |

Because per-worker RSS stays below `~400 MiB` (`434.1 MiB` max in the full `S = 4,096` run) thanks to chunked log-likelihood buffers and zero closure capture, **`20` workers** maximize throughput without swap (`6.60 GiB` total RSS out of `31 GiB`).

The full `492`-job (`6,888`-stage) benchmark completed on `20` workers in **`1,958.4s` (`32m 38s`, pipeline `32m 47.7s`)** with `38,923.3s` total worker CPU time, **`0` invalid stage evaluations**, `434.1 MiB` max worker RSS, and **`0.0 MiB` swap growth** (`19 GiB` available RAM throughout).

## Exact conjugate reference sanity check

At `S = 4,096`, `exact_ref` reproduces the Stage 6 `Bayes-AR(1..12)` results across all orders within `3.17e-4` NLPD (and `< 5.3e-5` NLPD for `p >= 2`):

- **Exact Micro NLPD winner:** `AR(4)` (`NLPD = 4.525741`, `ΔNLPD = −0.137679`, `MSE = 670.95`, `gMSE = 937.09`) vs. Stage 6 `4.525715` (`+2.6e-5`).
- **Exact Macro NLPD winner:** `AR(11)` (`NLPD = 4.513203`, `ΔNLPD = −0.124410`, `MSE = 642.77`, `gMSE = 912.84`) vs. Stage 6 `4.513217` (`−1.3e-5`).

## Predictive accuracy across methods and budgets

Mean predictive metrics and mean absolute approximation errors (`|method − exact_ref|`) pooled across all `12` AR orders × `5` seeds (`60` runs per cell):

### Micro-averaged predictive performance & approximation errors

| Budget ($S$) | Method | Mean NLPD (SD) | Mean \|NLPD Err\| | Mean ΔNLPD | Mean MSE | Mean \|MSE Err\| | Mean gMSE | Mean \|gMSE Err\| |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | `exact` | 4.5824 (0.1788) | 3.22e-5 | −0.081019 | 688.41 | 0.0316 | 957.32 | 0.0656 |
| 512 | `psis` | 4.5824 (0.1787) | 8.76e-5 | −0.081054 | 688.40 | 0.0820 | 957.33 | 0.1825 |
| 512 | `smc_conjugate` | 4.5824 (0.1788) | 3.64e-5 | −0.081014 | 688.41 | 0.0392 | 957.33 | 0.0777 |
| 512 | `smc_mh` | 4.5824 (0.1788) | 6.13e-5 | −0.081048 | 688.38 | 0.0794 | 957.31 | 0.1485 |
| 2,048 | `exact` | 4.5824 (0.1788) | 1.84e-5 | −0.081023 | 688.41 | 0.0203 | 957.32 | 0.0453 |
| 2,048 | `psis` | 4.5824 (0.1788) | 4.02e-5 | −0.081003 | 688.41 | 0.0427 | 957.32 | 0.1081 |
| 2,048 | `smc_conjugate` | 4.5824 (0.1788) | 2.06e-5 | −0.081021 | 688.41 | 0.0226 | 957.32 | 0.0493 |
| 2,048 | `smc_mh` | 4.5824 (0.1788) | 3.28e-5 | −0.081026 | 688.40 | 0.0418 | 957.30 | 0.0822 |

### Macro-averaged predictive performance & approximation errors

| Budget ($S$) | Method | Mean NLPD (SD) | Mean \|NLPD Err\| | Mean ΔNLPD | Mean MSE | Mean \|MSE Err\| | Mean gMSE | Mean \|gMSE Err\| |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | `exact` | 4.5630 (0.1580) | 3.04e-5 | −0.074647 | 657.68 | 0.0272 | 931.34 | 0.0681 |
| 512 | `psis` | 4.5629 (0.1580) | 8.61e-5 | −0.074690 | 657.67 | 0.0550 | 931.34 | 0.1872 |
| 512 | `smc_conjugate` | 4.5630 (0.1580) | 3.52e-5 | −0.074650 | 657.68 | 0.0289 | 931.34 | 0.0748 |
| 512 | `smc_mh` | 4.5629 (0.1580) | 5.79e-5 | −0.074687 | 657.65 | 0.0478 | 931.34 | 0.1435 |
| 2,048 | `exact` | 4.5630 (0.1580) | 1.53e-5 | −0.074652 | 657.68 | 0.0155 | 931.34 | 0.0415 |
| 2,048 | `psis` | 4.5630 (0.1581) | 3.92e-5 | −0.074638 | 657.68 | 0.0310 | 931.34 | 0.1052 |
| 2,048 | `smc_conjugate` | 4.5630 (0.1580) | 1.84e-5 | −0.074653 | 657.67 | 0.0177 | 931.33 | 0.0511 |
| 2,048 | `smc_mh` | 4.5630 (0.1580) | 2.62e-5 | −0.074663 | 657.67 | 0.0272 | 931.31 | 0.0997 |

Across horizons ($h \in \{3, 6, 9, 12\}$, i.e., `15, 30, 45, 60` min at `S = 2,048`), predictive errors grow monotonically with horizon while remaining very small (`< 6.1e-5` NLPD even at `h = 12`): for Micro `h = 3` vs `h = 12`, mean `|NLPD Err|` rises from `1.19e-5` to `2.29e-5` (`exact`), `1.38e-5` to `2.66e-5` (`smc_conjugate`), `1.80e-5` to `4.95e-5` (`smc_mh`), and `2.33e-5` to `6.04e-5` (`psis`). Brier score differences vs. `exact_ref` are `< 2.1e-6`, PICP differences `< 6e-5`, and MPIW differences `< 0.008 mg/dL`.

## Posterior approximation accuracy

Mean standardized posterior moment and quantile errors relative to the exact NIG analytical posterior (`nig_posterior_exact_summary()`), averaged across all 14 expanding-prefix stages and 60 `(order × seed)` runs per cell:

| Budget ($S$) | Method | Mean Max Std Mean Err ($\beta$) | Final Stage Std Mean Err ($\beta$) | Mean Std Mean Err ($\sigma^2$) | Mean Rel SD Err ($\beta$) | Mean Rel SD Err ($\sigma^2$) | Mean Std Quantile Err ($\beta$) | Mean Std Quantile Err ($\sigma^2$) |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | `exact` | 0.0670 | 0.0658 | 0.0359 | 0.0507 | 0.0253 | 0.1568 | 0.0771 |
| 512 | `smc_conjugate` | 0.0730 | 0.0632 | 0.0394 | 0.0550 | 0.0277 | 0.1723 | 0.0872 |
| 512 | `smc_mh` | 0.1295 | 0.1161 | 0.1147 | 0.0781 | 0.0552 | 0.2360 | 0.1692 |
| 512 | `psis` | 0.1377 | 0.1533 | 0.0874 | 0.0935 | 0.0569 | 0.3058 | 0.1694 |
| 2,048 | `exact` | 0.0341 | 0.0345 | 0.0180 | 0.0251 | 0.0122 | 0.0771 | 0.0368 |
| 2,048 | `smc_conjugate` | 0.0372 | 0.0341 | 0.0195 | 0.0276 | 0.0134 | 0.0853 | 0.0389 |
| 2,048 | `smc_mh` | 0.0735 | 0.0660 | 0.0583 | 0.0415 | 0.0287 | 0.1291 | 0.0895 |
| 2,048 | `psis` | 0.0737 | 0.0775 | 0.0442 | 0.0524 | 0.0311 | 0.1701 | 0.1025 |

Both `exact` and `smc_conjugate` halve posterior errors cleanly from `S = 512` to `S = 2,048` (`~1/√S`), with `smc_conjugate` tracking `exact` within `~9%`. `smc_mh` and `psis` achieve comparable standardized parameter-mean error (~`0.074 SD` at `S = 2,048`, ~`2x` ideal exact sampling), with `smc_mh` maintaining tighter tail/quantile accuracy (`0.129 SD` vs. `0.170 SD` for `psis`) because periodic MH rejuvenation prevents importance weight concentration across multiple `72`-step blocks.

## Diagnostics, computational cost, and historical-likelihood accounting

| Budget ($S$) | Method | Mean Refreshes (`/13`) | Mean Rejuv. (`/13`) | Mean Max $\hat{k}$ | Mean ESS | Mean Min ESS | Mean MH Accept | Mean Hist LL Evals | Mean Inference Time (s) | Mean Hist LL Time (s) | Mean Pred Time (s) | Mean Job Wall (s) |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | `exact` | 13.00 | 0.00 | — | 512.0 | 512.0 | — | 0 | 0.019 | 0.00 | 17.89 | 17.98 |
| 512 | `psis` | 2.13 | 0.00 | 1.016 | 245.1 | 44.3 | — | 0 | 0.059 | 0.00 | 15.67 | 15.81 |
| 512 | `smc_conjugate` | 0.00 | 8.13 | — | 455.5 | 285.6 | 1.000 | 0 | 0.075 | 0.00 | 15.64 | 15.79 |
| 512 | `smc_mh` | 0.00 | 7.98 | — | 455.8 | 289.5 | 0.290 | 1.593e9 | 56.30 | 56.01 | 21.26 | 77.68 |
| 2,048 | `exact` | 13.00 | 0.00 | — | 2,048.0 | 2,048.0 | — | 0 | 0.052 | 0.00 | 62.73 | 62.87 |
| 2,048 | `psis` | 1.83 | 0.00 | 1.021 | 930.6 | 128.6 | — | 0 | 0.272 | 0.00 | 62.48 | 62.99 |
| 2,048 | `smc_conjugate` | 0.00 | 8.23 | — | 1,826.0 | 1,148.4 | 1.000 | 0 | 0.293 | 0.00 | 62.51 | 62.92 |
| 2,048 | `smc_mh` | 0.00 | 8.20 | — | 1,828.2 | 1,160.6 | 0.281 | 6.529e9 | 231.02 | 230.07 | 76.29 | 307.59 |

Key operational findings:

1. **PSIS refresh savings vs. $\hat{k}$ behavior:** `psis` reduces exact posterior refreshes by **84%–86%** (`1.83`–`2.13` refreshes vs. `13` full refits), typically refreshing only around stages `6` and `10` where cumulative glucose trajectory shifts push `pareto_k > 0.7` (average max trigger $\hat{k} \approx 1.02$, minimum ESS `~128.6` at `S = 2,048`).
2. **Dimensionality scaling:** Higher AR orders concentrate the likelihood ratio slightly more: at `S = 2,048`, `psis` refreshes grow from `1.0` (`p = 1..4`) to `2.4–2.8` (`p = 7..12`); `smc_mh` rejuvenations rise from `5.0` (`p = 1`) to `9.0–9.8` (`p = 9..12`), while MH acceptance stays well-calibrated from `32.2%` (`p = 1`) to `26.5%–27.0%` (`p = 9..12`).
3. **Why full-history cost matters for SMC:** When analytical conjugate refreshes are available (`exact`, `smc_conjugate`, conjugate-refreshed `psis`), inference overhead is negligible (`0.02s–0.29s`), and forecasting (`15.6s–62.7s`) dominates. When nonconjugate MH rejuvenation visits the observation history (`smc_mh`), total job runtime increases **4.9x** at `S = 2,048` (`307.59s` vs. `62.99s`) — with **`99.6%` (`230.07s / 231.02s`) of inference time spent evaluating the `~6.53 billion` cumulative historical observation likelihoods** (note that in an `O(1)` sufficient-stat world SMC looks artificially cheap, whereas in nonconjugate state-space/GARCH models full-history sweeps scale with `S × n_t × M`). Prediction in `smc_mh` is also slightly slower (`76.3s` vs. `62.5s`) because all `2,048` MH-moved distinct particles carry non-identical weights across steps.

## Model-selection agreement and selection regret

Selection regret $\mathrm{Regret}(A) = J_{\mathrm{exact}}(p_{\text{selected by } A}) - \min_{p=1..12} J_{\mathrm{exact}}(p)$ evaluated against `exact_ref` (`AR(4)` Micro best = `4.525741`; `AR(11)` Macro best = `4.513203`):

| Aggregation | Budget ($S$) | Method | Agreement Rate (`/5` seeds) | Mean NLPD Regret | Max NLPD Regret | Spearman $\rho$ (SD) | Kendall $\tau$ | MSE Diff at Selected | gMSE Diff at Selected |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Micro | 512 | `exact` | 0.60 (`3/5`) | 6.69e-6 | 1.67e-5 | 0.973 (0.022) | 0.921 | 0.125 | 0.789 |
| Micro | 512 | `psis` | 0.40 (`2/5`) | 1.00e-5 | 1.67e-5 | 0.961 (0.021) | 0.885 | 0.084 | 0.526 |
| Micro | 512 | `smc_conjugate` | 0.80 (`4/5`) | 3.34e-6 | 1.67e-5 | 0.983 (0.013) | 0.945 | 0.167 | 1.051 |
| Micro | 512 | `smc_mh` | 0.60 (`3/5`) | 6.69e-6 | 1.67e-5 | 0.976 (0.011) | 0.915 | 0.125 | 0.789 |
| Micro | 2,048 | `exact` | **1.00** (`5/5`) | **0.00** | **0.00** | **0.993** (0.009) | **0.976** | 0.209 | 1.314 |
| Micro | 2,048 | `psis` | 0.40 (`2/5`) | 1.00e-5 | 1.67e-5 | 0.976 (0.026) | 0.927 | 0.084 | 0.526 |
| Micro | 2,048 | `smc_conjugate` | **1.00** (`5/5`) | **0.00** | **0.00** | 0.986 (0.013) | 0.952 | 0.209 | 1.314 |
| Micro | 2,048 | `smc_mh` | 0.60 (`3/5`) | 6.69e-6 | 1.67e-5 | 0.980 (0.017) | 0.939 | 0.125 | 0.789 |
| Macro | 512 | `exact` | 0.80 (`4/5`) | 2.65e-6 | 1.32e-5 | 0.983 (0.009) | 0.939 | 0.001 | 0.015 |
| Macro | 512 | `psis` | 0.40 (`2/5`) | 7.94e-6 | 1.32e-5 | 0.966 (0.008) | 0.897 | 0.004 | 0.044 |
| Macro | 512 | `smc_conjugate` | 0.60 (`3/5`) | 5.30e-6 | 1.32e-5 | 0.989 (0.006) | 0.952 | 0.003 | 0.029 |
| Macro | 512 | `smc_mh` | 0.40 (`2/5`) | 7.94e-6 | 1.32e-5 | 0.989 (0.009) | 0.958 | 0.004 | 0.044 |
| Macro | 2,048 | `exact` | **0.80** (`4/5`) | 2.65e-6 | 1.32e-5 | **0.993** (0.007) | **0.970** | 0.001 | 0.015 |
| Macro | 2,048 | `psis` | 0.60 (`3/5`) | 5.30e-6 | 1.32e-5 | 0.980 (0.017) | 0.933 | 0.003 | 0.029 |
| Macro | 2,048 | `smc_conjugate` | **0.80** (`4/5`) | 2.65e-6 | 1.32e-5 | 0.992 (0.006) | 0.964 | 0.001 | 0.015 |
| Macro | 2,048 | `smc_mh` | 0.40 (`2/5`) | 7.94e-6 | 1.32e-5 | 0.986 (0.000) | 0.939 | 0.004 | 0.044 |

**Interpretation of near-tie order switching:** Every single Micro disagreement switched strictly between `AR(4)` (`4.525741`) and near-tied `AR(5)` (`4.525758`, exact gap only `1.67e-5` NLPD), and every Macro disagreement switched strictly between `AR(11)` (`4.513203`) and `AR(12)` (`4.513217`, exact gap only `1.32e-5` NLPD). Consequently, **worst-case NLPD selection regret across all `16` method–budget–seed combinations never exceeded `1.67e-5` (`< 0.00002` nats)**, and rank correlations exceeded `0.96` everywhere (`>= 0.976` at `S = 2,048`). Notice `AR(5)` also happens to have lower exact MSE (`670.74`) and gMSE (`935.78`) than `AR(4)` (`670.95` / `937.09`), explaining why `AR(5)` picks show slightly smaller `MSE Diff` relative to the global MSE minimum.

## Practical guidance for later nonconjugate Bayesian models

- **PSIS-LFO-CV (`loo::psis`)** cuts full posterior refits by **~85%** while holding predictive NLPD approximation error within `4e-5` (`S = 2,048`) and max regret at `1.67e-5`, making it the most compute-efficient sequential validator when a single HMC/MCMC refit is expensive (e.g., `softplus` with learned scale or state-space models), provided Pareto $\hat{k} \le 0.7$ triggers refits promptly.
- **SMC-IBIS** achieves tighter posterior quantile accuracy (`~24%` lower beta quantile error at `S = 2,048`) and higher ESS (`~1,828` vs. `931`) than PSIS when observations induce moderate shifts, **but** when analytical conjugate updates are unavailable and rejuvenation must traverse cumulative history (`smc_mh`), historical likelihood evaluation (`6.53 billion` scalar observations across `14` stages at `S = 2,048`) dominates total runtime (`~4.9x` slower than exact/PSIS in this benchmark). Always benchmark exact historical-rejuvenation cost explicitly rather than extrapolating constant-per-step cost to nonconjugate IBIS.
