# Conjugate Normal–Inverse-Gamma Bayesian AR/X and velocity-SETAR/X on ReplaceBG

This report documents exact Normal–Inverse-Gamma (NIG) conjugate Bayesian
inference for Gaussian (`identity`) and `softplus` AR/X and velocity-SETAR/X
models on the [frozen ReplaceBG training cohort](replacebg-replication.md)
(24 participants, 30,680 initial paired transitions, 42,954 paired transitions
across 14 LFO stages, 11,403 validation origins, 72-observation expanding-prefix
refit cadence, and zero-new-bolus forecast scenarios). Per the
[experimental protocol](experimental_protocol.md), **log-Gaussian Bayesian models
are excluded** from scope, and the two model families run strictly sequentially
on 22 workers to avoid concurrent memory contention.

## Prior, conjugate updating, and multi-step forecasting

Conditional on working-scale glucose $Z_{i,t} = T(Y_{i,t})$ (`identity` or
`softplus` with profiled initial-training scale $a^\star$ held fixed across all
14 stages to preserve conjugacy) and original-scale velocity regime
$S_{i,t} \in \{1, 2, 3\}$ for SETAR/X, each regression block follows
$Z = X \beta + \varepsilon$ with independent Normal–Inverse-Gamma prior:

$$
\sigma^2 \sim \mathrm{InvGamma}(a_0, b_0), \qquad
\beta \mid \sigma^2 \sim \mathcal{N}(m_0, \sigma^2 C_0),
$$

where $1/\sigma^2 \sim \mathrm{Gamma}(a_0, b_0)$ in shape–rate form
($\mathbb{E}[\sigma^2] = b_0 / (a_0 - 1)$ for $a_0 > 1$). Default configurable
hyperparameters are `m0 = 0`, diagonal `C0` with `intercept_var = 100`,
`ar_var = 10`, `xreg_var = 10`, `a0 = 2`, and `b0 = 25` (prior $\nu_0 = 2a_0 = 4$
degrees of freedom).

- **QR-stacked exact updating:** Posterior updates (`nig_posterior_from_stats()`,
  `update_nig_posterior_stats()`) stack the upper-triangular precision factor
  $[R_0, R_0 m_0]$ over centered incremental `gaussian_ar_stats` factors via a
  single QR decomposition without forming or inverting $X^\top X$. Sequential
  tranche updating reproduces full-prefix batch posteriors and marginal
  log-likelihoods (with `softplus` Jacobians) identically.
- **Static draws & finite-moment enforcement:** Each simulated trajectory draws
  $(\beta^{(s)}, \sigma^{2(s)})$ once via `draw_nig_posterior()` (using nested
  by-row `L'Ecuyer-CMRG` uniform streams) and holds those static parameters
  fixed across all horizon steps $h = 1, \ldots, 12$. For AR/X, future Gaussian
  innovations are marginalized analytically given each static draw; for
  velocity-SETAR/X, trajectories dynamically reassign original-scale velocity
  regimes at every step and Rao–Blackwellize the final Gaussian innovation at
  $h \in \{3, 6, 9, 12\}$. Original-scale predictive means and squared/absolute
  point losses are explicitly withheld (`NA`) whenever posterior degrees of
  freedom $\nu \le h$ ($\min_r \nu_r \le h$ for SETAR/X).

Run sequentially from the package root using:

```sh
CGMFORECAST_WORKERS=22 Rscript scripts/run-replacebg-bayesian-ar.R
CGMFORECAST_WORKERS=22 Rscript scripts/run-replacebg-bayesian-setar.R
```

Outputs are written to `cgmforecast/outputs/replacebg-bayesian-ar/` and
`cgmforecast/outputs/replacebg-bayesian-setar/`.

## Training-validation results

### 1. Conjugate Gaussian and Softplus AR/X (`48` configurations, `672` stage posteriors)

#### Micro-averaged AR/X winners (equal weight across origins and horizons)

| Scale | Family | Selected model | Micro NLPD (512) | Micro NLPD (2,048) | Micro ΔNLPD (512) | Micro MSE | Micro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Identity | AR | `Bayes-AR(4)` | 4.525715 | 4.525725 | −0.137705 | 670.94 | 937.16 |
| Identity | ARX | `Bayes-ARX(5)` | 4.526912 | 4.526849 | −0.136507 | 673.61 | 938.67 |
| Softplus | AR | `Bayes-Softplus-AR(4)` | 4.515915 | 4.515923 | −0.147505 | 669.63 | 938.28 |
| Softplus | ARX | `Bayes-Softplus-ARX(5)` | 4.517322 | 4.517264 | −0.146098 | 669.90 | 937.49 |

#### Macro-averaged AR/X winners (equal weight across participants and horizons)

| Scale | Family | Selected model | Macro NLPD (512) | Macro NLPD (2,048) | Macro ΔNLPD (512) | Macro MSE | Macro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Identity | AR | `Bayes-AR(11)` | 4.513217 | 4.513213 | −0.124397 | 642.75 | 912.76 |
| Identity | ARX | `Bayes-ARX(10)` | 4.511522 | 4.511601 | −0.126092 | 641.12 | 910.09 |
| Softplus | AR | `Bayes-Softplus-AR(12)` | 4.501648 | 4.501609 | −0.135965 | 641.10 | 913.58 |
| Softplus | ARX | `Bayes-Softplus-ARX(12)` | 4.500043 | 4.500055 | −0.137570 | 638.13 | 909.84 |

Bayesian conjugate AR/X selected the same `softplus` scales (`53.68–56.30`
mg/dL, `54.11` for `AR(4)` and `54.07` for `ARX(5)`) and matched or slightly
improved upon classical plug-in AR/X NLPD across all groups (`Bayes-Softplus-AR(4)`
micro `4.515915` vs. classical `4.516030`; `Bayes-Softplus-ARX(12)` macro
`4.500043` vs. classical `4.500325`). Monte Carlo shifts between `512` and
`2,048` static parameter draws were at most `7.96e-5` NLPD because future
innovations are integrated analytically.

### 2. Conjugate Gaussian and Softplus velocity-SETAR/X (`768` configurations, `10,752` stage posteriors)

#### Micro-averaged velocity-SETAR/X winners (`192` distinct triples)

| Scale | Family | Selected model | Micro NLPD (512) | Micro NLPD (2,048) | Micro NLPD (4,096) | Micro ΔNLPD (512) | Micro MSE | Micro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Identity | SETAR | `Bayes-SETAR(3,3,2)` | 4.543567 | 4.518527 | 4.510100 | −0.119853 | 669.40 | 935.41 |
| Identity | SETARX | `Bayes-SETARX(3,3,3)` | 4.545055 | 4.519982 | 4.510700 | −0.118365 | 675.23 | 940.04 |
| Softplus | SETAR | `Bayes-Softplus-SETAR(3,3,2)` | 4.537297 | 4.511882 | 4.504117 | −0.126123 | 669.85 | 937.60 |
| Softplus | SETARX | `Bayes-Softplus-SETARX(3,1,4)` | 4.541187 | 4.514027 | 4.505817 | −0.122232 | 671.67 | 938.24 |

#### Macro-averaged velocity-SETAR/X winners (`192` distinct triples)

| Scale | Family | Selected model | Macro NLPD (512) | Macro NLPD (2,048) | Macro NLPD (4,096) | Macro ΔNLPD (512) | Macro MSE | Macro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Identity | SETAR | `Bayes-SETAR(3,3,2)` | 4.542910 | 4.514834 | 4.506531 | −0.094704 | 641.03 | 911.50 |
| Identity | SETARX | `Bayes-SETARX(3,1,4)` | 4.539958 | 4.511391 | 4.504806 | −0.097656 | 640.88 | 909.44 |
| Softplus | SETAR | `Bayes-Softplus-SETAR(3,3,2)` | 4.533252 | 4.505274 | 4.497658 | −0.104362 | 641.65 | 913.99 |
| Softplus | SETARX | `Bayes-Softplus-SETARX(3,1,4)` | 4.532391 | 4.503698 | 4.496002 | −0.105223 | 638.81 | 908.87 |

#### Reused common-order velocity-SETAR/X winners ($p_1 = p_2 = p_3 \in \{1..4\}$)

Across all four scale × family pairs and both micro and macro aggregations, the
common-order winner was uniformly **`(3,3,3)`**. Evaluated at `4,096` draws:
- `Bayes-SETAR(3,3,3)`: Micro NLPD `4.510160` (`4.545013` at 512; MSE `669.40`, gMSE `935.70`); Macro NLPD `4.506576` (`4.544237` at 512; MSE `641.02`, gMSE `911.74`).
- `Bayes-SETARX(3,3,3)`: Micro NLPD `4.510700` (`4.545055` at 512; MSE `675.23`, gMSE `940.04`); Macro NLPD `4.504065` (`4.540446` at 512; MSE `640.78`, gMSE `909.04`).
- `Bayes-Softplus-SETAR(3,3,3)`: Micro NLPD **`4.503864`** (`4.538167` at 512; MSE `669.89`, gMSE `938.00`); Macro NLPD `4.497362` (`4.534140` at 512; MSE `641.68`, gMSE `914.35`).
- `Bayes-Softplus-SETARX(3,3,3)`: Micro NLPD `4.505044` (`4.541597` at 512; MSE `671.94`, gMSE `938.44`); Macro NLPD **`4.495449`** (`4.533126` at 512; MSE **`638.92`**, gMSE **`908.83`**).

At `4,096` draws, `Bayes-Softplus-SETARX(3,3,3)` (`4.495449` macro NLPD) and
`Bayes-Softplus-SETAR(3,3,3)` (`4.503864` micro NLPD) slightly edge out their
classical plug-in counterparts (`4.495951` and `4.504131`). Across the full
768-model Bayesian SETAR/X grid sorted directly by point losses,
`Bayes-SETAR(11,2,4)` minimized micro MSE (`660.98`, gMSE `922.23`, with
`Bayes-SETAR(10,2,4)` at `922.10` gMSE), `Bayes-Softplus-SETARX(12,2,4)`
minimized macro MSE (`631.87`, gMSE `898.08`), and `Bayes-SETARX(12,2,4)`
minimized macro gMSE (`897.24`, MSE `633.07`).

## Prior/posterior checks, MC sensitivity, and runtime

- **Prior-predictive & finite-moment checks:** Under `a0 = 2` ($\nu_0 = 4$),
  1-step Student-$t$ prior-predictive summaries across 500 initial-training
  histories yielded `prior_moment_finite_h3 = TRUE` and `FALSE` for
  $h \in \{6, 9, 12\}$. Once updated on training prefixes, every stage had
  $\nu \in [30,684, 42,785]$ for AR/X and $\min_r \nu_r \in [498, 709]$ (`n_r2`
  494–705) for SETAR/X, guaranteeing `moment_finite_h12 = TRUE` (`0` unavailable
  means, `0` invalid or divergent fits) across all 11,424 fits. All
  posterior-mean companion spectral radii stayed strictly `< 1` (`100%` across
  all regimes). All `24` AR/X and `384` SETAR/X `softplus` profiles converged
  to interior solutions (`0` boundary, `0` flat).
- **SETAR/X Monte Carlo sensitivity:** Increasing draws from `512` to `2,048`
  shifted equal-horizon NLPD by `−0.025` to `−0.029`, and from `2,048` to `4,096`
  by `−0.0066` to `−0.0104` (overall `4,096 − 512` shift `−0.033` to `−0.038`;
  max single-horizon shift `0.068`).
- **Sequential wall time (`CGMFORECAST_WORKERS=22`):**
  - Bayesian AR/X (`48` configs, `672` + `112` fits): `178.48 s` (`512`) +
    `216.08 s` (`2,048`) = **6m 36s** (`715 MB` coordinator RSS).
  - Bayesian SETAR/X (`768` configs, `10,752` + `112` + `112` fits): `2,382.81 s`
    (`512`) + `145.94 s` (`2,048`) + `249.59 s` (`4,096`) = **46m 21s**
    (`750 MB` coordinator RSS, `~10 GiB` total host RAM, zero swap pressure).
