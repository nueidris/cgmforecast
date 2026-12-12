# Classical Gaussian ARMA/X on frozen ReplaceBG training data

The pilot uses the [frozen ReplaceBG replication cohort](replacebg-replication.md)
with 24 participants, 11,403 common validation origins, four forecast horizons,
and a 72-observation person-relative expanding-prefix refit schedule. Initial
fit rows match the paired AR/X benchmark. The official held-out data are
outside the pipeline. Only past recorded boluses enter the fit and the
zero-new-bolus forecast scenario.

The benchmark evaluates the full AR-order grid $p \in \{0, 1, \ldots, 12\}$
with MA orders $q \in \{1, 2\}$ (excluding the null model $p = q = 0$), three
glucose scales (identity, log, softplus), and models with or without the four
bolus spline features — **156 configurations** across 14 expanding-prefix
stages (2,184 conditional fits). The existing $q = 0$ AR/X results are retained
separately.

## Conditional likelihood and forecasts

For transformed or original glucose $z_t$, the conditional mean is

$$c + \sum_j \phi_j z_{t-j} + \sum_j \theta_j e_{t-j}
+ \beta^\mathsf{T} X_{t-1}.$$

The bolus contribution is in the conditional mean recursion.
With $\sigma^2 = \mathrm{RSS}/n$ profiled out, Gaussian conditional maximum
likelihood minimizes $n\log(\mathrm{RSS}/n)/2$. The optimization uses BFGS
with an analytical recursive gradient, initialized from OLS with zero MA
coefficients. This is a single-start conditional optimization. Stationarity
and invertibility are checked after estimation using the roots of
$1-\sum_j\phi_j u^j$ and $1+\sum_j\theta_j u^j$.
Ineligible fits are recorded and the corresponding candidate is excluded
from selection.

Innovations are initialized at zero at the start of each uninterrupted
paired fitting run. Gaps in qualifying paired rows reset the state, as do
independent trajectories. All paired response rows contribute. With the
stage's fitted coefficients fixed, the innovation state for each forecast
uses only filtered innovations dated at or before its origin. An origin
immediately after the paired history becomes available may have zero initial
innovation history. Forecast means recurse with future innovations set to
their conditional mean of zero. Conditional forecast variances sum the squared
ARMA impulse responses multiplied by the fitted innovation variance.

Softplus profiles the original-scale likelihood separately for every
order pair and covariate specification on the initial prefix. The
starting grid has nine log-spaced scales between 0.01 and 10 times the
initial response median, followed by bounded local refinement with the
existing likelihood optimizer. The selected scale is frozen in the LFO
refits. Log and softplus scoring uses the transformation Jacobian and
original-scale predictive means.

```sh
CGMFORECAST_WORKERS=16 Rscript scripts/run-replacebg-arma.R
```

The output directory is `outputs/replacebg-arma/`. It contains the frozen
cohort manifest, fit timings, per-stage diagnostics, softplus profiles,
horizon and patient-level scores, and candidate selection. Selection uses
equal-horizon NLPD averaged across the four horizons, reporting both micro
and macro NLPD, MSE, and gMSE. The estimates are training-validation results.

## Training-validation results

### Micro-averaged winners (equal weight across horizons)

| Scale | Family | Selected model | Micro NLPD | Micro ΔNLPD | Micro MSE | Micro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Identity | ARMA | ARMA(5,1) | 4.525910 | −0.137510 | 670.74 | 935.79 |
| Identity | ARMAX | ARMAX(5,1) | 4.527204 | −0.136215 | 673.51 | 938.58 |
| Log | ARMA | Log-ARMA(4,1) | 4.604760 | −0.058660 | 680.74 | 955.45 |
| Log | ARMAX | Log-ARMAX(4,1) | 4.607009 | −0.056410 | 683.63 | 962.28 |
| Softplus | ARMA | Softplus-ARMA(4,1) | 4.516150 | −0.147270 | 669.65 | 938.19 |
| Softplus | ARMAX | Softplus-ARMAX(5,1) | 4.517630 | −0.145790 | 669.86 | 937.45 |

### Macro-averaged winners (equal weight across participants and horizons)

| Scale | Family | Selected model | Macro NLPD | Macro ΔNLPD | Macro MSE | Macro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| Identity | ARMA | ARMA(11,1) | 4.513370 | −0.124244 | 642.77 | 912.86 |
| Identity | ARMAX | ARMAX(11,1) | 4.511771 | −0.125843 | 641.05 | 909.93 |
| Log | ARMA | Log-ARMA(4,2) | 4.588281 | −0.049333 | 651.85 | 931.86 |
| Log | ARMAX | Log-ARMAX(4,1) | 4.587809 | −0.049805 | 650.01 | 931.16 |
| Softplus | ARMA | Softplus-ARMA(12,1) | 4.501751 | −0.135863 | 641.12 | 913.90 |
| Softplus | ARMAX | Softplus-ARMAX(12,1) | 4.500322 | −0.137292 | 638.05 | 909.58 |

Expanding the grid to the full $p \in \{0, \ldots, 12\}$ left the micro winners
at $p \in \{4, 5\}$ (where Softplus-ARMA(4,1) scored 4.516150 micro NLPD,
669.65 micro MSE, and 938.19 micro gMSE vs. 4.516030, 669.62, and 938.19 for
Softplus-AR(4)), while shifting the identity and softplus **macro** winners to
higher AR orders ($p = 11, 12$), with **Softplus-ARMAX(12,1)** achieving the
lowest macro NLPD (4.500322), macro MSE (638.05), and macro gMSE (909.58).
Macro averages favored ARMAX over ARMA across all three scales, whereas micro
averages favored ARMA over ARMAX.

All **2,184 fits** across all 156 configurations were eligible, stationary, and
invertible (0 invalid fits). All 52 softplus profiles converged to interior
solutions. Sixteen workers completed fitting and scoring in **391.30 seconds**
(6m 31.5s). The package suite passed 375 expectations (1 opt-in parallel skip)
and `R CMD check --no-manual` reported `Status: OK`.
