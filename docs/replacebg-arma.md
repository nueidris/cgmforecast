# Classical Gaussian ARMA/X on frozen ReplaceBG training data

The pilot uses the [frozen ReplaceBG replication cohort](replacebg-replication.md)
with 24 participants, 11,403 common validation origins, four forecast horizons,
and a 72-observation person-relative expanding-prefix refit schedule. Initial
fit rows match the paired AR/X benchmark. The official held-out data are
outside the pipeline. Only past recorded boluses enter the fit and the
zero-new-bolus forecast scenario.

The pilot grid evaluates AR orders 0, 1, 4 and 5, MA orders 1 and 2, three
glucose scales, and models with or without the four bolus spline features.
Orders 4 and 5 are the micro-NLPD-selected AR/X orders on the identity and
softplus scales. Orders 0 and 1 cover simpler MA and ARMA structures. The
grid is a configurable 48-candidate pilot of the full $p=0,\ldots,12$,
$q=1,2,3$ search. The existing $q=0$ AR/X results are retained separately.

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
CGMFORECAST_WORKERS=4 Rscript scripts/run-replacebg-arma.R
```

The output directory is `outputs/replacebg-arma/`. It contains the frozen
cohort manifest, fit timings, per-stage diagnostics, softplus profiles,
horizon and patient-level scores, and candidate selection. Selection uses
micro NLPD averaged equally across the four horizons. The pilot estimates
are training-validation results.

## Training-validation results

| Scale | Best ARMA | Micro NLPD | Best ARMAX | Micro NLPD |
| --- | --- | ---: | --- | ---: |
| Identity | ARMA(5,1) | 4.525910 | ARMAX(5,1) | 4.527204 |
| Log | Log-ARMA(4,1) | 4.604760 | Log-ARMAX(4,1) | 4.607009 |
| Softplus | Softplus-ARMA(4,1) | 4.516150 | Softplus-ARMAX(5,1) | 4.517630 |

The corresponding AR and ARX representatives scored 4.525832 and
4.527154 for identity, 4.604669 and 4.606876 for log, and 4.516030
and 4.517583 for softplus. Across the six scale and covariate groups,
the best pilot MA model scored between 0.000046 and 0.000134 worse
than its AR or ARX reference. Softplus-ARMA(4,1) had a micro MSE of
669.65 and gMSE of 938.19, compared with 669.62 and 938.19 for
Softplus-AR(4). The differences are descriptive for this grid and cohort.

All 672 fits were eligible, stationary and invertible. All 16 softplus
profiles converged to interior solutions. Four workers completed fitting
and scoring in 262.13 seconds (263.87 seconds end to end). The initial
four-configuration identity timing run on the frozen sensitivity subset
took 12.31 seconds with one worker. The runs differ in sample and scope.

The package suite passed 354 expectations with mirai enabled. The fresh
synthetic pipeline completed eight targets and `R CMD check --no-manual`
reported `Status: OK`.
