# Classical Gamma-GARMA/X on ReplaceBG training data

The pilot uses the previously frozen cohort of 24 participants, 11,403
validation origins, 30,680 initial paired fitting transitions, and 14
expanding-prefix stages with a 72-observation refit interval. The four
forecast horizons are 15, 30, 45 and 60 minutes. Training and forecasts use
the recorded-normal-bolus definition. The official test file is outside
this workflow.

## Specification and numerical procedure

The likelihood follows the observation-driven GARMA approach with the
project's structural bolus regression. Given the known history,
$Y_t$ has a Gamma distribution with shape $a$ and conditional mean
$\mu_t=\exp(\eta_t)$. Its rate is $a/\mu_t$ and variance is
$\mu_t^2/a$. The model is

$$
\eta_t = c + \sum_{j=1}^p \phi_j \log Y_{t-j}
       + \sum_{j=1}^q \theta_j e_{t-j} + \beta^\mathsf{T} X_{t-1},
\qquad e_t=\log Y_t-\eta_t.
$$

The residual is on the link scale and its conditional mean is
$\operatorname{digamma}(a)-\log(a)$. See the
[original GARMA framework](https://doi.org/10.1198/016214503388619238).
Initial residuals are set to zero for every contiguous paired run and
are reset at gaps. All eligible conditional response rows contribute.

Joint conditional maximum likelihood estimates the structural coefficients
and the log shape with an analytic recursive gradient and L-BFGS-B.
There is one starting point, based on log-scale OLS with zero MA terms.
The log shape is bounded by −12 and +12. Fits at the shape boundary,
failed optimizations and failures of the log-scale AR/MA root checks
are marked ineligible. The checks use the AR polynomial
$1-\sum_j\phi_j u^j$ and the MA polynomial $1+\sum_j\theta_j u^j$.

Under fixed fitted parameters and the known no-new-bolus scenario, future
link-scale residuals are independent log-Gamma shocks. Conditional means
are obtained from their Gamma fractional moments. If any required moment
does not exist, mean-based losses are unavailable. For density, PIT,
intervals and excursion probabilities, the final Gamma observation is
integrated out analytically conditional on simulated previous shocks.
Each stage uses a common random stream across origins and configurations;
the sensitivity run nests the original paths inside the larger draw count.
The sensitivity run re-evaluates the primary micro winner from each
combination of with/without bolus and with/without MA terms, holding
the winning order fixed.

The benchmark evaluates the full AR-order grid $p \in \{0, 1, \ldots, 12\}$
and $q \in \{0, 1, 2\}$, excluding the null model $p = q = 0$. There are **76
configurations** (including the Gamma-AR/X special cases with $q = 0$) across
14 expanding-prefix stages (1,064 main fits). The primary search uses 512
shared paths and the sensitivity calculation re-evaluates the four micro
winners at 2,048 paths (56 fits).

Run from the package root using:

    CGMFORECAST_WORKERS=16 Rscript scripts/run-replacebg-garma.R

Outputs in `outputs/replacebg-garma/` include the frozen cohort fingerprint,
micro and macro NLPD, MSE, gMSE, horizon and participant scores, filter-fit
diagnostics and the paired simulation sensitivity table. Candidate selection
gives the four horizons equal weight.

## Training-validation results

### Micro-averaged winners (equal weight across horizons)

| Bolus terms | MA terms | Selected model | Micro NLPD (512) | Micro NLPD (2,048) | Micro ΔNLPD (512) | Micro MSE | Micro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| No | No | Gamma-GARMA(3,0) | 4.890710 | 4.804582 | +0.227290 | 688.37 | 978.53 |
| No | Yes | Gamma-GARMA(2,1) | 4.895372 | 4.812513 | +0.231952 | 685.22 | 974.80 |
| Four splines | No | Gamma-GARMAX(3,0) | 4.921006 | 4.833258 | +0.257586 | 693.66 | 989.89 |
| Four splines | Yes | Gamma-GARMAX(4,2) | 4.926512 | 4.843425 | +0.263092 | 690.02 | 985.16 |

### Macro-averaged winners (equal weight across participants and horizons)

| Bolus terms | MA terms | Selected model | Macro NLPD (512) | Macro NLPD (2,048) | Macro ΔNLPD (512) | Macro MSE | Macro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| No | No | Gamma-GARMA(3,0) | 4.850004 | 4.775206 | +0.212390 | 660.08 | 954.46 |
| No | Yes | Gamma-GARMA(2,1) | 4.856798 | 4.784039 | +0.219184 | 657.95 | 952.72 |
| Four splines | No | Gamma-GARMAX(3,0) | 4.869869 | 4.793326 | +0.232255 | 659.76 | 957.44 |
| Four splines | Yes | Gamma-GARMAX(4,2) | 4.877770 | 4.804650 | +0.240156 | 657.60 | 955.69 |

Restoring the full $p \in \{0, \ldots, 12\}$ grid shifted all four winners to
`Gamma-GARMA(3,0)`, `Gamma-GARMA(2,1)`, `Gamma-GARMAX(3,0)`, and
`Gamma-GARMAX(4,2)` (identical across micro and macro NLPD). Increasing path
count from 512 to 2,048 preserved the exact winner ordering, lowered
equal-horizon micro NLPD by 0.083–0.088 (max single-horizon shift 0.146) and
macro NLPD by 0.073–0.077 (max single-horizon shift 0.119), and left the exact
analytical Gamma predictive means, MSE, and gMSE unchanged. All scored
forecasts had finite means (`0` unavailable means). All four models remained
well above Softplus-AR(4) (micro NLPD 4.516030, micro MSE 669.62, micro gMSE
938.19) and Softplus-ARMAX(12,1) (macro NLPD 4.500322, macro MSE 638.05, macro
gMSE 909.58) on every metric.

The main run evaluated **1,064 fits** across 76 configurations: 980 fits were
eligible and 84 `optimization_failed` fits across 22 configurations rendered
those 22 configurations ineligible for selection (54 of 76 configurations fully
eligible across all 14 stages). All 56 sensitivity fits at 2,048 paths were
eligible. On 16 workers, the main grid took **518.48 seconds** and the
sensitivity check took **126.24 seconds** (total **644.72 seconds**, 10m 45s).
The package suite passed 375 expectations (1 opt-in parallel skip) and
`R CMD check --no-manual` reported `Status: OK`.
