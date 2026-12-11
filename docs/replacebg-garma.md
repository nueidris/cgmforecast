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

The pilot uses $p$ in {0, 1, 4, 5} and $q$ in {0, 1, 2}, excluding
$p=q=0$. There are 22 configurations including the Gamma-AR/X special
cases with $q=0$. The primary search uses 512 shared paths and the
sensitivity calculation uses 2,048 paths. More extensive order and
simulation grids remain configurable.

Run from the package root using:

    CGMFORECAST_WORKERS=4 Rscript scripts/run-replacebg-garma.R

Outputs in outputs/replacebg-garma/ include the frozen cohort fingerprint,
micro and macro NLPD, MSE, gMSE, horizon and participant scores, filter-fit
diagnostics and the paired simulation sensitivity table. Candidate
selection gives the four horizons equal weight.

## Training-validation results

| Bolus terms | MA terms | Winner at 512 paths | Micro NLPD, 512 | Micro NLPD, 2,048 | Micro MSE | Micro gMSE |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| No | No | Gamma-GARMA(4,0) | 4.899325 | 4.817604 | 684.72 | 974.32 |
| No | Yes | Gamma-GARMA(4,2) | 4.899786 | 4.818089 | 685.14 | 975.88 |
| Four splines | No | Gamma-GARMAX(4,0) | 4.933593 | 4.848481 | 690.00 | 985.30 |
| Four splines | Yes | Gamma-GARMAX(4,1) | 4.929463 | 4.844489 | 689.87 | 984.99 |

The selected Gamma models retained their ordering with more paths, but
their absolute NLPD fell by about 0.082–0.085. At individual horizons the
largest absolute shift was 0.133. These two resolutions establish
material simulation sensitivity. The 2,048-path values are a sensitivity
result, and the small differences among the Gamma models do not establish
a resolved ranking of the entire candidate grid. All four values remained
higher than the prior Softplus-AR(4) micro NLPD of 4.516030 at the tested
resolutions. The exact Gamma predictive means and mean-based losses were
unchanged across path counts. All scored forecasts had finite means.

The main run evaluated 308 fits. Fourteen optimizer iteration-limit
failures across three configurations made those configurations ineligible
for selection. The 56 sensitivity fits for the selected configurations
were all eligible. On four workers, the main grid took 210.48 seconds and
the sensitivity check took 84.76 seconds. Total wall clock was 297.18
seconds. The formula, likelihood gradient, Gamma GLM reduction,
one-step distribution, analytical forecast mean and paired LFO grid
all had synthetic checks. The fresh spline smoke pipeline completed
and the built package passed R CMD check.
