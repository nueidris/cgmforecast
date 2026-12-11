# ReplaceBG Gaussian AR/X transformation comparison

The run uses the [frozen 24-participant training cohort](replacebg-replication.md)
with 30,680 initial paired fitting transitions, 11,403 common validation
origins and 45,612 scored targets per eligible model. It verifies the cohort
and origin fingerprints, exact equality of scored origin keys and fit-row
counts, and that each participant's fitted prefix ends before their scored
origin. The pooled LFO schedule refits every 72 eligible glucose observations
per participant. All four horizons use the same selected order per model
class. The official test partition is outside this workflow.

The candidate grid includes identity, log and softplus Gaussian AR and
four-spline ARX at orders 1–12. Dose histories and the no-new-bolus scenario
are inherited from the paired replication. Transformations apply only to
glucose. Fit the Gaussian likelihood on the model scale and use the
original-scale density, including its change-of-variables Jacobian, for
validation. The log model uses the lognormal mean. Softplus predictive
means use deterministic integration over the Gaussian latent marginal.
The persistence and extrapolation references use the same matched rows
and prefix-only calibration as the replication.

For each softplus order and covariate specification, profile the
original-scale conditional likelihood on the initial fitting transitions
using the Jacobian. The lower and upper bounds are 0.01 and 10 times the
median initial response, respectively. Use the existing 25-point grid
spaced on the log scale and refine the best eligible cell locally. The
scale for each candidate stays fixed during all validation refits.
The output includes each tested grid point, selected scale, bounds, initial
sample size, likelihood range, convergence and boundary flags.

```sh
Rscript scripts/run-replacebg-transformations.R
```

The CSV files under `outputs/replacebg-transformations/` contain the
frozen-cohort manifest, complete candidate and horizon scores, patient
aggregates, matched-order comparisons, profile diagnostics, and fit
diagnostics. The primary selection criterion is micro-averaged NLPD on the
glucose scale with four equally weighted horizons.

## Training validation results

| Scale | Selected AR | Micro NLPD | Selected ARX | Micro NLPD | ARX − AR |
| --- | --- | ---: | --- | ---: | ---: |
| Identity | AR(4) | 4.525832 | ARX(5) | 4.527154 | +0.001321 |
| Log | Log-AR(4) | 4.604669 | Log-ARX(4) | 4.606876 | +0.002207 |
| Softplus | Softplus-AR(4) | 4.516030 | Softplus-ARX(5) | 4.517583 | +0.001554 |

The identity horizon NLPDs and score counts reproduced the prior replication
exactly. Softplus improved each family's micro NLPD over identity by about
0.01 and both softplus winners improved at every horizon. Log was worse
than identity at each horizon for both families. All six representatives
improved on probabilistic persistence in average micro NLPD. The matched
orders nearest the family winners showed the same direction for the ARX
comparison. Under macro weighting, Softplus-ARX(12) scored 4.500325
and Softplus-AR(12) scored 4.501756. These descriptive results refer to
the recorded-normal-bolus cohort and overlap across forecast origins.

All 24 softplus profiles converged, with scales between 53.68 and 56.30
mg/dL inside the shared 1.65–1,650 mg/dL search interval. No profile was
flagged as flat or a boundary solution. The micro-selected softplus
scales were 54.11 and 54.07 mg/dL for AR(4) and ARX(5), respectively.

All 1,008 candidate fits across 14 stages were eligible. The full run took
296.68 seconds wall clock with about 1.66 GiB peak RSS. The package suite
passed 312 expectations, the fresh synthetic spline smoke pipeline completed
all eight targets, and `R CMD check --no-manual` reported `Status: OK`.

## Point forecast losses and computational benchmarks

Micro NLPD gives every forecast origin the same weight within a horizon.
Macro NLPD first averages origins within each participant and gives each
participant the same weight within a horizon. Both give the four horizons
equal weight. MSE and gMSE use the same aggregation rules and predictive
means on the glucose scale. MSE averages squared errors. The implemented
gMSE upweights overprediction when observed glucose is low and
underprediction when observed glucose is high. Both losses have units
of (mg/dL)².

The rows below use the models selected by micro NLPD, plus both baselines.
The macro columns score these same models with equal participant weights.

| Model | Micro MSE | Micro gMSE | Macro MSE | Macro gMSE |
| --- | ---: | ---: | ---: | ---: |
| Persistence | 848.11 | 1,141.53 | 796.97 | 1,086.20 |
| Linear extrapolation | 1,582.08 | 1,855.97 | 1,467.52 | 1,745.00 |
| AR(4) | 670.95 | 937.09 | 643.23 | 914.98 |
| ARX(5) | 673.51 | 938.57 | 641.20 | 910.98 |
| Log-AR(4) | 680.71 | 955.23 | 651.86 | 931.45 |
| Log-ARX(4) | 683.59 | 962.06 | 650.01 | 931.00 |
| Softplus-AR(4) | 669.62 | 938.19 | 642.25 | 916.63 |
| Softplus-ARX(5) | 669.85 | 937.44 | 638.51 | 910.85 |

Across the entire grid, Softplus-AR(5) had the lowest micro MSE (669.13)
and AR(5) had the lowest micro gMSE (935.78). Softplus-ARX(12) had the
lowest macro MSE (638.05) and macro gMSE (909.58). Primary model selection
still uses micro NLPD. The differences between minimum point losses and
those of the micro-NLPD winners are descriptive.

At 72 observations per refit, the identity-only full-cohort fit and
scoring took 19.24 seconds for 336 candidate fits. The three-scale run
took 292.91 seconds for 1,008 candidate fits, including softplus profiling
and adaptive integration for softplus predictive means. These are single-run
totals for two workloads. The full three-scale command took 296.68 seconds
and peaked at about 1.66 GiB RSS. On the matched 4,430-origin identity-only
subset, the 72- and 18-observation cadences took 7.94 and 29.03 seconds,
respectively.
