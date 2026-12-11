# Session 2 — Synthetic classical Gaussian AR/X

## Implemented

- Pooled conditional Gaussian AR/X by centered QR, with same-order lag
  columns and optional preconstructed exogenous inputs. The square-root
  summary supports exact-in-principle batch merges with a between-batch mean
  correction. Conditional ML uses RSS divided by the number of transitions.
  The fitted object records log likelihood, rank, centered slope-design
  condition, innovation variance and the companion spectral radius.
- Analytical marginal distributions at all four horizons. Forecasts use the
  same fixed fit at every horizon and propagate innovation variance through
  the AR impulse response. Generic ARX calls require an explicit array
  of covariates available under the origin's scenario.
- Gaussian persistence and fixed three-step linear extrapolation.
  Each uses horizon-specific mean squared historical errors from its permitted
  prefix as the zero-centered variance. Scoring includes NLPD, ME, MAE, MSE,
  gMSE, PIT, interval coverage and width, and excursion Brier scores.
- An expanding-prefix LFO comparison using common conditional transitions
  and evaluation targets, micro and macro summaries, and equal-horizon
  delta NLPD against persistence. Tests cover duplicate and gap boundaries,
  differing participant starts and lengths, and invariance to held-out values
  and to updates unavailable at the first stage.
- A source investigation for AZT1D and Loop. The original AZT1D file inventory
  yielded the archive name, size and published SHA-256. Its archive endpoint
  returned HTTP 403. Loop access follows the repository's terms and identity
  process. [Crosswalk notes](source-crosswalk.md)

## Decision details

The development split reserves the initial 75% of valid canonical glucose
records per trajectory. A stage adds the preceding 18 verified records per
person for this fixture, counted within each person's timeline. Staggered
calendar starts and gaps never permit histories to cross segment boundaries.
This schedule models retrospective evaluation by participant-relative record
count. A single calendar-time deployment cutoff would require a different
schedule.
For stage $s$, the transition likelihood and baseline calibration use only the
initial prefix and blocks strictly before $s$. Histories at an origin may
include observations from the current block through that origin. A baseline
calibration origin is admitted only when its longest target is in the fit
prefix. The calibration set uses stride one, separately from the origin stride.
The default synthetic implementation refits QR at each stage. The mergeable
statistics are tested against batch estimation and remain an optional path for
larger runs.

Every order trains on transitions with a full maximum-order glucose history
and scores on the same 780 paired origins. The initial stability rule excludes a
fit when its companion spectral radius is at least $1-10^{-10}$. No coefficient
constraint is applied during estimation. A rank-deficient, numerically
degenerate, or excluded nonstationary stage makes the entire candidate
ineligible. There is a separate generic option to retain a nonstationary fit
for analysis. The micro average is the selection default and exact score ties
follow ascending order. See [design and formulas](mathematical_specifications.md).

## Synthetic results

The fixture has 10 independent series, 360 official-training records each,
and generating AR coefficients 0.65 and −0.22. Innovation variance is 49
(mg/dL)². An additional 36 fixture records per person exercise the official
test boundary. The LFO comparison used 5 stages and 60 eligible AR fits.
The first-stage fit at order 2 used 2,580 transitions, estimated coefficients
0.65876 and −0.22027, and obtained variance 48.36 (mg/dL)².

| Model | Mean of four horizon NLPDs | Mean delta NLPD | Mean MAE (mg/dL) |
| --- | ---: | ---: | ---: |
| Persistence | 3.93847 | 0 | 9.96735 |
| AR(2) | 3.55888 | −0.37959 | 6.87443 |
| AR(10) | 3.55592 | −0.38255 | 6.85801 |

AR(10) minimized the prespecified criterion on this fixture. Its advantage
over the generating AR(2) was about 0.003 NLPD. This is a finite-sample
multi-horizon prediction comparison, and the generating order is useful as a
separate coefficient and variance check. The outcome does not establish a
good order for CGM data.

A single stride sensitivity run at 5, 15, 30 and 60 minutes scored 780, 260,
130 and 70 origins respectively. All four selected AR(10) for this seed, with
mean delta NLPD of −0.383, −0.391, −0.358 and −0.346 respectively. Approximate
end-to-end computation from an empty targets store took 2.56 s and reached
247,868 KiB of maximum RSS on the verification host. These are small synthetic
workloads and single-run measurements.

## Commands and next work

```sh
Rscript -e 'roxygen2::roxygenise()'
Rscript -e 'testthat::test_local()'
Rscript scripts/run-classical-smoke.R
air format --check R pipelines scripts tests _targets.R
R CMD build --no-manual .
R CMD check --no-manual cgmforecast_0.1.0.tar.gz
```

The pipeline writes machine-readable scores, prefix manifests, coefficient
diagnostics, baseline calibration and the selected order in
`outputs/classical-smoke/`. The cold run used a temporary store and GNU time.
The final suite passed 153 expectations, and the package check returned
Status OK with remote clock verification disabled in the sandbox.
No real eligible origin count or real predictive result has been established.
The source archive access and crosswalk are the next tasks for real data.
Log and softplus Gaussian variants, the insulin activity kernel and lag
basis, and a measured real-data benchmark are later classical tasks.
