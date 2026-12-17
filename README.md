# cgmforecast

An internal R package and research pipeline for pooled probabilistic glucose
forecasting. The current codebase audits locally supplied Metabo-Net files,
crosswalks the local AZT1D v1 release, and benchmarks classical identity, log,
and softplus Gaussian AR models on deterministic synthetic fixtures.
The [experimental protocol](docs/experimental_protocol.md) defines the study.
The [roadmap](docs/implementation_status.md) distinguishes implemented
interfaces from planned estimators and experiments.

## Run from this directory

Use R 4.6.1 and the system dependencies in the
[environment instructions](docs/reproducibility.md).

```sh
Rscript -e 'renv::restore(prompt = FALSE)'
Rscript -e 'testthat::test_local()'
Rscript scripts/run-smoke.R
Rscript -e 'print(targets::tar_read(synthetic_origins)$origins[, .N, by = analysis_partition])'
```

The fixture is deterministic. It exercises native-CGM flags, recorded
rapid-insulin histories, chronological partitions, velocity regimes and four
terminal glucose targets. The unit tests also introduce gaps, duplicate times
and missing or unverified observations. The smoke run needs no external data.

```sh
Rscript scripts/audit-data.R
quarto render reports/data-audit.qmd
```

The audit expects the two supplied Parquets at the paths in
[the data configuration](configs/data.yml). It writes aggregate CSVs in
`outputs/audit/`. See the [field dictionary](docs/data_dictionary.md) and
[constituent evidence](docs/provenance_review.md) before interpreting any
count as patient-time eligible for modeling. Public-source membership,
local release identity and native observation provenance are distinct checks.

## Inspect and reproduce

```r
targets::tar_manifest()
targets::tar_network()
targets::tar_outdated()
targets::tar_meta(fields = c(name, seconds, warnings, error))
targets::tar_read(sample_audit)
```

The pipeline sources the local R functions, tracks input and configuration
files, and caches the smoke and audit branches separately. Each command runs
only its named target and dependencies. No real-data model-selection or
held-out evaluation target exists yet. The statistical functions also
work directly after package installation using `R CMD INSTALL .`.

The [mathematical specifications](docs/mathematical_specifications.md)
document eligibility, forecasting and gMSE. The
[methodology log](docs/methodology_decisions.md) records defaults and open
decisions. The [session 1](docs/session_01.md), [session 2](docs/session_02.md),
and [session 3](docs/session_03.md) records give verified commands,
audit counts and computational measurements.

## Synthetic classical benchmark

Run the untransformed pooled Gaussian AR comparison against probabilistic
persistence and linear extrapolation.

```sh
Rscript scripts/run-classical-smoke.R
```

The command runs a seeded synthetic fixture, compares orders 1–12 on shared
leave-future-out origins, and writes CSVs to `outputs/classical-smoke/`. The
[session results](docs/session_02.md) document the evaluation and the
[source investigation](docs/source-crosswalk.md) records the remaining real
data requirements.

## Crosswalks and transformation benchmark

```sh
Rscript scripts/audit-azt1d.R
Rscript scripts/audit-replacebg.R
Rscript scripts/audit-dclp3.R
Rscript scripts/run-transformation-smoke.R
```

The AZT1D crosswalk verifies `configs/azt1d.yml` against `train.parquet`
(`outputs/azt1d/`); following forensic inspection, **AZT1D is formally
uncertified for paired AR/X**. The training-only **ReplaceBG**
(`outputs/replacebg/`) and **DCLP3** (`outputs/dclp3/`) crosswalks establish
native-CGM and rapid-acting formulation evidence. Whole-bin basal
coverage and normal-dose agreement are strongest in ReplaceBG.
Complete bolus recording remains unresolved. See the
[bolus evidence review](docs/bolus-coverage-review.md). The separate synthetic
benchmark compares identity, log, and softplus Gaussian AR fits and records the
frozen softplus profiles in `outputs/transformation-smoke/` (documented in
[session 3](docs/session_03.md)).

Run the first paired spline AR/X benchmark with synthetic delivered boluses
using `Rscript scripts/run-spline-smoke.R`. It writes aggregate tables to
`outputs/spline-arx-smoke/`. The five-hour window in configs/spline-smoke.yml
is a benchmark setting. The four-function spline basis is fitted jointly
with the AR coefficients at each expanding stage.

Run the paired ReplaceBG training pilot in two steps. The first command
freezes the cohort and writes the input and origin manifests. The second
compares Gaussian AR and four-spline ARX at three refit cadences using the
same validation origins.

```sh
Rscript -e 'targets::tar_make(names = "replacebg_pilot_manifest")'
Rscript scripts/run-replacebg-pilot.R
```

The pilot uses audited recorded normal boluses and the official training
file. See the [ReplaceBG pilot report](docs/replacebg-pilot.md) for the dose
definition, LFO schedule and results. Aggregate tables are generated under
`outputs/replacebg-pilot/`.

For the larger training-only replication, run
`Rscript scripts/audit-replacebg-cohort.R`, then
`Rscript -e 'targets::tar_make(names = "replacebg_replication_manifest")'`
to freeze the cohort, and finally `Rscript scripts/run-replacebg-replication.R`.
The [cohort and replication report](docs/replacebg-replication.md) records the
eligibility and window rules, output locations, and 72-versus-18 cadence check.

Run `Rscript scripts/run-replacebg-transformations.R` to compare identity,
log and softplus AR and four-spline ARX on the frozen 24-participant cohort
at the 72-observation cadence. The run writes candidate scores, profile
likelihood diagnostics and the cohort fingerprint to
`outputs/replacebg-transformations/`. See the
[transformation report](docs/replacebg-transformations.md).

Set `CGMFORECAST_WORKERS=4` before a ReplaceBG run to evaluate model
configurations on four local mirai workers. The default is one worker.
The [parallel benchmark instructions](docs/replacebg-parallel.md)
show how to measure both configurations and verify score equality.

Run `CGMFORECAST_WORKERS=16 Rscript scripts/run-replacebg-arma.R` for
the full $p \in \{0, \ldots, 12\}$, $q \in \{1, 2\}$ classical ARMA/X
benchmark (156 configurations). It uses the frozen training cohort and writes
outputs to `outputs/replacebg-arma/`. The
[ARMA/X report](docs/replacebg-arma.md) records the conditional likelihood,
innovation initialization, and micro/macro NLPD, MSE, and gMSE results.

Run `CGMFORECAST_WORKERS=16 Rscript scripts/run-replacebg-garma.R` for
the full $p \in \{0, \ldots, 12\}$, $q \in \{0, 1, 2\}$ ($p + q > 0$) classical
[Gamma-GARMA/X benchmark](docs/replacebg-garma.md) (76 configurations). It uses
the same frozen training cohort and writes validation scores and a 2,048-path
simulation sensitivity comparison to `outputs/replacebg-garma/`.

Run `CGMFORECAST_WORKERS=22 Rscript scripts/run-replacebg-setar.R` for the
classical [velocity-SETAR/X benchmark](docs/replacebg-setar.md) across all 192
distinct three-regime order triples, three transformations (`identity`, `log`,
`softplus`), and both bolus specifications (1,152 configurations). It writes
validation scores, common-order selections, and 512/2,048/4,096
Rao–Blackwellized simulation sensitivity tables to `outputs/replacebg-setar/`.

## Historical Bayesian benchmarks

The commands below reproduce the completed Bayesian AR/X and ARMA/X
experiments. These families have been dropped from active benchmarking
due to computational cost. The [MS-AR](docs/ms-ar-benchmark-plan.md) and
[TV-AR](docs/tv-ar-benchmark-plan.md) plans describe the active scope and
the GPU validation workflow. See the [decision log](docs/methodology_decisions.md#active-numerical-bayesian-scope)
for the excluded families and archived five-regime AR-HMM increment.

Run Bayesian Normal–Inverse-Gamma conjugate inference sequentially by family
(excluding log-Gaussian per protocol) on the frozen ReplaceBG cohort:

```sh
CGMFORECAST_WORKERS=22 Rscript scripts/run-replacebg-bayesian-ar.R
CGMFORECAST_WORKERS=22 Rscript scripts/run-replacebg-bayesian-setar.R
```

These evaluate Gaussian (`identity`) and `softplus` conjugate AR/X (48
configurations) and velocity-SETAR/X (768 configurations), writing results,
prior/posterior summaries, and nested Rao–Blackwellized sensitivity tables to
`outputs/replacebg-bayesian-ar/` and `outputs/replacebg-bayesian-setar/`. See
the [Bayesian conjugate report](docs/replacebg-bayesian-conjugate.md).

Profile parallel worker memory/swap scaling and run the PSIS-LFO-CV vs.
SMC-IBIS Gaussian `AR(1–12)` benchmark against the exact NIG conjugate posterior
sequence (`492` jobs, `5` seeds, budgets `512` & `2,048`, `exact_ref = 4,096`):

```sh
Rscript scripts/benchmark-psis-smc-workers.R
CGMFORECAST_WORKERS=20 Rscript scripts/run-replacebg-psis-smc.R
```

Results and diagnostics are written to `outputs/replacebg-psis-smc/`. See the
[PSIS/SMC report](docs/replacebg-psis-smc.md).

Run Stage 8 nonconjugate Bayesian ARMA/ARMAX (`p ∈ {0..12}`, `q ∈ {1..2}`,
`identity` & frozen `softplus`; Bayesian Gamma-GARMA/X pruned per classical
deficit) using Stan (`rstan`) and segment-aware PSIS-LFO-CV across `104`
configurations + `2,048`-draw winner sensitivity verification:

```sh
Rscript scripts/benchmark-bayesian-arma-workers.R
CGMFORECAST_WORKERS=16 Rscript scripts/run-replacebg-bayesian-arma.R
```

Results, Stan convergence summaries, and PSIS refresh diagnostics are written to
`outputs/replacebg-bayesian-arma/`. See the
[Bayesian ARMA/X report](docs/replacebg-bayesian-arma.md).
