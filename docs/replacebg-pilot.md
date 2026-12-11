# ReplaceBG paired training pilot

## Recording rule and frozen cohort

The reproducible inputs are the original ReplaceBG public archive and the
MetaboNet official training Parquet file. Their SHA-256 checksums and file
sizes are in `outputs/replacebg-pilot/files.csv`. No official test records
were read by the pilot targets. Source crosswalk and individual formulation
evidence are described in the [bolus coverage review](bolus-coverage-review.md).

Use the uniquely matched native CGM observations in mg/dL for participants
with verified rapid-acting insulin. Align pump deliveries to the five-minute
right endpoint. Require coverage from basal duration records attributable to
one pump upload and agreement between the harmonized dose and the available
normal-delivery ledger. Use recorded delivered units. An explicit local zero
requires the same coverage and no positive normal dose in the source bin.
Missing or conflicting dose records and unresolved extended or combination
delivery windows leave dose unknown. This is a retrospective screen for
recorded normal doses within audited intervals.

| Official training eligibility | Count |
| --- | ---: |
| Participants with matched native glucose and verified formulation | 174 |
| Matching native glucose observations in these participants | 10,668,960 |
| Qualifying recorded normal dose bins | 9,957,352 |
| Eligible paired origins before the internal split and stride | 6,330,217 |
| Participants with at least one eligible paired origin | 174 |

The origin count requires 60 consecutive past dose bins through the origin
and uninterrupted native glucose through the 60-minute target. Future dose
coverage plays no role in this count. The earlier 6,267,198-origin diagnostic
in `origins_full_bin.csv` imposes an additional dose coverage requirement
through the last target and is retained as an audit comparison.

The pilot settings define a candidate pool of up to 24 participants in
source ID order. For each participant, consider nonoverlapping seven-day
windows from their first retained CGM measurement. Take the first window
with at least 200 paired initial transitions, 72 eligible validation origins
and at least one initial baseline calibration origin. The first eight
participants screened qualified. Their windows contain 15,306 observations,
of which 11,483 are in the initial per-person 75% prefixes. The paired fit
design contains 9,547 transitions across the windows, including 6,972 in the
initial prefixes (73.0% of paired transitions). The frozen validation sample
contains 2,360 origins and 9,440 targets across four horizons. `pilot_manifest.csv`
records separate fingerprints of the cohort and origin keys. The exact frozen
rows are cached locally in the `replacebg_pilot_frozen` target.

## Models, scenario and refits

The pilot compares identity-scale Gaussian AR and ARX for orders 1–12.
The ARX conditional mean adds four jointly fitted natural cubic spline lag
features. For each origin, the feature indexed by \(\ell\) equals
\(\sum_{j=0}^{59} U_{t-j} B_\ell(j)\) for the first transition. At later
transitions the weights advance along the lag grid and doses older than
five hours leave the feature. New future doses are set to zero. The row
environment for each conditional fit and the predictive origins are shared
by AR and ARX. Both models use pooled conditional Gaussian maximum likelihood
and exact Gaussian plug-in marginal forecasts at 15, 30, 45 and 60 minutes.
Persistence and linear extrapolation use prefix-only Gaussian error calibration.

The LFO schedule groups validation observations per participant into blocks
of 18, 36 or 72 eligible glucose observations. Each pooled fit uses the
initial prefixes and earlier blocks across participants. In an uninterrupted
segment the corresponding times elapsed are 90, 180 and 360 minutes. The
synchronization is relative to each participant's own split, and validation
histories advance at every origin even though coefficients are held fixed
within each block. All cadences use a one-observation scoring stride. The
run verifies exact origin-key equality, equal fitted row counts across
candidates, and that each participant's fitted prefix ends strictly before
their scored origin. Within each cadence, selection minimizes the average
micro NLPD across the four equally weighted horizons.

## Results

| Refit block | Stages | Candidate fits | Best AR NLPD | Best ARX NLPD | ARX minus AR | Fit and score elapsed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 18 | 27 | 648 | 4.290994 | 4.289636 | −0.001358 | 4.9 s |
| 36 | 14 | 336 | 4.291286 | 4.289969 | −0.001317 | 2.3 s |
| 72 | 7 | 168 | 4.291941 | 4.289730 | −0.002211 | 1.4 s |

The micro-selected winners were AR(6) and ARX(9) at all three cadences.
Comparing ARX(6) with AR(6) gives micro NLPD differences of −0.000881,
−0.000897 and −0.001755, respectively. At the 72-observation cadence, the
micro NLPD difference between the selected candidates was +0.001071 at
15 minutes, −0.000048 at 30 minutes, −0.004297 at 45 minutes and −0.005572
at 60 minutes. Against persistence, aggregated micro delta NLPD for ARX(9)
was about −0.172 at each cadence. Macro selection preferred AR(9), AR(6)
and AR(8) across cadences, while ARX(9) remained preferred in its family.

Use 72 observations as a provisional development cadence and retain 18 as
a sensitivity comparison on a larger, more diverse set of training windows.
The largest micro NLPD change from 18 to 72 observations was 0.000947
among the two selected models. The pilot windows were chosen by deterministic
coverage rules and represent eight participants. The observed score differences
are descriptive. Forecast verification uses observed glucose, which can reflect
new boluses administered after the origin despite the zero-new-bolus forecast
scenario. Bolus coefficients describe predictive associations under the model.

## Reproduction and verification

Run from the package root with restored dependencies.

```sh
Rscript -e 'targets::tar_make(names = "replacebg_pilot_manifest")'
Rscript scripts/run-replacebg-pilot.R
Rscript -e 'testthat::test_local()'
Rscript -e 'targets::tar_make(names = "spline_smoke_artifacts", store = tempfile())'
```

The results use R 4.6.1 on x86-64 Linux, BLAS 3, LAPACK 3.12.0,
data.table 1.18.6.1, DBI 1.3.0, DuckDB 1.5.6, targets 1.12.1 and yaml 2.3.12.
The Gaussian pilot is deterministic. Measured pilot fitting and export from a
prebuilt cohort took 10.62 s wall clock and about 332 MiB maximum RSS. The
separate cohort build, which scans the archive and training Parquet, took
roughly 20–23 s and about 10.7 GiB maximum RSS. The cadence timings above
measure the sequential evaluations inside the same run. No candidate fits
failed. The package suite passed 296 expectations, the fresh synthetic pipeline
completed all eight targets, and `R CMD check --no-manual` reported `Status: OK`.

Full results in `outputs/replacebg-pilot/` include micro and macro horizon
scores, candidate estimates and diagnostics, matched-order comparisons, and
input and cohort manifests. The remaining work before a broader classical
experiment is a descriptive eligible-cohort audit and a larger training-only
replication across participants and time windows.
