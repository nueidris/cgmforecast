# ReplaceBG training cohort and paired replication

## Cohort audit

The audit uses the original ReplaceBG archive and the official MetaboNet training Parquet. It reuses the [recorded-normal-bolus rule](replacebg-pilot.md) and writes aggregate CSV files under `outputs/replacebg-cohort/`, with filenames and SHA-256 checksums in `files.csv`. The target graph for this experiment uses the official training file exclusively.

| Sequential criterion | Rows or origins | Participants |
| --- | ---: | ---: |
| Official ReplaceBG training rows | 18,139,804 | 188 |
| Unique timestamps on the five-minute grid | 18,139,804 | 188 |
| Uniquely matched observed native CGM | 11,468,618 | 188 |
| Participant-level rapid-acting formulation evidence | 10,668,960 | 174 |
| Qualifying recorded normal dose bin | 9,957,352 | 174 |
| Complete five-hour dose history | 6,711,546 | 174 |
| Complete five-hour dose history and observed glucose through 60 minutes | 6,330,217 | 174 |

The harmonized training extract had 6,590,439 missing glucose values and 1,194,898 missing bolus values. It had zero missing timestamp, duplicate timestamp or off-grid rows. Among the uniquely matched native glucose rows with formulation evidence, 711,608 bins did not meet the dose rule. The 9,957,352 qualifying bins comprised 202,140 positive recorded doses and 9,755,212 accepted zero-dose bins. The full-bin pump evidence covers recorded normal doses and unresolved windows remain outside the dose history.

The native glucose rows with formulation evidence represent **37,045 observed patient-days** (101.42 patient-years on a 365.25-day convention), compared with 44,613.55 nominal patient-days across the same participants' first-to-last inclusive recording spans. There were 91,204 continuous native glucose segments with a median of 170 minutes and 91,030 intervening gaps with a median of 5 missing minutes (90th percentile 115). The dose runs yielded 6,711,546 complete five-hour histories before imposing future glucose continuity. Aggregate glucose, increments and velocities are computed on the final origin sample. The median glucose concentration was 151 mg/dL, median five-minute increment 0 mg/dL and median fifteen-minute velocity −0.067 mg/dL/min. Some increments are extreme (−235 to +183 mg/dL over five minutes); matching the source establishes provenance for these values.

| Velocity regime | Origin occupancy | Median episode | Mean episode |
| --- | ---: | ---: | ---: |
| Reference | 96.06% | 140 min | 263.08 min |
| Decreasing | 1.48% | 10 min | 14.30 min |
| Increasing | 2.47% | 15 min | 15.47 min |

The regimes use original-scale 15-minute velocity and the fixed ±2 mg/dL/min thresholds. Episodes stop across gaps in eligible origins and across individuals. Boundary episodes are flagged as left or right censored and included at their observed lengths.

## Replication protocol

The candidate pool consists of the first 64 source-ordered participants qualifying for dose extraction. Exclude all eight pilot participants. Select the first 24 participants with a qualifying pair of seven-day windows, using source order and the earliest qualifying pair per participant. Windows are anchored to each participant's first eligible native glucose measurement and separated by at least one intervening week. Each must contain at least 500 observations. Screening requires at least 200 usable initial fit transitions, 72 validation origins and one complete baseline calibration window per participant. Use a single chronological 75% split across the selected observations per participant. The sensitivity subset takes eight evenly spaced positions in the ordered 24-person cohort. These choices use data availability and continuity.

The paired models use pooled conditional Gaussian maximum likelihood, identity-scale glucose, orders 1–12, and the pilot's four natural cubic spline lag features across 60 five-minute bolus bins. Forecasts use exact Gaussian plug-in marginals under the no-new-bolus scenario. Estimation uses common response rows, and performance uses identical eligible origins at 15, 30, 45 and 60 minutes, scored at every eligible five-minute origin. Primary selection uses micro NLPD with equal horizon weights. Macro and within-run integer-coded participant scores, baseline-relative scores and same-order comparisons are also exported. Refit the full cohort every 72 eligible validation observations per participant. Refit the frozen eight-person subset at both 72 and 18, with the same cohort and validation origins for the two runs.

```sh
Rscript scripts/audit-replacebg-cohort.R
Rscript -e 'targets::tar_make(names = "replacebg_replication_manifest")'
Rscript scripts/run-replacebg-replication.R
```

The replication writes aggregate artifacts under `outputs/replacebg-replication/`. The manifest fingerprints the frozen full and sensitivity cohorts and origin keys. The original participant IDs and individual timestamp histories stay in the local target cache.

## Replication results

The full sample contains 81,479 glucose observations and 30,680 initial
paired fitting transitions out of 42,954 eligible transitions. Its 11,403
validation origins yield 45,612 scored targets for each successful model.
The sensitivity sample contains 12,449 initial paired fitting transitions
and 4,430 validation origins. Within each sample, the run verified matching
origin keys, common fitted row counts and a fitted prefix that ends before
each participant's forecast origin.

| Sample | Refit block | Stages | AR | ARX | Micro NLPD AR | Micro NLPD ARX | ARX − AR | Fit and score |
| --- | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: |
| Full | 72 | 14 | AR(4) | ARX(5) | 4.525832 | 4.527154 | +0.001321 | 19.24 s |
| Sensitivity | 72 | 14 | AR(11) | ARX(11) | 4.545503 | 4.542069 | −0.003434 | 7.94 s |
| Sensitivity | 18 | 54 | AR(11) | ARX(11) | 4.545149 | 4.541734 | −0.003415 | 29.03 s |

On the full sample, the selected AR's micro NLPD was lower at each horizon.
The ARX-minus-AR differences for equal orders 4 and 5 were +0.001524 and
+0.001281. Both selected candidates improved on probabilistic persistence
by approximately 0.137 micro NLPD. Participant weighting changes the
comparison. With the micro-selected orders held fixed, ARX improved
average participant NLPD for 15 of 24 participants and the unweighted mean
difference was −0.001954. Macro selection chose AR(11) and ARX(11), with
macro NLPDs of 4.513371 and 4.511771. The direction and small magnitude of
the gain depend on the sample and weighting. These descriptive results
use overlapping forecast horizons.

The two subset cadences selected the same order in both families. For each
selected model, the change in micro NLPD from 18 to 72 was less than 0.00036.
Keeping the full-cohort selected orders fixed on the same subset also gave
cadence changes below 0.00027. Use 72 as the working cadence for subsequent
development while keeping the cadence check available.

All 1,968 candidate fits passed the numerical eligibility and stationarity
checks. The audit and cohort freeze, including a rebuild of the pilot
exclusions, completed in 107.29 seconds wall clock and used approximately
10.85 GiB peak RSS. Fitting and export from the frozen cohorts took 59.04
seconds and approximately 811 MiB peak RSS. The suite passed 308 expectations,
the fresh spline smoke pipeline completed its eight targets, and
`R CMD check --no-manual` completed with `Status: OK`. Source checksums,
cohort fingerprints, candidate estimates, complete horizon scores and
participant-level aggregates are available in the generated CSV files.
