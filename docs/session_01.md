# Session 1 — Package and sample intake audit

The workspace contained a LaTeX manuscript, local R guidance and two Parquet
files. No existing R package or functional parent Git history was found. The
computational package lives in its own Git root beside the manuscript.
The [protocol](experimental_protocol.md) records the supplied research design.
The [decision log](methodology_decisions.md) describes the initial choices.
The [roadmap](implementation_status.md) lists the steps required for AR/X.

## Findings from the supplied files

| Quantity | Official training file | Official test file |
| --- | ---: | ---: |
| Total local rows from Parquet metadata | 132,811,004 | 22,069,548 |
| Rows passing the public-source label screen | 132,620,038 | 22,069,548 |
| Source-local participants passing that screen | 1,718 | 351 |
| Unique positive finite harmonized CGM cells | 111,183,391 | 19,560,193 |
| Five-minute grid-equivalent patient-days with valid CGM | 386,053.44 | 67,917.34 |
| Five-minute grid-equivalent patient-years with valid CGM | 1,056.96 | 185.95 |
| Nominal patient-days within each partition | 461,334.74 | 77,095.62 |
| Contiguous runs of valid harmonized CGM | 986,286 | 161,456 |
| Duplicate timestamps within a source, participant and partition | 0 | 0 |

The run covered 14 source labels supported by the public cohort documentation.
The training file has 190,966 rows outside that screen under the OhioT1DM
label. Of 169 source-local keys shared across the files, 164 have strictly
earlier training times. Five CTR3 keys have an overlap or tie and incomplete
split flags. There are 182 test-only keys. Resolve CTR3 identity and timing
before designating the shared keys as known patients.

Training bolus fields contained 15,224,447 NULLs, 109,645,300 zeros,
7,750,287 positives and four negatives. BrisT1D and CTR3 training bolus fields
are entirely NULL. The source review documents what is known about native
cadence, interpolation and insulin coverage by source. Row-level provenance
and the exact local release version remain unresolved. The audit therefore
leaves real paired-origin counts, native eligible patient-time, glucose
increment and velocity distributions, and regime occupancy and durations
pending. The audit produces summary CSVs and a Quarto HTML report. The
test inputs enter integrity and eligibility checks only.

## Statistical implementation and verification

The package implements provenance-aware segmentation and distinct histories
and outcomes at 3, 6, 9 and 12 steps. It applies the prespecified original-scale
velocity calculation and the published gMSE penalty. The gMSE section in the
[mathematical specifications](mathematical_specifications.md) documents the
midpoint interpretation of a printed coordinate in the original formula.

The deterministic smoke pipeline processed 432 fixture rows and returned
170 internal-training origins and 48 validation origins, yielding 872 terminal
targets. The 91 synthetic expectations verify sorting, partitions,
segmentation, duplicate times, missingness, chronology, causal lag indexing,
holdout invariance, regime thresholds and gMSE numerical values. A separate
single-thread fixture run with 21,600 rows produced 10,900 origins and 43,600
targets. R elapsed time was 0.048 s for standardizing and splitting and 0.031 s
for origin construction in that run. This was a single timing, without
repetitions or general performance claims.

The full audit from an empty target store took 35.06 seconds and reported a
maximum RSS of 8,896,952 KiB (8.48 GiB) from GNU time. The timing covers Parquet
hashing, source and partition summaries, timeline queries and inclusion CSVs.
This peak is reported for the measured command and workers. It is not an R
allocation count or the amount of usable data. Rendering is a separate step.
The run used a 20-logical-CPU Intel Core i7-13650HX host with 31 GiB of RAM,
four DuckDB threads for intake and two for the timeline.

## Commands exercised

- `Rscript -e 'renv::restore(prompt = FALSE)'` against a populated package
  cache and a new library with renv bootstrapped, followed by `renv::status()`.
- `Rscript -e 'roxygen2::roxygenise()'` and
  `Rscript -e 'testthat::test_local()'`.
- `air format --check R pipelines scripts tests _targets.R`.
- `R CMD build --no-manual` and `R CMD check --no-manual`.
- `devtools::document()`, `devtools::test()` and `devtools::check(args = "--no-manual")` in a separate development library. The final package check returned zero errors, warnings and notes with its remote clock check disabled.
- `Rscript scripts/run-smoke.R`, `Rscript scripts/audit-data.R` and
  `quarto render reports/data-audit.qmd`. The cold audit used
  `targets::tar_make(names = "sample_audit", store = tempfile())` and GNU time.

The [environment notes](reproducibility.md) give the R, dependency and system
versions, along with the optional development-tool setup. The raw files and
artifact outputs are external to the package tarball. Stage 1 remains open at
the native timestamp and bolus coverage crosswalk. The next executable task
is to recover and verify that mapping for a single source with documented
native CGM and rapid-acting event exports, then validate synthetic pooled
Gaussian AR fits against the corresponding conditional likelihood.
