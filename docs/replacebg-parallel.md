# ReplaceBG model-configuration parallel benchmark

Each configuration is an AR order, a glucose transformation, and a choice
of whether to include the four-spline bolus terms. The main process builds
the common fitting design, validation origins, baseline calibration and
no-new-bolus forecast scenarios. Each worker receives the same read-only
context once. It profiles its softplus candidates on the initial prefix,
runs their refits in stage order, and scores their original-scale forecasts.
It returns fit diagnostics, model summaries, and PIT values. The main process
combines these results in candidate order and computes the persistence-relative
scores and selections. The benchmark uses deterministic likelihood fits and
deterministic predictive means.

ReplaceBG uses model-level mirai workers within its targets. The target
controller and cadence loop run serially. This keeps parallel work at one
level, while maintaining common origins across candidates and one frozen
scale per softplus candidate.

## Reproduction

Restore dependencies from the package root and ensure the frozen training
manifest target is available. The measured cases read the cached cohort and
write results in a private directory. They use identity, log and softplus,
AR orders 1–12, both covariate specifications and 72 observations per refit.
One worker runs in the main R process. The four-worker case uses four local
mirai processes and a dispatcher. The measurement harness requests one
thread for BLAS and OpenMP libraries in all runs and sets one data.table
thread. It captures fresh-session wall time, including worker setup and output,
and samples aggregate process-group RSS every 50 milliseconds on Linux.
Summed RSS counts shared pages per process and sampling can miss brief peaks.

```sh
Rscript -e 'targets::tar_make(names = "replacebg_replication_manifest")'
python3 scripts/measure-replacebg-workers.py --workers 4 \
  --output-dir outputs/replacebg-parallel
Rscript scripts/check-replacebg-parallel-scores.R \
  outputs/replacebg-parallel/workers-1.rds \
  outputs/replacebg-parallel/workers-4.rds
```

The equality check covers the cohort fingerprint, horizon and participant
scores, candidate selection, matched-order comparisons, softplus profile grids,
fit diagnostics and non-runtime timing fields. The public benchmark workflow
has no official test target dependency.

For a parallel pipeline run on a multithreaded BLAS build, set the BLAS
thread limits before launching R as in the measurement harness.

## Observed benchmark

The Linux host exposed 20 logical CPUs on an Intel Core i7-13650HX. The
runs used R 4.6.1, mirai 2.7.4, nanonext 1.10.4 and the system reference
BLAS. Each evaluated all 72 model configurations at 14 refit stages
(1,008 fits) on the frozen 24-participant cohort and 11,403 origins.
The cohort and origin digests were
`d690f4723c8423a16ece952ad9e1f144` and
`4ebdb2f8c682138262715b7c5eea98d9`. All fits were eligible.

| Workers | Wall time | Sampled peak summed RSS | Maximum measured processes |
| ---: | ---: | ---: | ---: |
| 1 | 237.059 s | 0.675 GiB | 1 |
| 4 | 72.842 s | 4.079 GiB | 5 |

The four-worker run was 3.25 times faster and used approximately
6.05 times the sampled peak summed RSS. The two runs returned exactly
identical scores, selections, profile grids and fit diagnostics. The
horizon NLPDs also agreed within 1.8 × 10⁻⁹ in absolute value with
the earlier serial CSV export. These measurements cover one fresh
process per setting on this host. The aggregate timing record is
`outputs/replacebg-parallel-measured/timing.json`.

The standard four-worker targets entry point reproduced the saved
benchmark results exactly. The package suite passed 313 expectations
with the mirai test enabled, the fresh synthetic pipeline completed
all eight targets, and `R CMD check --no-manual` reported `Status: OK`.
