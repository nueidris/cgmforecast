# cgmforecast

An internal R package and research pipeline for pooled probabilistic glucose
forecasting. This first milestone audits locally supplied Metabo-Net files and
tests construction of longitudinal histories and matched forecast origins.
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
only its named target and dependencies. No model-selection or held-out
evaluation target exists in this milestone. The statistical functions also
work directly after package installation using `R CMD INSTALL .`.

The [mathematical specifications](docs/mathematical_specifications.md)
document eligibility, forecasting and gMSE. The
[methodology log](docs/methodology_decisions.md) records defaults and open
decisions. The [session record](docs/session_01.md) gives verified commands,
audit counts and computational measurements.
