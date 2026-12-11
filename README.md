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

## AZT1D training crosswalk and transformation benchmark

```sh
Rscript scripts/audit-azt1d.R
Rscript scripts/run-transformation-smoke.R
```

The crosswalk verifies the archive from `configs/azt1d.yml` and reads the
AZT1D portion of the official training file. Its aggregate outputs are in
`outputs/azt1d/`. Following forensic inspection of the archive and bundled raw
exports, **AZT1D is formally uncertified for paired AR/X**; public releases and
clinical protocols for **ReplaceBG** and **DCLP3** are staged in `../data/raw/`
as the next crosswalk targets (see [source-crosswalk.md](docs/source-crosswalk.md)).
The separate synthetic benchmark compares identity, log,
and softplus Gaussian AR fits and records the frozen softplus profiles.
Its scores are in `outputs/transformation-smoke/` (documented in
[session 3](docs/session_03.md)).
