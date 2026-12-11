# Session 3 — AZT1D alignment and transformed Gaussian AR

## AZT1D crosswalk

The supplied version-1 AZT1D ZIP matches the Mendeley Data checksum. The
[training crosswalk](source-crosswalk.md) uses the displayed wall-clock
timestamps and forward five-minute bin endpoints. The user approved grid
alignment of observed values. The analysis retains collisions, disagreements
and mixed CGM/BGM records as separate outcomes. It uses only the AZT1D portion
of the official MetaboNet training file.
The crosswalk confirmed 21 subject links and 223,173 unique equal released
CGM values across 20 people. There were zero one-to-one value disagreements.
Requiring a 12-observation glucose history and four targets leaves 210,835
provisional CGM-only origins. Across the unique links, both bolus fields are
missing in 207,434 bins and equal in the 15,739 bins with finite dose values.
Subsequent forensic inspection of the archive confirmed zero formulation
metadata, a contradictory single-subject zero-fill (`7,789 / 7,816` zeros from
one subject), and upstream raw-to-released merge defects (including `+33`
phantom duplicated boluses and stripped alarm/abort/extended-duration fields);
**AZT1D is therefore formally uncertified for paired AR/X** (details in
[source-crosswalk.md](source-crosswalk.md)). Public releases and clinical
protocols for **ReplaceBG** and **DCLP3** are staged in `../data/raw/` for the
next training-only crosswalk.
The audit from an empty targets store took approximately 9.6 seconds and
reached 729,212 KiB peak process RSS for the verified inputs.

## Synthetic classical experiment

The original AR fixture was reused. There are 10 participants, 780 paired
validation origins, four forecast horizons, and five expanding-prefix stages.
All 36 candidates were eligible at every stage. The new implementation fits
log and softplus Gaussian AR on their latent scales and evaluates all scores
in mg/dL. Likelihoods include the transformation Jacobian. Point forecasts use
the original-scale predictive mean, with adaptive quadrature for softplus.
Each softplus order profiles its scale on 2,580 shared initial-training
transitions. The default bounds in this run were 1.35 to 1,349.44 mg/dL,
and the fitted scales were 62.57 to 75.32 mg/dL. All 12 profiles had interior
solutions and exceeded the configured flatness tolerance.

| Transformation | Selected candidate | Equal-horizon micro delta NLPD |
| --- | --- | ---: |
| Identity | AR(10) | −0.382550 |
| Log | Log-AR(10) | −0.376440 |
| Softplus | Softplus-AR(10) | −0.381376 |

The scores measure agreement with one finite synthetic sample whose generating
process was ordinary AR(2). They provide an end-to-end check of common origins,
stage likelihoods, profile reuse and transformation-specific selection.
The comparison took approximately 10.2 seconds and peaked at 267,260 KiB
of process RSS in the measured run.

## Reproduce

```sh
Rscript -e 'roxygen2::roxygenise()'
Rscript -e 'testthat::test_local()'
Rscript scripts/audit-azt1d.R
Rscript scripts/run-transformation-smoke.R
```

Aggregate artifacts are written to `outputs/azt1d/` and
`outputs/transformation-smoke/`. The package build and tests use synthetic
fixtures. No original subject CSVs or participant crosswalk tables are stored
in the package or published.

The final suite passed 243 expectations. `R CMD build --no-manual` and
`R CMD check --no-manual` completed with status OK. Air formatting and
the aggregate CSV reconciliation checks passed.
