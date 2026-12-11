# MetaboNet intake and field dictionary

The local Parquet files have 37 columns; `outputs/audit/schema.csv` records the
actual DuckDB types, and `source_membership.csv` records labels without claiming
that a label proves provenance. Files are local inputs, not distributed here.
Fingerprints in `files.csv` identify the inspected files, not their origin or
license. The downloader, release version and chain of custody are unverified.

The [MetaboNet data page](https://metabo-net.org/data) describes a standardized
five-minute table. Its [data dictionary](https://metabo-net.org/data-dictionary)
was not machine-readable during this audit, so exact units, event semantics,
time zones, timestamp alignment, and meanings of null and zero have **not** been
independently confirmed. Never equate a missing event with zero automatically.
The source site says data have been resampled; individual observations must not
be assumed to be independent or always equally spaced.

| Field(s) | Working interpretation, not a unit specification |
| --- | --- |
| `source_file`, `id`, `date` | Dataset label, source-local participant ID, timestamp. Use `(source_file, id)` as the candidate participant key. Verify uniqueness and time zone. |
| `CGM` | Continuous glucose measurement; verify units and sensor handling. |
| `insulin`, `basal`, `bolus` | Insulin-related fields. Do not assume a rate, dose, or additive relationship without the full dictionary and source documentation. |
| `carbs`, `meal_label` | Recorded carbohydrate and meal information; sparse events do not imply known absence. |
| `is_test`, `subject_split_across_traintest` | Release split indicators; validate against file membership and actual participant/time overlap. |
| `age`, `age_of_diagnosis`, `height`, `weight`, `gender`, `ethnicity`, `is_pregnant` | Demographic or clinical attributes; their timing and coding require verification. |
| `cgm_device`, `insulin_delivery_algorithm`, `insulin_delivery_device`, `insulin_delivery_modality`, `insulin_type_basal`, `insulin_type_bolus` | Device, delivery and insulin descriptors. |
| `air_temp`, `skin_temp`, `galvanic_skin_response`, `heartrate`, `steps`, `calories_burned` | Environmental or physiological variables; units and availability require verification. |
| `workout_duration`, `workout_intensity`, `workout_label` | Exercise information; units and event conventions require verification. |
| `treatment_group`, `randomization_date`, `extension_date`, `misc_notes` | Study metadata and notes; interpretation is source-specific. |

## Public-source gate

[MetaboNet-Bench Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13321326/pdf/#page=14)
lists 13 datasets in its public release, including eight Jaeb studies governed
by Jaeb terms. The file labels `Loop` and `ShanghaiT1DM` map to Loop
Observational Study and Shanghai T1DM, respectively. The site also lists SIESTA
as a Creative Commons constituent. These 14 labels are allowed in
`configs/public-sources.yml`. A label match is not proof of provenance or that
the downloaded files are that exact release. The benchmark reports a custom
MetaboNet noncommercial research and education license alongside the constituent
terms; consult the actual release terms before redistribution or other use.

| Label | Attribution and license reported by MetaboNet |
| --- | --- |
| AZT1D | [Dataset DOI](https://doi.org/10.17632/gk9m674wcx.1); CC BY 4.0 |
| BrisT1D | [Original publication](https://arxiv.org/abs/2507.17757); CC BY 4.0 |
| HUPA-UCM | [Dataset DOI](https://doi.org/10.17632/3hbcscwz44.1); CC BY 4.0 |
| ShanghaiT1DM | [Dataset DOI](https://doi.org/10.6084/m9.figshare.c.6310860); CC BY 4.0 |
| CTR3, DCLP3, DCLP5, Flair, IOBP2, Loop, PEDAP, ReplaceBG | Jaeb terms per benchmark Table 3; [Jaeb public dataset index](https://public.jaeb.org/datasets/diabetes); [Loop terms and attribution](https://public.jaeb.org/dataset/560) |
| T1D-UOM | [Original study and data descriptor](https://www.nature.com/articles/s41597-025-05695-1), [dataset DOI](https://doi.org/10.5281/zenodo.15806142); CC BY 4.0 per benchmark |
| SIESTA | [CONICET repository](https://ri.conicet.gov.ar/handle/11336/238329); CC BY-NC-SA 2.5 AR, including noncommercial and share-alike terms |

OhioT1DM is excluded from content summaries and modeling; the official
[processor](https://github.com/replicahealth/metabonet_processor) identifies it as
requiring separate access. Confirm the actual release, original terms and approvals
before expanding the gate or redistributing anything. The project paper
[distinguishes public and DUA-governed subsets](https://arxiv.org/abs/2601.11505).

## Audit scope

`Rscript scripts/audit-data.R` runs the `sample_audit` target from the package
root. Its function uses DBI/DuckDB for file-backed aggregation and reads source
membership first; summaries then query only allowlisted sources. `files.csv`,
`schema.csv`, and `source_membership.csv` describe the unverified intake;
`inventory.csv`, `subject_overlap.csv`, `partition_timing.csv`, `training_summary.csv`, and
`training_formulations.csv` cover only
the allowlist. The test file is inspected for structure and participant overlap,
not CGM distributions or model selection. Null counts are SQL NULL counts;
non-finite numeric values may require separate checks. Counts of participants
are source-local, not deduplicated across studies. Dates are reported as stored;
no timezone is inferred. Source-specific bolus coverage, eligibility and
clinical interpretation require original documentation.

The [T1D-UOM native descriptor](https://www.nature.com/articles/s41597-025-05695-1.pdf#page=4)
reports rapid- and long-acting basal insulin and distinguishes U from U/hour
in the original files; this must not be assumed to describe transformed
MetaboNet fields. Bolus zero and missing counts in the training audit describe
recorded values only, not known lack of insulin. Formulation frequencies are
row-weighted; a participant can occur in multiple categories.


`partition_timing.csv` compares stored timestamp boundaries in DuckDB before
conversion to R and reports shared-subject ordering and whether the split flag is
true on every row in both files; it does not check flags for non-shared subjects.
See [provenance_review.md](provenance_review.md) for source-level native cadence,
interpolation and insulin-event evidence and limitations.


The timeline audit now groups source-local subject timestamps at nanosecond
precision. It exports a frequency table of consecutive timestamp differences
and a frequency table of uninterrupted run lengths using unique, finite,
positive CGM grid cells. A duplicate timestamp invalidates its entire cell.
The audit sums nominal spans within each official partition separately.
The split-timing table compares maximum train and minimum test within each
shared key. Five CTR3 keys fail strict temporal order and their split flags
are inconsistent with an unambiguous known-patient interpretation.
See the [source-level review](provenance_review.md).
