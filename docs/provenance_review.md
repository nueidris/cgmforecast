# Provisional source and observation provenance review

This is an evidence matrix, not a final cohort. It distinguishes the nominal
source cadence from the provenance of each local cell. MetaboNet describes a
[resampled five-minute grid](https://metabo-net.org/about); it does not provide
an observation/interpolation flag in the local schema. **No non-null local CGM
cell is certified here as a native observation.** A five-minute row spacing,
a repeated value, or a source's nominal cadence cannot establish that fact.
Benchmark-specific interpolation described in [MetaboNet-Bench](https://pmc.ncbi.nlm.nih.gov/articles/PMC13321326/)
is a separate pipeline and must not be assumed to describe this raw release.

| Local source | Native CGM cadence evidence | Insulin/bolus provenance and next decision | Original material for a future crosswalk |
| --- | --- | --- | --- |
| AZT1D | The [source paper](https://openreview.net/pdf/a2e17212bee162f9df2a0c19ba88b715a955c477.pdf#page=2) describes pump CSV CGM at five-minute intervals; it does not certify every local cell. | Original CSV has bolus logs, size and type; hourly basal extracted from PDFs, repeated into five-minute bins. Original processing assigns zero when no bolus record is present. This convention is not proof of complete capture or of the local conversion. | [Mendeley source](https://doi.org/10.17632/gk9m674wcx.1); obtain source CSVs and verify IDs, dates and processing versions. |
| BrisT1D | Nominal native cadence and interpolation not established in this review. | Local training `bolus` is entirely NULL; `insulin` exists but its meaning and decomposition are unverified. Do not infer absence of dosing. | [Bristol repository](https://data.bris.ac.uk/data/dataset/33z5jc8fa6tob21ptrugzqog08), `device_data/processed_state` and README; check whether native logs, identifiers and matching times are available. |
| CTR3 | Not established in this review; five-minute grid is not evidence of native cadence. | Local training `bolus` is entirely NULL; its `insulin` cannot be presumed to be a bolus event series. Review original release and crosswalk. | [Jaeb public study index](https://public.jaeb.org/datasets/diabetes); identify exact CTR3 archive and glossary. |
| DCLP3 | The [trial](https://doi.org/10.1056/NEJMoa1907863) used Dexcom G6, documented to report [every five minutes](https://www.dexcom.com/en-us/g6/how-it-works). Link trial-phase and raw sensor timestamps before classifying local cells. | Local non-null/zero bolus counts do not establish complete event capture; inspect source glossary and conversion. | [Jaeb index](https://public.jaeb.org/datasets/diabetes), exact DCLP3 release and glossary. |
| DCLP5 | Not established; inspect original device and CGM records. | Local bolus counts are record availability, not verification of capture. | [Jaeb index](https://public.jaeb.org/datasets/diabetes), exact DCLP5 release and glossary. |
| Flair | Not established; inspect device cadence and any original processing. | Local bolus counts do not certify that event histories are complete. | [Jaeb index](https://public.jaeb.org/datasets/diabetes), FLAIR public archive and glossary. |
| HUPA-UCM | [Original descriptor](https://pmc.ncbi.nlm.nih.gov/articles/PMC11214197/) states CGM every 15 minutes; its processed five-minute records use linear interpolation. Do not claim a local five-minute value is measured without a raw crosswalk. | Original insulin records are pump-derived or manually logged for MDI; processed five-minute boluses are summed and missing intervals set to zero. Local training includes four negative bolus values requiring review. Neither a rapid formulation nor an observed zero proves complete bolus capture. | [Mendeley raw and processed data](https://doi.org/10.17632/3hbcscwz44.1); raw sensor timestamps, original IDs, bolus records and processing history are needed. |
| IOBP2 | Not established; inspect native device and raw CGM data. | Bionic-pump treatment alone does not prove the completeness or interpretation of the local `bolus` field. | [Jaeb index](https://public.jaeb.org/datasets/diabetes); identify IOBP2 study release and glossary, not the separate IOBP2X extension. |
| Loop | The [study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8080906/) describes Dexcom and Medtronic compatibility. Confirm the actual device and native cadence by participant and verify the local harmonization. | Local bolus values include missing and zero; pump use does not demonstrate event completeness or semantic alignment. | [Jaeb Loop dataset](https://public.jaeb.org/dataset/560) and [index](https://public.jaeb.org/datasets/diabetes) list its dated public archive and terms. Obtain its readme/glossary and CGM/insulin event tables through the documented access process; validate release and ID linkage. |
| PEDAP | Not established; inspect device-specific sampling and original CGM data. | Automated pump study and a rapid-acting drug do not establish exhaustive bolus events. | [Jaeb index](https://public.jaeb.org/datasets/diabetes), PEDAP public archive and data dictionary. |
| ReplaceBG | Not established; inspect original CGM device sampling and release. | Audit event timestamps and completeness before treating zeros as no bolus. | [Jaeb index](https://public.jaeb.org/datasets/diabetes), ReplaceBG public archive and glossary. |
| ShanghaiT1DM | The [original article](https://acris.aalto.fi/ws/portalfiles/portal/100206019/Chinese_diabetes_datasets_for_data_driven_machine_learning.pdf#page=5) reports a 15-minute device interval. A five-minute local grid is not a native-observation mask. | Original spreadsheets describe pump basal and meal bolus as well as injections; delivery and event completeness differ by participant. | [Figshare collection](https://doi.org/10.6084/m9.figshare.c.6310860), individual original Excel tables; match identifiers, times and values. |
| SIESTA | Not established here, including whether original records were interpolated. | Local bolus values and device/formulation metadata do not prove complete events. | [CONICET repository](https://ri.conicet.gov.ar/handle/11336/238329) and [second repository record](https://ri.conicet.gov.ar/handle/11336/298533); examine native files and exact version. |
| T1D-UOM | The original study describes CGM devices but this review has not established cadence for each participant or local interpolation. | [Native descriptor](https://www.nature.com/articles/s41597-025-05695-1.pdf#page=4) records basal as U for long-acting or U/hour for rapid-acting, and bolus as U; this refers to original files, not necessarily MetaboNet units. Formulation is not event coverage. | [Zenodo](https://doi.org/10.5281/zenodo.15806142), original glucose, basal and bolus CSVs; verify version and ID/time crosswalk. |

The public-cohort gate is a provenance-based *source* screen, not a native
frequency screen, selection of a final analytic cohort, or clinical-data
validation. A future crosswalk must document released file versions and licenses,
participant mapping, time zones and shifts, rounding or resampling, duplication,
and matching tolerance. For each proposed match it should establish a one-to-one
native timestamp/value link and retain unmatched, ambiguous, altered and
interpolated cases separately. Until then, no target is claimed to be a direct
native measurement, and no source is asserted to have complete rapid-insulin
bolus histories merely from the formulation field.

The Jaeb [Loop access page](https://public.jaeb.org/dataset/560) requires user
identity and agreement to terms before download; no original files were fetched
or crosswalked in this review. Repository links above identify candidates, not
proof that they can be matched to this local version. Literature checked on
2026-12-11; local aggregate values refer only to training data.
