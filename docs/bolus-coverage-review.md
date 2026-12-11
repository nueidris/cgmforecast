# Bolus evidence before paired AR/X

The checkout started clean at c6119f7. Commit f9c4bd5 added synthetic classical
and transformed Gaussian AR plus the AZT1D audit. Commit 9ae2b10 recorded the
AZT1D non-certification and staged Jaeb releases. Commit c6119f7 added the
training-only ReplaceBG and DCLP3 crosswalks. The original CSV tier labels
beginning with paired_certified identify the screening criteria in that
commit. Bolus completeness requires additional evidence.

## ReplaceBG

The staged release's HInsulin table and MetaboNet training metadata agree on
one rapid-acting pump formulation for 174 participants. There are 101 aspart,
72 lispro and one glulisine participant without documented switching or
concurrent injection under the crosswalk rule. The archive dictionary defines
HDeviceBasal.Duration as actual duration in milliseconds. Its
ParentHDeviceUploadsID links each row to an upload. HDeviceUploads records
upload time and device type, with no coverage range or bolus-log completeness
field. The published trial describes collection of pump data.
[Jaeb release index](https://public.jaeb.org/datasets/diabetes) ·
[Trial publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC5864100/)

The earlier basal-span code permitted some gaps. It also used the immediately
following record to define a gap, which can be misleading where basal records
overlap. On rerun, legacy counts differed from the prior cached counts, and
the query lacked a tie-breaker for simultaneous basal starts. The query now
breaks such ties by duration. The new audit separately merges touching or
overlapping positive-duration basal records within each documented pump
upload. It requires the complete half-open five-minute bin to lie in one such
union. It screens unique-CGM rows with verified participant formulation and
excludes documented extended-bolus windows. It reconciles regular bolus
amounts by bin with a tolerance below 0.0001 U. A zero requires explicit local
zero and absence of a positive dose in the available ledger. All counted
bins also require documented full-bin basal duration and non-null local basal.

| Output on official training | Count |
| --- | ---: |
| Formulation-matched participants contributing screened ticks | 174 |
| Local zero bins meeting full-bin and normal-ledger rules | 9,755,212 |
| Local positive bins meeting the same rules | 202,140 |
| All screened ticks | 9,957,352 |
| Potential origins with 3-hour insulin history | 7,201,723 |
| Potential origins with 4-hour insulin history | 6,711,546 |
| Potential origins with 5-hour insulin history | 6,267,198 |

Of 207,320 local positive bins on unique-CGM formulation-matched rows
outside extended windows, 205,660 matched available normal-dose records
before the full-bin checks. No local zero on these rows disagreed with a
positive dose on the normal ledger. The archive has 20,766 extended-dose
records with positive duration, up to eight hours for Tidepool square and
dual/square records. The preliminary audit marked extended windows and
compared totals but did not independently reconstruct delivered amounts
across bins.

The full-bin result establishes documented pump activity and dose agreement.
It cannot distinguish true absence of a bolus from an event omitted from
both the source export and its harmonized derivative. The device-event table
records clock changes and the device-issue table reports some malfunctions.
Neither enumerates complete dose histories for all uploads.

### Release completeness audit

The audit checked the trial protocol and release dictionary first, then
checked the archive headers and upload links, and finally reran the
training-only coverage pipeline from an empty target store. The source ZIP
matched SHA-256
`6d4bb4e47e71fff72cd3eb94c5a5e60c9f32e066606bb3883821debf528dc004`.
The inventory lists 54 ZIP entries, including 30 data tables. The trial
protocol v2.0, §6.4, printed p. 23, describes visit-based device downloads.
The trial article identifies Tidepool and Diasend as upload routes.
Neither defines the source-history bounds of the released bolus records.
The release contains no coverage manifest, complete-history flag or
documented device event sequence that could verify a continuous bolus
interval. A database record ID and a valid upload link identify exported
rows but cannot account for omitted device events.
[Trial publication](https://doi.org/10.2337/dc16-2482) ·
[Tidepool upload metadata](https://tidepool.redocly.app/docs/device-data/data-types/upload) ·
[Tidepool normal bolus schema](https://developer.tidepool.org/data-model/device-data/types/bolus/normal.html)

As a separate check, source records were restricted to the span between
each of the 188 ReplaceBG training participants' first and last local
timestamps, using the existing enrollment-relative clock mapping. Among
the linked pump upload IDs, **1,256 Tidepool uploads** had both basal and
bolus records in those spans. Another **4** had basal records only, **109**
had bolus records only, and **120** had neither in the analyzed span.
Three Diasend uploads had bolus records but no basal records in those
spans. These are counts of records present in the selected window. An
upload with either stream absent from that window does not, by itself,
establish why it is absent.

Of 268,546 calculator records in those spans, 268,485 had a recorded
bolus link and all such links resolved within the same participant and
upload. The calculator table records recommendations or inputs, so a
successful link adds no independent evidence of complete delivery logging.
The spans also contained 577 pump clock-change records. Five-minute
alignment is accepted. Clock-change records can flag boundaries that
need checking, but they do not verify recording coverage.

**Qualification result.** This release verifies **zero five-minute
intervals** as having complete bolus recording under the requested
criterion, so **zero origins** qualify for the paired fit under that rule.
The reproduced operational screen retained **9,957,352** provisional
five-minute bins, meaning bins `[t − 5 min, t)` labeled at their right
endpoint. Of these, 202,140 had a matching positive normal dose and
9,755,212 had a zero with no positive normal dose in the available ledger.
There were **6,267,198** potential five-hour-history origins under that
screen before splitting or striding. Eligibility was checked
retrospectively using source metadata and four observed targets.
That screen does not establish prospective availability of the exported
records, an independent zero-dose observation, or a training cohort
approved under the complete-recording requirement.

The audit used the official training file and took 21.09 s from an empty
target store at approximately 10.77 GiB peak process RSS. The existing
full-bin coverage and origin CSVs contain aggregate counts. Neither
paired model was fitted.

## DCLP3

Individual insulin records support 96 matching single-analog participants
under the training screen, with 57 lispro and 39 aspart. The trial restricted
pump insulin to these two analogs. The manual describes scheduled downloads
through study-specific t:connect, at least every four weeks for the
closed-loop group. The release dictionary identifies a visit-level
download checkbox (`DLStudyPump`). It provides neither effective
device-history bounds nor completeness for the delivered-bolus table.
Basal-rate changes are timestamped commanded changes without a
duration or upload identifier. The six-hour spacing rule therefore
remains a telemetry proxy. The code now flags
normal-bolus conflicts in either direction, including a positive in the
source where MetaboNet reports zero.
[Jaeb DCLP3 release](https://public.jaeb.org/dataset/573) ·
[Trial procedure manual](https://repository.niddk.nih.gov/study/292)

## Other constituents

The AZT1D paper describes retrospective event alignment and zero
substitution where no record appears. Its released bolus categories
describe mode of delivery, and the archive lacks subject-level insulin
formulation and reliable interval coverage. The pump's labeled insulin
compatibility does not identify the formulation each participant used.
[AZT1D original methods](https://openreview.net/pdf/a2e17212bee162f9df2a0c19ba88b715a955c477.pdf) · [Tandem labeling](https://www.tandemdiabetes.com/support-center/pumps-and-supplies/tslimx2-insulin-pump/article/insulin-compatibility-with-tslimx2)

T1D-UOM combines pump exports and electronically logged injections. Its
public bolus schema contains timestamp and delivered units. The published
rapid/long-acting distinction concerns basal records, and the source
describes possible missing entries from synchronization and reporting.
In the tagged release, zero-valued bolus rows can have the same timestamps
as positive dose rows. These zeros cannot establish a no-dose interval.
[T1D-UOM study and dictionaries](https://pmc.ncbi.nlm.nih.gov/articles/PMC12331950/) · [Public release](https://zenodo.org/records/15806142) · [Tagged source records](https://github.com/sharpic/ManchesterCSCoordinatedDiabetesStudy/tree/V1.0.3/Insulin%20Data/Bolus%20Data)

## Reproduce and proceed

Run Rscript scripts/audit-replacebg.R and Rscript scripts/audit-dclp3.R
from the package root. The added aggregate files are
outputs/replacebg/replacebg_bolus_full_bin.csv and
outputs/replacebg/replacebg_origins_full_bin.csv. The two commands read the
official training file. The held-out file and participant-level tables
are outside the audit outputs.

The measured audit commands took 18.97 s for ReplaceBG and 11.29 s for
DCLP3. Peak process RSS was approximately 10.8 and 5.0 GiB, respectively.
The package suite passed 271 expectations and `R CMD check --no-manual`
returned Status OK with remote clock verification disabled in the sandbox.

ReplaceBG supplies the strongest formulation and pump recording evidence.
Full bolus coverage still requires an export guarantee or independent
completeness range linking both streams, and verified clock handling.
A study of recorded normal pump boluses within the documented operational
subset would have a narrower predictor than complete rapid-acting delivery.
That choice needs to be explicit before real paired fitting.
