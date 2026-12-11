# Public-source crosswalk investigation

Checked 2026-12-11. Initial candidate screening below used source documentation
and the existing **training-only aggregate** audit; subsequent sections record
the verified local AZT1D v1 archive inspection, training alignment, forensic
bolus audit, formal **AZT1D non-certification for paired AR/X**, and local
staging of the public ReplaceBG and DCLP3 releases and clinical protocols. No
test values were examined and no source-specific real paired AR/X adapter is
certified yet.

## Candidate 1: AZT1D, open original release

[Mendeley version 1](https://data.mendeley.com/datasets/gk9m674wcx/1),
published 2025-05-27, identifies DOI `10.17632/gk9m674wcx.1`, 25 people,
and CC BY 4.0. [MetaboNet's source description](https://metabo-net.org/about)
identifies that release and says it standardized units and column names and
resampled to a five-minute grid; it does not specify a versioned AZT1D mapping,
identifier transformation, interpolation rule or time-zone policy. Its public
[processor](https://github.com/replicahealth/metabonet_processor) explicitly
covers the separately governed datasets DiaTrend, OhioT1DM, OpenAPS, T1DEXI and
Tidepool; it is not evidence of the public AZT1D conversion.

The [original methods](https://openreview.net/pdf/a2e17212bee162f9df2a0c19ba88b715a955c477.pdf#page=2)
describe Dexcom G6 Pro and Tandem pump export, with CGM at nominal five-minute
intervals and bolus type and amounts in pump CSV. However, the authors align
bolus and carbohydrate events with glucose, and set bolus and carbohydrates to
zero where no record is present. Their published variables include
`EventDateTime`, `CGM` in mg/dL, `BolusType`, and
`TotalBolusInsulinDelivered` in units. The released table is therefore already
processed, not by itself a raw event ledger or evidence that a zero represents
complete recording. Nominal cadence is not a row-level observation flag.

The existing `outputs/audit/training_summary.csv` and
`training_formulations.csv` report 241,871 AZT1D rows for 21 source-local
people, with 237,290 non-null CGM cells and 16,338 non-null bolus cells;
`insulin_type_bolus` is missing for this group. These are availability counts,
not native-observation, rapid-formulation, or completeness counts. In
particular, local AZT1D metadata alone do **not** satisfy the roadmap's named
rapid-acting formulation requirement. A verified join to original participant
or interval metadata could resolve it; missingness here is not a final exclusion.

The Mendeley landing page was accessible to the web reader, but its dynamic file
listing was not exposed there; the direct metadata URL was inaccessible to that
reader and a local HTTPS request failed DNS resolution. No original data file or
checksum was retrieved or inspected. This is an access/tool limitation, not a
claim that the open release itself is unavailable. The exact release archive,
file inventory and checksums remain unverified. The in-app browser was unavailable. A local filename search in the project
and Downloads found no AZT1D archive. No source rows were obtained, so an
exact ID/timestamp/value comparison could not be attempted. The published
`BolusType` describes delivery category (standard, correction, automatic),
not the insulin formulation; the methods describe dose but do not establish a
named insulin formulation. The archive itself remains uninspected, so it may
contain additional metadata.

## Candidate 2: Loop, named formulations but terms-gated files

The training formulation audit records named rapid formulations for Loop, among
other entries; this identifies a stronger candidate for the paired insulin
question, but does not establish individual or interval coverage. The [Jaeb
study page](https://public.jaeb.org/dataset/560) requires name, email,
institution, planned use and acceptance of terms before download. Its [public
study index](https://public.jaeb.org/datasets/diabetes) lists the Loop archive
dated 2023-01-31. No form was submitted, no terms accepted and no archive
fetched. Consequently the native file inventory, release checksum, source ID
mapping, timestamp transformations, event semantics and recording coverage
remain unknown. An externally visible archive URL is not permission to bypass
the documented access process.

## Evidence needed and execution sequence

1. Obtain a lawfully available original AZT1D release through Mendeley, or a
   properly authorized Loop archive through Jaeb. Store files outside version
   control; record DOI or release date, retrieval date, license or terms, file
   names, byte sizes and SHA-256 checksums. Record the local train file's
   checksum separately. Pin the actual MetaboNet release and the transformation
   version; a label or current website alone does not identify the local build.
2. Obtain the original table dictionary and transformation documentation. For
   AZT1D verify whether source event timestamps and unprocessed sensor exports
   are included, how `EventDateTime`, `CGM`, `BolusType` and
   `TotalBolusInsulinDelivered` were created, whether sensor values were
   interpolated and how multiple events and empty intervals were handled. For
   Loop inspect its readme and glossary for sensor event and pump-delivery
   tables, participant identifiers, insulin formulation, status and units.
3. Establish a source-participant-to-local-ID mapping with versioned evidence;
   do not assume matching numeric IDs. Establish timestamp zone, shifts, grid
   rule, interval endpoints and glucose/dose units before comparing values.
   Investigate duplicates and any precision or conversion tolerance; prespecify
   and justify tolerances independently of desired matches.
4. In training only, join each local CGM candidate to native source records
   using the documented mapping. Retain one-to-one exact timestamp/value matches,
   source and local duplicates, ambiguous matches, altered/interpolated rows,
   missing and unmatched rows as distinct outcomes. Equality to an already
   processed table does not by itself prove native measurement. Report counts
   and patient-time only as aggregates; protect participant-level crosswalks.
5. Independently establish formulation and interval-level pump/event recording
   coverage, including automated, correction and manual boluses, interruptions,
   non-pump doses and missing exports. Verify mapping of event time, dose units,
   aggregation window and delivered versus requested dose. An observed event
   supports a positive dose only when the delivery and formulation are
   verified; absence of an event is zero only inside demonstrably complete
   coverage. Keep unknown intervals missing. A device, formulation, nominal
   sampling frequency, or zero-filled source table is insufficient alone.
6. Only after these gates pass, implement a versioned source adapter and synthetic
   tests for exact, ambiguous, missing, interpolated, duplicate, zero and gap
   cases. Run the eligibility flow on training only; preserve unknowns and do
   not fit real models until the paired sample audit is complete. If necessary
   evidence is absent from a release, retain the source as unavailable rather
   than infer eligibility.

## Official archive metadata verified

A subsequent network-enabled request to the
[Mendeley public file inventory](https://data.mendeley.com/public-api/datasets/gk9m674wcx/files?folder_id=root&version=1)
returned one archive, `AZT1D 2025.zip`, at 776,131,685 bytes. It published
SHA-256 `2c6b4183fdc729c708c1b3230ab1988d2c9006dd35729537f2de07f649f0d113`.
The official archive download and view endpoints returned HTTP 403 in this
environment. This is the repository-published hash. Local content verification
and the ID, timestamp, glucose and bolus comparison require the archive bytes.

## Local release verified

The supplied archive now matches the published version-1 SHA-256. It contains
25 processed subject CSVs, release notes and a manuscript. The CSVs have
306,712 rows in total, all with numeric glucose values under the appropriate
header. One file labels its glucose column as a mixture of CGM and BGM and
does not provide a row-level modality flag. The bundled manuscript reports
320,488 CGM entries, a difference unresolved by the release notes. Additional
documentation describes nominal five-minute pump CSV readings and alignment
of glucose and events while preparing the release. The archive provides the
processed tables rather than separately labeled, original device exports.

The original `TotalBolusInsulinDelivered` field has 287,778 blanks, 7,816
explicit numeric zeros and 11,118 positive values. The visible delivery
categories include standard, correction, automatic and extended boluses.
The formulation, interval completeness and event-time conventions for
extended delivery remain unresolved. This prevents using blanks as zero and
blocks certifying the paired sample. [Official release](https://doi.org/10.17632/gk9m674wcx.1)

## Training alignment results

The official training file has SHA-256
`2a6a3478d0f3f17b660ec88171af1113ff68d422d8ac1e5de325b12e6886dc3a`.
The crosswalk first compares category-free glucose traces and validates each
subject link separately on two nonoverlapping alternating calendar-day
panels. It matched 21 of 21 local subjects to 25 released subjects.
Rounding the displayed wall clock to the next five-minute boundary,
leaving already aligned records at their timestamp, produced 117,388 of
117,706 exact matches on one panel and 119,340 of 119,584 on the other.
The weakest confirmed match had 2,545 equal ticks in one panel over at
least nine dates, and the strongest competing pair had 73. The clock
coordinates are used as displayed, without inferring a timezone.
The comparison exports alternative rounding-rule totals for review.

| Outcome | Local training rows |
| --- | ---: |
| Unique equal values from a released CGM field | 223,173 |
| Unique equal values from the mixed CGM/BGM field | 12,760 |
| Multiple source records in the same aligned bin | 1,357 |
| Missing local glucose | 4,581 |
| Unique source and local glucose value disagreement | 0 |
| Populated local data without a source record | 0 |

The 223,173 unique CGM links included 13,826 records already on the grid
and 209,347 shifted forward by 1–299 seconds. There were no duplicate
or off-grid local train keys. Equal values on unique links are evidence that
MetaboNet preserved the released values after grid alignment. The largest
remaining provenance questions concern the release's upstream processing
and interval-level rapid-acting bolus coverage. The 1,357 multi-record
bins remain ambiguous even when some values agree.

The unique released-CGM links form 849 continuous five-minute runs across
20 people. A 12-observation history ending at the origin and valid targets at
15, 30, 45 and 60 minutes leave **210,835 prospective CGM-only origins**
within these runs before splitting or striding. This is a provisional
eligibility count based on released values. An eligible insulin window has
yet to be established for the paired comparison.

Within the 223,173 linked CGM rows, the released and local bolus fields both
contain 207,434 missing values, 8,076 equal positive doses and 7,663 equal
zeros. There are zero finite-value mismatches or disagreements in recorded
missingness. This verifies preservation of the distributed dose field for
the linked cells. The distributed records still lack named formulations and
an interval-level event coverage indicator. A positive released value or
numeric zero may therefore be audited as a field value without treating
the whole interval as a complete rapid-acting event history.

## AZT1D forensic audit and formal non-certification decision

**Decision:** AZT1D (Mendeley v1, DOI `10.17632/gk9m674wcx.1`) is **formally
uncertified for paired AR/X**. Direct inspection of all 25 subject CSVs
(`306,712` rows), `README.txt`, bundled `Manuscript.pdf`, and two raw Tandem
t:connect Therapy Timeline CSV exports bundled under `Visual Statistics/`
established five blocking defects:

1. **Absent formulation metadata:** `insulin_type_bolus` is 100% NULL for AZT1D
   in `train.parquet` (`0 / 237,290` observed CGM rows), and `Manuscript.pdf`,
   `README.txt`, the 25 CSVs, and both raw t:connect exports contain zero
   insulin drug/formulation records. `Manuscript.pdf` §II eligibility requires
   only active CGM + Control-IQ pump use and does not exclude off-label
   ultra-rapid insulin.
2. **Contradictory single-subject zero-fill:** `Manuscript.pdf` §III-A states
   that missing bolus and carbohydrate periods are filled with `0`, whereas 24
   of 25 released CSVs leave non-bolus rows blank (`287,778 / 306,712 = 93.83%`)
   and **one single subject** has `0` blanks and `7,790` explicit zeros (`7,789`
   with `BolusType == "0"`, accounting for `99.65%` of all `7,816` zeros in the
   archive). MetaboNet preserved this inconsistent encoding verbatim (median
   per-subject non-null bolus rate `3.74%`, min `1.41%`).
3. **Upstream raw-to-released merge corruption:** Comparing the two bundled raw
   t:connect exports against their corresponding released subject CSVs shows:
   - Export B (`10,722` raw EGV rows with seconds; `527` raw boluses, `0` zeros)
     became a released CSV with `11,605` rows, seconds truncated to `:00`,
     `920` repeated timestamps, and `560` positive boluses (**+33 phantom
     duplicated boluses**).
   - Export A (`13,355` raw EGV rows; `429` raw boluses including `15`
     `Terminated by Alarm`, `2` `User Aborted`, `9` zero-delivered, and `160`
     `UserOverride = 1`) became `13,390` rows (`54` repeated timestamps) and
     `426` numeric boluses while stripping completion status, request/completion
     timestamps, and extended-bolus duration fields (`Duration`, `Bolex*`).
4. **Unresolved extended boluses & decomposition mismatches:** Ten of 25
   subjects have extended/dual-wave boluses (`67` distinct `BolusType` strings
   encoding split percentages) without a duration or delivery-window column.
   `1,936 / 18,934` bolus rows (`10.2%`) have
   `|CorrectionDelivered + FoodDelivered - TotalBolusInsulinDelivered| > 1e-4`
   (up to `25 U`), primarily from `UserOverride = 1` manual boluses.
5. **AID confounding & incomplete OCR basal:** `Automatic Bolus/Correction`
   accounts for `3,478` rows (`31.3%` of positive boluses, present in all 25
   subjects) and is collapsed into MetaboNet `bolus`. `Basal` is blank on
   `34.5%` of rows (`105,823 / 306,712`) and otherwise hourly PDF-OCR repeated
   across 12 five-minute bins. Additional release artifacts include `5,789`
   repeated clock rows, `DeviceMode` values `"0"` (`5,262`) and `"sleepsleep"`
   (`33`), and the unresolved `306,712` vs. `320,488` row-count discrepancy.

AZT1D remains documented as a verified release-value CGM-only alignment
reference (`223,173` unique linked ticks ≈ `2.12` patient-years; `210,835`
provisional CGM-only origins across 20 people) and will not enter paired AR/X
estimation unless raw, uncorrupted per-participant device exports and verified
participant-level formulation metadata become available.

## Training-only constituent screen and staged Jaeb releases (ReplaceBG and DCLP3)

A training-only aggregate audit of `train.parquet` across all 14 allowlisted
public sources (`1 patient-year = 288 × 365.25 = 105,192` five-minute ticks;
uncertified harmonized upper bounds prior to raw-source crosswalks) yielded:

- **All public-label valid CGM:** `1,056.96` PY (`1,715` subjects).
- **Disqualified or blocked sources:** `BrisT1D` and `CTR3` (`bolus` 100% NULL),
  `HUPA-UCM` (15-min interpolated CGM, no formulation, 4 negative boluses),
  `ShanghaiT1DM` (15-min CGM, regular human insulin), `T1D-UOM` and `SIESTA`
  (no named bolus formulation), `AZT1D` (uncertified above), `Flair` (median
  `160.09` positive bolus ticks/day, median `0.130 U` — Medtronic automated
  basal micro-boluses in `bolus`), and `IOBP2` (median `60.78` positive
  ticks/day, median `0.200 U` — iLet autonomous dosing with no basal/bolus
  split + mixed `Fiasp`).
- **Clean standard rapid-acting candidate pool (`Loop`, `ReplaceBG`, `DCLP3`,
  `DCLP5`, `PEDAP`):** `719.56` PY (`1,038` subjects) using `Humalog`/`Novolog`/
  `Apidra` (`786.19` PY / `1,115` subjects if ultra-rapid `Fiasp` in `Loop`,
  `+66.63` PY across `77` subjects, is admitted; `105.35` PY / `186` subjects
  for open-loop SAP only: `ReplaceBG` `100.59` PY + `DCLP5` SAP `4.76` PY).
  Continuous paired-origin upper bounds (uninterrupted 5-min CGM + bolus runs
  through `t + 12`) are `656.23` PY (1h history), `608.14` PY (3h), `587.05` PY
  (4h), and `567.36` PY (5h).

The two highest-priority public Jaeb releases and their clinical protocols are
now staged locally in `../data/raw/` (outside version control):

| Staged file (`../data/raw/`) | Bytes | SHA-256 |
| --- | ---: | --- |
| `Replace-BG Dataset.zip` | 174,942,355 | `6d4bb4e47e71fff72cd3eb94c5a5e60c9f32e066606bb3883821debf528dc004` |
| `REPLACE-BG RCT Protocol 10-27-15 v2.0 [clean].pdf` | 508,688 | `983e977b4b8f481078dae85e5336fb15f352e077bbd6e44733116902dee42eb2` |
| `DCLP3 Public Dataset - Release 3 - 2022-08-04.zip` | 195,304,936 | `6dbe8580fe38612622f0ebf5da58fed04b4ed556d1e06bf3a67813791222f5dc` |
| `DCLP3_Clinical_Protocol_Pivotal_Study_v10.0 5 NOV 2018.pdf` | 620,786 | `5c0d40363be807754a81c8e3b170790b929f92500bbfeeb43e3bd3f9f6af6127` |

- **ReplaceBG intake summary (52 files, 949.48 MB uncompressed):** Open-loop
  SAP RCT (active threshold suspend excluded, Protocol v2.0 §2.3.2 #5);
  Dexcom G4 Platinum (5-min cadence, 40–400 mg/dL, no CGM imputation, §1.2,
  §7.2.3); personal heterogeneous pumps. Core tables include `HDeviceCGM.txt`,
  `HDeviceBolus.txt` (`Normal`, `ExpectedNormal`, `Extended`,
  `ExpectedExtended`, `Duration`, `ExpectedDuration`), `HDeviceBasal.txt`,
  `HDeviceUploads.txt`, `HDeviceDtTmVer.txt` (clock verification), and
  `HInsulin.txt`. Because Protocol v2.0 does not restrict insulin formulation
  (§6.2), participant-level formulation verification in `HInsulin.txt` and
  pump-upload coverage auditing in `HDeviceUploads.txt` are mandatory before
  admitting rows. Training upper bound: `100.59` PY (`176` named rapid-acting
  subjects; `70.25–78.29` continuous paired-origin PY for 3h–5h insulin windows).
- **DCLP3 intake summary (87 files, 1,589.08 MB uncompressed):** 2:1 pivotal
  RCT of Tandem t:slim X2 with Control-IQ (AID) vs. non-automated SAP control
  using unblinded Dexcom G6 with no point-level CGM interpolation (Protocol
  v10.0 §4.1.3, §6.1.2, §10.4.3). Protocol strictly mandates **lispro (Humalog)
  or aspart (NovoLog) only**, prohibiting glulisine and other insulins (§2.2 #9,
  §9.1–9.2). Core tables include `Pump_CGMGlucoseValue.txt`,
  `Pump_BolusDelivered.txt` (with `BolusType`), `Pump_BasalRateChange.txt`,
  `DexcomClarityCGM_a.txt`, `OtherCGM_a.txt`, `Insulin_a.txt`, and
  `PtRoster_a.txt` (note UTF-16LE encoding on `_a.txt` tables). Off-pump
  syringe injections require Control-IQ OFF for ~4 h (§5.1.1) and are not
  pump-logged. Training upper bound: `45.92` PY (`101` subjects, `≥99.66%`
  bolus non-null per subject; `40.51–41.78` continuous paired-origin PY for
  3h–5h insulin windows).

**No ReplaceBG or DCLP3 cells are certified yet.** Each staged release requires
its own training-only crosswalk and fixture-tested adapter verifying native
observations, participant/timestamp alignment, named rapid-acting formulation,
extended-bolus timing, and interval-level recording coverage before fitting
paired real-data AR/X models.

## Initial ReplaceBG and DCLP3 training crosswalk results

The subsequent [bolus evidence review](bolus-coverage-review.md) qualifies
the original tier labels and reports the stronger ReplaceBG full-bin screen.

Both staged releases were crosswalked against `train.parquet` (`is_test = FALSE`
only) using `audit_replacebg()` (`configs/replacebg.yml`, `outputs/replacebg/`,
15.6 s) and `audit_dclp3()` (`configs/dclp3.yml`, `outputs/dclp3/`, 9.1 s),
after passing all 266 synthetic unit-test expectations.

### Shared harmonization discovery

Both sources map raw native timestamps to the **right endpoint** of their
five-minute bin (`(floor(sec / 300) + 1) * 300`, i.e., half-open `[t-5m, t)`
labeled at `t`), outperforming `ceiling`, `nearest`, `floor`, and `exact` on
both alternating calendar-day panels. Across both training cohorts, there were
**zero `different_value` rows and zero `no_source_record` rows**.

### ReplaceBG (`Replace-BG Dataset.zip`, open-loop SAP)

- **Linkage & native CGM (`HDeviceCGM.txt`, `RecordType = 'CGM'`, Day-0 anchor
  `2015-01-01 00:00:00`):** Exact ID match for `188 / 188` training subjects.
  Out of `11,549,365` non-null local CGM cells: `11,468,618` (`99.30%`) are
  `matched_unique_cgm` (1-to-1 exact raw Dexcom G4 reading), `62,114` (`0.54%`)
  are `boundary_clipped_39_401` (`39 -> 40`, `401 -> 400`), `18,297` (`0.16%`)
  are `ambiguous_source_bin`, `336` are `multi_raw_equal_value`, and `0` are
  `different_value` or `no_source_record`.
- **Formulation (`HInsulin.txt`):** `174` training subjects are certified
  single-analog rapid-acting pump users matching `train.parquet` (`101`
  `Novolog (Aspart)`, `72` `Humalog (Lispro)`, `1` `Apidra (Glulisine)`), with
  zero switching and zero concurrent non-pump injections. Fourteen subjects are
  excluded (`6` missing local formulation despite single raw analog, `5`
  multi-analog switchers, `3` concurrent `Lantus`/`Regular (R)` injection
  records).
- **Bolus conservation & interval-level coverage (`HDeviceBolus.txt` +
  `HDeviceBasal.txt`):** Per-subject total bolus IU ratio `local / raw` has
  p10 = `1.000`, median = `1.000`, p90 = `1.000`, median abs diff = `0.000 U`
  (`182 / 188` within 2%). Documented extended-bolus `Duration` (ms for
  Tidepool `square`/`dual/square`, min for Diasend `Combination` per
  ReadMe.rtf defines the extended window marked by the preliminary audit. The
  delivered extended amount was not independently reconstructed for each bin.
  Among `10,732,273` unique-CGM zero-bolus ticks, `10,470,517` (`97.56%`) lie
  inside positive-duration raw `HDeviceBasal.txt` delivery intervals **and**
  have non-null local `basal`.
- **Certified paired AR/X origins (`outputs/replacebg/replacebg_origins.csv`):**
  - `paired_certified` (primary, incl. documented-duration extended boluses):
    **`174` subjects**, **`10,123,025` ticks (`96.23` PY)** →
    `8,724,058` origins (1h), **`7,682,410` (`73.03` PY)** (3h),
    **`7,233,457` (`68.76` PY)** (4h), **`6,819,093` (`64.83` PY)** (5h).
  - `paired_certified_no_ext` (normal-bolus-only sensitivity):
    **`174` subjects**, **`9,952,645` ticks (`94.61` PY)** →
    `7,231,135` (`68.74` PY) (3h), `6,743,487` (`64.11` PY) (4h),
    `6,300,479` (`59.90` PY) (5h).

### DCLP3 (`DCLP3 Public Dataset - Release 3 - 2022-08-04.zip`, Control-IQ AID)

- **Linkage & native CGM (`Pump_CGMGlucoseValue.txt`, `dt_eff = coalesce(DataDtTm_adjusted, DataDtTm)`):**
  Exact ID match for `101 / 101` training subjects (all in `CLC` arm). Using
  `DataDtTm_adjusted` when present gained `+79,438` exact panel matches over raw
  `DataDtTm`. Out of `4,835,303` non-null local CGM cells: `4,779,387`
  (`98.84%`) are `matched_unique_cgm` (`HighLowIndicator = 0`), `21,638`
  (`0.45%`) are `multi_raw_equal_value`, `19,912` (`0.41%`) are
  `ambiguous_source_bin`, `11,815` (`0.24%`) are `matched_high_censored_400`
  (`HLI = 1 -> 400`), `2,551` (`0.05%`) are `matched_low_censored_40`
  (`HLI = 2 -> 40`), and `0` are `different_value` or `no_source_record`.
- **Formulation (`Insulin_a.txt` + `PtRoster_a.txt` + Protocol v10.0):** `96`
  training subjects are certified single-analog pump users (`57`
  `Humalog (Lispro)`, `39` `Novolog (Aspart)`), with all pre-study MDI
  injections stopped on or before `RandDt`. Five subjects are excluded (`2`
  switched between Humalog and Novolog; `3` had post-randomization backup
  injection stop dates).
- **Bolus conservation, extended-bolus gap & telemetry coverage
  (`Pump_BolusDelivered.txt` + `Pump_BasalRateChange.txt`):** Per-subject total
  bolus IU ratio `local / raw` has p10 = `1.000`, median = `1.000`, p90 =
  `1.000`, median abs diff = `0.0005 U` (`101 / 101` within 1%). Raw `Standard`
  boluses match `170,212 / 173,540` (`98.08%`) bins 1-to-1 with `0` local zeros
  on raw positive `Standard` boluses. Because `Pump_BolusDelivered.txt` omits
  extended-bolus durations (and MetaboNet spread the `3,388` `Extended` boluses
  backward across >24 five-minute bins), the primary certified tier
  (`paired_certified_no_ext`) excludes ticks within `[-4h, 0]` of any raw
  `Extended` bolus or with positive local bolus unexplained by a raw `Standard`
  bolus. Among `4,578,620` unique-CGM zero-bolus ticks, `4,506,828` (`98.43%`)
  lie inside active `Pump_BasalRateChange` telemetry (`<= 6h` inter-event gap)
  and have non-null local `basal`. Note that DCLP3 `Standard` boluses combine
  manual boluses and Control-IQ automated correction boluses.
- **Certified paired AR/X origins (`outputs/dclp3/dclp3_origins.csv`):**
  - `paired_certified_no_ext` (primary certified tier):
    **`96` subjects**, **`4,339,900` ticks (`41.26` PY)** →
    `3,964,425` origins (1h), **`3,705,740` (`35.23` PY)** (3h),
    **`3,593,043` (`34.16` PY)** (4h), **`3,487,838` (`33.16` PY)** (5h).
  - `paired_certified_incl_ext` (sensitivity including imputed extended spread):
    **`96` subjects**, **`4,483,463` ticks (`42.62` PY)** →
    `3,933,021` (`37.39` PY) (3h), `3,837,513` (`36.48` PY) (4h),
    `3,748,515` (`35.63` PY) (5h).

### Combined certified paired AR/X training cohort

Combining `ReplaceBG` (`paired_certified`) and `DCLP3` (`paired_certified_no_ext`)
yields **`270` certified training subjects** and **`14,462,925` certified ticks
(`137.49` patient-years)**: **`11,388,150` paired origins (`108.26` PY)** at 3h
insulin history, **`10,826,500` (`102.92` PY)** at 4h, and **`10,306,931`
(`97.99` PY)** at 5h — naturally stratified into open-loop SAP (`ReplaceBG`,
`96.23` PY) and Control-IQ AID (`DCLP3`, `41.26` PY).
