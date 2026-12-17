# Initial-training excursion trace

This descriptive, intentionally excursion-enriched example is drawn only
from the frozen ReplaceBG v2 official training cohort, specifically the
Stage D first-stage initial-training conditional design. It is not a test
set, a representative participant, or evidence of forecasting accuracy.
The script verifies the frozen cohort and origin fingerprints and the
60,912 initial design rows. It uses the same lagged histories and segment
boundaries as the prior calibration.

A candidate is 864 consecutive five-minute histories (72 hours of samples,
with the final point at 71 hours 55 minutes). Candidates start at hourly
intervals from the start of each continuous initial-design run. A break in
the original row sequence or a gap in timestamps ends a run. Among these
candidates, the script selects the window with the largest count of
histories whose absolute 30-minute glucose change is at least 30 mg/dL;
the first candidate in frozen design order breaks ties. The score favors
frequent rapid changes and does not identify a clinically validated event.

The history's latest observation is lag 1 of the conditional response; its
30-minute change is lag 1 minus lag 7. As in the calibration, quiet means
90–160 mg/dL and absolute 30-minute change at most 10 mg/dL; excursion means
below 70 or above 180 mg/dL, or absolute 30-minute change at least 30 mg/dL.
The remaining histories are other. These classes are descriptive, not
diagnoses. The observation used in the 30-minute change can precede the
start of the exported trace.

| Sample | Histories | Quiet | Excursion | Other | Rapid change |
|---|---:|---:|---:|---:|---:|
| Initial design | 60,912 | 15,224 (25.0%) | 25,569 (42.0%) | 20,119 (33.0%) | 9,991 (16.4%) |
| Selected trace | 864 | 115 (13.3%) | 446 (51.6%) | 303 (35.1%) | 241 (27.9%) |

These counts describe exposure, not independent events: adjacent histories
overlap. The initial design pools participants and segments; this single
selected trace cannot establish population frequencies.

Run `Rscript scripts/select-tvar-excursion-trace.R` from the package root
with the project R dependencies available. The local, git-ignored
`outputs/tvar-excursion-trace/relative-trace.csv` contains elapsed minutes,
glucose, 30-minute change and class; `exposure-summary.csv` contains the
counts. Files are created with owner-only permissions. The trace omits
participant identifiers and calendar times, but remains individual-level
health data and should remain private; removing identifiers does not make
it anonymous. The official test data are not loaded.
