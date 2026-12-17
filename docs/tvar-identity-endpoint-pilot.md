# Identity TV-AR GPU endpoint pilot

The fits used the frozen v2 Stage D cohort and the same maximum-lag
design as Stage D. The initial fitting prefix supplies 60,912 eligible
no-bolus regression rows across 168 independent runs. The common
validation manifest contains 8,808 origins with digest
d654de20ff4f43f8816ad6d308629722. No validation data entered either fit.
The official test set stayed untouched.

Initial-training checks used both quiet and excursion histories.
The broader static priors exceeded the proposed quiet-history tail
limit even at zero drift. With tighter static priors, a half-normal
scale of 0.02 for the aggregate drift SD gave quiet and excursion
extreme-trajectory rates of 1.225% and 2.400% for p=1, and 0.675%
and 2.025% for p=6. None of these simulations was nonfinite.
[Calibration details](tvar-prior-calibration.md)

## Measured resource use

The float64 TensorFlow 2.22 and TFP 0.25 implementation batches
independent segments on an RTX 3050 Laptop GPU with 6 GiB VRAM.
Each fresh isolated GPU process used four chains, 30 warmup steps,
40 saved draws per chain and five leapfrog steps per transition.
Only one fit ran at a time. The GPU counters were sampled about once
per second. Host RAM is GNU time's peak process RSS.

| Order | Wall time | GPU utilization peak | Fit VRAM peak | Device VRAM peak | Host RAM peak |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 71.05 s | 95% | 2,516 MiB | 3,071 MiB | 2.47 GiB |
| 6 | 144.31 s | 99% | 2,516 MiB | 3,082 MiB | 2.58 GiB |

Fit VRAM includes the TensorFlow allocator reservation. The logical
limit was 2,400 MiB. The device total includes desktop processes.
These figures measure initial fitting memory. Later prefixes and LFO
scoring still need separate memory measurements.

## Exploratory posterior inspection

| Order | Median s | Median H (min) | Median sigma (mg/dL) | R-hat for s, H, sigma |
| ---: | ---: | ---: | ---: | --- |
| 1 | 0.0808 | 49.5 | 4.82 | 1.01, 1.45, 1.64 |
| 6 | 0.109 | 146 | 3.47 | 2.68, 1.98, 2.68 |

The Spearman correlation of s and sigma was −0.41 for p=1 and
−0.999 for p=6. At p=6, both had bulk ESS near six. The pooled
association may reflect chains in different regions and cannot
establish a posterior trade-off. Both MAP initializations reported
nonconvergence. Neither fit produced a flagged HMC energy error,
but the short chains fail the mixing criteria for ranked forecasts.
The apparent departure from the narrow drift prior warrants
investigation with better initialization and longer chains.

## Full-grid planning scenarios

For p=1–6, linear interpolation between the measured endpoint
wall times gives about 10.8 minutes for six initial fits with the short
timing chains. For a reference budget of 200 warmup steps, 250 saved
draws per chain and ten leapfrog steps, scaling the measured HMC
phase by the transition and leapfrog ratio gives about 12.5–27.5
minutes per fit and about two hours for six initial fits on one GPU
worker. At the initial-prefix cost, zero, three or thirteen refreshes
per model imply about 2, 8 or 28 hours of fitting. These are scenarios,
with no measured refresh rate. They exclude PSIS filtering and
forecast scoring, assume linear interpolation across orders, and do
not model longer later prefixes or separate HMC compilation from
sampling. One worker used about 2.6 GiB host RSS and 2.5 GiB process
VRAM at peak. Two-worker measurements are still pending.

This pilot timed the first GPU posterior fit for each endpoint.
PSIS and predictive utilities have synthetic checks. A full TV-AR
PSIS-LFO-CV validation run and forecast scores remain pending.

Aggregate diagnostics and traces are in outputs/replacebg-v2-tvar-pilot/.
The command-line scripts for the private initial design, calibration, endpoint
measurement and posterior summary are under scripts/. Use the
TensorFlow build with CUDA, set TVAR_PYTHON to its interpreter and
provide TVAR_TFP_SITE if TensorFlow Probability is in a separate
package directory.
