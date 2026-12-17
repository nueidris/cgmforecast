# Float32 TV-AR follow-up on real training data

Both fits use 60,912 observed responses from the frozen ReplaceBG v2
initial fitting prefix. The previous prior-predictive checks used
simulated continuations initialized from real glucose histories. This
follow-up also inspects a deterministic 72-hour observed training trace
with 446 excursion histories and 115 quiet histories. The trace was
chosen within training for excursion exposure. Its results are
descriptive for an excursion-enriched window.
[Trace selection and exposure](tvar-excursion-trace.md)

The GPU inference path defaults to float32, with float64 available for
numerical checks. The MAP optimizer now compares prior-centered and
data-informed OLS/PACF starts and optimizes the negative log posterior
per observation. HMC still targets the full likelihood and prior.
Synthetic tests check likelihood and gradient agreement across precisions.
These checks do not establish predictive equivalence for TV-AR on the
full validation cohort.

The matched resource runs use four chains, 160 warmup iterations,
250 retained draws per chain and five leapfrog steps. First run both
orders serially on the RTX 3050 Laptop GPU, then repeat the same workload
with two isolated GPU workers. Each process has a 2,400 MiB logical
TensorFlow allocation limit. Device memory includes desktop use. The
two-worker RAM number is a sampled simultaneous RSS sum. The official
test set stays outside both workloads.

## Longer-chain posterior and real excursion inspection

The single-worker fits took 153.06 seconds at p=1 and 276.33 seconds at
p=6. The chosen MAP point converged at p=1 after 23 iterations. At p=6
both starts remained finite and reported line-search failure. The best
point was used to initialize HMC. Neither short diagnostic detected a
large HMC energy error.

| Order | Median s | Median H (min) | Median sigma (mg/dL) | Bulk ESS for s, H, sigma |
| ---: | ---: | ---: | ---: | --- |
| 1 | 0.0694 | 22.1 | 4.12 | 680, 590, 641 |
| 6 | 0.0288 | 1.32 | 3.75 | 1,651, 2,277, 1,374 |

At p=6 the pooled s–sigma rank correlation fell from −0.999 to −0.543,
with correlations between −0.62 and −0.49 in individual chains. Half-life
still misses the proposed diagnostics, with R-hat near 1.02 and tail
ESS near 155. Its median is below the five-minute observation interval,
so the fitted p=6 process is closer to rapidly renewed coefficients
than slowly drifting effects. At p=1 the corresponding correlation is
−0.27, and the half-life estimate supports more persistent changes.
The sampler and the short timescale at p=6 still need investigation
before the full validation benchmark.

Within the real training trace, median filtered five-minute coefficient
movement (RMS across lags) was 0.00682 in quiet histories and 0.01146
in excursions at p=1. At p=6 the corresponding figures were 0.000545
and 0.000776. The filter starts at the window boundary and conditions on
the trace through each observation. These figures describe filtered mean
updates on one selected training trace.
