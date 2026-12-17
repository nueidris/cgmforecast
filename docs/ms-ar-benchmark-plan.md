# Bayesian MS-AR implementation and benchmark plan

## Model and scope

The repository's Stage D AR-HMM already implements a Bayesian
Markov-switching autoregression. Continue that model under the name MS-AR.
The hidden state has a homogeneous Markov transition matrix. The current
state selects the intercept, AR coefficients and innovation standard
deviation of the Gaussian conditional observation model. Autoregressive
terms use observed glucose lags on the working scale, including lags
from before a regime switch. Reset the filtered state at each independent
recording segment. Use identity and frozen softplus scales and evaluate
all predictive densities on the glucose scale.

Active fits have no bolus regressors and use two to four states. Keep
the four fixed forecast horizons and one fitted stochastic process per
configuration. The existing five-state candidates and partial run are
archived because of wall time. The legacy Stage D YAML still contains
the five-state extension. Before launching new experiments, introduce
an active configuration and validate its scope before workers start.

The first validation cohort is the same frozen ReplaceBG v2 sample as
Stage D, with 16 open-loop participants, 21-day windows, 8,808 common
origins and 14 expanding-prefix stages. Reuse the 144-observation refit
blocks and 15-minute origin stride so scores can be compared directly.
Record and check the cohort, origin and frozen softplus-scale fingerprints
before fitting. Reproduce the v2 micro-average as the primary selection
criterion. Add macro results using per-participant loss averages as a
secondary view. The official test set stays outside this workflow.
See the [Stage D report](replacebg-v2-arhmm.md) for the reference run.

## Implementation sequence

1. **Verify the filtering and prediction reference.** Test CPU float64
   filtering against exact state-sequence enumeration on tiny fixtures.
   Check GPU log-likelihood and gradient parity, segment resets, fixed
   softplus Jacobians, and forecasts at all four horizons. Keep the
   likelihood and origin-state updates forward-filtered. For the existing
   interacting multiple model (IMM) forecast, compare against exact
   mixtures at short horizons and higher-precision path simulation with
   Rao–Blackwellized scores at longer horizons. Measure error in NLPD
   and event probabilities before using IMM for selection.
2. **Stabilize GPU posterior sampling.** Reuse the segmented TensorFlow/XLA
   forward scan and isolated GPU fit subprocess from Stage D. Begin with
   identity MS-AR with two states and a low AR order. Verify prior
   predictive paths and inspect rank plots, common state summaries and
   label orientation. Compare warmup and HMC tuning on this small case
   before profiling larger orders. Diagnose high posterior curvature,
   weakly occupied states, and poor mixing before increasing worker count.
   Proposed checks for a ranked model include zero post-warmup divergences,
   rank-normalized split R-hat below 1.01, and bulk and tail ESS at least
   400 for key quantities. Report any parameters or predictive quantities
   that fail those checks. [Rank-normalized MCMC diagnostics](https://doi.org/10.1214/20-BA1221)
3. **Verify GPU-enabled PSIS-LFO-CV.** Sample the initial and refresh
   posteriors on GPU. Use the exact, segmented forward likelihood for the
   incremental log ratios of each parameter draw, carrying its filtered
   state across permitted within-segment prefix updates. Reuse the
   chain-aware relative efficiency calculation in the AR-HMM path. Report
   the Pareto shape and effective sample size at each stage. Start with
   the Stage D refresh threshold of 0.7, check sensitivity to draw count,
   and run full posterior refits at predeclared early, middle and late
   stages for at least one candidate. Compare PSIS against those refits
   on the same horizons and origins, including a near-threshold stage
   when available. A refresh addresses unstable importance weights.
   HMC diagnostics still have to pass on the refreshed draws.
   [PSIS-LFO-CV methodology](https://doi.org/10.1080/00949655.2020.1783262)
4. **Profile the pilot and freeze the sweep.** Measure cold compile time,
   warm GPU posterior time, PSIS-only updates, forecast scoring, peak
   aggregate host RSS and peak GPU VRAM. Compare one isolated GPU worker
   against two on the same representative workload. Start with AR
   orders 2 and 9, two states, and both scales. Add four states after the
   two-state run passes diagnostics and fits the resource budget. Use the
   measured cost and quality to set a per-fit limit and decide whether to
   include three states or expand the AR order grid. Freeze the limits and
   remaining candidates before the larger run. Keep each configuration's
   prefix sequence ordered and checkpoint completed configurations and
   refresh diagnostics.

## Results and decision rules

Use the shared v2 persistence, linear extrapolation and classical scores
as references, checking origin equality before combining their tables.
Publish horizon-specific NLPD and delta NLPD against persistence, the
equal-horizon aggregate, MSE, gMSE, interval coverage and width, PIT and
both excursion Brier scores. Include filtered state occupancy, episode
durations and expected state durations derived from the transition
matrix. Treat latent states as statistical regimes.

Record per-stage convergence and PSIS diagnostics, refresh counts,
numerical checks, runtime, host RAM, VRAM, software versions and candidate
failures. Preserve previous Stage D estimates as pilot results, including
the unsuccessful or partial runs. A candidate requires acceptable
posterior diagnostics, PSIS agreement with the reference refits, and
predictive approximation error small enough for its ranking to be
interpretable. When scores are closer than the measured approximation
error, report the ordering as unresolved. Select one structure across
all four horizons using training-validation artifacts.
