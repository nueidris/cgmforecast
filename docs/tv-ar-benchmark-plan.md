# Bayesian TV-AR implementation and benchmark plan

## Scope and frozen validation design

Implement no-bolus Bayesian TV-AR on the identity and softplus scales.
The initial tests and timing benchmark use identity only, with orders 1–6.
Introduce softplus after the identity implementation is verified and timed.
Use one static hyperparameter vector per fitted process and continuously
varying AR coefficients. Keep the existing MS-AR plan for no-bolus models
with two to four regimes. The completed Bayesian AR/X and ARMA/X experiments
remain historical references. Velocity-SETARMA/X and bolus-enabled MS-ARX
are excluded for computational cost. The configured five-regime AR-HMM
candidates and partial results are archived because of wall time.

Use the frozen Stage D ReplaceBG v2 cohort and schedule for direct
comparison with AR-HMM. Verify the manifest before starting and retain
the 16 participants, 21-day windows, 14 expanding-prefix stages,
144-observation refit blocks, 15-minute origin stride and 8,808 common
validation origins. Score at 15, 30, 45 and 60 minutes. Retain the paired
origin eligibility rules, including dose-history eligibility, to keep the
sample identical to Stage D. Use the original-scale micro NLPD with equal
horizon weights for selection and report macro scores as a secondary view.
The official test set stays outside this workflow.

## Proposed state-space specification

On the working scale, use

$$
\begin{aligned}
Z_t &= c + x_t^\mathsf{T}(\bar\phi + b_t)+\epsilon_t,\qquad
x_t=(Z_{t-1},\ldots,Z_{t-p})^\mathsf{T}, \quad
\epsilon_t\sim N(0,\sigma^2),\\
b_t &= \rho b_{t-1}+\eta_t,\qquad
\eta_t\sim N(0,(1-\rho^2)\tau^2 I_p),\quad
b_{\mathrm{start}}\sim N(0,\tau^2 I_p),\quad 0<\rho<1.
\end{aligned}
$$

Center and scale working-scale glucose using the initial training prefix
and freeze those constants. Use the candidate order's frozen Stage A
softplus scale where available, recording its fingerprint and the
initial-only profile source. Apply the inverse working-scale and softplus
maps and the complete density Jacobian when evaluating glucose predictions.

The intercept, baseline AR vector, residual variance, persistence and state
scale are shared across participants. Each uninterrupted paired segment has
an independent state initialized from the displayed prior. No transition or
lag crosses a gap. The scalar \(\tau\) is the marginal state standard
deviation of each lag coefficient. The first model uses isotropic drift and
a fixed intercept to keep covariance estimation small. Check regularizing
priors on \(\tau\), \(\rho\), and the baseline AR vector using prior
predictive trajectories from training histories. Compare at least two
plausible drift scales before freezing numerical prior hyperparameters.
The zero-drift limit reduces to a static conditional Gaussian AR.
Mean reversion applies to the coefficient state. Assess glucose trajectory
stability separately with prior and posterior predictive checks. Record
extreme or nonfinite forecasts and investigate before ranking a candidate.

## Implementation and verification

1. Implement the GPU Kalman likelihood and check it against tiny, independent
   float64 fixtures. A direct joint Gaussian calculation or an existing
   trusted Kalman routine is enough for these checks. There is no separate
   CPU filter deliverable.
   The observation design is known during filtering because it consists of
   observed lags. Integrate out coefficient states for the static
   hyperparameter likelihood. Check tiny cases against a direct joint
   Gaussian density, segment boundaries against separately filtered runs,
   the zero-drift case against the static AR likelihood, and suffix mutations
   against unchanged prefix scores and filtered states.
2. Reuse the Stage D TensorFlow/TFP/XLA environment and isolated GPU fit
   subprocess pattern. Replace the discrete-state log-semiring scan with
   a segmented linear-Gaussian filter. Benchmark a batched sequential loop
   against an associative scan before choosing the GPU kernel. Verify CPU/GPU
   parity for per-observation likelihoods, filtered means and covariances,
   and gradients at representative parameter values. Use chain, record or
   draw batching where it improves measured runtime. Keep sampler and
   diagnostic thresholds separate from the legacy AR-HMM settings.
   [Parallel linear-Gaussian filtering](https://arxiv.org/abs/1905.13002)
3. For each static posterior draw, carry the causal filter state through the
   active segment to the origin. Sample the coefficient state from its
   filtering distribution and evolve it jointly with future glucose using
   complete paths through step 12. Future lags depend on simulated outcomes,
   so the conditional Kalman likelihood does not make multi-step forecasts
   Gaussian. For each horizon, integrate its final observation innovation
   analytically given the sampled state and previous simulated glucose.
   Combine the conditional densities with normalized static-draw weights
   in log space. Use the same mixture for PIT, event probabilities and
   interval inversion, and integrate the softplus conditional mean on the
   glucose scale. Start with 512 paths and check 2,048 nested paths and
   independent seeds for predictive score accuracy. Treat differences below
   measured Monte Carlo error as unresolved.

## GPU PSIS-LFO-CV benchmark

1. Sample static hyperparameters at the first stage and at refresh stages.
   At every stage use the marginal Kalman predictive likelihood to accumulate
   log ratios from the last refreshed prefix. Carry one filtered state per draw
   and active segment when extending a prefix. Compute PSIS with chain-aware
   relative efficiency, keeping draw and chain identities. Use a refresh
   cutoff of \(\min(0.7,1-1/\log_{10}S)\) for \(S\) stored draws and report
   weight ESS. Measure the PSIS workflow directly, including GPU refreshes
   triggered by its diagnostics. Full-refit LFO is outside the benchmark.
   During a validation block, advance origin
   filter states using observed histories and keep the static weights fixed
   until the next scheduled prefix update.
   [PSIS-LFO-CV](https://doi.org/10.1080/00949655.2020.1783262) ·
   [PSIS diagnostics](https://www.jmlr.org/papers/v25/19-556.html)
2. Start with identity TV-AR(1) and TV-AR(6) to profile the smallest and
   largest state sizes in the pilot. Then time orders 2–5 under the same
   workload. Treat the endpoint timings as estimates, since refresh counts
   and sampler behavior can change with order.
   Evaluate sampler warmup and posterior geometry before expanding. Proposed
   checks for a model entering the ranked comparison are zero post-warmup
   divergences, rank-normalized split R-hat below 1.01, and bulk and tail ESS
   of at least 400 for key hyperparameters and predictive summaries.
   Count and diagnose failures. The historical AR-HMM scores are a
   descriptive comparator given their documented sampler problems.
3. Profile one isolated GPU worker before attempting two. Record cold
   compilation, warm HMC fit and refresh times, PSIS updates, scoring time,
   total wall time, peak process-tree RSS, per-worker VRAM and failure
   counts. Set the VRAM and wall-time budget for the sweep from those
   results and complete the identity grid at orders 1–6.
   Cache by frozen manifest, configuration and fitting stage, and expand
   only after verifying numerical agreement and measuring the runtime.
4. Compare with persistence and the best same-origin v2 classical models,
   then include a diagnostic-qualified MS-AR result when available.
   Export micro and macro NLPD, persistence-relative NLPD, MSE, gMSE,
   PIT, interval coverage and width, and excursion Brier scores. Publish
   stage diagnostics, score sensitivity, fit and refresh counts, software
   versions and runtime artifacts with the candidate table.

At this stage these are implementation and benchmark proposals. The next
coding task is the GPU identity Kalman likelihood with independent prefix,
segment and static-AR equivalence tests.

## Drift calibration and endpoint pilot

Calibrate the drift prior using only the initial fitting prefix. Inspect
12-step prior-predictive trajectories starting from both quiet histories
and histories with large recent glucose changes or excursions. Keep drift
independent of glucose level and velocity for this pilot. Use per-lag
marginal state SD $s/\sqrt p$ and monitor the five-minute shock scale
$s\sqrt{1-\rho^2}/\sqrt p$ separately from sustained coefficient
departures. The calibration selected a provisional half-normal scale
of 0.02 for $s$ and tightened the static priors. See the
[calibration record](tvar-prior-calibration.md).

Fit and time identity $p=1$ and $p=6$ on the same initial prefix
before expanding. Summarize $s$, $H$, and $\sigma$ jointly using
chain diagnostics, rank correlations and marginal intervals. Treat
short timing chains as exploratory. Estimate one-worker full-grid wall
time using endpoint cold fit measurements and separate scenarios for
PSIS refresh counts. Report GPU utilization, sampled VRAM and process
peak RSS. Timing of initial fits alone cannot measure refresh frequency,
forecast scoring cost or two-worker scaling.

See the [measured identity endpoint pilot](tvar-identity-endpoint-pilot.md).
