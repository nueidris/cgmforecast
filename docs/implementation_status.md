# Implementation roadmap

## First-session boundary

The statistical package prepares canonical series and paired forecast origins.
The pipeline separately audits real files and exercises the canonical contract
on a deterministic longitudinal fixture. The original gMSE implementation has
numerical reference tests. Real-data model estimates and held-out scores are
future outputs. See the [audit report](../reports/data-audit.qmd) for the
difference between a public-source label and an eligible native observation.

## Current implementation

The synthetic Gaussian AR benchmark, expanding-prefix schedule, baseline
calibration, score aggregation, and generic ARX interface are operational.
Classical log and softplus AR now run on the same synthetic validation fixture.
The AZT1D training crosswalk verified release-value preservation against its
Mendeley v1 archive, and subsequent forensic inspection formally left **AZT1D
uncertified for paired AR/X**. Both staged public Jaeb releases — **ReplaceBG**
(`audit_replacebg()`) and **DCLP3** (`audit_dclp3()`) — have now passed
fixture-tested training-only crosswalks, certifying **`270` subjects** and
**`137.49` patient-years** (`96.23` PY open-loop SAP in ReplaceBG + `41.26` PY
Control-IQ AID in DCLP3; `97.99–108.26` continuous paired-origin PY for 3h–5h
insulin windows; see [source-crosswalk.md](source-crosswalk.md)). The
[third session](session_03.md) records the transformation benchmark and AZT1D
crosswalk results; the [second session](session_02.md) records the
untransformed AR benchmark.

## Classical AR/X milestones

Items 1 and 3–6 are verified (Item 1 certified on `ReplaceBG` and `DCLP3` in
training; `AZT1D` formally uncertified for paired AR/X; Items 3–6 verified on
synthetic fixtures). Item 2 (complete descriptive audit on eligible training
trajectories) and Items 7–8 (rapid-acting kernel + ARX predictors + controlled
real-data benchmark) are the next milestones.

1. Reconcile a documented public release and the checksum manifest. Start with
   one source having named rapid-acting formulations and sensor and pump event
   exports. Match native events to harmonized rows, quantify unmatched,
   multiply matched and interpolated cells, resolve clock alignment, and verify
   when absence of a dose means recorded zero. Implement and fixture-test this
   adapter before admitting its first real row.
2. Generate the complete eligibility flow by source, number of people and
   observed patient-time, together with paired origin counts. Describe glucose,
   increments, velocities and contiguous regime episodes on eligible training
   trajectories. Report observed boundary episodes as censored. Complete the
   audit before fitting real-data models.
3. Define a synchronized expanding-prefix LFO stage table with the final
   observed index for every contributing individual and the associated
   forecast origins. Test staggered starts, unequal lengths and an embargo on
   all targets beyond each prefix. Share the schedule and origin manifest
   across candidates.
4. Implement persistence and three-step linear extrapolation, with each
   horizon's Gaussian error variance estimated from prefix-only squared
   errors under a zero-mean error assumption. Implement model-independent
   densities, CDFs, intervals and raw, micro and macro evaluation tables.
5. Build pooled design rows without crossing segments. Implement Gaussian
   AR(1–12) conditional ML by QR as the numerical reference, cumulative
   sufficient statistics, rank/condition/variance diagnostics, and common
   fixed-parameter multi-step Gaussian forecasts. Check independent synthetic
   coefficient recovery, innovation variance and simulation agreement.
6. Implement classical log and softplus transformations and profile the scale
   separately by candidate using original-scale initial-training likelihood.
   Test both Jacobians, extreme values, analytic lognormal mean and softplus
   integration, and detect flat or boundary profiles.
7. Choose a documented rapid-acting activity kernel and a low-dimensional
   distributed-lag basis using the represented formulations. Add ARX
   predictors and test past-dose propagation with no future administrations.
   Measure historical and paired-origin sample loss for the selected durations.
8. Run synthetic model-selection integration, then a controlled real training
   subset. Record wall time, peak RSS, stride sensitivity, candidate count and
   expected full cost. Select one structure across all horizons by paired delta
   NLPD. Record failures as invalid candidates before any large run.

## Subsequent milestones

| Stage | Prerequisite and verification |
| --- | --- |
| Classical ARMA/X and Gamma-GARMA/X | Resolve the Gamma recursion, stability/invertibility parameterizations and segment initialization. Validate exact matching cases and full conditional likelihood. |
| Classical velocity-SETAR/X | Validate 192 distinct order triples with four reusable common-order fits, regime-specific ranks and recursive simulated switching. Benchmark Rao–Blackwellized NLPD precision. |
| Conjugate Gaussian and softplus AR/X, SETAR/X | Verify Normal–Inverse-Gamma batch/sequential equivalence, moment conditions, and static draws held fixed along trajectories. |
| PSIS and SMC | Benchmark only Gaussian AR(1–12) against the same conjugate posterior sequence. Compare predictive errors, diagnostics, runtime, memory and selection regret. |
| Later Bayesian models | Resolve conditional innovation/latent-state definitions. Marginalize with HMM or Kalman filters where tractable. |
| Final test | Freeze selection manifest, estimation rules, transformations and features. Refit using official train. Run a separate explicit held-out command with frozen parameters. |
