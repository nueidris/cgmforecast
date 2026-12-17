# Implementation roadmap

## First-session boundary

The statistical package prepares canonical series and paired forecast origins.
The pipeline separately audits real files and exercises the canonical contract
on a deterministic longitudinal fixture. The original gMSE implementation has
numerical reference tests. A small ReplaceBG training pilot has produced
paired AR/X validation scores. Held-out scores are future outputs. See the
[audit report](../reports/data-audit.qmd) for the
difference between a public-source label and an eligible native observation.

## Current implementation

The synthetic Gaussian AR benchmark, expanding-prefix schedule, baseline
calibration, score aggregation, and generic ARX interface are operational.
Classical log and softplus AR now run on the same synthetic validation fixture.
The AZT1D training crosswalk verified release-value preservation against its
Mendeley v1 archive, and subsequent forensic inspection formally left **AZT1D
uncertified for paired AR/X**. Both staged public Jaeb releases — **ReplaceBG**
(`audit_replacebg()`) and **DCLP3** (`audit_dclp3()`) — have now passed
fixture-tested training-only crosswalks with named formulation matches for
174 ReplaceBG and 96 DCLP3 participants. ReplaceBG's full-bin screen
establishes pump activity and normal-dose agreement. The approved
recorded-normal-bolus definition supports the [training pilot](replacebg-pilot.md).
Exhaustive bolus capture remains unresolved in the public exports. See the
[bolus evidence review](bolus-coverage-review.md).

## Classical AR/X milestones

Items 3–6 are verified on synthetic fixtures. ReplaceBG now has a descriptive
training-cohort audit and a 24-participant paired identity-scale replication
with a matched cadence subset. The micro and macro comparisons favor
different families on the full sample. The 72-observation cadence remains
the working choice. See the [cohort and replication report](replacebg-replication.md).
The [paired transformation comparison](replacebg-transformations.md)
used the same frozen cohort and cadence. Softplus improved average micro
NLPD over identity in both families. Log scored worse.
The [classical ARMA/X benchmark](replacebg-arma.md) used the same frozen origins
and evaluated the full $p \in \{0, \ldots, 12\}$, $q \in \{1, 2\}$ grid (156
configurations, 2,184 eligible fits, excluding $p = q = 0$). Micro winners
remained at $p \in \{4, 5\}$ while macro winners shifted to $p \in \{11, 12\}$
(Softplus-ARMAX(12,1) achieved macro NLPD 4.500322, MSE 638.05, gMSE 909.58).
The [Gamma-GARMA/X benchmark](replacebg-garma.md) evaluated the full
$p \in \{0, \ldots, 12\}$, $q \in \{0, 1, 2\}$ grid excluding $p = q = 0$
(76 configurations, including Gamma-AR/X special cases; 54 fully eligible).
All four winners shifted to `Gamma-GARMA(3,0)`, `Gamma-GARMA(2,1)`,
`Gamma-GARMAX(3,0)`, and `Gamma-GARMAX(4,2)`; NLPD showed material Monte Carlo
sensitivity between 512 and 2,048 paths (`0.073–0.088`).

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
7. Use four natural cubic lag basis functions for delivered bolus doses.
   The synthetic paired AR/X comparison is operational. Evaluate history
   requirements on the eligible cohort. Fixed activity kernels are deferred.
8. Run synthetic model-selection integration, then a controlled real training
   subset. Record wall time, peak RSS, stride sensitivity, candidate count and
   expected full cost. Select one structure across all horizons by paired delta
   NLPD. Record failures as invalid candidates before any large run.

## Subsequent milestones

| Stage | Prerequisite and verification |
| --- | --- |
| Classical ARMA/X and Gamma-GARMA/X | Full $p \in \{0, \ldots, 12\}$ benchmarks complete ([ARMA/X](replacebg-arma.md), [Gamma-GARMA/X](replacebg-garma.md)). |
| Classical velocity-SETAR/X | **Complete ([SETAR/X](replacebg-setar.md)).** Evaluated all 192 distinct order triples across 3 scales and both bolus specs (`1,152` configs, `16,128` eligible fits) with nested 512/2,048/4,096 Rao–Blackwellized precision benchmarking on 22 workers (`Softplus-SETARX(3,3,3)` reached 4.495951 macro NLPD at 4,096 paths; `SETAR(11,2,4)` reached 660.96 micro MSE / 922.13 micro gMSE). |
| Conjugate Gaussian and softplus AR/X, SETAR/X | **Complete ([Bayesian conjugate report](replacebg-bayesian-conjugate.md)).** Implemented exact QR-stacked NIG updating, 1-step analytical Student-$t$, multi-step static-draw Rao–Blackwellized forecasting, and moment-existence checks (`df > h`); evaluated AR/X (`48` configs, `672` fits) and velocity-SETAR/X (`768` configs, `10,752` fits) sequentially on 22 workers (`Bayes-Softplus-SETARX(3,3,3)` achieved `4.495449` macro NLPD at 4,096 paths; `Bayes-SETARX(12,2,4)` achieved `897.24` macro gMSE). |
| PSIS and SMC | **Complete ([PSIS/SMC report](replacebg-psis-smc.md)).** Benchmarked expanding-window PSIS-LFO-CV (`loo::psis(r_eff = 1)`, $\hat{k} > 0.7$ refresh) and Chopin IBIS/SMC (both idealized conjugate refresh and full-history Random-Walk MH rejuvenation, ESS `< 0.5 S`) on ordinary Gaussian `AR(1..12)` against the exact NIG conjugate reference (`S = 4,096`) across `S ∈ {512, 2,048}` and `5` seeds (`492` jobs, `6,888` stage evaluations, `0` invalid). Profiled worker memory (`20` workers optimal with `0.0 MiB` swap delta). Max selection regret was `1.67e-5` NLPD across all runs; full-history MH likelihood sweeps accounted for `99.6%` of `smc_mh` inference time. |
| Stage 8 Bayesian ARMA/X (Stan + PSIS-LFO-CV) | **Complete ([Bayesian ARMA/X report](replacebg-bayesian-arma.md)).** Bayesian Gamma-GARMA/X pruned per classical deficit. Implemented structural ARMA/ARMAX (`inst/stan/arma_gaussian.stan`, `rstan 2.32.7` / Stan `2.39.0`) with scaled thin-QR regression, Durbin–Levinson invertibility bijection, MLE warm-start, `dense_e` NUTS, segment-aware incremental PSIS-LFO-CV (`loo::relative_eff()`, $\hat{k} > 0.7$), and Rao–Blackwellized multi-step scoring across all `104` configurations (`1,456` stage evaluations, `0` invalid, `0` divergences, `max_rhat = 1.019`, `min_bulk_ess = 572.5`, `3.67` refreshes/model) on `16` profiled `mirai` workers (`1,280` grid draws + `2,048`-draw winner sensitivity). `Bayes-Softplus-ARMAX(12,1)` achieved `4.500063` macro NLPD (`4.500107` at 1,280) and `Bayes-Softplus-ARMA(4,1)` `4.516225` micro NLPD (`4.516323` at 2,048). |
| Cohort v2 (`replacebg_v2_p16_21d`) Stages A–C | **Complete.** Froze 16-participant, 21-day open-loop cohort (`block_steps = 144`, `stride_steps = 3`, Micro-only reporting), upgraded kernels to Fastverse + C++17 AVX2/FMA3 + `libmvec`, and completed Stage A (`Softplus-AR(8)`, NLPD `4.4430`), Stage B (`Softplus-ARMA(2,2)`, NLPD `4.4429`), Stage B2 (`Softplus-ARIMAX(12,1,0)`, NLPD `4.4912`), and Stage C (`SETAR(3,4)` `±1`, NLPD `4.4501`, MSE `561.36`, gMSE `765.70`). |
| Cohort v2 Stage D: Bayesian AR-HMM (GPU `greta` + PSIS-LFO-CV) | **Complete ([Stage D AR-HMM report](replacebg-v2-arhmm.md)).** Implemented GPU-accelerated segmented AR-HMM (`inst/python/ar_hmm_greta.py`, `R/model-bayesian-arhmm.R`) with XLA associative scan, dense Hessian-preconditioned HMC, isolated per-stage GPU subprocesses, and C++17 AVX2 `fp64` filtering + IMM Rao–Blackwellized scoring (`src/arhmm_kernel.cpp`). Evaluated all `72` models (`p ∈ {1..12}`, `K ∈ {2,3,4}`, `identity` + `softplus`; `72/72` eligible). `Softplus-AR-HMM(9,4)` achieved `4.3237` Micro NLPD (`ΔNLPD = -0.2814` vs Persistence), `547.29` MSE, `741.06` gMSE, and `15.71` MAE — beating every prior family on all metrics. |
| Active Bayesian MS-AR | Continue the existing no-bolus AR-HMM implementation on the identity and softplus scales, with two to four regimes. The Stage D scores are historical pilot results. Its HMC diagnostics preclude treating the existing fit as a validated posterior benchmark. Follow the [MS-AR benchmark plan](ms-ar-benchmark-plan.md). |
| Bayesian scope cuts | Bayesian AR/X, ARMA/X, velocity-SETARMA/X and bolus-enabled MS-ARX are out of active scope due to computational cost. The five-regime AR-HMM increment is archived as a partial run due to wall time. See the [decision log](methodology_decisions.md#active-numerical-bayesian-scope). |
| Bayesian TV-AR | **Initial GPU timing pilot complete.** Identity orders 1 and 6 ran on the frozen v2 initial prefix. Their short chains did not meet mixing criteria. The [endpoint report](tvar-identity-endpoint-pilot.md) gives calibration, posterior and resource results. Full PSIS-LFO-CV and softplus remain planned. |
| Final test | Freeze selection manifest, estimation rules, transformations and features. Refit using official train. Run a separate explicit held-out command with frozen parameters. |
