# Methodology decision log

| Decision | Status and rationale | What can change |
| --- | --- | --- |
| Research specification | The supplied protocol is archived in full with Markdown transport escapes removed. It includes two copies of section 32 and skips section 10. No earlier pilot code or numerical results were present in this workspace. | Preserve the supplied text. Record later amendments separately. |
| Package location | A separate package and local Git repository sit alongside the existing manuscript and raw data. | Input paths are YAML settings relative to the package root. |
| Provenance | Imported nonmissing CGM, five-minute spacing, a device name or a zero dose alone cannot certify an observation. Source admission to the descriptive audit and row-level admission to estimation are separate decisions. | Attach a source-to-grid crosswalk or a verifiable harmonizer contract and document unit, native cadence, observed/imputed indicator and bolus capture. |
| Timestamp convention | Intake works on stored timestamps. The canonical API accepts already resolved POSIXct instants. UTC display of synthetic instants is a storage convention. | A real adapter must document shifted time, zone and interval endpoints before conversion. |
| Duplicates and gaps | Drop duplicate times within each official partition from usable histories and break continuity. Audit overlap across partitions separately so held-out rows cannot change development histories. Require a continuous span through the longest target. Start histories afresh at an official partition boundary. | The strict official boundary sacrifices some early known-patient test origins. Revisit before freezing the final test protocol. |
| Internal split | Configurable 75% initial training, calculated with a ceiling per source-local person on unique eligible CGM cells. This is an initial data-interface split. | Once verified insulin histories exist, check the proportion of paired usable transitions in the initial prefix. Freeze the actual schedule before fitting. |
| Evaluation origins | First validation origin can use prior official training history. The origin and all targets must fall in the same internal analysis partition. Origin stride is anchored at the segment or internal partition start. | A stride of one and an insulin window of six records exercise the synthetic interface only. Real insulin duration, MA burn-in and stride remain open. |
| gMSE | Implemented Del Favero et al. with the midpoint-consistent form of the Appendix A sigmoid. Evidence and source-location details are in the mathematical specifications. | Review the printed coordinate discrepancy before publication. |
| Compute | DuckDB reads projected data directly from Parquet for the large intake. A local deterministic fixture and serial targets establish the reference. | Measure runtime and resident memory before choosing parallel workers or a production ingestion batch size. |
| Candidate selection | Likelihood estimation, equal-horizon delta NLPD and common fitted process are fixed. Micro-averaging is a proposed first default. | Report micro and macro results. Choose the primary aggregation and final stride from the training design. |
| Future models | Section 10 is absent. The Gamma conditional mean link alone does not determine which lagged response and innovation enter the GARMA recursion. | Specify the linked response, innovation, initial mean and shape model before implementing Gamma-GARMA. Also specify stability policy, priors and latent-state models at their respective stages. |

## Classical Gaussian smoke comparison

| Decision | Status and rationale |
| --- | --- |
| Expanding prefixes | The smoke uses common blocks of 18 verified records per person and a 75% initial prefix. The production schedule remains configurable. |
| Comparable fits | Conditional AR candidates share the maximum-order response mask. Baselines train on stride-one historical windows with all targets in the stage prefix. |
| Candidate diagnostics | Gaussian AR is fitted by centered QR. Mark fits invalid for rank deficiency, numerical variance failure or companion radius at least $1-10^{-10}$ under the default smoke policy. The fit reports condition and spectral radius without clipping parameters. |
| Selection | Rank eligible candidates by equal-horizon micro delta NLPD with the smaller order first on exact ties. Macro, horizon-specific and relative point scores remain descriptive outputs. |
| Real-data release | The AZT1D official inventory was accessible. Its archive returned HTTP 403. The source-to-grid and bolus-coverage evidence remains pending. |

## AZT1D intake and transformed Gaussian smoke

| Decision | Status and rationale |
| --- | --- |
| Released timestamps | The user authorized alignment to the five-minute grid. Preserve a glucose value only if it has a unique, unchanged source match under the documented time-alignment rule. Duplicate, mixed-modality and inconsistent records require separate evidence. |
| Original source provenance | The verified AZT1D archive distributes processed subject CSVs. A value-preserving MetaboNet link establishes consistency with this release. Certification that no upstream interpolation occurred still depends on the original acquisition and processing evidence. |
| Insulin availability | Preserve source blanks. The archive describes delivery categories and units, and the positive amounts and explicit zeros can be audited. Named formulations, interval-level recording coverage, and the timing of extended doses require further evidence for paired AR/X. |
| Softplus profile and validation | Use candidate-specific initial-training bounds and an original-scale objective. Freeze the scale within LFO. Record boundary flags and profile sensitivity. Evaluate identity, log, and softplus on identical origins with matched baselines. |

## AZT1D non-certification and Jaeb candidate staging

| Decision | Status and rationale |
| --- | --- |
| AZT1D paired AR/X disposition | **Formally uncertified for paired AR/X** (scope: AZT1D v1 release `10.17632/gk9m674wcx.1` and MetaboNet training/test rows). Primary-source forensic inspection of all 25 CSVs, bundled `Manuscript.pdf`, `README.txt`, and two bundled raw Tandem t:connect exports confirmed: (i) zero insulin-formulation metadata (`insulin_type_bolus` 100% NULL; protocol does not restrict off-label ultra-rapid insulin); (ii) single-subject zero-fill (`7,789 / 7,816` zeros with `BolusType == "0"` from one subject vs. blanks across the other 24, contradicting `Manuscript.pdf` §III-A); (iii) upstream merge defects (`+33` phantom duplicated boluses and `920` repeated `:00`-truncated timestamps in one export pair; stripped `Terminated by Alarm`, `User Aborted`, `Duration`, and `Bolex*` fields in the other); (iv) `67` extended-bolus labels without duration and `1,936` decomposition mismatches from user overrides; and (v) Control-IQ auto-corrections collapsed into MetaboNet `bolus` plus 34.5% missing OCR `Basal`. Re-entry requires raw, uncorrupted per-participant device exports and verified participant-level formulation metadata. |
| Bolus-semantics screen (`Flair`, `IOBP2`) | Excluded from the clean bolus-ARX candidate pool based on training-only aggregate cadence and dose distributions: `Flair` has median `160.09` positive bolus ticks/day (55.5% of non-null bins, median `0.130 U`), reflecting Medtronic automated basal micro-boluses in `bolus`; `IOBP2` has median `60.78` positive ticks/day (median `0.200 U`) from autonomous iLet dosing with no basal/bolus split and mixed `Fiasp`. Re-admission would require separate protocol approval and raw dose decomposition. |
| Staged Jaeb crosswalk targets (`ReplaceBG`, `DCLP3`) | Public releases and clinical protocols for `ReplaceBG` (open-loop SAP, threshold suspend excluded) and `DCLP3` (2:1 Control-IQ AID vs. open-loop SAP; protocol-mandated lispro/aspart only) were crosswalked in training only (`audit_replacebg()`, `audit_dclp3()`). Both use five-minute `right_endpoint` binning (`(floor(sec/300)+1)*300`) with zero `different_value` and zero `no_source_record` rows. **ReplaceBG** certifies `174` single-analog rapid-acting open-loop SAP subjects (`10,123,025` ticks / `96.23` PY; `64.83–73.03` paired-origin PY for 3h–5h windows) using `HDeviceBasal` positive-duration interval coverage and documented extended-bolus durations. **DCLP3** certifies `96` single-analog Control-IQ subjects (`4,339,900` ticks / `41.26` PY; `33.16–35.23` paired-origin PY for 3h–5h windows) under `paired_certified_no_ext` (excluding unrecorded-duration extended-bolus windows and `> 6h` basal telemetry gaps; noting `Standard` boluses include Control-IQ auto-corrections). Both are fixture-tested (266 passing expectations) and ready for Milestone Item 2 (descriptive training audit) and Item 7 (insulin kernel selection). |

## Bolus coverage review after the Jaeb crosswalks

The legacy paired-certification tier labels reflect preliminary screens. In
ReplaceBG, the stricter screen requires full five-minute basal coverage from
one identified pump upload and agreement with the available normal-bolus
ledger. In DCLP3, spacing between basal rate changes remains a recording
proxy. An upload or an interval with documented basal activity does not
establish exhaustive bolus reporting. The latest evidence and conditioning
criteria are in the [bolus coverage review](bolus-coverage-review.md).

## First paired spline AR/X benchmark

The primary comparison is Gaussian AR and Gaussian ARX with four natural
cubic spline basis functions over bolus lag. The fixed activity kernel is
deferred. Five-minute alignment of recorded pump clocks is accepted.
The dose input is delivered units available by the origin. Planned doses
and a retrospective final total assigned to an earlier interval would
introduce future information. Extended and combination delivery can only
enter when the portion already delivered can be dated and quantified.
For forecasts, the selected scenario assumes zero new doses and ages the
known past deliveries; missing past records remain unknown. AR and ARX
share both training transitions and validation origins.

The ReplaceBG pilot uses the authorized recorded-normal-bolus definition.
In qualifying five-minute intervals, use delivered normal units agreed by
the original pump ledger and harmonized record. An explicit harmonized zero
may be used when the qualifying source window contains no positive normal
delivery. Exclude extended and combination delivery windows under the
coverage screen and preserve unresolved dose bins as missing. Future glucose
targets require observed native CGM continuity. Their actual boluses affect
neither origin eligibility nor model inputs. Bolus capture beyond this
operational definition remains unresolved.

Freeze the first qualifying seven-day window from each of eight training
participants selected deterministically by coverage. Reserve the first 75%
of observations per participant for estimation. The development cadence
comparison uses blocks of 18, 36 and 72 validation observations per
participant and a common one-step forecast-origin stride. The fixed
five-hour history and micro NLPD selection are pilot settings. See the
[pilot report](replacebg-pilot.md) for the exact screen and findings.

## Larger ReplaceBG replication

Preserve the pilot’s model specification and evaluate a separate training
cohort of 24 participants with two separated seven-day windows each. Use
one chronological 75% split per participant across their selected windows
and a common five-minute stride. Freeze the full cohort and the evenly
spaced eight-participant sensitivity subset before fitting. The full run
refits every 72 eligible glucose observations per participant. The
sensitivity subset uses both 72 and 18 with identical origins. Use micro
NLPD for selection and report macro and within-run participant scores.
See the [cohort and replication report](replacebg-replication.md).

## Classical velocity-SETAR/X benchmark

Velocity regimes $V_{i,t} = (Y_{i,t-1} - Y_{i,t-4}) / 15$ (`< -2`, `[-2, 2]`,
`> 2` mg/dL/min) are assigned strictly on the original glucose scale across all
transformations (`identity`, `log`, `softplus`), with independent regime AR
orders ($p_1 \in 1..12, p_2 \in 1..4, p_3 \in 1..4$; 192 triples including the
4 reused common-order triples). Fits use `stability_policy = "allow"` so local
high-velocity roots ($\rho_2 \approx 1.01$ in `log`) are recorded rather than
discarded while multi-step simulations check trajectory finiteness cleanly without
clipping. See the [velocity-SETAR/X report](replacebg-setar.md).

## Conjugate NIG Bayesian AR/X and velocity-SETAR/X

Exact Normal–Inverse-Gamma updating uses shape–rate $\mathrm{InvGamma}(a_0, b_0)$
and $\beta \mid \sigma^2 \sim \mathcal{N}(m_0, \sigma^2 C_0)$ with configurable
defaults (`intercept_var = 100`, `ar_var = 10`, `xreg_var = 10`, `a0 = 2`,
`b0 = 25`), computed via centered QR stacking without matrix inversion and
conditioned on the frozen initial-training profiled softplus scale $a^\star$.
Log-Gaussian Bayesian models are excluded. Predictive trajectories draw static
parameters once per trajectory, hold them fixed across all 12 steps, and enforce
multi-step finite moments (`df > h`, `min_df > h`) explicitly. AR/X and
velocity-SETAR/X run strictly sequentially (`scripts/run-replacebg-bayesian-ar.R`
and `scripts/run-replacebg-bayesian-setar.R`) to avoid memory contention. See the
[Bayesian conjugate report](replacebg-bayesian-conjugate.md).

## PSIS-LFO-CV and SMC-IBIS on ordinary Gaussian AR(1–12)

PSIS-LFO-CV and Chopin IBIS/SMC are strictly restricted to ordinary untransformed (`identity`) Gaussian `AR(1..12)` without insulin covariates (`n_xreg = 0`), evaluated on the shared frozen `30,680`–`42,781` paired-transition ReplaceBG cohort so scores and posteriors align directly with exact NIG `Bayes-AR(1..12)`. PSIS uses `loo::psis(log_ratios, r_eff = 1)` with Pareto threshold `k > 0.7`. IBIS resamples systematically when `ESS < 0.5 S` and benchmarks both idealized conjugate refreshes (`smc_conjugate`) and nonconjugate-extensible full-history Random-Walk MH rejuvenation (`smc_mh`, `10` steps in unconstrained `(beta, log sigma2)` with empirical Cholesky scaling `2.38 / sqrt(d + 1)`), recording full cumulative historical likelihood evaluation costs separately from inference and forecasting time. Worker-count memory/swap profiling established `20` `mirai` workers (`6.60 GiB` process-tree RSS, `0.0 MiB` swap delta) as optimal for the `31 GiB` host. See the [PSIS/SMC report](replacebg-psis-smc.md).

## Stage 8 pruning of Bayesian Gamma-GARMA/X

Full-grid Bayesian **Gamma-GARMA/X** is formally pruned from Stage 8 based on decisive structural inferiority in the classical ReplaceBG benchmark (`docs/replacebg-garma.md`). At `2,048` simulated paths, the strongest classical variant (`Gamma-GARMA(3,0)`) reached only `4.804582` Micro NLPD (`4.775206` Macro NLPD; ΔNLPD `+0.227` worse than persistence at `512` paths) and suffered `84` L-BFGS-B optimization failures across `22` of `76` configurations — trailing `Bayes-Softplus-AR(4)` (`4.515915`) and `Bayes-Softplus-SETAR(3,3,3)` (`4.503864`) by ~`0.28–0.30` nats. Given `30,680`–`42,954` paired transitions, posterior parameter integration cannot close a `~0.3` nat misspecification gap caused by the constant-CV Gamma variance assumption under a log link, so MCMC computation is redirected to nonconjugate families capable of competing on the original glucose scale.

## Stage 8 Bayesian ARMA/ARMAX with Stan and PSIS-LFO-CV

Stage 8 extends Bayesian inference to nonconjugate structural **Gaussian and Softplus ARMA/ARMAX** across $p \in \{0, \ldots, 12\}$ and $q \in \{1, 2\}$ (`q = 0` already exact in Stage 6; log-Gaussian excluded per protocol), conditioning on the frozen initial-training profiled `softplus` scale $a^\star$. Inference uses **`rstan 2.32.7` (Stan `2.39.0`)** compiled with `-O3 -march=native -mtune=native` and scalar `fma` accumulation, scaled thin-QR orthogonalization of the linear predictor block (`alpha = R_ast_inv * gamma`), exact Durbin–Levinson bijection enforcing strict MA invertibility ($\kappa \in (-1, 1)^q \mapsto \theta \in \mathcal{I}_q$) with analytic log-Jacobian adjustment, MLE warm-start initialization, and `metric = "dense_e"` NUTS adaptation (`4` chains, `220` warmup, `540` total iterations = `1,280` draws across all 104 configurations, verified with `250` warmup / `762` iterations = `2,048` draws on all Micro/Macro winners). Sequential updating uses **PSIS-LFO-CV** (`loo::psis` with chain-aware `r_eff` via `loo::relative_eff()` and Pareto threshold $\hat{k} > 0.7$) backed by exact segment-aware incremental innovation filtering across contiguous runs (`R/inference-psis-arma.R`), triggering full Stan HMC refreshes only when $\hat{k} > 0.7$. Predictive evaluation integrates parameter uncertainty across PSIS-weighted static draws while analytically marginalizing future Gaussian/ARMA impulse-response shocks (`R/prediction-bayesian-arma.R`). On the 20-thread / 31 GiB host, worker memory/swap profiling established **`16` `mirai` workers** (`11.33 GiB` tree RSS, `0.0 MiB` swap delta, peak `1.670 jobs/min`) as optimal. See the [Stage 8 Bayesian ARMA/X report](replacebg-bayesian-arma.md).
## Active numerical Bayesian scope

Decision recorded 2026-12-13. Keep the existing results and implementations as historical benchmarks.

| Family or configuration | Active disposition |
| --- | --- |
| Bayesian AR/X and ARMA/X, with and without bolus | Drop from further benchmarking and final candidate selection because of computational cost. Their completed runs remain reproducible historical references. |
| Bayesian velocity-SETARMA/X | Drop because of computational cost. The completed velocity-SETAR/X benchmarks are a separate family. |
| Bayesian MS-ARX with bolus covariates | Drop because of computational cost. |
| AR-HMM with five regimes | Drop because of wall time. Preserve the configured candidates and partial results as historical artifacts. |
| Bayesian MS-AR on identity and softplus scales | Continue with two to four regimes and GPU-enabled PSIS-LFO-CV using the existing AR-HMM implementation as the reference. |
| Bayesian TV-AR | Plan GPU-enabled PSIS-LFO-CV on the frozen ReplaceBG v2 cohort. Benchmark identity TV-AR at orders 1–6 before adding softplus. Retain diagnostic-triggered posterior refreshes and omit the full-refit LFO comparison. |

See the benchmark plans for [MS-AR](ms-ar-benchmark-plan.md) and
[TV-AR](tv-ar-benchmark-plan.md).
