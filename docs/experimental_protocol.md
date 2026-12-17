# 1. Project context

**Scope amendment, 2026-12-13.** The supplied protocol below is retained
for reference. For the active Bayesian families and exclusions, use the
[methodology decision log](methodology_decisions.md#active-numerical-bayesian-scope)
and the benchmark plans for [MS-AR](ms-ar-benchmark-plan.md) and
[TV-AR](tv-ar-benchmark-plan.md). The scope amendment takes precedence
over the candidate lists in Sections 7.2 and 24 of the original protocol.

This project constitutes the computational component of an undergraduate Statistics monograph (bachelor's thesis).

Our research concerns the statistical modelling and short-term probabilistic prediction of continuous glucose monitoring (CGM) time series using classical and Bayesian autoregressive models.

We are primarily interested in interpretable statistical models, stochastic process representations, predictive distributions, regime-dependent dynamics and computational statistical inference.

The project is not intended to develop neural networks, automated insulin delivery algorithms, insulin dosing recommendations or a clinical decision-support system.

You shall have expertise in:

- Mathematical statistics.
- Time series analysis.
- Bayesian inference.
- Statistical computing.
- Numerical optimization.
- Sequential Monte Carlo.
- Reproducible computational research.
- Probabilistic forecasting.
- Efficient processing of longitudinal datasets.

Mathematical correctness, methodological transparency, computational efficiency and reproducibility are more important than rapidly producing preliminary predictive scores.

Inspect the existing repository before making architectural decisions. If the repository already contains useful code, preserve and improve it rather than unnecessarily replacing it.

If no implementation exists, initialize a suitable research repository.
---

# 2. Research objectives

The principal objective is to compare the predictive performance of different statistical autoregressive model classes for short-term glucose forecasting.

The research questions include:

1. Does increasing autoregressive model complexity improve short-term CGM prediction?
2. Do positive-domain predictive distributions improve predictive performance or uncertainty calibration?
3. Does incorporating rapid-acting bolus insulin information improve predictions?
4. Do velocity-defined autoregressive regimes improve predictions relative to ordinary autoregressive models?
5. Do different model classes provide better predictions of hypoglycemic and hyperglycemic events?

All models must be evaluated on a common, reproducible experimental framework.

The study is fundamentally predictive rather than causal. Insulin regression coefficients must not automatically be interpreted as causal physiological effects.

---

# 3. General methodological restrictions

The following decisions are established and must be respected.

- Do not implement dynamically changing autoregressive orders.
- Do not implement neural forecasting architectures.
- Do not implement Bayesian log-transformed Gaussian AR, ARMA or SETAR models, with or without exogenous predictors.
- Use common model parameters across individuals, rather than personalized or hierarchical models.
- Select model structures using out-of-sample predictive losses.
- Use Negative Log Predictive Density (NLPD) as the primary model-selection criterion.
- Use the same selected model structure and fitted stochastic process across all forecasting horizons.
- Preserve the official Metabo-Net training and test partitions.
- Conduct classical experiments before Bayesian experiments.
- Treat sequential conjugate updating, PSIS and SMC as computational methods for Bayesian cross-validation, not as adaptive online learning mechanisms.

---

# 4. Dataset

## 4.1. Data source

Use the publicly available subset of Metabo-Net.

Official resources:

- https://metabo-net.org/
- https://metabo-net.org/data
- https://metabo-net.org/about
- Dataset publication: https://doi.org/10.1177/19322968261441637
- MetaboNet-Bench: https://pmc.ncbi.nlm.nih.gov/articles/PMC13321326/

Consult the official documentation and any available constituent dataset documentation before implementing preprocessing.

Use only the public subset. Do not attempt to bypass data use agreements or access restricted datasets.

Do not assume that dataset versions, schemas, download locations or sample sizes are identical to those reported in earlier publications. Record the actual version and files used.

## 4.2. Inclusion criteria

Our experimental sample must consist of observations satisfying the following requirements:

1. Native CGM sampling frequency of five minutes.
2. Recorded bolus insulin information.
3. Rapid-acting bolus insulin, where the formulation can be established.
4. Glucose concentrations expressed in mg/dL.
5. Sufficient temporal continuity for constructing autoregressive histories.
6. Sufficient insulin history for constructing distributed-lag features.
7. Valid observed CGM targets at the required forecasting horizons.

An important distinction is that Metabo-Net harmonizes constituent datasets onto a five-minute grid. A five-minute timestamp interval in the harmonized data does not necessarily establish native five-minute CGM sampling.

Investigate original data provenance, sensor metadata and interpolation indicators.

Do not silently classify interpolated observations as native CGM measurements.

If native sampling frequency or interpolation provenance cannot be established reliably for a constituent dataset, flag that dataset and document the uncertainty. Use a conservative inclusion policy unless a different policy is explicitly approved.

Distinguish reliably recorded zero insulin administrations from missing insulin records.

A missing insulin value must not automatically be replaced with zero.

## 4.3. Mandatory sample audit

Perform a comprehensive sample audit before fitting real-data models.

Investigate the actual dataset schema. Documented variables may include:

- id
- date
- CGM
- bolus
- basal
- insulin
- insulin_type_bolus
- insulin_type_basal
- cgm_device
- insulin_delivery_device
- insulin_delivery_modality
- insulin_delivery_algorithm
- source_file
- is_test
- subject_split_across_traintest

Verify the actual meanings, units and availability of these fields.

The audit must report:

- Number of constituent datasets.
- Number of individuals.
- Number of observations.
- Patient-days and patient-years.
- Native CGM sampling frequencies.
- Bolus insulin availability.
- Insulin formulation availability.
- Missing glucose values.
- Missing insulin values.
- Duplicate timestamps.
- Temporal inconsistencies.
- Distribution of recording gaps.
- Number and lengths of continuous recording segments.
- Official training and test membership.
- Known-patient and novel-patient test membership, if identifiable.
- Number of observations and individuals retained after each inclusion criterion.
- Number of eligible forecasting origins.
- Distribution of glucose concentrations.
- Distribution of glucose increments.
- Distribution of glucose velocities.
- Occupancy and duration of the velocity-defined regimes specified later.

Produce a sequential inclusion/exclusion table showing the effects of each filtering criterion.

Distinguish observed patient-time from nominal recording spans containing missing observations.

Use training data for exploratory analyses and decisions affecting model development.

The official test set may be audited for data integrity and eligibility under predefined rules, but must not influence model structures, transformations, thresholds, hyperparameters or selection criteria.

Record any uncertainty concerning original dataset provenance.

Do not fabricate data or results when the dataset is unavailable.
---

# 5. Formal prediction problem

Let Y[i,t] denote the glucose concentration of individual i at time t.

Let U[i,t] denote the recorded rapid-acting bolus insulin administered in the corresponding sampling interval.

The sampling interval is:

Δ = 5 minutes.

The forecasting horizons are:

H = {3, 6, 9, 12}

corresponding to:

- 15 minutes.
- 30 minutes.
- 45 minutes.
- 60 minutes.

At each forecasting origin t, the information available consists exclusively of observations and insulin records known by time t.

Denote this information by F[i,t].

For each model M, the principal predictive object is:

F[M,i,t,h](y) = P(Y[i,t+h] ≤ y | F[i,t], M).

The implementation must support:

- Predictive densities.
- Predictive means, when finite.
- Predictive medians.
- Predictive quantiles.
- Predictive intervals.
- Predictive event probabilities.
- Simulated future trajectories.
- Marginal predictive distributions at all four horizons.

Fit one generative stochastic process per selected model, rather than four independent direct forecasting models.

---

# 6. Common models across individuals

We are estimating pooled statistical models with parameters shared across individuals.

The parameter vector is common across individuals. However, the following must remain individual-specific:

- Autoregressive histories.
- Moving-average innovation histories.
- Recording segments.
- Insulin activity histories.
- Velocity-regime assignments.
- Filtered latent states.
- Predictive distributions.

Never concatenate different individuals' trajectories as though they formed a single time series.

Never construct lags across missing-data gaps or discontinuous recording segments unless an explicitly justified missing-data model is implemented.

Initially, assume separate trajectories are conditionally independent given the shared parameters. Document this modelling assumption.

No patient-specific random effects or intercepts are required in the initial experiments.

---

# 7. Model classes

## 7.1. Classical inference

Implement the following model classes:

| Model | Without insulin | With insulin |
|---|---|---|
| Gaussian AR | AR | ARX |
| Log-transformed Gaussian AR | Log-AR | Log-ARX |
| Softplus-transformed Gaussian AR | Softplus-AR | Softplus-ARX |
| Gaussian ARMA | ARMA | ARMAX |
| Log-transformed Gaussian ARMA | Log-ARMA | Log-ARMAX |
| Softplus-transformed Gaussian ARMA | Softplus-ARMA | Softplus-ARMAX |
| Gamma-GARMA | Gamma-GARMA | Gamma-GARMAX |
| Gaussian velocity-SETAR | SETAR | SETARX |
| Log-transformed velocity-SETAR | Log-SETAR | Log-SETARX |
| Softplus-transformed velocity-SETAR | Softplus-SETAR | Softplus-SETARX |

Gamma-AR and Gamma-ARX are included as the q = 0 special cases of Gamma-GARMA and Gamma-GARMAX.

Do not implement classical SETARMA, TVAR or Markov-switching models in the initial experiment.

## 7.2. Bayesian inference

The later Bayesian stage will include:

| Model | Inference approach |
|---|---|
| Gaussian AR/X | Exact conjugate inference |
| Softplus AR/X | Exact conjugate inference |
| Gaussian ARMA/X | Numerical Bayesian inference |
| Softplus ARMA/X | Numerical Bayesian inference |
| Gamma-GARMA/X | Numerical Bayesian inference |
| Gaussian velocity-SETAR/X | Regime-specific conjugate inference |
| Softplus velocity-SETAR/X | Regime-specific conjugate inference |
| Gaussian velocity-SETARMA/X | Numerical Bayesian inference |
| Softplus velocity-SETARMA/X | Numerical Bayesian inference |
| Gaussian TVAR/X | Conditional Kalman filtering and Bayesian parameter inference |
| Softplus TVAR/X | Conditional Kalman filtering and Bayesian parameter inference |
| Gaussian MS-AR/X | Conditional HMM filtering and Bayesian parameter inference |
| Softplus MS-AR/X | Conditional HMM filtering and Bayesian parameter inference |

Exclude all Bayesian log-Gaussian variants from the current experimental scope.

The exclusion is motivated by the difficulty of guaranteeing finite original-scale predictive moments under posterior parameter uncertainty, especially when recursively forecasting multiple steps ahead.

The Bayesian model classes are future implementation targets. Do not prioritize their implementation before the classical experiments are operational.

---

# 8. Gaussian autoregressive and moving-average models

Let Z[i,t] denote either the original glucose concentration or a transformed glucose concentration.

Use the following conditional ARMAX specification:

Z[i,t] = c
+ Σ(j=1,...,p) φ[j] Z[i,t-j]
+ Σ(j=1,...,q) θ[j] ε[i,t-j]
+ βᵀ X[i,t-1]
+ ε[i,t],

where:

ε[i,t] ~ Normal(0, σ²).

Here X[i,t-1] contains the insulin-related covariates available before observing Z[i,t].

For q = 0, the model reduces to ARX.

When insulin covariates are omitted, it reduces to AR or ARMA.

Implement classical parameter estimation using Gaussian likelihood.

For pure AR models, use efficient linear algebra and sufficient statistics. Ordinary least squares provides the corresponding conditional Gaussian maximum-likelihood coefficient estimates.

For ARMA models, use a clearly documented conditional or exact Gaussian likelihood implementation.

Be careful that ARMAX and regression-with-ARMA-errors formulations are not automatically equivalent. Do not use a library implementation whose mathematical specification differs from the model above without documenting and resolving the difference.

If conditional innovations are initialized using zeros or another approximation, document the initialization and burn-in policy.

Ensure innovation histories are reset appropriately at recording discontinuities.

## 8.1. Candidate orders

The proposed initial non-threshold search space is:

- p ∈ {1, ..., 12} for AR.
- p ∈ {0, ..., 12} and q ∈ {0, ..., 3} for the general ARMA family.

Don't evaluate the zero-zero case, an intercept-only model.

When benchmarking the incremental contribution of moving-average terms, retain the pure AR results separately.

These non-threshold order bounds are initial configurable choices, rather than immutable theoretical restrictions.

Use the same order bounds across comparable inference paradigms unless there is a documented computational reason not to.

## 8.2. Stability and invertibility

Investigate stationarity and invertibility constraints for ARMA models.

Document:

- Whether parameters are constrained during estimation.
- Whether stationarity and invertibility are enforced.
- The mathematical parameterization used.
- How unstable or explosive fitted models are handled.
- Whether failed configurations are excluded or assigned an invalid score.

Do not silently clip forecasts or parameters to conceal numerical instability.

Ordinary unconstrained conjugate Bayesian AR regression does not automatically impose stationarity. The exact conjugate benchmark must remain mathematically consistent with the priors actually used.

---
# 9. Positive-domain predictive distributions

Glucose concentration is strictly positive.

We will compare unrestricted Gaussian models with transformed Gaussian models and Gamma conditional models.

All evaluation must occur on the original glucose scale.

## 9.1. Identity transformation

Z = Y.

This produces ordinary Gaussian predictive distributions whose support includes negative values.

Retain this as an unrestricted baseline.

Do not clip negative simulated observations to zero in the ordinary Gaussian model. Doing so changes its implied predictive distribution.

## 9.2. Log transformation

Z = log(Y).

Y = exp(Z).

This is permitted for classical inference only.

For a Gaussian conditional predictive distribution on the transformed scale, the corresponding conditional original-scale distribution is lognormal.

Its predictive density must include the Jacobian:

fY(y) = fZ(log(y)) / y, for y > 0.

Do not confuse exp(E[Z]) with E[exp(Z)].

For fixed parameters and Gaussian latent forecasts, use the appropriate lognormal predictive mean when computing mean-based point predictions.

## 9.3. Softplus transformation

Define the positive transformation:

g_a(z) = a log(1 + exp(z/a)), a > 0.

Its inverse is:

g_a^(-1)(y) = a log(exp(y/a) - 1), y > 0.

The transformed process is:

Z = g_a^(-1)(Y).

The predictive density on the original scale is:

fY(y) = fZ(g_a^(-1)(y)) / (1 - exp(-y/a)), for y > 0.

Use numerically stable implementations of:

- Softplus.
- Inverse softplus.
- The log-Jacobian.
- Exponential and logarithmic operations.

Avoid naive expressions that overflow or suffer catastrophic cancellation.

### Selection of the scale parameter a

This decision is established:

Estimate a through profile likelihood using exclusively the initial training partition.

Freeze the estimated a throughout LFO cross-validation and final testing.

Do not optimize a using validation scores or test data.

The original-scale log-likelihood is:

ℓY(θ, a) = ℓZ(θ; a) - Σ log(1 - exp(-Y/a)).

The profile likelihood is obtained by maximizing over the remaining model parameters conditional on a.

The Jacobian term is mandatory.

For each candidate order specification and transformation-dependent model, define clearly how the profiled scale is obtained.

An acceptable initial implementation is to profile a separately for each candidate structure, cache the result and freeze it throughout validation.

Investigate whether a common profiled scale across related candidate orders offers a substantial computational advantage. Treat this as an alternative procedure, not as an undocumented replacement.

Use a positive, training-data-informed optimization interval. Consider optimizing log(a).

Document optimization bounds, convergence, boundary solutions and the sensitivity of the likelihood to a.

For Bayesian models, condition on a fixed scale obtained from the initial training data. Do not integrate over a continuous prior for a in the initial conjugate implementation.

This preserves conditional conjugacy.

Note that softplus preserves finite latent moments rather than guaranteeing their existence independently of the latent model. Check the relevant moment conditions for multi-step Bayesian prediction.

---

# 11. Velocity-based SETAR models

The only threshold autoregressive model in the current experimental scope is velocity-based SETAR.

Do not implement position-based SETAR.

## 11.1. Motivation

Conventional position-based threshold models define regimes according to the level of a stochastic process.

Our hypothesis is that glucose dynamics may instead depend on the recent direction and magnitude of variation.

In particular, rapidly increasing and rapidly decreasing glucose concentrations may exhibit different autoregressive dynamics from relatively stable concentrations.

These are statistical regimes.

Do not automatically interpret high-velocity regimes as mathematically nonstationary processes. Large local increments do not imply nonstationarity.

The terms decreasing regime, reference regime and increasing regime are preferable.

## 11.2. Fixed regime definition

Define the glucose velocity:

V[i,t] = (Y[i,t] - Y[i,t-k]) / (5k).

The units are mg/dL/min.

For the primary experiment, fix:

k = 3.

Therefore:

V[i,t] = (Y[i,t] - Y[i,t-3]) / 15.

Define the regime for predicting Y[i,t+1] as:

- S[i,t+1] = 2 if V[i,t] < -2.
- S[i,t+1] = 1 if -2 ≤ V[i,t] ≤ 2.
- S[i,t+1] = 3 if V[i,t] > 2.

Regime interpretation:

- Regime 1: reference or relatively stable.
- Regime 2: decreasing glucose.
- Regime 3: increasing glucose.

The thresholds are fixed at ±2 mg/dL/min.

Do not estimate thresholds through likelihood or cross-validation.

The admissible window range originally discussed was 1 ≤ k ≤ 4, but the primary experiment fixes k = 3. Do not search over k unless a later sensitivity analysis is explicitly enabled.

Compute all regime assignments on the original glucose scale, even when the autoregressive response is log-transformed or softplus-transformed.

## 11.3. Model specification

For the active regime s:

Z[i,t+1] = c[s]
+ Σ(j=1,...,p[s]) φ[s,j] Z[i,t+1-j]
+ β[s]ᵀ X[i,t]
+ ε[i,t+1],

where:

ε[i,t+1] | S[i,t+1] = s ~ Normal(0, σ²[s]).

Initially use:

- Regime-specific intercepts.
- Regime-specific autoregressive coefficients.
- Regime-specific innovation variances.
- Regime-specific insulin coefficients when insulin predictors are included.

The last specification may be compared against shared insulin coefficients if regime occupancy is insufficient, but document any such alternative.

Autoregressive lags may include observations recorded before entering the active regime.

Do not restrict lag histories to observations generated within the current regime.

## 11.4. Structural search space

The order restrictions are:

1 ≤ p1 ≤ 12,

1 ≤ p2 ≤ 4,

1 ≤ p3 ≤ 4.

With k fixed at 3, the complete distinct-order search contains:

12 × 4 × 4 = 192 configurations.

Compare:

1. Common-order SETAR, where p1 = p2 = p3.
2. Distinct-order SETAR.

Under the specified restrictions, the common-order search contains p ∈ {1, 2, 3, 4}.

The common-order configurations are already contained within the distinct-order search. Reuse their fitted models and predictive scores.

Do not redundantly estimate identical configurations.

## 11.5. Classical estimation

Because regimes are determined entirely by observed historical glucose values, conditional Gaussian likelihood estimation reduces to separate linear regression problems within each regime.

Exploit this computational property.

For each regime, maintain or compute sufficient statistics:

- XᵀX.
- Xᵀz.
- zᵀz.
- Number of observations.

Cache shared computations across candidate orders wherever possible.

In particular, for fixed transformations and regressors, smaller-order regressions can reuse appropriately indexed statistics from a maximum-order design matrix.

Be aware that candidate-specific softplus scales may prevent some statistics from being shared.

Define explicit handling of:

- Insufficient observations within a regime.
- Rank-deficient regression matrices.
- Ill-conditioned design matrices.
- Near-zero estimated innovation variances.
- Invalid candidate models.

Report regime occupancy and numerical failures. Do not silently discard difficult regimes.

## 11.6. Bayesian estimation

For fixed thresholds, fixed k, fixed transformation and fixed autoregressive orders, Gaussian SETAR admits regime-specific conjugate Bayesian inference.

Use independent Normal–Inverse-Gamma priors for regime coefficients and innovation variances.

Only observations assigned to the corresponding regime contribute to its posterior sufficient statistics.

This applies to both Gaussian and softplus-transformed velocity-SETAR.

Bayesian log-transformed SETAR is excluded.

## 11.7. Multi-step forecasting

Recalculate the active regime at every simulated forecasting step using the original-scale simulated glucose trajectory and available observed history.

Do not freeze the regime at the forecasting origin.

Different simulated trajectories may enter different regimes.

This distinction is fundamental to obtaining the correct model-implied multi-step predictive distribution.

---

# 12. Rapid-acting bolus insulin predictors

The classical experiments will benchmark three input specifications:

1. No insulin predictors.
2. Fixed insulin activity kernel.
3. Low-dimensional basis-expanded distributed lags.

Do not introduce future carbohydrate intake or other physiological covariates in the initial model classes.

## 12.1. Fixed activity kernel

Define:

A[i,t] = Σ(j=0,...,m) a[j] U[i,t-j].

The sequence a[j] represents a prespecified insulin activity kernel.

Investigate pharmacologically defensible action kernels for the rapid-acting insulin formulations represented in the eligible sample.

The kernel should reflect delayed onset, increasing activity, peak activity and subsequent decline.

Distinguish insulin activity from insulin on board, which describes remaining estimated insulin rather than current activity.

The precise kernel and its duration are not yet established research decisions.

Do not invent or hard-code unsupported pharmacological parameters.

Select a suitable initial kernel based on documented literature and the available insulin formulations, and make the specification configurable.

## 12.2. Basis-expanded distributed lags

Represent the lag coefficients through a low-dimensional basis:

β[j] = Σ(l=1,...,b) γ[l] B[l](j).

Then define:

X[i,l,t] = Σ(j=0,...,m) B[l](j) U[i,t-j].

The distributed-lag contribution is:

Σ(l=1,...,b) γ[l] X[i,l,t].

This preserves linearity in the unknown coefficients for Gaussian ARX and SETARX.

Consider a small number of spline or other smooth basis functions, such as three to five.

The exact basis, historical duration and normalization must be documented and selected exclusively using training data and relevant literature.

Do not fit a large unrestricted insulin lag vector as the default specification.

## 12.3. Future insulin scenario

At forecasting origin t, assume no new bolus insulin is administered afterward.

For constructing future insulin regressors:

U[i,t+j] = 0 for j > 0.

Previously administered insulin must continue contributing to future estimated activity.

For example:

A[i,t+h | t] = Σ(u≤t) U[i,u] a[h+t-u].

The corresponding restriction applies to every basis-expanded insulin feature.

Never use the actual future insulin administrations when constructing retrospective forecasts.

Actual future bolus records may be used for retrospective evaluation or stratification only.

Report the limitation that forecasts are conditional on an assumed no-new-bolus scenario, while actual observed outcomes may reflect subsequent interventions.

Do not interpret this as a causal estimate of what would have happened without insulin.

---

# 13. Multi-step probabilistic forecasting

Use the same fitted generative model to produce predictions at horizons 3, 6, 9 and 12.

For nonlinear models, simulate complete future trajectories of length 12 and extract the required marginal predictive distributions.

For static-parameter Bayesian models, draw a parameter vector once per simulated trajectory and hold it fixed throughout that trajectory.

Do not independently redraw static parameters at every future step.

For classical models, initially use plug-in maximum-likelihood parameter estimates.

A parametric bootstrap for incorporating classical parameter uncertainty may be added as a secondary experiment. Clearly distinguish it from plug-in predictive inference.

## 13.1. Analytical forecasts

Use analytical multi-step predictive distributions whenever available.

For Gaussian AR and ARMA models with fixed parameters and specified future exogenous covariates, use exact conditional Gaussian forecasts where compatible with the chosen innovation initialization.

Apply the transformation formulas for log and softplus models when forecasting on the original scale.

Do not apply nonlinear transformations only to the conditional mean and then treat the result as the original-scale predictive expectation.

## 13.2. Simulation-based forecasts

For nonlinear or latent-regime models, use Monte Carlo simulation.

At each step:

1. Construct the relevant autoregressive history.
2. Construct the insulin covariates under the no-new-bolus scenario.
3. Determine or simulate the appropriate regime or latent state.
4. Generate the next conditional observation.
5. Update the simulated history.
6. Continue until horizon 12.

Use reproducible random number generation.

Reuse complete trajectories across all horizons and evaluation metrics.

Investigate the use of common random numbers across competing model configurations to reduce Monte Carlo variability in their comparisons.

Make the number of simulations configurable.

## 13.3. Predictive density evaluation

For NLPD, prefer analytical predictive densities or Rao–Blackwellized Monte Carlo density approximations.

For a nonlinear model, simulate intermediate observations until horizon h-1 and evaluate the conditional density of the actual observed target at horizon h.

The predictive density approximation is:

f_hat(y[t+h]) = (1/S) Σ(s=1,...,S) f(y[t+h] | simulated history[s], θ[s]).

For weighted Bayesian posterior approximations, replace equal weights with normalized importance or particle weights.

Use stable log-sum-exp computations.

Do not estimate the predictive density using arbitrary kernel density estimation when the conditional model density is available.

Do not replace zero-density or underflowing predictions with an undocumented probability floor. Distinguish numerical underflow from genuine zero density under the model.

Benchmark the Monte Carlo accuracy of predictive density estimates. The logarithm of an estimated predictive density can introduce finite-simulation bias into NLPD.

---

# 14. Cross-validation design

## 14.1. Official data partition

Preserve the official Metabo-Net training and test sets.

Do not randomly redistribute official test observations into training data.

Within the official training set, define:

- An initial chronological training partition.
- A subsequent chronological validation partition.

Use at least 50% of the eligible training observations for the initial estimation partition.

A 75/25 internal split is a proposed starting configuration, subject to the sample audit.

Make the split fraction configurable.

For pooled models, respect the temporal ordering of every individual's trajectory.

A possible implementation uses synchronized expanding prefixes of individual trajectories.

Do not create a fictitious chronological series by concatenating different individuals.

Document the precise pooled LFO scheduling scheme. At a validation stage, the likelihood may contain only data permitted by that stage's training prefixes.

All compared models must use consistent validation partitions.

## 14.2. Leave-Future-Out Cross-Validation

Use expanding-window Leave-Future-Out Cross-Validation (LFO-CV).

At a given forecasting origin or validation stage:

1. Estimate model parameters using the permitted training prefix.
2. Construct predictive distributions for horizons 3, 6, 9 and 12.
3. Evaluate predictions against the future observed targets.
4. Expand the estimation data according to the predefined validation schedule.
5. Repeat.

Exact classical LFO-CV means parameters are estimated using the corresponding expanded training prefix.

For conjugate Bayesian models, obtain the equivalent posterior using exact sufficient-statistic updating.

For nonconjugate Bayesian models, later use PSIS or SMC to approximate the same posterior sequence.

Do not confuse LFO-CV with ordinary random K-fold cross-validation.

The softplus scale is an exception to repeated parameter estimation: estimate it on the initial training partition and freeze it throughout cross-validation.

## 14.3. Forecasting stride

Use configurable forecasting-origin strides.

Potential values include:

- 5 minutes.
- 15 minutes.
- 30 minutes.
- 60 minutes.

All eligible observations may still contribute to parameter estimation even when validation forecasts are evaluated less frequently.

Benchmark computational costs and score stability before deciding on the final stride.

Do not interpret infrequent forecasting origins as a change in the five-minute sampling frequency of the underlying stochastic process.

## 14.4. Comparable evaluation origins

All candidate models within a comparison must be evaluated on the same eligible forecasting origins.

Use a common maximum-history requirement that accounts for:

- Maximum autoregressive order.
- Moving-average initialization.
- Velocity window.
- Insulin history.
- Required observed forecasting targets.

Where comparisons involve models with and without insulin, define a paired evaluation sample satisfying the insulin data requirements.

Do not allow one model to appear superior merely because it was evaluated on an easier subset of observations.

All four target horizons must fall within the appropriate validation or test partition.

Never use validation or test targets as model inputs before their observation times.

---

# 15. Primary model-selection criterion

Negative Log Predictive Density is the primary selection criterion.

For model M, individual i, forecasting origin t and horizon h:

NLPD[M,i,t,h] = -log f[M,i,t,h](Y[i,t+h]).

The horizon-specific score is the average over eligible evaluation origins.

Let M0 denote the probabilistic persistence baseline.

Define the relative logarithmic score:

ΔNLPD[h](M) = NLPD[h](M) - NLPD[h](M0).

The aggregated criterion is:

J(M) = (1/4) Σ(h ∈ H) ΔNLPD[h](M).

Select the model structure minimizing J(M).

Because the baseline score is constant across candidates evaluated on identical observations, this is equivalent to minimizing the average horizon-specific NLPD.

Do not normalize NLPD through a ratio. Differential logarithmic scores can be negative and depend on the density's measurement units.

Use equal weights for the four horizons.

Select one common structure across all horizons.

Retain one principal representative per model class and inference paradigm.

For the insulin and transformation comparisons, retain the best candidates within the corresponding ablation groups as well. Clearly define the hierarchy of model families, transformations and covariate specifications in the experiment configuration.

Do not select different orders for different forecasting horizons.

Report the complete validation score tables, including secondary metrics, but do not use test results to choose representatives.

---

# 16. Baseline models

Implement two simple forecasting baselines.

## 16.1. Persistence

The deterministic point prediction is:

Y_hat[i,t+h | t] = Y[i,t].

For probabilistic evaluation, construct a predictive error distribution estimated exclusively from the appropriate training data.

An initial probabilistic specification is:

Y[i,t+h] | F[i,t] ~ Normal(Y[i,t], τ²[h]),

where τ²[h] is estimated from historical h-step persistence errors.

Use horizon-specific error variances.

Document whether zero-mean forecast errors are imposed or a bias correction is estimated. Preserve the ordinary persistence point prediction as the baseline for relative point-prediction metrics.

## 16.2. Linear extrapolation

The deterministic point prediction is:

Y_hat[i,t+h | t] = Y[i,t] + (h/k)(Y[i,t] - Y[i,t-k]).

Use a prespecified recent trend window, or select it using only the training data.

The initial candidate can use k = 3.

Provide a probabilistic extension using historical forecast errors.

Do not arbitrarily clip the ordinary baseline forecasts unless a separately identified positive-domain baseline is defined.

Persistence is the reference for relative predictive loss.

Linear extrapolation is an additional reference model.

---

# 17. Secondary evaluation metrics

Parameter inference remains likelihood-based.

The following metrics are for predictive evaluation and secondary sensitivity analyses, rather than replacing the primary NLPD selection criterion.

Let:

e = predicted glucose - observed glucose.

Positive errors indicate overprediction.

## 17.1. Point-prediction metrics

Implement:

- Mean Error (ME).
- Mean Absolute Error (MAE).
- Mean Squared Error (MSE).
- Glucose-specific Mean Squared Error (gMSE).

Use the posterior predictive mean or classical predictive mean as the principal point forecast whenever finite.

Optionally report predictive-median results as a separately labelled decision rule.

Do not switch silently between means and medians across models.

If a required predictive moment does not exist, report that limitation rather than using an unstable Monte Carlo estimate as though it were a valid predictive expectation.

## 17.2. Glucose-specific MSE

Implement the original gMSE defined by:

Del Favero, Facchinetti and Cobelli (2012).

A Glucose-Specific Metric to Assess Predictors and Identify Models.

DOI:

https://doi.org/10.1109/TBME.2012.2185234

PubMed:

https://pubmed.ncbi.nlm.nih.gov/22275716/

The general form is:

gMSE = average of Pen(observed glucose, predicted glucose) × squared prediction error.

The penalty function is inspired by glucose error-grid considerations and places additional emphasis on clinically consequential prediction errors.

Retrieve and verify the actual original penalty function.

Do not substitute an invented asymmetric weighted MSE and call it gMSE.

Document the exact formula, constants, argument ordering and source.

Create unit tests based on published examples or independently verified numerical calculations.

If the original penalty cannot be retrieved, flag gMSE as pending rather than fabricating its implementation.

Other metrics and classical implementation may proceed independently.

## 17.3. Relative predictive losses

For nonnegative point-prediction losses, calculate:

RelativeLoss[h](M) = Loss[h](M) / Loss[h](Persistence).

Interpretation:

- Below 1: better than persistence.
- Equal to 1: equivalent.
- Above 1: worse than persistence.

Aggregate relative losses across horizons using equal weights.

Do not normalize Mean Error by the persistence Mean Error because it may be negative or close to zero.

Handle zero denominators explicitly.

Report both raw and relative losses.

---

# 18. Probabilistic calibration and uncertainty metrics

Implement predictive interval coverage probability (PICP):

PICP = fraction of observed targets lying within their predictive intervals.

Implement mean predictive interval width (MPIW):

MPIW = average upper predictive quantile minus lower predictive quantile.

Initially report central:

- 80% predictive intervals.
- 95% predictive intervals.

Keep the interval levels configurable.

Implement Probability Integral Transform (PIT):

PIT[i,t,h] = F[M,i,t,h](Y[i,t+h]).

Produce PIT histograms separately for each forecasting horizon and model.

For continuous correctly specified predictive distributions, PIT values should be marginally uniform.

Overlapping multi-step predictions need not produce independent PIT values.

Document CGM rounding or censoring issues. If observations are explicitly modelled as discrete or interval-censored, use an appropriate randomized PIT formulation.

Do not assume that interval coverage alone establishes predictive distribution quality.

Report NLPD, PICP and MPIW jointly.

---

# 19. Glycemic excursion prediction

For each forecasting horizon, define:

Hypoglycemic event:

Y[i,t+h] < 70 mg/dL.

Hyperglycemic event:

Y[i,t+h] > 180 mg/dL.

Calculate predictive probabilities:

p_low = P(Y[i,t+h] < 70 | F[i,t]).

p_high = P(Y[i,t+h] > 180 | F[i,t]).

Compute separate Brier scores:

BS_low = average of (p_low - observed_low_event)².

BS_high = average of (p_high - observed_high_event)².

These thresholds are evaluation thresholds, not SETAR position-regime thresholds.

Do not reintroduce position-based SETAR simply because these event thresholds are used.

An optional secondary evaluation may consider whether an excursion occurs at any time during the forecast window.

That event must be distinguished from an excursion at the particular terminal horizon.

The full simulated trajectories allow either event definition to be evaluated.

---

# 20. Regime diagnostics

For velocity-SETAR, report:

- Regime occupancy.
- Mean regime duration.
- Median regime duration.

Regime occupancy is the proportion of eligible time points assigned to each regime.

Define a regime episode as a contiguous sequence of observations assigned to the same regime.

An episode of length n observations represents 5n minutes under the adopted discrete-time duration convention.

Report duration in minutes.

Do not join episodes across:

- Different individuals.
- Recording gaps.
- Discontinuous segments.
- Artificial boundaries.

Record whether episodes touching segment boundaries are censored. Document whether such episodes are excluded or included as observed durations.

If feasible, report duration distributions and regime-specific innovation variances as secondary diagnostics.

For future Markov-switching models, calculate posterior expected occupancy and infer durations from latent-state trajectories.

For a homogeneous Markov chain, compare empirical durations against the theoretical expected duration:

E[duration of regime j] = 5 / (1 - P[j,j]).

This theoretical quantity is measured in minutes.
---

# 21. Aggregation across individuals and horizons

Report horizon-specific results at:

- 15 minutes.
- 30 minutes.
- 45 minutes.
- 60 minutes.

Also report aggregated results across all four horizons.

Metabo-Net individuals have unequal recording lengths.

Implement both:

Micro-average: each forecasting observation receives equal weight.

Macro-average: each individual receives equal weight.

Calculate patient-level metrics before macro-averaging.

Record which aggregation is used for model selection.

The primary aggregation has not yet been definitively established. An observation-weighted micro-average is a reasonable initial configurable default, but report both.

Do not conduct formal hypothesis tests by assuming independent overlapping prediction errors.

Dependence is not an obstacle to reporting descriptive empirical predictive losses.

Formal comparative inference and confidence intervals are not required for the initial implementation.

---

# 22. Bayesian conjugate inference

This stage follows completion of the classical benchmarks.

For a Gaussian AR or ARX model:

z_t = x_tᵀ β + ε_t,

ε_t ~ Normal(0, σ²).

Use the Normal–Inverse-Gamma prior:

β | σ² ~ Normal(m0, σ² C0).

σ² ~ InverseGamma(a0, b0).

Use a clearly documented inverse-gamma parameterization.

For a batch design matrix X and response vector z:

Cn^(-1) = C0^(-1) + XᵀX.

mn = Cn(C0^(-1)m0 + Xᵀz).

an = a0 + n/2.

bn = b0 + 0.5(zᵀz + m0ᵀC0^(-1)m0 - mnᵀCn^(-1)mn).

Use numerically stable matrix factorizations rather than explicit matrix inversion where avoidable.

Support:

- Batch conjugate estimation.
- Exact sequential updating.
- Posterior sampling.
- Analytical one-step Student-t prediction.
- Multi-step posterior predictive integration or simulation.

For softplus models, operate on the transformed observations and map predictive distributions to the original glucose scale.

For velocity-SETAR, maintain separate conjugate posterior sufficient statistics for each observed regime.

The prior hyperparameters must be configurable and documented.

Use prior-predictive and posterior-predictive checks.

Do not claim exact standard conjugacy when coefficient restrictions or hierarchical priors change the posterior family.

---

# 23. Computational benchmark: PSIS versus SMC

The initial numerical Bayesian inference comparison must be restricted to ordinary Gaussian AR(p) models.

Do not initially benchmark PSIS and SMC across the complete collection of nonlinear or latent-state models.

Use p ∈ {1, ..., 12} as the proposed benchmark order range.

The exact conjugate posterior provides the reference distribution.

All inference algorithms must target the same posterior sequence, likelihood and prior specification.

## 23.1. Exact conjugate reference

Obtain the exact parameter posterior at every required LFO stage.

Use sufficiently accurate numerical integration or Monte Carlo simulation for multi-step predictive scores.

Do not describe multi-step predictive densities as analytically exact merely because the parameter posterior is conjugate.

Quantify the numerical uncertainty of the reference predictions.

## 23.2. PSIS-LFO-CV

Implement the approach described by:

Bürkner, Gabry and Vehtari (2020), Approximate Leave-Future-Out Cross-Validation for Bayesian Time Series Models.

References:

- https://arxiv.org/abs/1902.06281
- https://doi.org/10.1080/00949655.2020.1783262
- https://mc-stan.org/loo/articles/loo2-lfo.html

Given posterior samples from an earlier LFO stage, update their importance weights using the likelihood contributions of subsequently included observations.

Use Pareto-smoothed importance sampling to regularize extreme importance ratios.

Monitor:

- Pareto shape diagnostics.
- Effective sample size.
- Number of posterior refreshes.
- Predictive score approximation errors.

Refresh the proposal posterior when its importance sampling approximation becomes unreliable.

Use established PSIS implementations rather than unnecessarily implementing generalized Pareto tail fitting from scratch.

Follow the diagnostic recommendations of the selected implementation and reference literature.

For the conjugate AR benchmark, posterior refreshes can be performed by exact conjugate sampling.

For later nonconjugate models, posterior refreshes may require MCMC.

Distinguish these costs. The conjugate refresh benchmark must not be presented as though it measures the cost of a full nonconjugate MCMC refit.

## 23.3. Sequential Monte Carlo

Implement a static-parameter SMC method such as Iterated Batch Importance Sampling (IBIS).

Reference:

Chopin (2002), A Sequential Particle Filter Method for Static Models.

https://doi.org/10.1093/biomet/89.3.539

Maintain a population of weighted parameter particles.

At each posterior update:

1. Evaluate new conditional likelihood contributions.
2. Update particle log-weights.
3. Normalize the weights.
4. Compute effective sample size.
5. Resample when necessary.
6. Apply a rejuvenation kernel preserving the target posterior.

Use an appropriate resampling method, such as systematic or stratified resampling.

The rejuvenation mechanism must target the current posterior.

The movement of particles does not imply that model parameters evolve in the underlying stochastic process.

For the conjugate benchmark, an exact posterior refresh can serve as an ideal reference variant.

Also investigate a practical rejuvenation mechanism that can be extended to nonconjugate models, so the comparison remains informative for later stages.

Record the costs of evaluating the complete historical likelihood during rejuvenation.

Do not assume that SMC has constant computational cost per incoming observation when static parameter rejuvenation requires revisiting the observation history.

## 23.4. Benchmark criteria

Compare the algorithms according to:

- Wall-clock execution time.
- Peak memory consumption.
- Posterior coefficient means and variances.
- Posterior quantiles.
- Predictive quantiles.
- Predictive event probabilities.
- Horizon-specific NLPD approximation error.
- Aggregated NLPD approximation error.
- Selected autoregressive order.
- Selected-order agreement.
- Number of posterior refreshes.
- Number of resampling operations.
- Number and cost of rejuvenation operations.
- Effective sample size.
- Pareto diagnostics.
- Monte Carlo variability across independent seeds.

Define selection regret as:

Regret(A) = J_exact(p_selected_by_A) - min_p J_exact(p).

Use the reference LFO scores to evaluate regret.

Compare methods under controlled computational budgets and comparable approximation accuracy.

Do not conclude that either PSIS or SMC is superior before obtaining empirical benchmarks.

---

# 24. Future nonconjugate Bayesian models

After the Gaussian AR benchmark, extend the validated inference methods to:

- Gaussian ARMA/X.
- Softplus ARMA/X.
- Gamma-GARMA/X.
- Gaussian velocity-SETARMA/X.
- Softplus velocity-SETARMA/X.
- TVAR/X.
- MS-AR/X.

Exclude log-Gaussian Bayesian variants.

Do not implement all these families immediately.

First ensure that the model interfaces support their future inclusion.

For SETARMA, explicitly define the innovation recursion across regime transitions. Different threshold ARMA formulations are possible and are not necessarily equivalent.

For TVAR, exploit conditional linear-Gaussian Kalman filtering when appropriate.

For finite-state MS-AR, exploit the exact forward filtering algorithm conditional on static parameters.

These models do not automatically require SMC². If their latent states can be marginalized analytically, use the tractable conditional likelihood rather than introducing unnecessary nested particle filters.

Reserve SMC² for specifications where latent-state likelihoods genuinely require particle approximation.

Reference:

Chopin, Jacob and Papaspiliopoulos (2013), SMC²: An Efficient Algorithm for Sequential Analysis of State-Space Models.

https://arxiv.org/abs/1101.1528

Detailed TVAR covariance specifications, Markov-switching priors and the number of latent regimes remain future methodological decisions.

---

# 25. Final held-out evaluation

After model selection:

1. Freeze the selected model structures.
2. Freeze the selected transformations and softplus scales.
3. Freeze insulin feature specifications.
4. Refit classical parameters using all eligible official training data.
5. Obtain Bayesian parameter posteriors using all eligible official training data.
6. Preserve the official test set exclusively for final evaluation.

During testing, update observed histories and any required conditional innovation histories.

Do not re-estimate model parameters using test observations.

Do not update static Bayesian posterior parameter weights using test observations.

For latent-state models, conditional latent-state distributions may be updated given each fixed parameter draw.

Recognize that keeping Bayesian parameter weights frozen is a deliberate frozen-parameter predictive protocol, rather than ordinary full Bayesian updating using all newly observed outcomes.

Use exactly the same predictive evaluation code for validation and testing wherever possible.

Report known-patient and novel-patient results separately if the official dataset supports this distinction.

The official test set must not be repeatedly inspected to guide model development.

---
# 26. Software architecture

## 26.1. General architecture

Use R as the primary programming language.

Develop this project as a reproducible computational research repository containing an internal R package, a dependency-aware experimental pipeline, automated tests and reproducible research reports.

The architecture must distinguish five layers:

1. **Statistical methods:** model definitions, likelihoods, estimators, posterior inference and predictive distributions.
2. **Data infrastructure:** dataset acquisition, auditing, preprocessing, segmentation and feature construction.
3. **Experimental orchestration:** cross-validation, candidate generation, benchmarking and model selection.
4. **Evaluation:** predictive losses, calibration metrics and regime diagnostics.
5. **Reporting:** reproducible scientific tables, figures and research documents.

Do not implement the project as a collection of loosely connected R scripts or notebooks.

The core statistical implementation should constitute an installable internal R package, provisionally named `cgmforecast`.

The package need not be submitted to CRAN, but it should follow contemporary R package development conventions.

If an existing repository already contains a suitable R implementation, inspect and adapt its architecture rather than unnecessarily replacing it.

## 26.2. R environment and dependency management

Use a modern stable release of R compatible with the required statistical and computational packages.

Record the exact R version used.

Use:

- `renv` for project-specific dependency management and environment restoration.
- `pak` for efficient package installation and dependency resolution.
- `usethis` for package infrastructure.
- `devtools` for interactive package development and checking.
- `roxygen2` for function documentation and namespace generation.

Commit the following environment files where applicable:

- `renv.lock`
- `.Rprofile`
- `renv/activate.R`
- `renv/settings.json`
- `DESCRIPTION`
- `NAMESPACE`

Do not commit the local package library.

Declare dependencies explicitly in `DESCRIPTION`.

Distinguish required package dependencies from optional development, reporting and Bayesian dependencies.

Do not make the entire `devtools` ecosystem a runtime dependency of the statistical package.

Avoid installing every anticipated Bayesian or compiled-code dependency during the initial classical implementation.

Record external system dependencies, including:

- C and C++ compilers.
- BLAS and LAPACK implementations.
- Arrow and DuckDB requirements.
- CmdStan version, once introduced.
- Quarto version.
- Operating system and architecture.

The `renv` lockfile records R package dependencies but does not independently reproduce every external system dependency. Document those separately.

The project should be reproducible through a documented environment setup procedure using `renv::restore()`.

Do not depend on RStudio, Positron or any other particular IDE to execute experiments.

All core tasks must be executable from a terminal using `Rscript`.

## 26.3. Repository structure

Use the following initial repository structure, adapting it where justified:

    cgmforecast/
    ├── AGENTS.md
    ├── README.md
    ├── DESCRIPTION
    ├── NAMESPACE
    ├── LICENSE
    ├── .Rprofile
    ├── .Rbuildignore
    ├── .gitignore
    ├── .lintr
    ├── air.toml
    ├── renv.lock
    ├── renv/
    │   ├── activate.R
    │   └── settings.json
    │
    ├── R/
    │   ├── data-acquisition.R
    │   ├── data-audit.R
    │   ├── data-schema.R
    │   ├── data-preprocessing.R
    │   ├── data-segmentation.R
    │   ├── data-partitions.R
    │   ├── features-lags.R
    │   ├── features-insulin.R
    │   ├── features-velocity.R
    │   ├── forecast-origins.R
    │   │
    │   ├── transform-identity.R
    │   ├── transform-log.R
    │   ├── transform-softplus.R
    │   ├── transform-profile.R
    │   │
    │   ├── model-specification.R
    │   ├── model-generics.R
    │   ├── model-persistence.R
    │   ├── model-extrapolation.R
    │   ├── model-ar.R
    │   ├── model-arma.R
    │   ├── model-garma.R
    │   ├── model-setar.R
    │   │
    │   ├── likelihood-gaussian.R
    │   ├── likelihood-arma.R
    │   ├── likelihood-gamma.R
    │   ├── likelihood-setar.R
    │   │
    │   ├── inference-ols.R
    │   ├── inference-mle.R
    │   ├── inference-sufficient-statistics.R
    │   ├── inference-conjugate.R
    │   ├── inference-psis.R
    │   ├── inference-smc.R
    │   │
    │   ├── prediction-distribution.R
    │   ├── prediction-analytical.R
    │   ├── prediction-simulation.R
    │   ├── prediction-density.R
    │   ├── prediction-events.R
    │   │
    │   ├── validation-lfo.R
    │   ├── validation-schedule.R
    │   ├── validation-candidates.R
    │   ├── validation-selection.R
    │   │
    │   ├── metrics-point.R
    │   ├── metrics-probabilistic.R
    │   ├── metrics-gmse.R
    │   ├── metrics-calibration.R
    │   ├── metrics-regimes.R
    │   ├── metrics-aggregation.R
    │   │
    │   ├── simulation-synthetic.R
    │   ├── benchmark-inference.R
    │   ├── utils-numerical.R
    │   └── utils-validation.R
    │
    ├── src/
    │   └── Compiled numerical routines, when required
    │
    ├── inst/
    │   ├── extdata/
    │   └── stan/
    │
    ├── man/
    ├── vignettes/
    │
    ├── tests/
    │   ├── testthat.R
    │   └── testthat/
    │       ├── helper-synthetic.R
    │       ├── test-data-audit.R
    │       ├── test-data-segmentation.R
    │       ├── test-features-lags.R
    │       ├── test-features-insulin.R
    │       ├── test-features-velocity.R
    │       ├── test-transformations.R
    │       ├── test-profile-likelihood.R
    │       ├── test-model-ar.R
    │       ├── test-model-arma.R
    │       ├── test-model-garma.R
    │       ├── test-model-setar.R
    │       ├── test-prediction.R
    │       ├── test-validation-lfo.R
    │       ├── test-metrics.R
    │       ├── test-conjugate.R
    │       ├── test-psis.R
    │       ├── test-smc.R
    │       └── test-integration.R
    │
    ├── _targets.R
    ├── pipelines/
    │   ├── data.R
    │   ├── features.R
    │   ├── baselines.R
    │   ├── classical-ar.R
    │   ├── classical-arma.R
    │   ├── classical-garma.R
    │   ├── classical-setar.R
    │   ├── bayesian-conjugate.R
    │   ├── bayesian-benchmark.R
    │   ├── bayesian-advanced.R
    │   └── evaluation.R
    │
    ├── configs/
    │   ├── data.yml
    │   ├── classical.yml
    │   ├── bayesian.yml
    │   ├── validation.yml
    │   ├── forecasting.yml
    │   ├── metrics.yml
    │   └── compute.yml
    │
    ├── scripts/
    │   ├── setup.R
    │   ├── download-data.R
    │   ├── audit-data.R
    │   ├── run-classical.R
    │   ├── run-bayesian.R
    │   ├── run-benchmarks.R
    │   ├── run-final-test.R
    │   └── render-reports.R
    │
    ├── data-raw/
    │   └── README.md
    │
    ├── datasets/
    │   ├── raw/
    │   ├── interim/
    │   └── processed/
    │
    ├── benchmarks/
    │   ├── regression.R
    │   ├── likelihood.R
    │   ├── forecasting.R
    │   ├── cross-validation.R
    │   └── bayesian-inference.R
    │
    ├── docs/
    │   ├── experimental_protocol.md
    │   ├── mathematical_specifications.md
    │   ├── data_dictionary.md
    │   ├── methodology_decisions.md
    │   ├── implementation_status.md
    │   └── reproducibility.md
    │
    ├── reports/
    │   ├── _quarto.yml
    │   ├── data-audit.qmd
    │   ├── classical-results.qmd
    │   ├── regime-analysis.qmd
    │   ├── bayesian-benchmarks.qmd
    │   ├── final-results.qmd
    │   └── references.bib
    │
    ├── results/
    │   ├── manifests/
    │   ├── validation/
    │   ├── benchmarks/
    │   ├── test/
    │   ├── tables/
    │   └── figures/
    │
    └── .github/
        └── workflows/
            ├── R-CMD-check.yaml
            └── tests.yaml

This structure represents the intended final architecture, not a requirement to create every file immediately.

Only introduce modules when they have a defined responsibility and implementation.

Use conventional flat source files within the package's `R/` directory. Group related functions through descriptive file prefixes rather than arbitrary nested package source directories.

The `src/` directory is reserved for compiled source code according to R package conventions.

The `inst/stan/` directory is reserved for future Stan model definitions.

Use `inst/extdata/` only for small redistributable examples and test fixtures.

Do not store the complete Metabo-Net dataset inside the installable package.

The `datasets/` directory is distinct from the conventional R package `data/` directory, which is intended for distributable package data objects.

Configure `.Rbuildignore` to exclude repository-level research infrastructure that is not part of the installable package.

Configure `.gitignore` to exclude raw datasets, generated caches, local package libraries, compiled artifacts and large experimental outputs.

## 26.4. R programming conventions

Use function-oriented, modular R programming.

Prefer pure functions where practical.

Functions should receive their inputs explicitly and return well-defined outputs.

Avoid dependence on:

- Global workspace objects.
- Uncontrolled package attachment.
- Absolute machine-specific paths.
- Implicit working-directory changes.
- Hidden mutable environments.
- Undocumented global options.
- Uncontrolled random number generation.

Use:

- `snake_case` identifiers.
- Explicit package namespaces for external functions where appropriate.
- Roxygen documentation.
- Consistent input validation.
- Informative error conditions.
- Structured warnings.
- Explicit return types and documented object contracts.

Use modern R syntax, including the native pipe `|>` where it improves readability.

Do not introduce an extensive object-oriented framework unnecessarily.

Prefer S3 classes for statistical models and predictive distributions, consistent with established R statistical modelling conventions.

Use `data.table` for high-volume data processing and ordinary matrices and vectors for numerical estimation.

Be mindful that `data.table` supports mutation by reference. Avoid unintentionally modifying shared inputs, especially objects reused across pipeline targets.

Use explicit copying when necessary.

Employ consistent numerical types and avoid repeated conversions between tables, matrices and lists inside performance-critical loops.

## 26.5. Statistical object architecture

Distinguish the following conceptual objects.

### Model specification

A model specification describes the intended mathematical model before estimation.

It should contain:

- Model family.
- Inference paradigm.
- Transformation.
- Autoregressive and moving-average orders.
- Regime-specific orders.
- Fixed regime thresholds.
- Insulin feature specification.
- Innovation distribution.
- Initialization policy.
- Estimation settings.
- Prior specification, when applicable.

A model specification must be serializable, reproducible and identifiable by a stable configuration identifier.

### Fitted model

A fitted model contains:

- Its model specification.
- Estimated parameters or posterior representation.
- Estimated transformation scale.
- Training partition identifier.
- Likelihood information.
- Optimization diagnostics.
- Convergence status.
- Numerical warnings.
- Computational measurements.

The fitted model must not contain a mutable global observation history shared across individuals.

### Forecast history

A forecast history contains the individual-specific state required to construct predictions:

- Observed glucose lags.
- Transformed glucose lags.
- Innovation history.
- Insulin history.
- Segment identifier.
- Forecast origin.
- Conditional latent-state information, when applicable.

### Predictive distribution

A predictive distribution represents the model-implied future glucose distribution at a specified horizon.

Possible representations include:

- Analytical Gaussian distributions.
- Transformed Gaussian distributions.
- Student-t distributions.
- Finite mixture distributions.
- Weighted posterior predictive samples.
- Monte Carlo predictive trajectories.
- Rao–Blackwellized conditional density representations.

Do not require every predictive distribution to have the same internal numerical representation.

A predictive distribution interface should expose the operations required for evaluation.

## 26.6. Common statistical interfaces

Implement S3 generics and methods where appropriate.

The public statistical API should provide operations conceptually equivalent to:

    fit_model(specification, data, ...)
    log_likelihood(object, data, ...)
    forecast_distribution(object, history, horizons, ...)
    simulate_paths(object, history, n_paths, ...)
    predictive_mean(distribution, ...)
    predictive_median(distribution, ...)
    predictive_quantile(distribution, probs, ...)
    predictive_cdf(distribution, q, ...)
    predictive_log_density(distribution, y, ...)
    predictive_event_probability(distribution, ...)
    update_history(history, observation, ...)

Additionally, conjugate Bayesian models should support:

    sufficient_statistics(data, ...)
    update_sufficient_statistics(statistics, new_data, ...)
    posterior_from_statistics(statistics, prior, ...)
    draw_posterior(posterior, n_draws, ...)

Use established R generics such as `coef()`, `logLik()`, `predict()` and `simulate()` where their semantics naturally match the intended operation.

Avoid redefining or masking established generics unnecessarily.

Use custom generics when standard interfaces cannot represent the required probabilistic operations.

Support batch forecasting so that the experimental pipeline does not require millions of individually dispatched S3 calls when vectorized numerical computation is possible.

The statistical model classes should remain independent of the experimental orchestration system.

A model should be estimable and testable without executing `targets`.

## 26.7. Data infrastructure

Use `data.table` as the primary in-memory data manipulation library.

Use `arrow` and Apache Parquet for persistent columnar data storage.

Use DuckDB through `DBI` and `duckdb` when the dataset audit or preprocessing cannot be performed efficiently in memory.

A possible data workflow is:

    Original Metabo-Net files
        → Schema verification
        → Data provenance audit
        → Columnar conversion
        → Eligibility filtering
        → Individual-specific segmentation
        → Feature construction
        → Training/validation/test partitions
        → Statistical design matrices

Preserve original source files.

Treat intermediate datasets as generated artifacts.

Do not overwrite raw data.

Use explicit identifiers for:

- Individual.
- Source dataset.
- Recording segment.
- Timestamp.
- Official partition.
- Internal validation stage.
- Forecasting origin.

Use appropriate date-time types and investigate time-zone conventions in the original dataset.

Do not silently infer time zones when the dataset contains anonymized or shifted timestamps.

For large files:

- Avoid loading all columns unnecessarily.
- Filter eligible observations before materializing large derived tables.
- Use column projection and predicate pushdown where supported.
- Avoid partitioning Parquet files so finely that thousands of small files are generated.
- Choose partitioning strategies informed by actual query patterns.

Use standard R matrices for fitted regression designs once the required data have been selected.

Do not force all numerical calculations to operate directly on tidy tables.

## 26.8. Numerical statistical computing

Use base R and established numerical libraries before introducing compiled routines.

Recommended initial functions and tools include:

- `stats::lm.fit()` for efficient low-level linear regression.
- `stats::optim()` and `stats::nlminb()` for likelihood optimization.
- `stats::optimize()` for suitable one-dimensional profile likelihood problems.
- `crossprod()` and `tcrossprod()` for sufficient statistics.
- `qr()` for rank-aware regression.
- `chol()` and triangular solves for positive-definite systems.
- `Matrix` for structured or sparse matrix problems when justified.
- `splines` for low-dimensional distributed-lag basis construction.

Avoid explicitly computing matrix inverses when factorization-based solutions are available.

Use sufficient-statistic updates for repeated AR and SETAR estimation.

Ensure that numerical shortcuts do not conceal rank deficiency or ill-conditioning.

Use standard matrix factorizations as the numerical reference implementation.

Do not assume that normal-equation solutions remain reliable for every regression problem.

For profile likelihood, store the objective value, optimization bounds, fitted scale, convergence status and evidence of boundary solutions.

### ARMA implementation

The standard `stats::arima()` function may serve as a reference implementation for ordinary Gaussian ARMA models.

However, its `xreg` formulation models regression with ARMA errors, which differs from the specific ARMAX recursion defined in our experimental protocol.

Do not substitute one formulation for the other.

The pooled ARMAX likelihood must preserve separate innovation recursions for different individuals and discontinuous segments.

Implement a custom conditional likelihood if necessary.

### Gamma-GARMA implementation

For Gamma-AR models with q = 0, use `stats::glm()` or `stats::glm.fit()` with a Gamma family and logarithmic link as a useful reference for conditional mean estimation.

The dispersion or shape parameter must be handled consistently with the specified full Gamma likelihood.

Do not assume the default GLM dispersion estimator is necessarily the joint maximum-likelihood estimator of the Gamma shape.

For q > 0, implement the appropriate recursive conditional likelihood explicitly.

### Compiled numerical routines

Initially implement mathematical reference versions in R.

Introduce compiled implementations only after correctness is established and profiling identifies a bottleneck.

Candidate technologies:

- `Rcpp`
- `RcppArmadillo`
- `TMB`

Suitable compiled-code targets include:

- ARMA innovation recursions.
- Gamma-GARMA likelihood recursions.
- Large batches of SETAR trajectory simulations.
- Multi-horizon predictive density evaluation.
- Sequential sufficient-statistic updates.
- SMC particle likelihood calculations.

Use `TMB` if automatic differentiation substantially improves complex likelihood optimization.

Do not introduce latent-effect integration approximations merely because TMB supports them.

Any approximation must be consistent with the statistical model and documented.

Maintain tests comparing compiled implementations against their mathematical R reference implementations.

## 26.9. Bayesian computational architecture

Use custom analytical implementations for conjugate Gaussian regression and SETAR models.

Do not use MCMC when the exact posterior is available.

For the later numerical inference stages, use:

- `loo` for Pareto-smoothed importance sampling.
- `posterior` for posterior draw representations and diagnostics.
- `cmdstanr` for nonconjugate MCMC when appropriate.
- `bayesplot` for posterior and computational diagnostics.

Do not confuse ordinary PSIS-LOO with PSIS-LFO-CV.

Use the underlying importance-sampling functions from `loo` while implementing the correct expanding-window LFO posterior sequence.

The PSIS and SMC algorithms should operate on a common model likelihood interface.

Implement SMC/IBIS in a modular way that separates:

- Particle initialization.
- Incremental likelihood evaluation.
- Importance-weight normalization.
- Effective sample size.
- Resampling.
- Rejuvenation.
- Predictive integration.
- Computational diagnostics.

Do not prematurely adopt a general-purpose particle filtering framework if the static-parameter AR benchmark can be implemented more transparently using ordinary R matrices and functions.

Use exact conjugate sampling as the reference for the initial Gaussian AR(p) comparison.

When moving to nonconjugate models, evaluate whether CmdStan, custom Metropolis–Hastings, automatic differentiation or compiled numerical kernels provide the most appropriate inference architecture.

## 26.10. Experimental orchestration with targets

Use `targets` as the central experimental orchestration system.

Use `tarchetypes` where it simplifies repetitive pipeline definitions.

The pipeline must represent explicit computational dependencies.

The main `_targets.R` file should coordinate separate pipeline-definition modules rather than contain all statistical implementation code.

The pipeline should conceptually contain:

    Dataset manifest
        → Data audit
        → Eligible observations
        → Continuous segments
        → Initial training partition
        → LFO validation schedule
        → Insulin features
        → Forecast origins
        → Candidate model specifications
        → Profiled transformation scales
        → Candidate LFO estimation
        → Predictive distributions
        → Validation losses
        → Selected representatives
        → Final training fits
        → Held-out evaluation
        → Scientific reports

Use dynamic branching over independent experimental configurations.

Appropriate branching dimensions include:

- Model family.
- Transformation.
- AR order.
- MA order.
- Regime-specific orders.
- Insulin specification.
- Inference algorithm.
- Independent simulation seeds.
- Computational benchmark settings.

Do not unnecessarily branch over individual five-minute observations.

Avoid generating millions of extremely small pipeline targets.

Use meaningful computational batches, with sequential updates occurring inside a branch when their mathematical structure requires ordered execution.

For example, one Gaussian AR candidate branch may internally process its entire expanding LFO sequence using cumulative sufficient statistics.

The same principle applies to PSIS and SMC: sequential posterior updates should occur within the corresponding ordered branch.

Cache and reuse:

- Eligible datasets.
- Segmentation results.
- Lagged feature matrices.
- Velocity assignments.
- Insulin convolution features.
- Validation schedules.
- Sufficient statistics.
- Profiled softplus scales.
- Candidate-level scores.

Ensure that changes to mathematical package implementations, configuration files or dataset manifests invalidate the relevant cached targets.

Explicitly track local package source changes or the corresponding build identifier. Do not assume that modifying an installed internal package necessarily invalidates every dependent experimental target.

Use file targets for generated Parquet files, serialized fitted models and other large external artifacts.

Avoid storing redundant complete predictive trajectory arrays in the target cache when sufficient summaries can be retained instead.

The pipeline must allow:

- Selective execution.
- Restarting interrupted experiments.
- Inspecting dependency graphs.
- Identifying outdated targets.
- Inspecting failed branches.
- Reusing valid completed computations.

## 26.11. Parallel computing

Use `crew` for parallel execution of independent targets.

Start with local parallel workers.

Only introduce distributed or HPC execution if the measured computational workload requires it.

Parallelize primarily across independent model configurations rather than across individual observations.

Within an individual configuration, preserve the temporal order of:

- Innovation recursions.
- LFO updates.
- Kalman filtering.
- HMM filtering.
- PSIS posterior sequences.
- SMC posterior sequences.

Avoid nested uncontrolled parallelism.

Coordinate worker counts with:

- Available CPU cores.
- Available RAM.
- BLAS threads.
- DuckDB threads.
- data.table threads.
- MCMC chain parallelism.
- Compiled-code thread counts.

A model-selection run must not accidentally allocate all available cores independently to each worker.

Use reproducible random-number streams.

For standalone parallel simulation, use an appropriate parallel RNG strategy, such as L'Ecuyer-CMRG.

Within `targets`, respect its reproducible target-specific seeding mechanism.

Do not assign seeds solely according to worker number or execution order.

When common random numbers are required across candidate configurations, construct them explicitly and reproducibly.

Changing the number of parallel workers should not materially change the intended experimental random-number assignments.

## 26.12. Configuration management

Use version-controlled YAML configuration files.

Read them through a suitable established package, such as `yaml`.

Separate configurations into:

- Dataset and inclusion criteria.
- Classical model search spaces.
- Bayesian model specifications.
- Validation schedules.
- Forecasting settings.
- Predictive metrics.
- Computational resources.

Validate configuration values before starting experiments.

Do not distribute experimental constants across unrelated R source files.

Provide named execution profiles, initially:

- `smoke`: synthetic data and minimal configurations.
- `development`: small controlled real-data subsets.
- `benchmark`: computational comparison experiments.
- `full`: complete approved validation experiments.
- `final_test`: explicitly authorized held-out evaluation.

The `full` profile must not automatically execute final held-out test evaluation.

The official test pipeline should be separately gated and require an explicit execution command.

Every final evaluation must record the immutable selected-model configuration and training-data manifest on which it depends.

Changing a test score must never influence candidate generation or validation selection.

## 26.13. Predictive distributions and scoring

Use `distributional` where its distribution representations are compatible with our mathematical models.

Do not force custom nonlinear predictive distributions into unsupported standard distribution objects.

Implement specialized S3 predictive representations for weighted mixtures, transformed distributions and Rao–Blackwellized density approximations when required.

Use `scoringRules` as a reference for supported proper scoring rules.

Implement project-specific metrics explicitly where necessary:

- Mean Error.
- MAE.
- MSE.
- Original gMSE.
- Relative loss against persistence.
- Horizon aggregation.
- Micro- and macro-averaging.
- Regime occupancy.
- Mean regime duration.
- Median regime duration.

Use vectorized predictive density and CDF calculations.

Perform numerical mixture calculations in log space where appropriate.

Do not use density estimates that contradict the probability model merely because a convenient package interface exists.

## 26.14. Automated testing

Use `testthat`, edition 3.

Use `withr` for temporary configuration changes and controlled local environments.

Tests must distinguish:

- Unit tests.
- Mathematical correctness tests.
- Numerical equivalence tests.
- Statistical simulation tests.
- Integration tests.
- Data-leakage tests.
- Computational benchmarks.

The ordinary test suite must not require downloading Metabo-Net.

Use small synthetic fixtures that reproduce the relevant data structure and statistical dependencies.

Statistical simulation tests should use documented seeds and reasonable numerical tolerances.

Do not require a stochastic estimator to reproduce an arbitrary point value exactly.

Numerical equivalence tests should compare against independently derived formulas or trusted implementations under identical assumptions.

Test both batch and sequential inference.

Test analytical and simulation-based forecasts.

Test R and compiled implementations against one another.

Run package checks using standard R package development tools.

Expected development commands include:

    Rscript -e 'devtools::document()'
    Rscript -e 'devtools::test()'
    Rscript -e 'devtools::check()'

Run the synthetic experimental pipeline independently of the real dataset.

The code must be capable of passing its core tests before any large experiment is executed.

## 26.15. Performance benchmarking

Use:

- `bench` for controlled runtime and allocation benchmarks.
- `profvis` and `Rprof` for profiling.
- Operating-system or process-level monitoring for peak resident memory.

Distinguish R allocation measurements from actual peak process memory.

Measure the cost of:

- Data loading.
- Data preprocessing.
- Feature construction.
- Likelihood evaluation.
- Profile likelihood.
- Parameter estimation.
- LFO updates.
- Predictive simulation.
- Predictive density evaluation.
- Metric aggregation.
- PSIS posterior refreshes.
- SMC rejuvenation.

Separate cold-start costs, compilation costs and steady-state execution costs.

Record CPU and memory configurations.

Benchmark the effect of increasing:

- Number of observations.
- Number of individuals.
- Number of candidate orders.
- Number of forecast origins.
- Number of simulated trajectories.
- Number of posterior samples or particles.
- Number of parallel workers.

Use benchmark results to justify compiled implementations, computational batching and validation strides.

## 26.16. Research documentation and reporting

Use Quarto for reproducible research reports.

Keep exploratory and presentation code separate from statistical model implementation.

Create reports for:

1. Dataset audit.
2. Classical model validation.
3. Velocity-regime analysis.
4. Bayesian conjugate inference.
5. PSIS versus SMC computational benchmarks.
6. Final held-out predictive performance.

Use `ggplot2` for publication-quality visualization.

Use `patchwork` when combining related figures.

Export figures in suitable vector formats, such as PDF or SVG, when appropriate for academic documents.

Produce machine-readable result tables in addition to formatted scientific tables.

Quarto reports should consume completed experimental artifacts from the pipeline.

They must not independently refit models or initiate hidden expensive experiments merely because a report is rendered.

Use BibTeX references for methodological citations.

Document mathematical model specifications using LaTeX-compatible notation.

If a package reference website is useful, introduce `pkgdown` after the internal statistical API has stabilized.

## 26.17. Code quality and continuous integration

Use a consistent R formatting standard.

Prefer Air for modern automated R formatting.

Use `lintr` for static analysis where appropriate.

Configure formatting and linting so they do not conflict.

Use GitHub Actions and `r-lib/actions` for continuous integration if the repository is hosted on GitHub.

Continuous integration should verify:

- Dependency restoration or installation.
- Package installation.
- Documentation consistency.
- Unit tests.
- Mathematical tests.
- Package checks.
- Synthetic-data pipeline smoke tests.
- Formatting and linting.

Do not run the complete Metabo-Net experiments in ordinary continuous integration.

Do not require confidential credentials or restricted dataset access to execute the test suite.

Treat test failures as implementation defects to investigate rather than bypass.

## 26.18. Command-line workflow

Provide simple documented entry points for all major research activities.

The intended workflow should be approximately:

    Rscript -e 'renv::restore()'
    Rscript -e 'devtools::test()'
    Rscript scripts/audit-data.R
    Rscript scripts/run-classical.R
    Rscript scripts/run-benchmarks.R
    Rscript scripts/render-reports.R

The scripts should be thin orchestration wrappers around the package and the `targets` pipeline.

Do not duplicate model implementations inside scripts.

Support selective target execution through commands equivalent to:

    targets::tar_make(names = "sample_audit")
    targets::tar_make(names = "classical_ar_results")

These target names are illustrative and should correspond to the actual pipeline definitions.

Provide commands to inspect:

- Pipeline dependencies.
- Outdated targets.
- Failed branches.
- Cached results.
- Experiment metadata.

Final held-out testing must use a separate explicit command.

## 26.19. Initial implementation priorities

The initial dependency set should be limited to packages required for:

- Package development.
- Data acquisition and auditing.
- Efficient preprocessing.
- Classical Gaussian regression.
- Predictive transformations.
- Forecast evaluation.
- Automated tests.
- Reproducible orchestration.

Initially prioritize:

- `usethis`
- `devtools`
- `roxygen2`
- `renv`
- `pak`
- `testthat`
- `withr`
- `data.table`
- `arrow`
- `yaml`
- `targets`
- `tarchetypes`
- `ggplot2`
- `bench`

Add `duckdb`, `crew` and other scaling dependencies when the sample audit or early computational benchmarks justify them.

Defer `cmdstanr`, `TMB`, `RcppArmadillo` and advanced Bayesian dependencies until their corresponding stages.

The first implementation session should establish:

1. The internal R package.
2. The reproducible project environment.
3. The initial `targets` pipeline.
4. The experiment configuration system.
5. The dataset audit interface.
6. Synthetic longitudinal data fixtures.
7. Initial data-processing tests.
8. Documentation of the statistical research protocol.

Do not create empty placeholder implementations for every future model.

Do not implement advanced Bayesian models before the classical infrastructure has been verified.

Do not change the mathematical experimental protocol merely to accommodate an existing R package.

The objective is to build a transparent, computationally efficient and extensible statistical research implementation in R.

---

# 27. Common model interfaces

Design shared interfaces so models can be compared through the same evaluation pipeline.

A model interface should support operations conceptually equivalent to:

- fit
- log_likelihood
- predict_distribution
- predict_mean
- predict_quantiles
- predict_log_density
- predict_event_probability
- simulate_paths
- update_history

Conjugate models should additionally support exact sufficient-statistic updates during cross-validation.

Distinguish:

- Static model parameters.
- Fitted posterior distributions.
- Individual-specific observation histories.
- Innovation states.
- Latent states.
- Model structural configurations.
- Forecasting scenarios.

Do not couple the metric implementation to a particular model class.

Model selection, predictive evaluation and result aggregation should use model-independent interfaces.

Use explicit types or data structures for forecasting origins, valid trajectories, predictive distributions and model configurations.

---

# 28. Computational efficiency requirements

The eligible Metabo-Net sample may still be very large.

Do not begin by running the complete Cartesian product of every model family, order, transformation, insulin specification and validation origin.

First perform representative computational benchmarks.

Exploit:

- Vectorized numerical operations.
- Efficient columnar data formats.
- Cached lagged design matrices.
- Cached insulin features.
- Cached regime assignments.
- Shared sufficient statistics.
- Incremental linear regression calculations.
- Reuse of common-order SETAR configurations.
- Analytical forecasts where possible.
- Batched Monte Carlo predictions.
- Reuse of simulated trajectories across horizons.
- Parallel evaluation of independent model configurations.
- Checkpointing and resumable experiment execution.

Avoid materializing unnecessary copies of the complete dataset.

Measure wall-clock time and peak memory.

Profile actual bottlenecks before introducing complex optimizations.

Report the estimated number of model configurations, estimation stages, forecast origins and simulated trajectories before running large experiments.

Make expensive experiments explicitly configurable.

Do not automatically launch the complete Bayesian experimental grid.

Use small synthetic and real-data development subsets for testing.

Ensure that parallel execution does not silently oversubscribe CPU threads through nested BLAS parallelism.

---

# 29. Numerical correctness and testing

Create automated tests for at least the following.

## Data processing

- Correct sorting and grouping by individual.
- Duplicate timestamp detection.
- Recording-gap detection.
- Correct lag construction.
- No lags across individuals.
- No lags across discontinuous segments.
- Correct missing insulin handling.
- Correct preservation of official train/test membership.
- Forecast-origin eligibility.
- No future-data leakage.

## Transformations

- Forward and inverse consistency.
- Strict positivity of log and softplus inverse-transformed predictions.
- Correct Jacobians.
- Stable behavior for extreme inputs.
- Consistency of transformed and original-scale densities.
- Correct profile likelihood calculation.

## Velocity regimes

- Correct calculation of the 15-minute glucose velocity.
- Correct threshold boundary behavior.
- Correct regime indexing.
- Correct search-space size of 192 distinct-order configurations.
- Correct handling of common-order configurations.
- Correct episode detection.
- No regime episodes spanning recording gaps.

## Statistical estimation

- Gaussian AR coefficient recovery from synthetic data.
- Agreement between conditional likelihood and OLS where applicable.
- Agreement with trusted ARMA implementations under matching assumptions.
- Gamma likelihood and gradient checks.
- SETAR parameter recovery from synthetic trajectories.
- Numerical optimization convergence diagnostics.
- Agreement between batch and sequential sufficient statistics.
- Agreement between batch and sequential conjugate posteriors.

## Forecasting

- Analytical versus simulated Gaussian forecasts.
- Correct forecast horizons.
- Correct insulin forecast scenarios.
- No use of actual future boluses.
- Correct recursive regime reassignment.
- Consistent static parameter draws within Bayesian trajectories.
- Correct original-scale predictive means where available.
- Numerically stable predictive log-density calculation.

## Metrics

- Mean Error.
- MAE.
- MSE.
- Original gMSE, once verified.
- NLPD.
- Predictive interval coverage.
- Mean predictive interval width.
- PIT.
- Brier scores.
- Relative loss against persistence.
- Micro- and macro-averaging.
- Horizon aggregation.

Include synthetic-data smoke tests running the complete pipeline from data preparation through model selection and evaluation.

---

# 30. Reproducibility and experiment outputs

Every experimental run should record:

- Dataset version.
- Source file identifiers or checksums.
- Inclusion criteria.
- Data partition specification.
- Model family.
- Structural orders.
- Transformation.
- Profiled softplus scale.
- Insulin specification.
- Parameter estimates or posterior configuration.
- Forecasting stride.
- Random seed.
- Number of simulations.
- Software version.
- Dependency versions.
- Optimization settings.
- Convergence diagnostics.
- Execution time.
- Peak memory.
- Failure conditions.

Store structured results in reusable formats such as Parquet, CSV or JSON.

Do not rely exclusively on console output or figures.

Create result tables containing at least:

- Model identifier.
- Inference paradigm.
- Transformation.
- Insulin feature specification.
- AR and MA orders.
- Regime-specific orders where applicable.
- Forecasting horizon.
- Number of eligible forecasts.
- NLPD.
- Relative NLPD.
- ME.
- MAE.
- MSE.
- gMSE.
- Relative point-prediction losses.
- PICP.
- MPIW.
- Hypoglycemia Brier score.
- Hyperglycemia Brier score.
- Runtime.

For SETAR and MS-AR, provide separate regime diagnostic tables.

Produce publication-quality figures when sufficient results exist, including:

- Dataset inclusion flow.
- Recording-length distributions.
- Glucose and velocity distributions.
- Regime occupancy.
- Regime duration distributions.
- Representative predictive trajectories.
- Predictive uncertainty bands.
- PIT histograms.
- Horizon-specific predictive score comparisons.
- Computational cost comparisons.

---

# 31. Implementation stages

Follow the sequence below.

## Stage 0 — Repository inspection and research documentation

Inspect the repository, available data files, dependencies and computing environment.

Create or update:

- Experimental protocol.
- Mathematical model specifications.
- Dataset documentation.
- Methodology decision log.
- Implementation roadmap.
- Persistent coding-agent instructions.

Identify any conflicts between existing code and this protocol.

## Stage 1 — Dataset acquisition and audit

Obtain or locate the publicly available Metabo-Net files.

Verify schema and provenance.

Implement reproducible inclusion criteria, chronological trajectory segmentation and official partition handling.

Generate the sample audit.

Do not estimate final model structures yet.

## Stage 2 — Core infrastructure

Implement:

- Common data representations.
- Lag construction.
- Forecast-origin construction.
- Identity, log and softplus transformations.
- Predictive distribution interfaces.
- Evaluation metrics.
- Persistence.
- Linear extrapolation.
- Synthetic-data generators.
- Initial test suite.

## Stage 3 — Classical AR and ARX

Implement conditional Gaussian maximum likelihood.

Implement profile-likelihood softplus scale estimation.

Implement exact analytical forecasts where applicable.

Implement initial expanding-window LFO-CV.

Benchmark insulin activity kernels and basis-expanded distributed-lag features.

Validate all calculations on synthetic data.

Run controlled computational experiments before expanding to the full dataset.

## Stage 4 — Classical ARMA and Gamma-GARMA

Implement moving-average innovation recursions.

Implement classical Gaussian ARMA/X and transformed alternatives.

Implement Gamma-GARMA/X.

Validate likelihoods, predictions and numerical optimization.

Compare computational costs against AR/X.

## Stage 5 — Classical velocity-SETAR

Implement fixed velocity regimes.

Compare common and distinct autoregressive orders.

Use the restricted 192-configuration search.

Exploit regime-specific regression sufficient statistics.

Generate occupancy and duration diagnostics.

Evaluate Gaussian, log and softplus variants.

## Stage 6 — Conjugate Bayesian models

Implement Gaussian and softplus AR/X.

Implement Gaussian and softplus velocity-SETAR/X.

Validate exact posterior calculations and predictions.

Compare classical and Bayesian predictive distributions.

## Stage 7 — PSIS and SMC benchmark

Restrict the initial computational comparison to Gaussian AR(p).

Compare both methods against conjugate inference.

Measure computational cost, approximation accuracy and selected-order agreement.

## Stage 8 — Remaining Bayesian models

Extend validated numerical inference to the remaining nonconjugate and latent-state model classes.

Finalize their mathematical specifications before implementation.

## Stage 9 — Final held-out evaluation

Freeze all selected configurations.

Fit using the complete eligible training set.

Evaluate the untouched official test set.

Generate final results, tables and figures.

---

# 32. Fixed decisions versus outstanding decisions

The following decisions must be treated as fixed:

- Public Metabo-Net data.
- Native five-minute CGM frequency.
- Recorded rapid-acting bolus insulin.
- Common parameters across individuals.
- Forecasting horizons of 15, 30, 45 and 60 minutes.
- One fitted process across all horizons.
- Likelihood-based parameter estimation.
- NLPD-based primary model selection.
- Equal horizon weighting.
- Persistence as the relative-loss reference.
- Linear extrapolation as an additional baseline.
- No future insulin administrations assumed.
- No online parameter learning during final evaluation.
- No forgetting factors.
- Log and softplus transformations in classical models.
- Softplus transformations in Bayesian Gaussian models.
- No Bayesian log-Gaussian models.
- Profile-likelihood softplus scale selection on initial training data.
- Frozen softplus scales throughout LFO-CV and testing.
- Velocity-SETAR only.
- Velocity thresholds of ±2 mg/dL/min.
- Fixed velocity window k = 3.
- SETAR orders p1 ∈ {1,...,12}, p2,p3 ∈ {1,...,4}.
- Both common-order and distinct-order SETAR.
- Exact conjugate Bayesian models before numerical Bayesian inference.
- PSIS versus SMC benchmark restricted initially to Gaussian AR(p).
- Regime occupancy, mean duration and median duration reporting.

The following remain configurable or require empirical or methodological investigation:

- Actual eligible sample size.
- Exact initial training proportion, at least 50%.
- Exact validation stride and pooled LFO schedule.
- Non-threshold maximum AR and MA orders.
- Insulin activity kernel.
- Insulin action duration.
- Distributed-lag basis specification.
- Minimum regime sample sizes.
- Stability and invertibility constraints.
- Softplus optimization interval.
- Bayesian prior hyperparameters.
- Monte Carlo sample sizes.
- PSIS diagnostics and refresh policy.
- SMC rejuvenation and resampling settings.
- Primary micro- versus macro-aggregation.
- Exact implementation of the published gMSE function.
- Detailed future SETARMA, TVAR and MS-AR specifications.

Do not silently transform outstanding methodological decisions into fixed assumptions.

For choices that do not fundamentally alter the research design, implement documented configurable defaults and report them.

For decisions that materially change the statistical estimand, model definition or experimental protocol, explain the alternatives and identify the issue before proceeding.

---

# 32. Fixed decisions versus outstanding decisions

The following decisions must be treated as fixed:

- Public Metabo-Net data.
- Native five-minute CGM frequency.
- Recorded rapid-acting bolus insulin.
- Common parameters across individuals.
- Forecasting horizons of 15, 30, 45 and 60 minutes.
- One fitted process across all horizons.
- Likelihood-based parameter estimation.
- NLPD-based primary model selection.
- Equal horizon weighting.
- Persistence as the relative-loss reference.
- Linear extrapolation as an additional baseline.
- No future insulin administrations assumed.
- No online parameter learning during final evaluation.
- No forgetting factors.
- Log and softplus transformations in classical models.
- Softplus transformations in Bayesian Gaussian models.
- No Bayesian log-Gaussian models.
- Profile-likelihood softplus scale selection on initial training data.
- Frozen softplus scales throughout LFO-CV and testing.
- Velocity-SETAR only.
- Velocity thresholds of ±2 mg/dL/min.
- Fixed velocity window k = 3.
- SETAR orders p1 ∈ {1,...,12}, p2,p3 ∈ {1,...,4}.
- Both common-order and distinct-order SETAR.
- Exact conjugate Bayesian models before numerical Bayesian inference.
- PSIS versus SMC benchmark restricted initially to Gaussian AR(p).
- Regime occupancy, mean duration and median duration reporting.

The following remain configurable or require empirical or methodological investigation:

- Actual eligible sample size.
- Exact initial training proportion, at least 50%.
- Exact validation stride and pooled LFO schedule.
- Non-threshold maximum AR and MA orders.
- Insulin activity kernel.
- Insulin action duration.
- Distributed-lag basis specification.
- Minimum regime sample sizes.
- Stability and invertibility constraints.
- Softplus optimization interval.
- Bayesian prior hyperparameters.
- Monte Carlo sample sizes.
- PSIS diagnostics and refresh policy.
- SMC rejuvenation and resampling settings.
- Primary micro- versus macro-aggregation.
- Exact implementation of the published gMSE function.
- Detailed future SETARMA, TVAR and MS-AR specifications.

Do not silently transform outstanding methodological decisions into fixed assumptions.

For choices that do not fundamentally alter the research design, implement documented configurable defaults and report them.

For decisions that materially change the statistical estimand, model definition or experimental protocol, explain the alternatives and identify the issue before proceeding.

---

# 33. Immediate task

Begin with the classical research infrastructure.

For the first implementation session:

1. Inspect the current repository and computing environment.
2. Establish a reproducible project architecture.
3. Save the experimental protocol in the repository.
4. Create an implementation roadmap and methodology decision log.
5. Implement or begin implementing the dataset audit.
6. Establish the common data-processing and forecasting-origin interfaces.
7. Create synthetic-data tests for these interfaces.
8. Identify the exact next tasks required to implement classical AR/X.
9. Report concrete results from the work completed.

Do not run large model-selection experiments before auditing the sample.

Do not implement all Bayesian models during this initial session.

Do not prematurely optimize performance without profiling.

If a required external source, dataset, dependency or methodological reference is unavailable, document the blocker and continue with independent tasks that can be completed correctly.

At the end of each implementation session, report:

- Files created or modified.
- Mathematical specifications implemented.
- Commands executed.
- Tests performed and their results.
- Any numerical or methodological issues.
- Decisions made without explicit research guidance.
- Computational measurements obtained.
- Remaining work.
- The recommended next implementation step.

Never claim that an experiment was executed unless it actually was.

Never invent empirical results.

Maintain a rigorous distinction between proposed methods, implemented methods and empirically validated methods.

Begin by inspecting the repository and carrying out the initial implementation tasks. Use GPT 6.0 Luna, GPT 6.1 Terra and 6.2 Sol, with reasonable effort settings, when necessary.
