# ReplaceBG Cohort v2 — Stage D: Bayesian AR-HMM (MS-AR)

This is the historical Stage D pilot. The five-regime increment has
configured candidates and partial results. Its wall time led to its
exclusion from active benchmarking and selection. The next benchmark
covers no-bolus MS-AR with two to four regimes and requires stronger
posterior diagnostics. See the [benchmark plan](ms-ar-benchmark-plan.md).

## 1. Protocol & Architecture

- **Frozen Cohort:** `replacebg_v2_p16_21d` (`P = 16` open-loop participants, `21` days each: `14` days Stage-1 initial training + `7` days expanding-prefix validation; `block_steps = 144`, `stride_steps = 3`, `14` LFO stages, `8,808` validation origins, `Micro`-only aggregation).
- **Candidate Grid (`72` models):** No external regressor (`bolus_spline = FALSE`), AR order $p \in \{1, \ldots, 12\}$, latent regimes $K \in \{2, 3, 4\}$, and working scales `identity` (`AR-HMM(p,K)`) and `softplus` (`Softplus-AR-HMM(p,K)`), reusing the frozen Stage-A causal Softplus scales from `outputs/replacebg-v2-classical/ar_profiles.csv`.
- **GPU Inference & PSIS-LFO-CV:**
  - `greta 0.6.0` + TensorFlow GPU `2.22.0` + TensorFlow Probability `0.25.0` (`inst/python/ar_hmm_greta.py`, `R/model-bayesian-arhmm.R`) with exact segmented log-semiring associative prefix scan (`tfp.math.scan_associative`), thin scaled QR orthogonalization of AR lags, ordered regime innovation SDs ($\sigma_1 < \cdots < \sigma_K$), identifiable sticky off-diagonal transition logits $P_{\text{off}}$ and initial logits $\pi_0$, XLA L-BFGS MAP, 4-wide central-difference dense Hessian eigendecomposition preconditioning, and XLA-compiled HMC (`4` chains × `200` burn-in + `250` post-warmup draws, `10` leapfrog steps, `DualAveragingStepSizeAdaptation`).
  - Per-stage GPU subprocess isolation (`scripts/fit-single-arhmm-stage.R`) capped at `1,350 MiB` logical TF VRAM per worker so XLA host RAM and GPU VRAM are reclaimed after every refit (`0 MiB` new swap).
  - Exact `float64` segmented forward filtering (`cpp_arhmm_filter_fp64`) and covariance-preserving IMM multi-horizon Rao–Blackwellized scoring (`cpp_arhmm_forecast_score_batch`) implemented in C++17 with AVX2/FMA3 + GLIBC `libmvec` (`src/arhmm_kernel.cpp`), coupled with chain-aware `loo::psis(..., r_eff)` (`k_threshold = 0.7`, `R/inference-psis-arhmm.R`).

## 2. Execution Integrity & Diagnostics

- **Eligibility:** `72 / 72` candidate models completed and eligible (`0` failures; `1,022` stage diagnostic rows across `72` models).
- **Runtime & Memory:** Cumulative single-model wall time `114,394.6s` (`31.78` model-hours across concurrent GPU workers; median `1,469.0s`/model, max `3,422.5s`/model); worker peak RSS median `985 MiB` (max `2,291 MiB`); `0 MiB` new swap under isolated GPU stage subprocesses.
- **PSIS & HMC Diagnostics:**
  - Total PSIS refits: `596` (median `8.0`/model, range `[3, 20]` — note the first 1-worker checkpoint recorded recycled RSS rows prior to the scalar RSS fix; all subsequent checkpoints record `<= 14` stages).
  - Chain mixing: median of per-model `median_rhat = 1.6357` (range `[1.4347, 1.8866]`, `max_rhat = 3.9078`), median `median_bulk_ess = 6.8` (min `4.5`), total divergent transitions `500` across all `72` models × `14` stages. These diagnostics limit confidence in posterior inference and motivate the follow-up checks.

## 3. Micro Selection Results by $(K, \text{Transformation})$

| Regimes $K$ | Scale | Best Model | $p$ | NLPD | $\Delta$NLPD | MSE | gMSE | MAE | PICP 80% | PICP 95% |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **4** | `softplus` | **`Softplus-AR-HMM(9,4)`** | 9 | **4.3237** | **-0.2814** | **547.29** | **741.06** | **15.71** | 0.8709 | 0.9658 |
| 4 | `identity` | `AR-HMM(2,4)` | 2 | 4.3284 | -0.2767 | 551.83 | 745.54 | 15.76 | 0.8667 | 0.9652 |
| 3 | `softplus` | `Softplus-AR-HMM(10,3)` | 10 | 4.3310 | -0.2741 | 563.33 | 769.21 | 15.87 | 0.8672 | 0.9644 |
| 3 | `identity` | `AR-HMM(9,3)` | 9 | 4.3348 | -0.2703 | 572.69 | 777.05 | 15.91 | 0.8676 | 0.9644 |
| 2 | `softplus` | `Softplus-AR-HMM(9,2)` | 9 | 4.3757 | -0.2294 | 573.09 | 777.45 | 15.99 | 0.8751 | 0.9648 |
| 2 | `identity` | `AR-HMM(10,2)` | 10 | 4.3771 | -0.2281 | 590.83 | 794.03 | 16.16 | 0.8712 | 0.9624 |

### Best Model (`Softplus-AR-HMM(9,4)`) by Horizon

| Horizon | NLPD | $\Delta$NLPD | MSE | gMSE | MAE | PICP 80% | PICP 95% |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **15 min** (`3` steps) | 3.5754 | -0.4161 | 109.54 | 130.48 | 7.07 | 0.8426 | 0.9612 |
| **30 min** (`6` steps) | 4.2477 | -0.2956 | 358.86 | 456.37 | 13.33 | 0.8766 | 0.9645 |
| **45 min** (`9` steps) | 4.6173 | -0.2261 | 682.60 | 915.74 | 18.84 | 0.8811 | 0.9681 |
| **60 min** (`12` steps) | 4.8544 | -0.1879 | 1038.17 | 1461.62 | 23.61 | 0.8833 | 0.9693 |

## 4. Cross-Family Comparison (`replacebg_v2_p16_21d`, Micro)

| Stage / Family | Best Model | Scale | NLPD | $\Delta$NLPD | MSE | gMSE | MAE | PICP 80% | PICP 95% |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Baseline | `persistence` | `identity` | 4.6051 | 0.0000 | 758.33 | 975.41 | 18.60 | 0.8351 | 0.9348 |
| Stage A (AR/X) | `Softplus-AR(8)` | `softplus` | 4.4430 | -0.1621 | 567.24 | 771.34 | 16.17 | 0.8394 | 0.9380 |
| Stage B (ARMA/X) | `Softplus-ARMA(2,2)` | `softplus` | 4.4429 | -0.1622 | 567.38 | 771.28 | 16.17 | 0.8388 | 0.9378 |
| Stage B2 (ARIMA $d=1$) | `Softplus-ARIMAX(12,1,0)` | `softplus` | 4.4912 | -0.1139 | 629.15 | 787.13 | 16.63 | 0.8409 | 0.9357 |
| Stage C (SETAR/X $\pm 1$) | `SETAR(3,4)` | `identity` | 4.4501 | -0.1550 | 561.36 | 765.70 | 16.09 | 0.8547 | 0.9557 |
| **Stage D (Bayesian AR-HMM)** | **`Softplus-AR-HMM(9,4)`** | **`softplus`** | **4.3237** | **-0.2814** | **547.29** | **741.06** | **15.71** | **0.8709** | **0.9658** |

Softplus-AR-HMM(9,4) recorded a micro NLPD 0.1192 lower than
Softplus-ARMA(2,2) on this shared validation cohort. Its MSE, gMSE and
MAE were also the lowest in the table. These are descriptive pilot
scores. The divergence count, chain mixing and low ESS limit confidence
in the posterior and motivate the new benchmark.
