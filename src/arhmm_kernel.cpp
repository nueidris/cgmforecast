#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include <cpp11.hpp>

// Declare GLIBC libmvec SIMD vector math functions so -O3 -march=alderlake
// auto-vectorizes transcendental loops with AVX2 (4x double).
#if defined(__GNUC__) && defined(__x86_64__)
extern "C" {
__attribute__((__simd__("notinbranch"))) double exp(double);
__attribute__((__simd__("notinbranch"))) double log(double);
__attribute__((__simd__("notinbranch"))) double log1p(double);
__attribute__((__simd__("notinbranch"))) double erfc(double);
}
#endif

namespace {

constexpr double kInvSqrt2Pi = 0.39894228040143267794;
constexpr double kLogSqrt2Pi = 0.91893853320467274178;
constexpr double kInvSqrt2 = 0.70710678118654752440;
constexpr int kMaxK = 8;
constexpr int kMaxP = 16;

// 16-point probabilists' Gauss-Hermite nodes and weights for Z ~ N(0, 1).
constexpr int kGhCount = 16;
constexpr double kGhNodes[kGhCount] = {
    -6.630878198393118,  -5.4722257059493433, -4.4929553025200111,
    -3.6008736241715482, -2.7602450476306988, -1.9519803457163327,
    -1.1638291005549624, -0.38676060450055605, 0.38676060450056049,
     1.1638291005549686,  1.9519803457163363,  2.7602450476306997,
     3.6008736241715491,  4.492955302520012,   5.4722257059493433,
     6.6308781983931286
};
constexpr double kGhWeights[kGhCount] = {
    1.4978147231618878e-10, 1.3094732162868078e-07, 1.5300032162487381e-05,
    0.00052598492657390621, 0.0072669376011846578,  0.04728475235401354,
    0.15833837275095047,    0.28656852123801346,    0.28656852123801096,
    0.15833837275094928,    0.047284752354014463,   0.007266937601184833,
    0.00052598492657391391, 1.5300032162487421e-05, 1.3094732162868404e-07,
    1.4978147231618485e-10
};

inline double softplus_inv_scalar(double z, double scale) {
  const double abs_ratio = -std::abs(z) / scale;
  const double corr = (abs_ratio < -37.0)
                          ? std::exp(std::log(scale) + abs_ratio)
                          : (scale * std::log1p(std::exp(abs_ratio)));
  return (z > 0.0 ? z : 0.0) + corr;
}

inline double glucose_transition_scalar(double distance, double width) {
  double u = distance / width;
  if (u <= 0.0) return 0.0;
  if (u >= 1.0) return 1.0;
  const double x = 2.0 * (u < 1.0 - u ? u : 1.0 - u);
  const double lower = x * x * x * (1.0 - 0.5 * x);
  return u <= 0.5 ? lower : (1.0 - lower);
}

inline double glucose_squared_error_scalar(double observed, double error) {
  const double low = glucose_transition_scalar(85.0 - observed, 30.0) *
                     glucose_transition_scalar(error, 10.0);
  const double high = glucose_transition_scalar(observed - 155.0, 100.0) *
                      glucose_transition_scalar(-error, 20.0);
  return (1.0 + 1.5 * low + high) * error * error;
}

void score_mixture_components(
    int n_comp,
    const double* mu,
    const double* sd,
    const double* w,
    bool is_softplus,
    double scale,
    bool has_obs,
    double y_obs,
    double z_obs,
    double obs_jac,
    double z70,
    double z180,
    int n_probs,
    const double* probs,
    const double* qprobs,
    double& out_mean,
    double& out_nlpd,
    double& out_pit,
    double& out_low,
    double& out_high,
    double* out_quants) {
  // 1) Point forecast mean on original glucose scale
  double mean_acc = 0.0;
  if (!is_softplus) {
    for (int c = 0; c < n_comp; ++c) {
      mean_acc += w[c] * mu[c];
    }
  } else {
    for (int q = 0; q < kGhCount; ++q) {
      const double node = kGhNodes[q];
      const double wq = kGhWeights[q];
      double q_acc = 0.0;
      for (int c = 0; c < n_comp; ++c) {
        const double z = mu[c] + sd[c] * node;
        const double pos = z > 0.0 ? z : 0.0;
        const double neg_abs_r = -(z >= 0.0 ? z : -z) / scale;
        const double y_gh = pos + scale * std::log1p(std::exp(neg_abs_r));
        q_acc += w[c] * y_gh;
      }
      mean_acc += wq * q_acc;
    }
  }
  out_mean = mean_acc;

  if (!has_obs) {
    return;
  }

  // 2) Vectorizable pass for PIT, p_low, p_high, and max shifted log-density
  double pit_acc = 0.0;
  double low_acc = 0.0;
  double high_acc = 0.0;
  double max_log_term = -INFINITY;

  for (int c = 0; c < n_comp; ++c) {
    const double wc = w[c];
    if (wc <= 0.0) continue;
    const double inv_sd = 1.0 / sd[c];
    const double inv_sd_rt2 = inv_sd * kInvSqrt2;

    const double dz = (z_obs - mu[c]) * inv_sd;
    const double lt = std::log(wc) - kLogSqrt2Pi - std::log(sd[c]) - 0.5 * dz * dz;
    if (lt > max_log_term) max_log_term = lt;

    pit_acc += wc * 0.5 * std::erfc(-(z_obs - mu[c]) * inv_sd_rt2);
    low_acc += wc * 0.5 * std::erfc(-(z70 - mu[c]) * inv_sd_rt2);
    high_acc += wc * 0.5 * std::erfc((z180 - mu[c]) * inv_sd_rt2);
  }

  double sum_exp = 0.0;
  for (int c = 0; c < n_comp; ++c) {
    const double wc = w[c];
    if (wc <= 0.0) continue;
    const double dz = (z_obs - mu[c]) * (1.0 / sd[c]);
    const double lt = std::log(wc) - kLogSqrt2Pi - std::log(sd[c]) - 0.5 * dz * dz;
    sum_exp += std::exp(lt - max_log_term);
  }
  out_nlpd = -(obs_jac + max_log_term + std::log(sum_exp));
  out_pit = pit_acc;
  out_low = low_acc;
  out_high = high_acc;

  // 3) Mixture quantiles on latent scale via safeguarded Newton-bisection
  for (int qi = 0; qi < n_probs; ++qi) {
    const double target_p = probs[qi];
    const double zp = qprobs[qi];
    double lo = INFINITY;
    double hi = -INFINITY;
    for (int c = 0; c < n_comp; ++c) {
      if (w[c] <= 0.0) continue;
      const double bnd = mu[c] + sd[c] * zp;
      if (bnd < lo) lo = bnd;
      if (bnd > hi) hi = bnd;
    }
    if (!(lo < hi)) {
      const double z_root = lo;
      out_quants[qi] = is_softplus ? softplus_inv_scalar(z_root, scale) : z_root;
      continue;
    }
    double z = 0.5 * (lo + hi);
    for (int iter = 0; iter < 40; ++iter) {
      if ((hi - lo) <= 1e-10 * (1.0 + std::abs(z))) break;
      double cdf = 0.0;
      double pdf = 0.0;
      for (int c = 0; c < n_comp; ++c) {
        const double wc = w[c];
        if (wc <= 0.0) continue;
        const double inv_sd = 1.0 / sd[c];
        const double u = (z - mu[c]) * inv_sd;
        cdf += wc * 0.5 * std::erfc(-u * kInvSqrt2);
        pdf += wc * inv_sd * kInvSqrt2Pi * std::exp(-0.5 * u * u);
      }
      const double err = cdf - target_p;
      if (std::abs(err) <= 1e-12) break;
      if (err < 0.0) {
        lo = z;
      } else {
        hi = z;
      }
      const double newton = (pdf > 1e-300) ? (z - err / pdf) : (0.5 * (lo + hi));
      if (newton > lo && newton < hi) {
        z = newton;
      } else {
        z = 0.5 * (lo + hi);
      }
    }
    out_quants[qi] = is_softplus ? softplus_inv_scalar(z, scale) : z;
  }
}

}  // namespace

[[cpp11::register]] cpp11::list cpp_arhmm_forecast_score_batch(
    cpp11::doubles_matrix<> hist_z,
    cpp11::doubles filt_probs,
    cpp11::doubles draw_weights,
    cpp11::doubles beta,
    cpp11::doubles sigma,
    cpp11::doubles p_trans,
    cpp11::integers horizons,
    bool is_softplus,
    double scale,
    bool has_obs,
    cpp11::doubles_matrix<> obs_y,
    cpp11::doubles_matrix<> obs_z,
    cpp11::doubles_matrix<> obs_jac,
    double z70,
    double z180,
    cpp11::doubles probs,
    cpp11::doubles qprobs) {
  const int n_origins = hist_z.nrow();
  const int p = hist_z.ncol();
  const int n_draws = draw_weights.size();
  const int n_h = horizons.size();
  const int n_probs = probs.size();

  if (p < 1 || p > kMaxP) {
    cpp11::stop("AR order p must be between 1 and %d.", kMaxP);
  }
  if (n_h < 1) {
    cpp11::stop("horizons must be non-empty.");
  }
  const int k_states = sigma.size() / n_draws;
  if (k_states < 1 || k_states > kMaxK) {
    cpp11::stop("Regime count K must be between 1 and %d.", kMaxK);
  }
  const int steps = horizons[n_h - 1];
  const int n_comp = n_draws * k_states;

  std::vector<int> h_to_idx(steps + 1, -1);
  for (int hi = 0; hi < n_h; ++hi) {
    const int h = horizons[hi];
    if (h < 1 || h > steps) cpp11::stop("Invalid horizon value.");
    h_to_idx[h] = hi;
  }

  cpp11::writable::doubles_matrix<> out_mean(n_origins, n_h);
  const int total_cells = n_origins * n_h;

  cpp11::writable::doubles out_nlpd(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_me(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_mae(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_mse(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_gmse(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_pit(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_low(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_high(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_brier_low(has_obs ? total_cells : 0);
  cpp11::writable::doubles out_brier_high(has_obs ? total_cells : 0);
  cpp11::writable::doubles_matrix<> out_quants(
      has_obs ? total_cells : 0, has_obs ? n_probs : 0);

  const double* fp_ptr = REAL(filt_probs.data());
  const double* dw_ptr = REAL(draw_weights.data());
  const double* beta_ptr = REAL(beta.data());
  const double* sig_ptr = REAL(sigma.data());
  const double* p_ptr = REAL(p_trans.data());
  const double* probs_ptr = REAL(probs.data());
  const double* qprobs_ptr = REAL(qprobs.data());

  std::vector<double> mix_mu(static_cast<size_t>(n_h) * n_comp);
  std::vector<double> mix_sd(static_cast<size_t>(n_h) * n_comp);
  std::vector<double> mix_w(static_cast<size_t>(n_h) * n_comp);
  std::vector<double> quants_buf(n_probs);

  const int stride_beta_s = k_states * (p + 1);
  const int stride_beta_k = p + 1;

  for (int m = 0; m < n_origins; ++m) {
    // Extract initial p lags for origin m (newest first: index 0 = z_t)
    double l0[kMaxP];
    for (int j = 0; j < p; ++j) {
      l0[j] = hist_z(m, j);
    }

    // Forward IMM Gaussian-mixture propagation over draws s = 0..n_draws-1
    for (int s = 0; s < n_draws; ++s) {
      const double ws = dw_ptr[s];
      const double* w_filt = fp_ptr + (static_cast<size_t>(m) * n_draws + s) * k_states;
      const double* beta_s = beta_ptr + static_cast<size_t>(s) * stride_beta_s;
      const double* sig_s = sig_ptr + static_cast<size_t>(s) * k_states;
      const double* p_s = p_ptr + static_cast<size_t>(s) * k_states * k_states;

      double w_prev[kMaxK];
      double mean_prev[kMaxK][kMaxP];
      double cov_prev[kMaxK][kMaxP][kMaxP];

      double w_cur[kMaxK];
      double mean_cur[kMaxK][kMaxP];
      double cov_cur[kMaxK][kMaxP][kMaxP];

      // Step h = 1 (exact K-component mixture)
      for (int k = 0; k < k_states; ++k) {
        double wk = 0.0;
        for (int i = 0; i < k_states; ++i) {
          wk += w_filt[i] * p_s[i * k_states + k];
        }
        w_cur[k] = wk;

        const double* bk = beta_s + k * stride_beta_k;
        double mu1 = bk[0];
        for (int j = 0; j < p; ++j) {
          mu1 += bk[j + 1] * l0[j];
        }
        const double sk = sig_s[k];

        mean_cur[k][0] = mu1;
        for (int j = 1; j < p; ++j) {
          mean_cur[k][j] = l0[j - 1];
        }
        for (int r = 0; r < p; ++r) {
          for (int c = 0; c < p; ++c) {
            cov_cur[k][r][c] = 0.0;
          }
        }
        cov_cur[k][0][0] = sk * sk;
      }

      if (h_to_idx[1] >= 0) {
        const size_t base = static_cast<size_t>(h_to_idx[1]) * n_comp +
                            static_cast<size_t>(s) * k_states;
        for (int k = 0; k < k_states; ++k) {
          mix_mu[base + k] = mean_cur[k][0];
          mix_sd[base + k] = sig_s[k];
          mix_w[base + k] = ws * w_cur[k];
        }
      }

      // Steps h = 2..steps via covariance-preserving IMM propagation
      for (int h = 2; h <= steps; ++h) {
        for (int k = 0; k < k_states; ++k) {
          w_prev[k] = w_cur[k];
          for (int r = 0; r < p; ++r) {
            mean_prev[k][r] = mean_cur[k][r];
            for (int c = 0; c < p; ++c) {
              cov_prev[k][r][c] = cov_cur[k][r][c];
            }
          }
        }

        for (int k = 0; k < k_states; ++k) {
          double wk = 0.0;
          for (int i = 0; i < k_states; ++i) {
            wk += w_prev[i] * p_s[i * k_states + k];
          }
          w_cur[k] = wk;

          if (wk <= 1e-300) {
            for (int r = 0; r < p; ++r) {
              mean_cur[k][r] = 0.0;
              for (int c = 0; c < p; ++c) cov_cur[k][r][c] = 0.0;
            }
            cov_cur[k][0][0] = sig_s[k] * sig_s[k];
            continue;
          }

          const double inv_wk = 1.0 / wk;
          const double* bk = beta_s + k * stride_beta_k;
          const double sk2 = sig_s[k] * sig_s[k];

          double mu_ik[kMaxK];
          double m_plus[kMaxK][kMaxP];
          for (int r = 0; r < p; ++r) mean_cur[k][r] = 0.0;

          // Pass 1: conditional means m_plus[i] and mixed mean_cur[k]
          for (int i = 0; i < k_states; ++i) {
            const double mik = (w_prev[i] * p_s[i * k_states + k]) * inv_wk;
            mu_ik[i] = mik;
            if (mik <= 0.0) continue;

            double m0 = bk[0];
            for (int j = 0; j < p; ++j) {
              m0 += bk[j + 1] * mean_prev[i][j];
            }
            m_plus[i][0] = m0;
            for (int j = 1; j < p; ++j) {
              m_plus[i][j] = mean_prev[i][j - 1];
            }
            for (int r = 0; r < p; ++r) {
              mean_cur[k][r] += mik * m_plus[i][r];
            }
          }

          // Pass 2: covariance cov_cur[k] = sum_i mik * (C_plus[i] + dm_i * dm_i^T)
          for (int r = 0; r < p; ++r) {
            for (int c = 0; c < p; ++c) cov_cur[k][r][c] = 0.0;
          }

          for (int i = 0; i < k_states; ++i) {
            const double mik = mu_ik[i];
            if (mik <= 0.0) continue;

            double g[kMaxP];
            double g_phi = 0.0;
            for (int r = 0; r < p; ++r) {
              double acc = 0.0;
              for (int c = 0; c < p; ++c) {
                acc += cov_prev[i][r][c] * bk[c + 1];
              }
              g[r] = acc;
              g_phi += bk[r + 1] * acc;
            }

            double dm[kMaxP];
            for (int r = 0; r < p; ++r) {
              dm[r] = m_plus[i][r] - mean_cur[k][r];
            }

            cov_cur[k][0][0] += mik * ((g_phi + sk2) + dm[0] * dm[0]);
            for (int r = 1; r < p; ++r) {
              const double v0r = mik * (g[r - 1] + dm[0] * dm[r]);
              cov_cur[k][0][r] += v0r;
              cov_cur[k][r][0] += v0r;
            }
            for (int r = 1; r < p; ++r) {
              const double dmr = dm[r];
              for (int c = r; c < p; ++c) {
                const double val = mik * (cov_prev[i][r - 1][c - 1] + dmr * dm[c]);
                cov_cur[k][r][c] += val;
                if (c != r) cov_cur[k][c][r] += val;
              }
            }
          }
        }

        const int hi = h_to_idx[h];
        if (hi >= 0) {
          const size_t base = static_cast<size_t>(hi) * n_comp +
                              static_cast<size_t>(s) * k_states;
          for (int k = 0; k < k_states; ++k) {
            const double v = cov_cur[k][0][0];
            mix_mu[base + k] = mean_cur[k][0];
            mix_sd[base + k] = std::sqrt(v > 1e-30 ? v : 1e-30);
            mix_w[base + k] = ws * w_cur[k];
          }
        }
      }
    }

    // Score each requested horizon for origin m
    for (int hi = 0; hi < n_h; ++hi) {
      const size_t base = static_cast<size_t>(hi) * n_comp;
      double pt = 0.0, nlpd = 0.0, pit = 0.0, plow = 0.0, phigh = 0.0;
      const double yv = has_obs ? obs_y(m, hi) : 0.0;
      const double zv = has_obs ? obs_z(m, hi) : 0.0;
      const double jv = has_obs ? obs_jac(m, hi) : 0.0;

      score_mixture_components(
          n_comp,
          mix_mu.data() + base,
          mix_sd.data() + base,
          mix_w.data() + base,
          is_softplus,
          scale,
          has_obs,
          yv,
          zv,
          jv,
          z70,
          z180,
          n_probs,
          probs_ptr,
          qprobs_ptr,
          pt,
          nlpd,
          pit,
          plow,
          phigh,
          quants_buf.data());

      out_mean(m, hi) = pt;
      if (has_obs) {
        const int cell = hi * n_origins + m;
        const double err = pt - yv;
        out_nlpd[cell] = nlpd;
        out_me[cell] = err;
        out_mae[cell] = std::abs(err);
        out_mse[cell] = err * err;
        out_gmse[cell] = glucose_squared_error_scalar(yv, err);
        out_pit[cell] = pit;
        out_low[cell] = plow;
        out_high[cell] = phigh;
        out_brier_low[cell] = (plow - (yv < 70.0 ? 1.0 : 0.0)) *
                              (plow - (yv < 70.0 ? 1.0 : 0.0));
        out_brier_high[cell] = (phigh - (yv > 180.0 ? 1.0 : 0.0)) *
                               (phigh - (yv > 180.0 ? 1.0 : 0.0));
        for (int qi = 0; qi < n_probs; ++qi) {
          out_quants(cell, qi) = quants_buf[qi];
        }
      }
    }
  }

  using namespace cpp11::literals;

  if (!has_obs) {
    return cpp11::writable::list({"mean"_nm = out_mean});
  }

  return cpp11::writable::list({
      "mean"_nm = out_mean,
      "nlpd"_nm = out_nlpd,
      "me"_nm = out_me,
      "mae"_nm = out_mae,
      "mse"_nm = out_mse,
      "gmse"_nm = out_gmse,
      "pit"_nm = out_pit,
      "p_low"_nm = out_low,
      "p_high"_nm = out_high,
      "brier_low"_nm = out_brier_low,
      "brier_high"_nm = out_brier_high,
      "quantiles"_nm = out_quants,
  });
}

[[cpp11::register]] cpp11::list cpp_arhmm_filter_fp64(
    cpp11::doubles y,
    cpp11::doubles_matrix<> x,
    cpp11::doubles log_jac,
    cpp11::doubles beta,
    cpp11::doubles sigma,
    cpp11::doubles p_trans,
    cpp11::doubles pi0,
    int n_draws,
    int k_states,
    cpp11::integers seg_starts,
    cpp11::integers run_segs,
    cpp11::integers run_start_rows,
    cpp11::integers run_end_rows,
    cpp11::integers eval_rows,
    bool has_init,
    cpp11::doubles init_log_alpha) {
  const int n_obs = y.size();
  const int d_dim = x.ncol();
  const int n_segs = seg_starts.size();
  const int n_runs = run_segs.size();
  const int n_eval = eval_rows.size();

  if (d_dim < 1 || d_dim > kMaxP + 1) {
    cpp11::stop("Design width d must be between 1 and %d.", kMaxP + 1);
  }
  if (k_states < 1 || k_states > kMaxK) {
    cpp11::stop("Regime count K must be between 1 and %d.", kMaxK);
  }

  int total_steps = 0;
  for (int r = 0; r < n_runs; ++r) {
    const int r0 = run_start_rows[r];
    const int r1 = run_end_rows[r];
    if (r1 >= r0) total_steps += (r1 - r0 + 1);
  }

  cpp11::writable::integers out_step_rows(total_steps);
  cpp11::writable::doubles_matrix<> out_step_ll(total_steps, n_draws);
  cpp11::writable::doubles out_loglik(n_draws);
  for (int s = 0; s < n_draws; ++s) out_loglik[s] = 0.0;

  const size_t sk_cnt = static_cast<size_t>(n_draws) * k_states;
  cpp11::writable::doubles out_eval_fp(static_cast<size_t>(n_eval) * sk_cnt);
  cpp11::writable::doubles out_tail_la(static_cast<size_t>(n_segs) * sk_cnt);

  double* fp_out = REAL(out_eval_fp.data());
  double* la_out = REAL(out_tail_la.data());
  if (has_init) {
    const double* init_ptr = REAL(init_log_alpha.data());
    std::copy(init_ptr, init_ptr + static_cast<size_t>(n_segs) * sk_cnt, la_out);
  } else {
    std::fill(la_out, la_out + static_cast<size_t>(n_segs) * sk_cnt, 0.0);
  }

  using namespace cpp11::literals;
  if (total_steps == 0) {
    return cpp11::writable::list({
        "step_rows"_nm = out_step_rows,
        "step_log_lik"_nm = out_step_ll,
        "loglik"_nm = out_loglik,
        "eval_filt_probs"_nm = out_eval_fp,
        "tail_log_alpha"_nm = out_tail_la,
    });
  }

  const double* y_ptr = REAL(y.data());
  const double* jac_ptr = REAL(log_jac.data());
  const double* beta_ptr = REAL(beta.data());
  const double* sig_ptr = REAL(sigma.data());
  const double* p_ptr = REAL(p_trans.data());
  const double* pi0_ptr = REAL(pi0.data());

  constexpr double kEps = 1e-300;
  std::vector<double> log_p(static_cast<size_t>(n_draws) * k_states * k_states);
  std::vector<double> log_pi0(sk_cnt);
  std::vector<double> log_sig(sk_cnt);
  std::vector<double> inv_sig(sk_cnt);

  for (size_t idx = 0; idx < log_p.size(); ++idx) {
    log_p[idx] = std::log(p_ptr[idx] > kEps ? p_ptr[idx] : kEps);
  }
  for (size_t idx = 0; idx < sk_cnt; ++idx) {
    log_pi0[idx] = std::log(pi0_ptr[idx] > kEps ? pi0_ptr[idx] : kEps);
    const double sv = sig_ptr[idx] > kEps ? sig_ptr[idx] : kEps;
    log_sig[idx] = std::log(sv);
    inv_sig[idx] = 1.0 / sv;
  }

  std::vector<int> eval_pos(n_obs, -1);
  for (int ei = 0; ei < n_eval; ++ei) {
    const int row = eval_rows[ei];
    if (row >= 0 && row < n_obs) eval_pos[row] = ei;
  }

  // Copy X into row-major buffer once for cache-friendly dot products across draws
  std::vector<double> x_row_buf(static_cast<size_t>(n_obs) * d_dim);
  for (int t = 0; t < n_obs; ++t) {
    double* dst = x_row_buf.data() + static_cast<size_t>(t) * d_dim;
    for (int j = 0; j < d_dim; ++j) {
      dst[j] = x(t, j);
    }
  }

  int out_row = 0;
  for (int r = 0; r < n_runs; ++r) {
    const int sid = run_segs[r];
    const int r0 = run_start_rows[r];
    const int r1 = run_end_rows[r];
    if (r1 < r0) continue;

    const int seg_start = seg_starts[sid];
    double* cur_alpha_seg = la_out + static_cast<size_t>(sid) * sk_cnt;

    for (int t = r0; t <= r1; ++t) {
      const double* xt = x_row_buf.data() + static_cast<size_t>(t) * d_dim;
      const double yt = y_ptr[t];
      const double jact = jac_ptr[t];
      const bool is_start = (t == seg_start);
      const int epos = eval_pos[t];
      out_step_rows[out_row] = t;

      for (int s = 0; s < n_draws; ++s) {
        const size_t sk_off = static_cast<size_t>(s) * k_states;
        double* alpha_s = cur_alpha_seg + sk_off;
        const double* beta_s = beta_ptr + sk_off * d_dim;
        const double* lsig_s = log_sig.data() + sk_off;
        const double* isig_s = inv_sig.data() + sk_off;
        const double* lp_s = log_p.data() + sk_off * k_states;
        const double* lpi_s = log_pi0.data() + sk_off;

        double lj[kMaxK];
        double max_lj = -INFINITY;

        for (int k = 0; k < k_states; ++k) {
          const double* bk = beta_s + static_cast<size_t>(k) * d_dim;
          double mu = 0.0;
          for (int j = 0; j < d_dim; ++j) {
            mu += xt[j] * bk[j];
          }
          const double dz = (yt - mu) * isig_s[k];
          const double emit = -kLogSqrt2Pi - lsig_s[k] - 0.5 * dz * dz + jact;

          double log_pred = 0.0;
          if (is_start) {
            log_pred = lpi_s[k];
          } else {
            double mt[kMaxK];
            double m_max = -INFINITY;
            for (int i = 0; i < k_states; ++i) {
              const double v = alpha_s[i] + lp_s[i * k_states + k];
              mt[i] = v;
              if (v > m_max) m_max = v;
            }
            double sexp = 0.0;
            for (int i = 0; i < k_states; ++i) {
              sexp += std::exp(mt[i] - m_max);
            }
            log_pred = m_max + std::log(sexp);
          }

          const double v = log_pred + emit;
          lj[k] = v;
          if (v > max_lj) max_lj = v;
        }

        double sum_exp = 0.0;
        for (int k = 0; k < k_states; ++k) {
          sum_exp += std::exp(lj[k] - max_lj);
        }
        const double ll_t = max_lj + std::log(sum_exp);
        out_step_ll(out_row, s) = ll_t;
        out_loglik[s] += ll_t;

        for (int k = 0; k < k_states; ++k) {
          const double la = lj[k] - ll_t;
          alpha_s[k] = la;
          if (epos >= 0) {
            fp_out[(static_cast<size_t>(epos) * n_draws + s) * k_states + k] =
                std::exp(la);
          }
        }
      }
      ++out_row;
    }
  }

  return cpp11::writable::list({
      "step_rows"_nm = out_step_rows,
      "step_log_lik"_nm = out_step_ll,
      "loglik"_nm = out_loglik,
      "eval_filt_probs"_nm = out_eval_fp,
      "tail_log_alpha"_nm = out_tail_la,
  });
}
