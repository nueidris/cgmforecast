#include <cpp11.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#if defined(__x86_64__) && defined(__GLIBC__) && defined(__GNUC__)
extern "C" {
  double exp(double) noexcept __attribute__((__simd__("notinbranch")));
  double log1p(double) noexcept __attribute__((__simd__("notinbranch")));
  double erfc(double) noexcept __attribute__((__simd__("notinbranch")));
}
#endif

namespace {

constexpr double INV_SQRT_2PI = 0.39894228040143267794;
constexpr double INV_SQRT_2 = 0.70710678118654752440;

inline double norm_cdf(double x) {
  return 0.5 * std::erfc(-x * INV_SQRT_2);
}

inline double norm_pdf(double x) {
  return INV_SQRT_2PI * std::exp(-0.5 * x * x);
}

inline double softplus_inv_c(double z, double scale, double inv_scale) {
  const double ratio = -std::abs(z) * inv_scale;
  const double pos = (z > 0.0) ? z : 0.0;
  return pos + scale * std::log1p(std::exp(ratio));
}

}  // namespace

[[cpp11::register]]
cpp11::doubles cpp_softplus_gaussian_mean(
    cpp11::doubles mean,
    cpp11::doubles sd,
    double scale,
    cpp11::doubles gh10_x,
    cpp11::doubles gh10_w,
    cpp11::doubles gh16_x,
    cpp11::doubles gh16_w,
    cpp11::doubles gl32_x,
    cpp11::doubles gl32_w
) {
  const int n = mean.size();
  const int n_gh10 = gh10_x.size();
  const int n_gh16 = gh16_x.size();
  const int n_gl32 = gl32_x.size();
  const double cap = 38.0 * scale;
  const double inv_scale = 1.0 / scale;

  const double* __restrict__ mean_ptr = REAL(mean);
  const double* __restrict__ sd_ptr = REAL(sd);
  const double* __restrict__ gh10x = REAL(gh10_x);
  const double* __restrict__ gh10w = REAL(gh10_w);
  const double* __restrict__ gh16x = REAL(gh16_x);
  const double* __restrict__ gh16w = REAL(gh16_w);
  const double* __restrict__ gl32x = REAL(gl32_x);
  const double* __restrict__ gl32w = REAL(gl32_w);

  cpp11::writable::doubles out(n);
  double* __restrict__ out_ptr = REAL(out);

  for (int i = 0; i < n; ++i) {
    const double m = mean_ptr[i];
    const double s = sd_ptr[i];
    if (s == 0.0) {
      out_ptr[i] = softplus_inv_c(m, scale, inv_scale);
    } else if (s * inv_scale <= 0.25) {
      double acc = 0.0;
      for (int k = 0; k < n_gh10; ++k) {
        acc += gh10w[k] * softplus_inv_c(m + s * gh10x[k], scale, inv_scale);
      }
      out_ptr[i] = acc;
    } else if (m - 6.5 * s >= 0.0) {
      double acc = 0.0;
      for (int k = 0; k < n_gh16; ++k) {
        acc += gh16w[k] * softplus_inv_c(m + s * gh16x[k], scale, inv_scale);
      }
      out_ptr[i] = acc;
    } else if (m + 4.0 * s < 0.0) {
      // Deep negative tail triggers exact adaptive integrate fallback in R.
      out_ptr[i] = NA_REAL;
    } else {
      const double inv_s = 1.0 / s;
      const double r = m * inv_s;
      double acc = m * norm_cdf(r) + s * norm_pdf(r);
      const double lo1 = std::max(m - 7.5 * s, -cap);
      const double hi1 = std::min(m + 7.5 * s, 0.0);
      const double span1 = std::max(0.0, hi1 - lo1);
      if (span1 > 0.0) {
        const double mid1 = 0.5 * (lo1 + hi1);
        const double h1 = 0.5 * span1;
        double r1 = 0.0;
        for (int k = 0; k < n_gl32; ++k) {
          const double z = mid1 + h1 * gl32x[k];
          r1 += gl32w[k] * std::log1p(std::exp(z * inv_scale)) * norm_pdf((z - m) * inv_s);
        }
        acc += (scale * inv_s) * span1 * r1;
      }
      const double lo2 = std::max(m - 7.5 * s, 0.0);
      const double hi2 = std::min(m + 7.5 * s, cap);
      const double span2 = std::max(0.0, hi2 - lo2);
      if (span2 > 0.0) {
        const double mid2 = 0.5 * (lo2 + hi2);
        const double h2 = 0.5 * span2;
        double r2 = 0.0;
        for (int k = 0; k < n_gl32; ++k) {
          const double z = mid2 + h2 * gl32x[k];
          r2 += gl32w[k] * std::log1p(std::exp(-z * inv_scale)) * norm_pdf((z - m) * inv_s);
        }
        acc += (scale * inv_s) * span2 * r2;
      }
      out_ptr[i] = acc;
    }
  }
  return out;
}

[[cpp11::register]]
cpp11::doubles_matrix<> cpp_mixture_quantiles(
    cpp11::doubles_matrix<> mu,
    cpp11::doubles_matrix<> sig,
    cpp11::doubles probs,
    cpp11::doubles zq_vec,
    double tol,
    int max_iter
) {
  const int nb = mu.nrow();
  const int nsim = mu.ncol();
  const int np = probs.size();

  cpp11::writable::doubles_matrix<> out(nb, np);
  if (nb == 0 || np == 0 || nsim == 0) {
    return out;
  }

  const double inv_nsim = 1.0 / static_cast<double>(nsim);
  const double* __restrict__ mu_ptr = REAL(mu);
  const double* __restrict__ sig_ptr = REAL(sig);
  const double* __restrict__ probs_ptr = REAL(probs);
  const double* __restrict__ zq_ptr = REAL(zq_vec);
  double* __restrict__ out_ptr = REAL(out);

  std::vector<double> mu_min(nb), mu_max(nb), sig_min(nb), sig_max(nb);
  std::vector<double> m_sum(nb), s2_sum(nb), mu_bar(nb), var_m(nb, 0.0), sd_tot(nb);

  double* __restrict__ mu_min_p = mu_min.data();
  double* __restrict__ mu_max_p = mu_max.data();
  double* __restrict__ sig_min_p = sig_min.data();
  double* __restrict__ sig_max_p = sig_max.data();
  double* __restrict__ msum_p = m_sum.data();
  double* __restrict__ s2sum_p = s2_sum.data();
  double* __restrict__ mbar_p = mu_bar.data();
  double* __restrict__ varm_p = var_m.data();
  double* __restrict__ sdtot_p = sd_tot.data();

  // Phase 1: stride-1 column-major reductions across paths i = 0..nb-1
  {
    const double* __restrict__ m0 = mu_ptr;
    const double* __restrict__ s0 = sig_ptr;
    for (int i = 0; i < nb; ++i) {
      const double mv = m0[i];
      const double sv = s0[i];
      mu_min_p[i] = mv;
      mu_max_p[i] = mv;
      sig_min_p[i] = sv;
      sig_max_p[i] = sv;
      msum_p[i] = mv;
      s2sum_p[i] = sv * sv;
    }
  }
  for (int k = 1; k < nsim; ++k) {
    const double* __restrict__ mk = mu_ptr + static_cast<size_t>(k) * nb;
    const double* __restrict__ sk = sig_ptr + static_cast<size_t>(k) * nb;
    for (int i = 0; i < nb; ++i) {
      const double mv = mk[i];
      const double sv = sk[i];
      mu_min_p[i] = std::min(mu_min_p[i], mv);
      mu_max_p[i] = std::max(mu_max_p[i], mv);
      sig_min_p[i] = std::min(sig_min_p[i], sv);
      sig_max_p[i] = std::max(sig_max_p[i], sv);
      msum_p[i] += mv;
      s2sum_p[i] += sv * sv;
    }
  }
  for (int i = 0; i < nb; ++i) {
    mbar_p[i] = msum_p[i] * inv_nsim;
  }
  for (int k = 0; k < nsim; ++k) {
    const double* __restrict__ mk = mu_ptr + static_cast<size_t>(k) * nb;
    for (int i = 0; i < nb; ++i) {
      const double d = mk[i] - mbar_p[i];
      varm_p[i] += d * d;
    }
  }
  for (int i = 0; i < nb; ++i) {
    sdtot_p[i] = std::sqrt((s2sum_p[i] + varm_p[i]) * inv_nsim);
  }

  // Phase 2: simultaneous Newton-bisection across i = 0..nb-1 for each quantile
  std::vector<double> lo_v(nb), hi_v(nb), x_v(nb), cdf_v(nb), pdf_v(nb);
  std::vector<uint8_t> done_v(nb);
  double* __restrict__ lo_p = lo_v.data();
  double* __restrict__ hi_p = hi_v.data();
  double* __restrict__ x_p = x_v.data();
  double* __restrict__ cdf_p = cdf_v.data();
  double* __restrict__ pdf_p = pdf_v.data();
  uint8_t* __restrict__ done_p = done_v.data();

  for (int j = 0; j < np; ++j) {
    const double q = probs_ptr[j];
    const double zq = zq_ptr[j];
    int active = 0;
    for (int i = 0; i < nb; ++i) {
      const double l_val = mu_min_p[i] + ((zq < 0.0) ? sig_max_p[i] : sig_min_p[i]) * zq;
      const double h_val = mu_max_p[i] + ((zq < 0.0) ? sig_min_p[i] : sig_max_p[i]) * zq;
      lo_p[i] = l_val;
      hi_p[i] = h_val;
      if (h_val - l_val <= 1e-12 * std::max(1.0, std::abs(l_val))) {
        x_p[i] = l_val;
        done_p[i] = 1;
      } else {
        x_p[i] = std::min(std::max(mbar_p[i] + sdtot_p[i] * zq, l_val), h_val);
        done_p[i] = 0;
        ++active;
      }
    }

    for (int iter = 0; iter < max_iter && active > 0; ++iter) {
      std::memset(cdf_p, 0, static_cast<size_t>(nb) * sizeof(double));
      std::memset(pdf_p, 0, static_cast<size_t>(nb) * sizeof(double));

      for (int k = 0; k < nsim; ++k) {
        const double* __restrict__ mk = mu_ptr + static_cast<size_t>(k) * nb;
        const double* __restrict__ sk = sig_ptr + static_cast<size_t>(k) * nb;
        for (int i = 0; i < nb; ++i) {
          const double inv_s = 1.0 / sk[i];
          const double u = (x_p[i] - mk[i]) * inv_s;
          cdf_p[i] += 0.5 * std::erfc(-u * INV_SQRT_2);
          pdf_p[i] += (INV_SQRT_2PI * inv_s) * std::exp(-0.5 * u * u);
        }
      }

      active = 0;
      for (int i = 0; i < nb; ++i) {
        if (done_p[i]) continue;
        const double f = cdf_p[i] * inv_nsim - q;
        if (std::abs(f) < tol) {
          done_p[i] = 1;
          continue;
        }
        double lo_i = lo_p[i];
        double hi_i = hi_p[i];
        const double x_i = x_p[i];
        if (f < 0.0) lo_i = x_i;
        if (f > 0.0) hi_i = x_i;
        lo_p[i] = lo_i;
        hi_p[i] = hi_i;
        const double df = pdf_p[i] * inv_nsim;
        const double xn = (df > 0.0) ? (x_i - f / df) : std::numeric_limits<double>::quiet_NaN();
        x_p[i] = (!std::isfinite(xn) || xn <= lo_i || xn >= hi_i) ? (0.5 * (lo_i + hi_i)) : xn;
        ++active;
      }
    }

    std::memcpy(out_ptr + static_cast<size_t>(j) * nb, x_p, static_cast<size_t>(nb) * sizeof(double));
  }

  return out;
}

[[cpp11::register]]
cpp11::list cpp_setar_forecast_batch(
    cpp11::doubles_matrix<> hist_z,
    cpp11::doubles_matrix<> hist_y,
    cpp11::doubles_matrix<> Z_std,
    cpp11::doubles c_v,
    cpp11::doubles sd_v,
    cpp11::doubles phi1,
    cpp11::doubles phi2,
    cpp11::doubles phi3,
    cpp11::doubles drift,
    int has_drift,
    int steps,
    cpp11::integers horizons,
    int trans_code,
    double scale,
    double thr_low,
    double thr_high
) {
  const int nb = hist_z.nrow();
  const int req_hist = hist_z.ncol();
  const int nsim = Z_std.nrow();
  const int N = nb * nsim;
  const int buf_cols = req_hist + steps - 1;
  const int p1 = phi1.size();
  const int p2 = phi2.size();
  const int p3 = phi3.size();
  const int p_max = std::max({p1, p2, p3});
  const int n_hor = horizons.size();

  const double* __restrict__ hist_z_ptr = REAL(hist_z);
  const double* __restrict__ hist_y_ptr = (trans_code != 0) ? REAL(hist_y) : nullptr;
  const double* __restrict__ Z_ptr = REAL(Z_std);
  const double* __restrict__ c_ptr = REAL(c_v);
  const double* __restrict__ sd_ptr = REAL(sd_v);
  const double* __restrict__ phi1_ptr = REAL(phi1);
  const double* __restrict__ phi2_ptr = REAL(phi2);
  const double* __restrict__ phi3_ptr = REAL(phi3);
  const double* __restrict__ drift_ptr = has_drift ? REAL(drift) : nullptr;
  const int* __restrict__ hor_ptr = INTEGER(horizons);

  std::vector<double> ph1(phi1_ptr, phi1_ptr + p1);
  std::vector<double> ph2(phi2_ptr, phi2_ptr + p2);
  std::vector<double> ph3(phi3_ptr, phi3_ptr + p3);
  const double* __restrict__ ph1_p = ph1.data();
  const double* __restrict__ ph2_p = ph2.data();
  const double* __restrict__ ph3_p = ph3.data();

  // Rolling path buffers stored per path row = i + k * nb, column col = 0..(buf_cols-1).
  std::vector<double> z_buf(static_cast<size_t>(N) * buf_cols);
  std::vector<double> y_buf;
  if (trans_code != 0) {
    y_buf.resize(static_cast<size_t>(N) * buf_cols);
  }
  double* __restrict__ z_ptr = z_buf.data();
  double* __restrict__ y_ptr = (trans_code != 0) ? y_buf.data() : nullptr;

  for (int j = 0; j < req_hist; ++j) {
    const int col = req_hist - 1 - j;
    const size_t offset = static_cast<size_t>(col) * N;
    const double* __restrict__ hz_col = hist_z_ptr + static_cast<size_t>(j) * nb;
    const double* __restrict__ hy_col = (trans_code != 0) ? (hist_y_ptr + static_cast<size_t>(j) * nb) : nullptr;
    for (int k = 0; k < nsim; ++k) {
      const size_t dst = offset + static_cast<size_t>(k) * nb;
      std::memcpy(z_ptr + dst, hz_col, static_cast<size_t>(nb) * sizeof(double));
      if (trans_code != 0) {
        std::memcpy(y_ptr + dst, hy_col, static_cast<size_t>(nb) * sizeof(double));
      }
    }
  }

  std::vector<int> hor_map(steps + 1, -1);
  for (int idx = 0; idx < n_hor; ++idx) {
    hor_map[hor_ptr[idx]] = idx;
  }

  std::vector<cpp11::writable::doubles_matrix<>> mu_out;
  std::vector<cpp11::writable::doubles_matrix<>> sig_out;
  mu_out.reserve(n_hor);
  sig_out.reserve(n_hor);
  for (int idx = 0; idx < n_hor; ++idx) {
    mu_out.emplace_back(nb, nsim);
    sig_out.emplace_back(nb, nsim);
  }

  const double c1 = c_ptr[0], c2 = c_ptr[1], c3 = c_ptr[2];
  const double s1 = sd_ptr[0], s2 = sd_ptr[1], s3 = sd_ptr[2];
  const size_t drift_reg_stride = static_cast<size_t>(nb) * steps;
  const double inv_scale = (trans_code == 2) ? (1.0 / scale) : 0.0;
  constexpr double inv_15 = 1.0 / 15.0;

  std::vector<double> mu1_v(nb), mu2_v(nb), mu3_v(nb), mu_arr_v(nb), sd_arr_v(nb);
  double* __restrict__ m1 = mu1_v.data();
  double* __restrict__ m2 = mu2_v.data();
  double* __restrict__ m3 = mu3_v.data();
  double* __restrict__ mu_p = mu_arr_v.data();
  double* __restrict__ sd_p = sd_arr_v.data();

  for (int h = 1; h <= steps; ++h) {
    const int cur = req_hist + h - 2;
    const int pos = hor_map[h];
    const size_t cur_off = static_cast<size_t>(cur) * N;
    const size_t lag3_off = static_cast<size_t>(cur - 3) * N;
    const size_t next_off = static_cast<size_t>(cur + 1) * N;
    double* __restrict__ mu_pos_ptr = (pos >= 0) ? REAL(mu_out[pos]) : nullptr;
    double* __restrict__ sig_pos_ptr = (pos >= 0) ? REAL(sig_out[pos]) : nullptr;
    const double* __restrict__ Z_col = Z_ptr + static_cast<size_t>(h - 1) * nsim;

    const double* __restrict__ d1_col = has_drift ? (drift_ptr + static_cast<size_t>(h - 1) * nb) : nullptr;
    const double* __restrict__ d2_col = has_drift ? (d1_col + drift_reg_stride) : nullptr;
    const double* __restrict__ d3_col = has_drift ? (d2_col + drift_reg_stride) : nullptr;

    int bad = 0;
    for (int k = 0; k < nsim; ++k) {
      const size_t k_off = static_cast<size_t>(k) * nb;
      const double z_err = Z_col[k];

      if (has_drift) {
        std::memcpy(m1, d1_col, static_cast<size_t>(nb) * sizeof(double));
        std::memcpy(m2, d2_col, static_cast<size_t>(nb) * sizeof(double));
        std::memcpy(m3, d3_col, static_cast<size_t>(nb) * sizeof(double));
      } else {
        for (int i = 0; i < nb; ++i) {
          m1[i] = c1;
          m2[i] = c2;
          m3[i] = c3;
        }
      }

      for (int j = 0; j < p_max; ++j) {
        const double* __restrict__ zj = z_ptr + static_cast<size_t>(cur - j) * N + k_off;
        if (j < p1 && j < p2 && j < p3) {
          const double f1 = ph1_p[j];
          const double f2 = ph2_p[j];
          const double f3 = ph3_p[j];
          for (int i = 0; i < nb; ++i) {
            const double zv = zj[i];
            m1[i] += f1 * zv;
            m2[i] += f2 * zv;
            m3[i] += f3 * zv;
          }
        } else {
          if (j < p1) {
            const double f1 = ph1_p[j];
            for (int i = 0; i < nb; ++i) m1[i] += f1 * zj[i];
          }
          if (j < p2) {
            const double f2 = ph2_p[j];
            for (int i = 0; i < nb; ++i) m2[i] += f2 * zj[i];
          }
          if (j < p3) {
            const double f3 = ph3_p[j];
            for (int i = 0; i < nb; ++i) m3[i] += f3 * zj[i];
          }
        }
      }

      const double* __restrict__ vc = (trans_code == 0) ? (z_ptr + cur_off + k_off) : (y_ptr + cur_off + k_off);
      const double* __restrict__ vl3 = (trans_code == 0) ? (z_ptr + lag3_off + k_off) : (y_ptr + lag3_off + k_off);
      for (int i = 0; i < nb; ++i) {
        const double vh = (vc[i] - vl3[i]) * inv_15;
        const bool is_low = (vh < thr_low);
        const bool is_high = (vh > thr_high);
        const double mu_val = is_low ? m2[i] : (is_high ? m3[i] : m1[i]);
        const double sd_val = is_low ? s2 : (is_high ? s3 : s1);
        mu_p[i] = mu_val;
        sd_p[i] = sd_val;
        bad |= (!std::isfinite(vh)) | (!std::isfinite(mu_val));
      }

      if (pos >= 0) {
        std::memcpy(mu_pos_ptr + k_off, mu_p, static_cast<size_t>(nb) * sizeof(double));
        std::memcpy(sig_pos_ptr + k_off, sd_p, static_cast<size_t>(nb) * sizeof(double));
      }

      if (h < steps) {
        double* __restrict__ zn_p = z_ptr + next_off + k_off;
        for (int i = 0; i < nb; ++i) {
          const double zn = mu_p[i] + sd_p[i] * z_err;
          zn_p[i] = zn;
          bad |= !std::isfinite(zn);
        }
        if (trans_code == 1) {
          double* __restrict__ yn_p = y_ptr + next_off + k_off;
          for (int i = 0; i < nb; ++i) {
            const double yn = std::exp(zn_p[i]);
            yn_p[i] = yn;
            bad |= !std::isfinite(yn);
          }
        } else if (trans_code == 2) {
          double* __restrict__ yn_p = y_ptr + next_off + k_off;
          for (int i = 0; i < nb; ++i) {
            const double yn = softplus_inv_c(zn_p[i], scale, inv_scale);
            yn_p[i] = yn;
            bad |= !std::isfinite(yn);
          }
        }
      }
    }

    if (bad) {
      using namespace cpp11::literals;
      return cpp11::writable::list({"divergent"_nm = true});
    }
  }

  cpp11::writable::list mu_list(n_hor);
  cpp11::writable::list sig_list(n_hor);
  for (int idx = 0; idx < n_hor; ++idx) {
    mu_list[idx] = mu_out[idx];
    sig_list[idx] = sig_out[idx];
  }

  using namespace cpp11::literals;
  return cpp11::writable::list({
    "divergent"_nm = false,
    "mu"_nm = mu_list,
    "sig"_nm = sig_list
  });
}
