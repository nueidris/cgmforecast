#include <cpp11.hpp>
#include <algorithm>
#include <cstring>
#include <vector>

[[cpp11::register]]
cpp11::doubles cpp_arma_innovations(
    cpp11::doubles response,
    cpp11::doubles_matrix<> design,
    cpp11::doubles par,
    cpp11::integers run_starts,
    cpp11::integers run_ends,
    int p,
    int q,
    int k
) {
  const int n = response.size();
  const int n_des = 1 + p + k;
  const int n_runs = run_starts.size();

  const double* __restrict__ resp_ptr = REAL(response);
  const double* __restrict__ design_ptr = REAL(design);
  const double* __restrict__ par_ptr = REAL(par);
  const int* __restrict__ rs_ptr = INTEGER(run_starts);
  const int* __restrict__ re_ptr = INTEGER(run_ends);

  std::vector<double> beta_base(n_des);
  for (int j = 0; j < n_des; ++j) {
    const int idx = (j <= p) ? j : (j + q);
    beta_base[j] = par_ptr[idx];
  }
  std::vector<double> theta(q);
  for (int m = 0; m < q; ++m) {
    theta[m] = par_ptr[p + 1 + m];
  }

  cpp11::writable::doubles out(n);
  double* __restrict__ out_ptr = REAL(out);

  if (n > 0) {
    std::memcpy(out_ptr, resp_ptr, static_cast<size_t>(n) * sizeof(double));
    for (int j = 0; j < n_des; ++j) {
      const double bj = beta_base[j];
      const double* __restrict__ col_j = design_ptr + static_cast<size_t>(j) * n;
      for (int t = 0; t < n; ++t) {
        out_ptr[t] -= col_j[t] * bj;
      }
    }
  }

  if (q == 0 || n == 0) {
    return out;
  }

  if (q == 1) {
    const double th0 = theta[0];
    for (int r = 0; r < n_runs; ++r) {
      const int rs = rs_ptr[r] - 1;
      const int re = re_ptr[r] - 1;
      if (rs >= re) continue;
      double prev = out_ptr[rs];
      for (int t = rs + 1; t <= re; ++t) {
        prev = out_ptr[t] - th0 * prev;
        out_ptr[t] = prev;
      }
    }
  } else if (q == 2) {
    const double th0 = theta[0];
    const double th1 = theta[1];
    for (int r = 0; r < n_runs; ++r) {
      const int rs = rs_ptr[r] - 1;
      const int re = re_ptr[r] - 1;
      if (rs >= re) continue;
      double e_m2 = out_ptr[rs];
      double e_m1 = out_ptr[rs + 1] - th0 * e_m2;
      out_ptr[rs + 1] = e_m1;
      for (int t = rs + 2; t <= re; ++t) {
        const double cur = out_ptr[t] - th0 * e_m1 - th1 * e_m2;
        out_ptr[t] = cur;
        e_m2 = e_m1;
        e_m1 = cur;
      }
    }
  } else {
    const double* __restrict__ th_ptr = theta.data();
    for (int r = 0; r < n_runs; ++r) {
      const int rs = rs_ptr[r] - 1;
      const int re = re_ptr[r] - 1;
      const int warmup_end = std::min(re, rs + q - 1);
      for (int t = rs + 1; t <= warmup_end; ++t) {
        double val = out_ptr[t];
        const int max_m = t - rs;
        for (int m = 0; m < max_m; ++m) {
          val -= th_ptr[m] * out_ptr[t - 1 - m];
        }
        out_ptr[t] = val;
      }
      for (int t = rs + q; t <= re; ++t) {
        double val = out_ptr[t];
        for (int m = 0; m < q; ++m) {
          val -= th_ptr[m] * out_ptr[t - 1 - m];
        }
        out_ptr[t] = val;
      }
    }
  }

  return out;
}

[[cpp11::register]]
cpp11::list cpp_arma_innovations_grad(
    cpp11::doubles response,
    cpp11::doubles_matrix<> design,
    cpp11::doubles par,
    cpp11::integers run_starts,
    cpp11::integers run_ends,
    int p,
    int q,
    int k
) {
  const int n = response.size();
  const int n_des = 1 + p + k;
  const int width = 1 + p + q + k;
  const int n_runs = run_starts.size();

  const double* __restrict__ resp_ptr = REAL(response);
  const double* __restrict__ design_ptr = REAL(design);
  const double* __restrict__ par_ptr = REAL(par);
  const int* __restrict__ rs_ptr = INTEGER(run_starts);
  const int* __restrict__ re_ptr = INTEGER(run_ends);

  std::vector<int> base_idx(n_des);
  std::vector<double> beta_base(n_des);
  for (int j = 0; j < n_des; ++j) {
    const int idx = (j <= p) ? j : (j + q);
    base_idx[j] = idx;
    beta_base[j] = par_ptr[idx];
  }
  std::vector<double> theta(q);
  for (int m = 0; m < q; ++m) {
    theta[m] = par_ptr[p + 1 + m];
  }

  cpp11::writable::doubles e_out(n);
  cpp11::writable::doubles_matrix<> deriv_out(n, width);
  double* __restrict__ e_ptr = REAL(e_out);
  double* __restrict__ deriv_ptr = REAL(deriv_out);

  if (n > 0) {
    std::memcpy(e_ptr, resp_ptr, static_cast<size_t>(n) * sizeof(double));
    for (int j = 0; j < n_des; ++j) {
      const double bj = beta_base[j];
      const double* __restrict__ col_j = design_ptr + static_cast<size_t>(j) * n;
      double* __restrict__ dcol = deriv_ptr + static_cast<size_t>(base_idx[j]) * n;
      for (int t = 0; t < n; ++t) {
        const double x = col_j[t];
        e_ptr[t] -= x * bj;
        dcol[t] = -x;
      }
    }
    for (int m = 0; m < q; ++m) {
      double* __restrict__ dm = deriv_ptr + static_cast<size_t>(p + 1 + m) * n;
      std::memset(dm, 0, static_cast<size_t>(n) * sizeof(double));
    }
  }

  if (q == 0 || n == 0) {
    using namespace cpp11::literals;
    return cpp11::writable::list({
      "innovations"_nm = e_out,
      "derivative"_nm = deriv_out
    });
  }

  // 1. Innovation recursion on e_ptr
  if (q == 1) {
    const double th0 = theta[0];
    for (int r = 0; r < n_runs; ++r) {
      const int rs = rs_ptr[r] - 1;
      const int re = re_ptr[r] - 1;
      if (rs >= re) continue;
      double prev = e_ptr[rs];
      for (int t = rs + 1; t <= re; ++t) {
        prev = e_ptr[t] - th0 * prev;
        e_ptr[t] = prev;
      }
    }
  } else if (q == 2) {
    const double th0 = theta[0];
    const double th1 = theta[1];
    for (int r = 0; r < n_runs; ++r) {
      const int rs = rs_ptr[r] - 1;
      const int re = re_ptr[r] - 1;
      if (rs >= re) continue;
      double e_m2 = e_ptr[rs];
      double e_m1 = e_ptr[rs + 1] - th0 * e_m2;
      e_ptr[rs + 1] = e_m1;
      for (int t = rs + 2; t <= re; ++t) {
        const double cur = e_ptr[t] - th0 * e_m1 - th1 * e_m2;
        e_ptr[t] = cur;
        e_m2 = e_m1;
        e_m1 = cur;
      }
    }
  } else {
    const double* __restrict__ th_ptr = theta.data();
    for (int r = 0; r < n_runs; ++r) {
      const int rs = rs_ptr[r] - 1;
      const int re = re_ptr[r] - 1;
      const int warmup_end = std::min(re, rs + q - 1);
      for (int t = rs + 1; t <= warmup_end; ++t) {
        double val = e_ptr[t];
        const int max_m = t - rs;
        for (int m = 0; m < max_m; ++m) {
          val -= th_ptr[m] * e_ptr[t - 1 - m];
        }
        e_ptr[t] = val;
      }
      for (int t = rs + q; t <= re; ++t) {
        double val = e_ptr[t];
        for (int m = 0; m < q; ++m) {
          val -= th_ptr[m] * e_ptr[t - 1 - m];
        }
        e_ptr[t] = val;
      }
    }
  }

  // 2. Seed MA derivative columns with stride-1 negated lagged innovations
  for (int m = 0; m < q; ++m) {
    double* __restrict__ dm = deriv_ptr + static_cast<size_t>(p + 1 + m) * n;
    for (int r = 0; r < n_runs; ++r) {
      const int rs = rs_ptr[r] - 1;
      const int re = re_ptr[r] - 1;
      for (int t = rs + m + 1; t <= re; ++t) {
        dm[t] = -e_ptr[t - 1 - m];
      }
    }
  }

  // 3. Tiled row-major IIR recursion across columns for contiguous AVX2 vectorization
  constexpr int TILE = 64;
  const int width_pad = ((width + 3) / 4) * 4;
  std::vector<double> tile(static_cast<size_t>(TILE + q) * width_pad, 0.0);
  double* __restrict__ tile_ptr = tile.data();
  const double* __restrict__ th_ptr = theta.data();

  for (int r = 0; r < n_runs; ++r) {
    const int rs = rs_ptr[r] - 1;
    const int re = re_ptr[r] - 1;
    const int len = re - rs + 1;
    if (len <= 1) continue;

    std::memset(tile_ptr, 0, static_cast<size_t>(q) * width_pad * sizeof(double));

    for (int off = 0; off < len; off += TILE) {
      const int chunk = std::min(TILE, len - off);

      for (int c = 0; c < width; ++c) {
        const double* __restrict__ dcol = deriv_ptr + static_cast<size_t>(c) * n + rs + off;
        for (int i = 0; i < chunk; ++i) {
          tile_ptr[static_cast<size_t>(q + i) * width_pad + c] = dcol[i];
        }
      }

      if (q == 1) {
        const double th0 = th_ptr[0];
        for (int i = 0; i < chunk; ++i) {
          double* __restrict__ cur = tile_ptr + static_cast<size_t>(1 + i) * width_pad;
          const double* __restrict__ prev1 = tile_ptr + static_cast<size_t>(i) * width_pad;
          for (int c = 0; c < width_pad; ++c) {
            cur[c] -= th0 * prev1[c];
          }
        }
      } else if (q == 2) {
        const double th0 = th_ptr[0];
        const double th1 = th_ptr[1];
        for (int i = 0; i < chunk; ++i) {
          double* __restrict__ cur = tile_ptr + static_cast<size_t>(2 + i) * width_pad;
          const double* __restrict__ prev1 = tile_ptr + static_cast<size_t>(1 + i) * width_pad;
          const double* __restrict__ prev2 = tile_ptr + static_cast<size_t>(i) * width_pad;
          for (int c = 0; c < width_pad; ++c) {
            cur[c] -= th0 * prev1[c] + th1 * prev2[c];
          }
        }
      } else {
        for (int i = 0; i < chunk; ++i) {
          double* __restrict__ cur = tile_ptr + static_cast<size_t>(q + i) * width_pad;
          for (int m = 0; m < q; ++m) {
            const double thm = th_ptr[m];
            const double* __restrict__ prev = tile_ptr + static_cast<size_t>(q + i - 1 - m) * width_pad;
            for (int c = 0; c < width_pad; ++c) {
              cur[c] -= thm * prev[c];
            }
          }
        }
      }

      for (int c = 0; c < width; ++c) {
        double* __restrict__ dcol = deriv_ptr + static_cast<size_t>(c) * n + rs + off;
        for (int i = 0; i < chunk; ++i) {
          dcol[i] = tile_ptr[static_cast<size_t>(q + i) * width_pad + c];
        }
      }

      if (off + chunk < len) {
        std::memmove(
          tile_ptr,
          tile_ptr + static_cast<size_t>(chunk) * width_pad,
          static_cast<size_t>(q) * width_pad * sizeof(double)
        );
      }
    }
  }

  using namespace cpp11::literals;
  return cpp11::writable::list({
    "innovations"_nm = e_out,
    "derivative"_nm = deriv_out
  });
}
