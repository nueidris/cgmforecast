data {
  int<lower=1> N;
  int<lower=1> M;
  int<lower=1, upper=3> Q;
  int<lower=1> S;
  array[S] int<lower=1, upper=N> seg_start;
  array[S] int<lower=1, upper=N> seg_len;
  vector[N] z;
  matrix[N, M] Q_ast;
  matrix[M, M] R_ast_inv;
  vector[M] m0;
  vector<lower=0>[M] c0_diag;
  real<lower=0> s0_theta;
  real<lower=0> a0;
  real<lower=0> b0;
}
parameters {
  vector[M] gamma;
  vector<lower=-1, upper=1>[Q] kappa;
  real<lower=0> sigma2;
}
transformed parameters {
  vector[M] alpha = R_ast_inv * gamma;
  vector[Q] theta;
  if (Q == 1) {
    theta[1] = -kappa[1];
  } else if (Q == 2) {
    theta[1] = -kappa[1] * (1.0 - kappa[2]);
    theta[2] = -kappa[2];
  } else {
    real a1_2 = kappa[1] * (1.0 - kappa[2]);
    real a2_2 = kappa[2];
    theta[1] = -(a1_2 - kappa[3] * a2_2);
    theta[2] = -(a2_2 - kappa[3] * a1_2);
    theta[3] = -kappa[3];
  }
}
model {
  // Exact log |det d(theta)/d(kappa)| for Durbin-Levinson invertibility bijection.
  if (Q == 2) {
    target += log1m(kappa[2]);
  } else if (Q == 3) {
    target += log1m(kappa[2]) + log1m(square(kappa[3]));
  }

  sigma2 ~ inv_gamma(a0, b0);
  alpha ~ normal(m0, sqrt(sigma2 * c0_diag));
  theta ~ normal(0, s0_theta);

  vector[N] r = z - Q_ast * gamma;
  real ss = 0.0;
  if (Q == 1) {
    real mth1 = -theta[1];
    for (s in 1:S) {
      int st = seg_start[s];
      int en = st + seg_len[s] - 1;
      real e1 = r[st];
      ss += square(e1);
      for (t in (st + 1):en) {
        e1 = fma(mth1, e1, r[t]);
        ss += square(e1);
      }
    }
  } else if (Q == 2) {
    real mth1 = -theta[1];
    real mth2 = -theta[2];
    for (s in 1:S) {
      int st = seg_start[s];
      int en = st + seg_len[s] - 1;
      real e2 = r[st];
      ss += square(e2);
      if (en >= st + 1) {
        real e1 = fma(mth1, e2, r[st + 1]);
        ss += square(e1);
        for (t in (st + 2):en) {
          real e0 = fma(mth1, e1, fma(mth2, e2, r[t]));
          ss += square(e0);
          e2 = e1;
          e1 = e0;
        }
      }
    }
  } else {
    real mth1 = -theta[1];
    real mth2 = -theta[2];
    real mth3 = -theta[3];
    for (s in 1:S) {
      int st = seg_start[s];
      int en = st + seg_len[s] - 1;
      real e3 = r[st];
      ss += square(e3);
      if (en >= st + 1) {
        real e2 = fma(mth1, e3, r[st + 1]);
        ss += square(e2);
        if (en >= st + 2) {
          real e1 = fma(mth1, e2, fma(mth2, e3, r[st + 2]));
          ss += square(e1);
          for (t in (st + 3):en) {
            real e0 = fma(mth1, e1, fma(mth2, e2, fma(mth3, e3, r[t])));
            ss += square(e0);
            e3 = e2;
            e2 = e1;
            e1 = e0;
          }
        }
      }
    }
  }

  target += -0.5 * N * log(2.0 * pi() * sigma2) - 0.5 * ss / sigma2;
}
