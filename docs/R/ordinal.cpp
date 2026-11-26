// =============================================================================
// Checked Analytic Newton-Raphson Cumulative Logit Solver (7 Ordinal Bands)
// =============================================================================
// Matches brms::cumulative("logit") parameterization exactly:
//   - Covariate is centered at the sample mean arm share (Xc = arm - mean(arm)),
//     so the 6 ordered threshold intercepts tau_c[0..5] represent cumulative
//     log-odds at the observed mean arm value, and:
//       logit P(Y <= k | arm) = tau_c[k] - beta * (arm - share)
//                             = tau_c[k] + (share - arm) * beta
//   - Positive beta (OR = exp(beta) > 1) shifts mass toward HIGHER bands (benefit).
//   - Normal priors: beta ~ N(0, sb^2), tau_c[k] ~ N(0, st^2) (ordered).
//     Setting sb = Inf, st = Inf recovers the exact Frequentist MLE.
//   - Retains all 7 prespecified bands, checks exact analytical score tolerance
//     (< 1e-6), strict threshold ordering, and positive-definite observed
//     information (Cholesky). Aborts on any failure rather than fabricating SEs.
// =============================================================================

#include <Rcpp.h>
#include <array>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

using Vec = std::array<double, 7>;
using Mat = std::array<Vec, 7>;

struct Eval {
  double logp = 0.0;
  Vec score{};
  Mat info{};
};

struct Fit {
  Vec par{};
  Mat lower{};
  double se = 0.0;
  double max_score = 0.0;
  int iter = 0;
};

inline double logistic(double x) {
  if (x >= 0.0) {
    double z = std::exp(-x);
    return 1.0 / (1.0 + z);
  } else {
    double z = std::exp(x);
    return z / (1.0 + z);
  }
}

Eval evaluate_po(const Vec &par, const Vec &ctrl, const Vec &active,
                 double share, double sb, double st) {
  Eval e;
  // Enforce strict threshold ordering: par[0] < par[1] < ... < par[5]
  for (int j = 0; j < 5; ++j) {
    if (!(par[j] < par[j + 1])) {
      e.logp = R_NegInf;
      return e;
    }
  }
  // Independent Gaussian priors on centered thresholds and treatment log-OR
  for (int j = 0; j < 7; ++j) {
    double sd = (j == 6) ? sb : st;
    double prec = std::isfinite(sd) ? (1.0 / (sd * sd)) : 0.0;
    e.logp -= 0.5 * prec * par[j] * par[j];
    e.score[j] -= prec * par[j];
    e.info[j][j] = prec;
  }

  // Exact multinomial cumulative-logit log-likelihood, score, and observed info
  for (int a = 0; a < 2; ++a) {
    const double shift = share - static_cast<double>(a);
    double f[8] = {}, d[8] = {}, dd[8] = {};
    f[7] = 1.0;
    for (int j = 0; j < 6; ++j) {
      f[j + 1]  = logistic(par[j] + shift * par[6]);
      d[j + 1]  = f[j + 1] * (1.0 - f[j + 1]);
      dd[j + 1] = d[j + 1] * (1.0 - 2.0 * f[j + 1]);
    }
    for (int k = 0; k < 7; ++k) {
      double p = f[k + 1] - f[k];
      double n = a ? active[k] : ctrl[k];
      if (!(p > 0.0)) {
        e.logp = R_NegInf;
        return e;
      }
      if (n == 0.0) continue;
      e.logp += n * std::log(p);

      // Category k depends only on tau[k] (upper), tau[k-1] (lower), and beta
      int idx[3] = {k, k - 1, 6};
      double du[3] = {1.0, 0.0, shift};
      double dl[3] = {0.0, 1.0, shift};
      double g[3];
      for (int i = 0; i < 3; ++i) {
        g[i] = (d[k + 1] * du[i] - d[k] * dl[i]) / p;
      }
      for (int i = 0; i < 3; ++i) {
        if ((i == 0 && k == 6) || (i == 1 && k == 0)) continue;
        e.score[idx[i]] += n * g[i];
        for (int j = 0; j < 3; ++j) {
          if ((j == 0 && k == 6) || (j == 1 && k == 0)) continue;
          double h = (dd[k + 1] * du[i] * du[j] - dd[k] * dl[i] * dl[j]) / p;
          e.info[idx[i]][idx[j]] += n * (g[i] * g[j] - h);
        }
      }
    }
  }
  return e;
}

Mat cholesky_pd(const Mat &a) {
  Mat l{};
  for (int i = 0; i < 7; ++i) {
    for (int j = 0; j <= i; ++j) {
      double v = a[i][j];
      for (int k = 0; k < j; ++k) v -= l[i][k] * l[j][k];
      if (i == j && !(v > 0.0 && std::isfinite(v))) {
        stop("Non-positive-definite observed information matrix in ordinal fit.");
      }
      l[i][j] = (i == j) ? std::sqrt(v) : (v / l[j][j]);
    }
  }
  return l;
}

Vec solve_chol(const Mat &l, Vec b) {
  for (int i = 0; i < 7; ++i) {
    for (int j = 0; j < i; ++j) b[i] -= l[i][j] * b[j];
    b[i] /= l[i][i];
  }
  for (int i = 6; i >= 0; --i) {
    for (int j = i + 1; j < 7; ++j) b[i] -= l[j][i] * b[j];
    b[i] /= l[i][i];
  }
  return b;
}

Fit fit_po_newton(const Vec &n0, const Vec &n1, double sb, double st) {
  double a = 0.0, n = 0.0;
  for (int k = 0; k < 7; ++k) {
    a += n1[k];
    n += n0[k] + n1[k];
  }
  if (a <= 0.0 || a >= n) {
    stop("Ordinal fit requires observations in both treatment and control arms.");
  }
  double share = a / n;

  // Smoothed empirical cumulative-logit starting values for the 6 thresholds
  Vec p{};
  double cum = 0.0;
  for (int k = 0; k < 6; ++k) {
    cum += n0[k] + n1[k] + 0.5;
    p[k] = std::log(cum / (n + 3.5 - cum));
  }
  p[6] = 0.0;

  for (int iter = 0; iter < 60; ++iter) {
    Eval e = evaluate_po(p, n0, n1, share, sb, st);
    Mat l  = cholesky_pd(e.info);
    double grad = 0.0;
    for (double s : e.score) grad = std::max(grad, std::abs(s));
    if (std::isfinite(e.logp) && grad < 1e-6) {
      // Since beta is the final (index 6) coordinate, Var(beta) = (I^-1)[6,6] = 1 / L[6,6]^2
      return {p, l, 1.0 / l[6][6], grad, iter};
    }

    Vec step = solve_chol(l, e.score);
    double scale = 1.0;
    bool accepted = false;
    for (int j = 0; j < 35; ++j) {
      Vec cand = p;
      for (int k = 0; k < 7; ++k) cand[k] += scale * step[k];
      double next_lp = evaluate_po(cand, n0, n1, share, sb, st).logp;
      if (std::isfinite(next_lp) && next_lp >= e.logp - 1e-10) {
        p = cand;
        accepted = true;
        break;
      }
      scale *= 0.5;
    }
    if (!accepted) stop("Backtracking line search failed in ordinal Newton fit.");
  }
  stop("Ordinal Newton fit exceeded 60-iteration convergence limit.");
  return {};
}

Vec to_vec7(NumericVector x) {
  if (x.size() != 7) stop("Expected exactly 7 ordinal band counts.");
  Vec v{};
  std::copy(x.begin(), x.end(), v.begin());
  return v;
}

// [[Rcpp::export]]
List ordinal_fit_cpp(NumericVector n0, NumericVector n1,
                     double prior_sd_beta, double prior_sd_tau) {
  Fit f = fit_po_newton(to_vec7(n0), to_vec7(n1), prior_sd_beta, prior_sd_tau);
  NumericMatrix lower(7, 7);
  for (int i = 0; i < 7; ++i) {
    for (int j = 0; j <= i; ++j) lower(i, j) = f.lower[i][j];
  }
  return List::create(
    _["par"]        = wrap(f.par),
    _["beta"]       = f.par[6],
    _["se"]         = f.se,
    _["lower"]      = lower,
    _["max_score"]  = f.max_score,
    _["iterations"] = f.iter
  );
}

// [[Rcpp::export]]
NumericMatrix simulate_paths_cpp(NumericMatrix u_sub,
                                 NumericMatrix u_out,
                                 NumericMatrix u_arm,
                                 NumericMatrix cdf_mat,
                                 double prevalence,
                                 IntegerVector block_ends,
                                 bool adaptive,
                                 double prior_sd_beta,
                                 double prior_sd_tau,
                                 double rar_gamma,
                                 NumericVector rar_bounds,
                                 double futility_or) {
  const int reps   = u_sub.ncol();
  const int blocks = block_ends.size();
  const int looks  = adaptive ? blocks : 1;
  const double log_fut = std::log(futility_or);

  NumericMatrix out(reps * looks, 34);
  for (int r = 0; r < reps; ++r) {
    if (r % 100 == 0) checkUserInterrupt();
    Vec ctrl{}, active{};
    int treated = 0, minority = 0, treated_min = 0;
    int deaths[2][2] = {};
    double pi = 0.50;

    for (int b = 0; b < blocks; ++b) {
      int start_i = (b == 0) ? 0 : block_ends[b - 1];
      int end_i   = block_ends[b];
      for (int i = start_i; i < end_i; ++i) {
        int is_min = (u_sub(i, r) < prevalence) ? 1 : 0;
        int arm    = (u_arm(i, r) < pi) ? 1 : 0;
        int dist   = arm ? (is_min ? 2 : 1) : 0;
        int k = 0;
        while (k < 6 && u_out(i, r) >= cdf_mat(k, dist)) ++k;
        (arm ? active : ctrl)[k] += 1.0;
        treated     += arm;
        minority    += is_min;
        treated_min += is_min * arm;
        if (k == 0) deaths[is_min][arm] += 1;
      }

      if (!adaptive && b != blocks - 1) continue;

      Fit f = fit_po_newton(ctrl, active, prior_sd_beta, prior_sd_tau);
      double beta     = f.par[6];
      double p_gt_1   = R::pnorm(beta / f.se, 0.0, 1.0, true, false);
      double p_lt_1   = R::pnorm(-beta / f.se, 0.0, 1.0, true, false);
      double p_gt_fut = R::pnorm((beta - log_fut) / f.se, 0.0, 1.0, true, false);

      int row = r * looks + (adaptive ? b : 0);
      double fields[17] = {
        static_cast<double>(r + 1),
        static_cast<double>(b + 1),
        static_cast<double>(end_i),
        pi,
        static_cast<double>(treated),
        static_cast<double>(minority),
        static_cast<double>(treated_min),
        beta,
        f.se,
        p_gt_1,
        p_gt_fut,
        f.max_score,
        static_cast<double>(f.iter),
        static_cast<double>(deaths[0][0]),
        static_cast<double>(deaths[0][1]),
        static_cast<double>(deaths[1][0]),
        static_cast<double>(deaths[1][1])
      };
      for (int j = 0; j < 17; ++j) out(row, j) = fields[j];
      for (int j = 0; j < 7; ++j) {
        out(row, 17 + j) = ctrl[j];
        out(row, 24 + j) = active[j];
      }
      out(row, 31) = static_cast<double>(treated) / static_cast<double>(end_i);
      out(row, 32) = (minority > 0) ? (static_cast<double>(treated_min) / static_cast<double>(minority)) : NA_REAL;
      out(row, 33) = p_lt_1;

      if (adaptive && b < blocks - 1) {
        double w1 = std::pow(p_gt_1, rar_gamma);
        double w0 = std::pow(p_lt_1, rar_gamma);
        pi = std::max(rar_bounds[0], std::min(rar_bounds[1], w1 / (w1 + w0)));
      }
    }
  }
  return out;
}
