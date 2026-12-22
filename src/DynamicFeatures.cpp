// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp14)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_set>
#include <vector>

using namespace Rcpp;

namespace {

struct RowUniqueValues {
  std::unordered_set<double> values;
  std::uint64_t small = 0;
  bool has_na = false;
  bool has_nan = false;
};

inline void add_value(RowUniqueValues& row, const double value) {
  if (value >= 0.0 && value < 64.0) {
    const auto index = static_cast<unsigned>(value);
    if (value == index) {
      row.small |= std::uint64_t{1} << index;
      return;
    }
  }
  if (R_IsNA(value)) {
    row.has_na = true;
  } else if (ISNAN(value)) {
    row.has_nan = true;
  } else {
    row.values.insert(value);
  }
}

inline int unique_count(const RowUniqueValues& row) {
  int n = static_cast<int>(row.values.size()) +
    static_cast<int>(row.has_na) + static_cast<int>(row.has_nan);
  for (auto bits = row.small; bits != 0; bits &= bits - 1) ++n;
  return n;
}

}

// [[Rcpp::export]]
IntegerVector dynamic_row_unique_counts_dense_cpp(NumericMatrix x) {
  const int n_rows = x.nrow();
  const int n_cols = x.ncol();
  const double* x_ptr = REAL(x);
  std::vector<RowUniqueValues> row_values(n_rows);

  for (int col_i = 0; col_i < n_cols; ++col_i) {
    const double* col = x_ptr + static_cast<std::size_t>(col_i) * n_rows;
    for (int row_i = 0; row_i < n_rows; ++row_i) {
      add_value(row_values[row_i], col[row_i]);
    }
  }

  IntegerVector out(n_rows);
  for (int row_i = 0; row_i < n_rows; ++row_i) {
    out[row_i] = unique_count(row_values[row_i]);
  }
  return out;
}


// [[Rcpp::export]]
IntegerVector dynamic_row_unique_counts_sparse_cpp(S4 x) {
  IntegerVector dims = x.slot("Dim");
  if (dims.size() != 2) {
    thisutils::log_message("x must have a two-dimensional Dim slot", "error");
  }
  const int n_rows = dims[0];
  const int n_cols = dims[1];
  IntegerVector row_index = x.slot("i");
  NumericVector values = x.slot("x");
  if (row_index.size() != values.size()) {
    thisutils::log_message("sparse matrix i and x slots must have the same length", "error");
  }

  std::vector<RowUniqueValues> row_values(n_rows);
  std::vector<int> row_stored(n_rows, 0);
  for (R_xlen_t value_i = 0; value_i < values.size(); ++value_i) {
    const int row_i = row_index[value_i];
    if (row_i < 0 || row_i >= n_rows) {
      thisutils::log_message("sparse matrix contains an out-of-bounds row index", "error");
    }
    add_value(row_values[row_i], values[value_i]);
    ++row_stored[row_i];
  }

  IntegerVector out(n_rows);
  for (int row_i = 0; row_i < n_rows; ++row_i) {
    const auto& row = row_values[row_i];
    out[row_i] = unique_count(row) +
      static_cast<int>(row_stored[row_i] < n_cols && (row.small & 1) == 0);
  }
  return out;
}

namespace {

inline double nb_loglik_fast(
    const double* y,
    const double* mu,
    const double* eta,
    int n,
    double theta,
    const double* lg_tbl,
    int lg_max,
    double lg_theta) {
  double ll = 0.0;
  const double log_theta = std::log(theta);
  for (int i = 0; i < n; ++i) {
    const double yi = y[i];
    const double mui = mu[i];
    const double den = theta + mui;
    const double log_den = std::log(den);
    if (yi == 0.0) {
      ll += theta * (log_theta - log_den);
    } else {
      double comb;
      if (yi >= 1.0 && yi < static_cast<double>(lg_max)) {
        const int y_int = static_cast<int>(yi);
        if (static_cast<double>(y_int) == yi) {
          comb = lg_tbl[y_int];
        } else {
          comb = std::lgamma(yi + theta) - lg_theta - std::lgamma(yi + 1.0);
        }
      } else {
        comb = std::lgamma(yi + theta) - lg_theta - std::lgamma(yi + 1.0);
      }
      ll += comb + theta * (log_theta - log_den) + yi * (eta[i] - log_den);
    }
  }
  return ll;
}

inline double nb_deviance(const double* y, const double* mu, int n, double theta) {
  double dev = 0.0;
  for (int i = 0; i < n; ++i) {
    const double yi = y[i];
    const double mui = mu[i];
    if (yi > 0.0) {
      dev += 2.0 * (yi * std::log(yi / mui) - (yi + theta) * std::log((yi + theta) / (mui + theta)));
    } else {
      dev += 2.0 * theta * std::log((mui + theta) / theta);
    }
  }
  return dev;
}

struct NbIrlsResult {
  arma::vec beta;
  arma::mat XtWX;
  arma::mat H;
  double ll = -std::numeric_limits<double>::infinity();
  double logdet_H = 0.0;
  bool ok = false;
};

NbIrlsResult solve_nb_irls(
    const double* X_row,
    int n,
    int p,
    const arma::mat& S,
    const double* y,
    const double* off,
    double lambda,
    double theta,
    const double* lg_tbl,
    int lg_max,
    double lg_theta,
    const arma::vec& beta_init,
    std::vector<double>& mu_buf,
    std::vector<double>& eta_buf,
    int max_iter = 25,
    double tol = 1e-7) {
  NbIrlsResult res;
  res.beta = beta_init;
  arma::mat XtWX(p, p);
  arma::vec grad(p);
  arma::vec delta(p);
  arma::mat S_pen = lambda * S;

  auto eval_mu = [&](const arma::vec& b) {
    const double* bp = b.memptr();
    for (int i = 0; i < n; ++i) {
      const double* xi = X_row + static_cast<std::size_t>(i) * p;
      double eta = off[i];
      for (int j = 0; j < p; ++j) eta += xi[j] * bp[j];
      if (eta > 18.0) eta = 18.0;
      else if (eta < -18.0) eta = -18.0;
      eta_buf[i] = eta;
      mu_buf[i] = std::exp(eta);
    }
  };

  eval_mu(res.beta);
  double pen = 0.5 * arma::dot(res.beta, S_pen * res.beta);
  res.ll = nb_loglik_fast(y, mu_buf.data(), eta_buf.data(), n, theta, lg_tbl, lg_max, lg_theta);
  double obj = res.ll - pen;
  if (!std::isfinite(obj)) return res;

  const double inv_theta = 1.0 / theta;
  bool converged = false;
  bool xtwx_fresh = false;
  for (int it = 0; it < max_iter; ++it) {
    XtWX.zeros();
    grad.zeros();
    double* Hp = XtWX.memptr();
    double* gp = grad.memptr();
    for (int i = 0; i < n; ++i) {
      const double mui = mu_buf[i];
      const double denom = 1.0 + mui * inv_theta;
      const double inv_d = 1.0 / denom;
      const double w = mui * inv_d;
      const double r = (y[i] - mui) * inv_d;
      const double* xi = X_row + static_cast<std::size_t>(i) * p;
      for (int c = 0; c < p; ++c) {
        const double xc = xi[c];
        gp[c] += xc * r;
        const double wxc = w * xc;
        double* Hcol = Hp + c * p;
        for (int row = 0; row <= c; ++row) {
          Hcol[row] += wxc * xi[row];
        }
      }
    }
    for (int c = 0; c < p; ++c) {
      for (int row = 0; row < c; ++row) {
        XtWX(c, row) = XtWX(row, c);
      }
    }
    grad -= S_pen * res.beta;
    if (arma::norm(grad, "inf") < tol * 10.0 * (1.0 + std::abs(obj))) {
      converged = true;
      xtwx_fresh = true;
      break;
    }
    arma::mat H = XtWX + S_pen;
    H.diag() += 1e-8;
    bool solved = arma::solve(delta, H, grad, arma::solve_opts::likely_sympd);
    if (!solved || !delta.is_finite()) {
      H.diag() += 1e-4;
      solved = arma::solve(delta, H, grad);
      if (!solved || !delta.is_finite()) break;
    }

    double step = 1.0;
    double best_obj = obj;
    arma::vec cand = res.beta;
    bool accepted = false;
    for (int ls = 0; ls < 8; ++ls) {
      cand = res.beta + step * delta;
      eval_mu(cand);
      const double c_pen = 0.5 * arma::dot(cand, S_pen * cand);
      const double c_ll = nb_loglik_fast(y, mu_buf.data(), eta_buf.data(), n, theta, lg_tbl, lg_max, lg_theta);
      const double c_obj = c_ll - c_pen;
      if (std::isfinite(c_obj) && c_obj >= obj - 1e-9 * (1.0 + std::abs(obj))) {
        res.beta = cand;
        best_obj = c_obj;
        res.ll = c_ll;
        accepted = true;
        break;
      }
      step *= 0.5;
    }
    if (!accepted) {
      eval_mu(res.beta);
      if (arma::norm(delta, "inf") < 1e-6) {
        converged = true;
        xtwx_fresh = true;
      }
      break;
    }
    const double diff = std::abs(best_obj - obj);
    obj = best_obj;
    if (diff < tol * (1.0 + std::abs(obj))) {
      converged = true;
      break;
    }
  }
  if (!converged) return res;

  // Final XtWX and H at converged beta (skip recomputation if already fresh)
  if (!xtwx_fresh) {
    XtWX.zeros();
    double* Hp = XtWX.memptr();
    for (int i = 0; i < n; ++i) {
      const double mui = mu_buf[i];
      const double w = mui / (1.0 + mui * inv_theta);
      const double* xi = X_row + static_cast<std::size_t>(i) * p;
      for (int c = 0; c < p; ++c) {
        const double wxc = w * xi[c];
        double* Hcol = Hp + c * p;
        for (int row = 0; row <= c; ++row) {
          Hcol[row] += wxc * xi[row];
        }
      }
    }
    for (int c = 0; c < p; ++c) {
      for (int row = 0; row < c; ++row) {
        XtWX(c, row) = XtWX(row, c);
      }
    }
  }
  res.XtWX = XtWX;
  res.H = XtWX + S_pen;
  res.H.diag() += 1e-9;
  double sign = 0.0;
  arma::log_det(res.logdet_H, sign, res.H);
  res.ok = std::isfinite(res.ll) && std::isfinite(res.logdet_H) && sign > 0.0;
  return res;
}

}  // namespace

// Fast single-threaded C++ penalized 1D GAM solver (NB + Gaussian) sharing one
// mgcv::s(t, bs = "cs") design matrix X (n x p) and penalty matrix S (p x p).
// [[Rcpp::export(rng = false)]]
List fit_gam_1d_cpp(
    NumericMatrix Y,
    NumericMatrix X,
    NumericMatrix S_mat,
    NumericVector time_vec,
    NumericVector log_exposure,
    double log_ref_exposure,
    LogicalVector is_nb,
    LogicalVector use_exposure) {
  const int n_genes = Y.nrow();
  const int n = Y.ncol();
  const int p = X.ncol();
  if (X.nrow() != n || S_mat.nrow() != p || S_mat.ncol() != p ||
      time_vec.size() != n || log_exposure.size() != n ||
      is_nb.size() != n_genes || use_exposure.size() != n_genes) {
    thisutils::log_message("fit_gam_1d_cpp: dimension mismatch", "error");
  }

  arma::mat X_arma(REAL(X), n, p, false, true);
  arma::mat S_arma(REAL(S_mat), p, p, false, true);
  // Row-major copy of X (n x p) for L1/L2-friendly inner loops
  std::vector<double> X_row(static_cast<std::size_t>(n) * p);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < p; ++j) {
      X_row[static_cast<std::size_t>(i) * p + j] = X_arma(i, j);
    }
  }

  arma::mat XtX = X_arma.t() * X_arma;
  arma::mat R_s;
  const bool have_Rs = (p > 1) && arma::chol(R_s, XtX.submat(1, 1, p - 1, p - 1));
  arma::vec S_eig = arma::eig_sym(S_arma);

  // Continuous Wood (2013) fractional-rank smooth test statistic (matches mgcv:::testStat)
  // across ALL ref_df in (0, p - 1] with zero rank discontinuity at ref_df == 1.
  auto wood_smooth_pvalue = [&](const arma::mat& Vp_ss, const arma::vec& beta_s,
                                double ref_df, double df_res, bool use_f_test) -> double {
    if (!have_Rs || !std::isfinite(ref_df) || ref_df <= 0.0) return 1.0;
    const int d_s = static_cast<int>(beta_s.n_elem);
    const double rank = std::min(static_cast<double>(d_s), ref_df);
    arma::mat Vproj = R_s * Vp_ss * R_s.t();
    Vproj = 0.5 * (Vproj + Vproj.t());
    arma::vec evals;
    arma::mat evecs;
    if (!arma::eig_sym(evals, evecs, Vproj) || evals.n_elem == 0) return 1.0;
    // Reverse to descending order to match R's eigen()
    const int m = static_cast<int>(evals.n_elem);
    arma::vec ev(m);
    arma::mat U(m, m);
    for (int j = 0; j < m; ++j) {
      ev[j] = evals[m - 1 - j];
      U.col(j) = evecs.col(m - 1 - j);
    }
    if (!std::isfinite(ev[0]) || ev[0] <= 0.0) return 1.0;

    int k = static_cast<int>(std::floor(rank));
    if (k < 0) k = 0;
    double nu = rank - static_cast<double>(k);
    int k1 = (nu > 1e-12) ? (k + 1) : std::max(1, k);
    const double tol_ev = ev[0] * 1e-14;
    int r_est = 0;
    for (int j = 0; j < m; ++j) if (ev[j] > tol_ev) ++r_est;
    if (r_est < 1) return 1.0;
    double rank_eff = rank;
    if (r_est < k1) {
      k1 = k = r_est;
      nu = 0.0;
      rank_eff = static_cast<double>(r_est);
    }
    arma::vec Rb = R_s * beta_s;
    double stat0 = 0.0, stat1 = 0.0;
    if (nu > 1e-12 && k > 0) {
      arma::mat vec0 = U.cols(0, k1 - 1);
      for (int j = 0; j < k - 1; ++j) vec0.col(j) /= std::sqrt(ev[j]);
      arma::mat vec1 = vec0;
      const double b12 = std::sqrt(std::max(0.0, 0.5 * nu * (1.0 - nu)));
      arma::mat B(2, 2);
      B(0, 0) = 1.0 / ev[k - 1];
      B(0, 1) = b12 / std::sqrt(ev[k - 1] * ev[k]);
      B(1, 0) = B(0, 1);
      B(1, 1) = nu / ev[k];
      arma::vec be;
      arma::mat bu;
      if (arma::eig_sym(be, bu, B)) {
        arma::mat rB = bu * arma::diagmat(arma::sqrt(arma::clamp(be, 0.0, arma::datum::inf))) * bu.t();
        arma::mat tail2 = vec0.cols(k - 1, k);
        vec0.cols(k - 1, k) = tail2 * rB.t();
        arma::mat flip = rB;
        flip.col(0) *= -1.0;
        vec1.cols(k - 1, k) = tail2 * flip.t();
      }
      arma::vec proj0 = vec0.t() * Rb;
      arma::vec proj1 = vec1.t() * Rb;
      stat0 = arma::dot(proj0, proj0);
      stat1 = arma::dot(proj1, proj1);
    } else {
      const int use_k = (k == 0) ? 1 : k;
      double s = 0.0;
      for (int j = 0; j < use_k; ++j) {
        const double pj = arma::dot(U.col(j), Rb);
        s += (pj * pj) / ev[j];
      }
      stat0 = stat1 = s;
      if (k == 0 || k == 1) rank_eff = 1.0;
    }
    const double df_use = std::max(1.0, rank_eff);
    if (use_f_test) {
      const double p0 = R::pf(stat0 / df_use, df_use, df_res, false, false);
      const double p1 = R::pf(stat1 / df_use, df_use, df_res, false, false);
      return std::min(1.0, 0.5 * (p0 + p1));
    }
    const double p0 = R::pchisq(stat0, df_use, false, false);
    const double p1 = R::pchisq(stat1, df_use, false, false);
    return std::min(1.0, 0.5 * (p0 + p1));
  };
  int rank_S = 0;
  double logdet_S_pos = 0.0;
  const double s_max = S_eig.max();
  for (arma::uword k = 0; k < S_eig.n_elem; ++k) {
    if (S_eig[k] > s_max * 1e-10) {
      ++rank_S;
      logdet_S_pos += std::log(S_eig[k]);
    }
  }

  std::vector<double> log_ref_vec(n, log_ref_exposure);
  const double* log_exp_ptr = REAL(log_exposure);
  double sum_exp_obs = 0.0;
  for (int i = 0; i < n; ++i) sum_exp_obs += std::exp(log_exp_ptr[i]);
  const double sum_exp_ref = static_cast<double>(n) * std::exp(log_ref_exposure);

  NumericMatrix fitted_out = Rcpp::no_init_matrix(n_genes, n);
  NumericMatrix lower_out = Rcpp::no_init_matrix(n_genes, n);
  NumericMatrix upper_out = Rcpp::no_init_matrix(n_genes, n);
  NumericVector pvalue_out(n_genes, NA_REAL);
  NumericVector rsq_out(n_genes, NA_REAL);
  NumericVector dev_out(n_genes, NA_REAL);
  NumericVector peak_out(n_genes, NA_REAL);
  NumericVector valley_out(n_genes, NA_REAL);
  IntegerVector n_above_out(n_genes, NA_INTEGER);
  LogicalVector ok_out(n_genes, false);

  const double* Y_ptr = REAL(Y);
  const double* t_ptr = REAL(time_vec);
  std::vector<double> y_row(n);
  std::vector<double> mu_buf(n);
  std::vector<double> eta_buf(n);
  std::vector<double> mu_best(n);
  std::vector<double> eta_best(n);
  constexpr int lg_max = 64;
  double lg_tbl[lg_max];

  constexpr double phi_gr = 0.6180339887498949;

  for (int g = 0; g < n_genes; ++g) {
    double y_sum = 0.0;
    double y_min = std::numeric_limits<double>::infinity();
    bool all_fin = true;
    for (int i = 0; i < n; ++i) {
      const double v = Y_ptr[g + static_cast<std::size_t>(i) * n_genes];
      if (!R_finite(v)) { all_fin = false; break; }
      y_row[i] = v;
      y_sum += v;
      if (v < y_min) y_min = v;
    }
    if (!all_fin) continue;
    int n_above = 0;
    const double y_mean = y_sum / static_cast<double>(n);
    double sst = 0.0;
    for (int i = 0; i < n; ++i) {
      if (y_row[i] > y_min) ++n_above;
      const double d = y_row[i] - y_mean;
      sst += d * d;
    }
    n_above_out[g] = n_above;

    if (!is_nb[g]) {
      // Exact Gaussian penalized spline via REML
      arma::vec y_vec(y_row.data(), n, false, true);
      arma::vec Xty = X_arma.t() * y_vec;
      const double yty = arma::dot(y_vec, y_vec);
      const double df_reml = std::max(1.0, static_cast<double>(n - (p - rank_S)));

      auto eval_gauss_reml = [&](double log_lam) -> double {
        const double lam = std::exp(log_lam);
        arma::mat H = XtX + lam * S_arma;
        H.diag() += 1e-10;
        arma::vec b;
        if (!arma::solve(b, H, Xty, arma::solve_opts::likely_sympd)) {
          return -std::numeric_limits<double>::infinity();
        }
        double logdet_H = 0.0, sign = 0.0;
        arma::log_det(logdet_H, sign, H);
        if (sign <= 0.0 || !std::isfinite(logdet_H)) {
          return -std::numeric_limits<double>::infinity();
        }
        // rss + lam * b'Sb = y'y - b' X'y
        const double quad = std::max(1e-15, yty - arma::dot(b, Xty));
        return -0.5 * df_reml * std::log(quad / df_reml) +
          0.5 * (rank_S * log_lam + logdet_S_pos) - 0.5 * logdet_H;
      };

      double a = -10.0, b_hi = 18.0;
      double c1 = b_hi - phi_gr * (b_hi - a);
      double c2 = a + phi_gr * (b_hi - a);
      double f1 = eval_gauss_reml(c1), f2 = eval_gauss_reml(c2);
      for (int it = 0; it < 28; ++it) {
        if (f1 > f2) {
          b_hi = c2; c2 = c1; f2 = f1;
          c1 = b_hi - phi_gr * (b_hi - a);
          f1 = eval_gauss_reml(c1);
        } else {
          a = c1; c1 = c2; f1 = f2;
          c2 = a + phi_gr * (b_hi - a);
          f2 = eval_gauss_reml(c2);
        }
      }
      const double best_lam = std::exp(0.5 * (a + b_hi));
      arma::mat H = XtX + best_lam * S_arma;
      H.diag() += 1e-10;
      arma::vec beta;
      arma::mat Hinv;
      if (!arma::solve(beta, H, Xty, arma::solve_opts::likely_sympd) ||
          !arma::inv_sympd(Hinv, H)) {
        continue;
      }
      arma::vec fit_v = X_arma * beta;
      double rss = 0.0;
      for (int i = 0; i < n; ++i) {
        const double r = y_row[i] - fit_v[i];
        rss += r * r;
      }
      arma::mat Fmat = Hinv * XtX;
      const double edf_tot = std::max(1.0, std::min(static_cast<double>(p), arma::trace(Fmat)));
      arma::mat F_ss = Fmat.submat(1, 1, p - 1, p - 1);
      const double ref_df = std::min(static_cast<double>(p - 1), arma::trace(2.0 * F_ss - F_ss * F_ss));
      const double df_res = std::max(1.0, static_cast<double>(n) - edf_tot);
      const double phi_hat = rss / df_res;
      arma::mat Vp = phi_hat * Hinv;

      arma::vec beta_s = beta.subvec(1, p - 1);
      arma::mat Vp_ss = Vp.submat(1, 1, p - 1, p - 1);
      const double pval = (phi_hat > 0.0)
        ? wood_smooth_pvalue(Vp_ss, beta_s, ref_df, df_res, true)
        : 1.0;
      const double dev_expl = sst > 0.0 ? std::min(1.0, 1.0 - rss / sst) : 0.0;
      const double rsq = sst > 0.0
        ? std::min(1.0, 1.0 - (rss / df_res) / (sst / std::max(1.0, static_cast<double>(n - 1))))
        : 0.0;

      int pk_i = 0, vl_i = 0;
      double pk_v = -std::numeric_limits<double>::infinity();
      double vl_v = std::numeric_limits<double>::infinity();
      for (int i = 0; i < n; ++i) {
        const double* xi = X_row.data() + static_cast<std::size_t>(i) * p;
        double var_i = 0.0;
        for (int r = 0; r < p; ++r) {
          double acc = 0.0;
          for (int c = 0; c < p; ++c) acc += Vp(r, c) * xi[c];
          var_i += xi[r] * acc;
        }
        const double se_i = std::sqrt(std::max(0.0, var_i));
        const double fi = fit_v[i];
        fitted_out(g, i) = fi;
        lower_out(g, i) = fi - 2.0 * se_i;
        upper_out(g, i) = fi + 2.0 * se_i;
        if (fi > pk_v) { pk_v = fi; pk_i = i; }
        if (fi < vl_v) { vl_v = fi; vl_i = i; }
      }
      pvalue_out[g] = pval;
      rsq_out[g] = rsq;
      dev_out[g] = dev_expl;
      peak_out[g] = t_ptr[pk_i];
      valley_out[g] = t_ptr[vl_i];
      ok_out[g] = true;
    } else {
      // Negative Binomial penalized spline via Laplace REML
      if (y_min < 0.0 || y_sum <= 0.0) continue;
      const double* off_ptr = use_exposure[g] ? log_exp_ptr : log_ref_vec.data();
      const double denom_exp = use_exposure[g] ? sum_exp_obs : sum_exp_ref;
      const double b0_null = std::log(std::max(1e-12, y_sum / std::max(1e-12, denom_exp)));

      arma::vec beta_warm(p, arma::fill::zeros);
      beta_warm[0] = b0_null;

      const double var_y = sst / std::max(1.0, static_cast<double>(n - 1));
      double best_lth = (var_y > y_mean * 1.01)
        ? std::log(std::max(0.05, (y_mean * y_mean) / (var_y - y_mean)))
        : 3.0;
      best_lth = std::max(-3.0, std::min(7.0, best_lth));
      double best_llam = 2.0;

      auto fill_lg_tbl = [&](double theta, double& lg_theta) {
        lg_theta = std::lgamma(theta);
        lg_tbl[0] = 0.0;
        for (int k = 1; k < lg_max; ++k) {
          lg_tbl[k] = std::lgamma(static_cast<double>(k) + theta) - lg_theta -
            std::lgamma(static_cast<double>(k + 1));
        }
      };

      double cached_lth = std::numeric_limits<double>::quiet_NaN();
      double cached_lg_theta = 0.0;

      auto eval_nb_reml = [&](double log_lam, double log_th, arma::vec& warm) -> double {
        const double lam = std::exp(log_lam);
        const double th = std::exp(log_th);
        if (log_th != cached_lth) {
          fill_lg_tbl(th, cached_lg_theta);
          cached_lth = log_th;
        }
        NbIrlsResult r = solve_nb_irls(
          X_row.data(), n, p, S_arma, y_row.data(), off_ptr,
          lam, th, lg_tbl, lg_max, cached_lg_theta, warm, mu_buf, eta_buf, 16, 1e-5
        );
        if (!r.ok) return -std::numeric_limits<double>::infinity();
        warm = r.beta;
        const double pen = 0.5 * lam * arma::dot(r.beta, S_arma * r.beta);
        return r.ll - pen + 0.5 * (rank_S * log_lam + logdet_S_pos) - 0.5 * r.logdet_H;
      };

      // Fast exact safeguarded Newton update for log(theta) given fixed mu & eta
      auto eval_nb_ll_mu = [&](double th, const std::vector<double>& mu_cur, const std::vector<double>& eta_cur) -> double {
        double lg_th_loc = 0.0;
        fill_lg_tbl(th, lg_th_loc);
        cached_lth = std::numeric_limits<double>::quiet_NaN();
        return nb_loglik_fast(y_row.data(), mu_cur.data(), eta_cur.data(), n, th, lg_tbl, lg_max, lg_th_loc);
      };

      auto update_lth_newton = [&](double cur_lth, const std::vector<double>& mu_cur, const std::vector<double>& eta_cur) -> double {
        double lt = cur_lth;
        double cur_ll = eval_nb_ll_mu(std::exp(lt), mu_cur, eta_cur);
        if (!std::isfinite(cur_ll)) return cur_lth;
        for (int it = 0; it < 6; ++it) {
          const double th = std::exp(lt);
          constexpr int DGT_MAX = 64;
          double dg_diff[DGT_MAX];
          double tg_diff[DGT_MAX];
          dg_diff[0] = 0.0;
          tg_diff[0] = 0.0;
          for (int k = 1; k < DGT_MAX; ++k) {
            const double inv_tk = 1.0 / (th + static_cast<double>(k - 1));
            dg_diff[k] = dg_diff[k - 1] + inv_tk;
            tg_diff[k] = tg_diff[k - 1] - inv_tk * inv_tk;
          }
          bool has_base_gt = false;
          double dg_th = 0.0;
          double tg_th = 0.0;
          double g1 = 0.0;
          double g2 = 0.0;
          const double log_th = std::log(th);
          const double inv_th = 1.0 / th;
          for (int i = 0; i < n; ++i) {
            const double yi = y_row[i];
            const double mui = mu_cur[i];
            const double den = th + mui;
            const double inv_den = 1.0 / den;
            double d1 = log_th - std::log(den) + 1.0 - (yi + th) * inv_den;
            double d2 = inv_th - 2.0 * inv_den + (yi + th) * inv_den * inv_den;
            if (yi > 0.0) {
              const int ki = static_cast<int>(yi);
              if (ki > 0 && ki < DGT_MAX && static_cast<double>(ki) == yi) {
                d1 += dg_diff[ki];
                d2 += tg_diff[ki];
              } else {
                if (!has_base_gt) {
                  dg_th = R::digamma(th);
                  tg_th = R::trigamma(th);
                  has_base_gt = true;
                }
                d1 += R::digamma(yi + th) - dg_th;
                d2 += R::trigamma(yi + th) - tg_th;
              }
            }
            g1 += d1;
            g2 += d2;
          }
          // Derivatives wrt lt = log(th): dL/dlt = th * g1; d2L/dlt2 = th * g1 + th^2 * g2
          const double dl = th * g1;
          const double d2l = th * g1 + th * th * g2;
          if (!std::isfinite(dl) || !std::isfinite(d2l) || std::abs(dl) <= 1e-9) break;
          double step = (d2l < -1e-9) ? (-dl / d2l) : (dl > 0.0 ? 0.5 : -0.5);
          if (step > 1.5) step = 1.5;
          else if (step < -1.5) step = -1.5;
          bool accepted = false;
          for (int ls = 0; ls < 4; ++ls) {
            const double cand_lt = std::max(-3.5, std::min(8.0, lt + step));
            if (std::abs(cand_lt - lt) < 1e-9) break;
            const double cand_ll = eval_nb_ll_mu(std::exp(cand_lt), mu_cur, eta_cur);
            if (std::isfinite(cand_ll) && cand_ll >= cur_ll - 1e-9 * (1.0 + std::abs(cur_ll))) {
              const double moved = std::abs(cand_lt - lt);
              lt = cand_lt;
              cur_ll = cand_ll;
              accepted = true;
              if (moved < 2e-3) return lt;
              break;
            }
            step *= 0.5;
          }
          if (!accepted) break;
        }
        return lt;
      };

      // Two fast outer rounds: golden-section on log_lambda (caching best mu/eta) +
      // safeguarded Newton on log_theta, plus conditional 3-point parabolic lambda polish.
      double lth_delta = 1.0;
      for (int round = 0; round < 2; ++round) {
        double a = (round == 0) ? -5.0 : std::max(-7.0, best_llam - 2.5);
        double b_hi = (round == 0) ? 15.0 : std::min(17.0, best_llam + 2.5);
        double c1 = b_hi - phi_gr * (b_hi - a);
        double c2 = a + phi_gr * (b_hi - a);
        double best_f = -std::numeric_limits<double>::infinity();
        bool have_best = false;
        auto track_eval = [&](double ll_cand) -> double {
          double fv = eval_nb_reml(ll_cand, best_lth, beta_warm);
          if (std::isfinite(fv) && fv > best_f) {
            best_f = fv;
            mu_best = mu_buf;
            eta_best = eta_buf;
            have_best = true;
          }
          return fv;
        };
        double f1 = track_eval(c1);
        double f2 = track_eval(c2);
        const int n_it = (round == 0) ? 7 : 3;
        for (int it = 0; it < n_it; ++it) {
          if (f1 > f2) {
            b_hi = c2; c2 = c1; f2 = f1;
            c1 = b_hi - phi_gr * (b_hi - a);
            f1 = track_eval(c1);
          } else {
            a = c1; c1 = c2; f1 = f2;
            c2 = a + phi_gr * (b_hi - a);
            f2 = track_eval(c2);
          }
        }
        best_llam = 0.5 * (a + b_hi);
        if (have_best) {
          const double prev_lth = best_lth;
          best_lth = update_lth_newton(best_lth, mu_best, eta_best);
          lth_delta = std::abs(best_lth - prev_lth);
        }
      }
      // Conditional 3-point parabolic polish on log_lambda only if theta moved materially
      if (lth_delta >= 0.03) {
        const double h_step = 1.0;
        const double fm = eval_nb_reml(best_llam - h_step, best_lth, beta_warm);
        const double f0 = eval_nb_reml(best_llam, best_lth, beta_warm);
        const double fp = eval_nb_reml(best_llam + h_step, best_lth, beta_warm);
        if (std::isfinite(fm) && std::isfinite(f0) && std::isfinite(fp)) {
          const double denom_q = 2.0 * (fm - 2.0 * f0 + fp);
          if (denom_q < -1e-9) {
            double shift = h_step * (fm - fp) / denom_q;
            if (shift > h_step) shift = h_step;
            else if (shift < -h_step) shift = -h_step;
            best_llam = std::max(-7.0, std::min(17.0, best_llam + shift));
          } else if (fp > f0 && fp >= fm) {
            best_llam = std::min(17.0, best_llam + h_step);
          } else if (fm > f0 && fm > fp) {
            best_llam = std::max(-7.0, best_llam - h_step);
          }
        }
      }

      const double final_lam = std::exp(best_llam);
      const double final_th = std::exp(best_lth);
      fill_lg_tbl(final_th, cached_lg_theta);
      cached_lth = best_lth;
      NbIrlsResult fit = solve_nb_irls(
        X_row.data(), n, p, S_arma, y_row.data(), off_ptr,
        final_lam, final_th, lg_tbl, lg_max, cached_lg_theta, beta_warm, mu_buf, eta_buf, 25, 1e-7
      );
      if (!fit.ok) continue;

      arma::mat Vp;
      if (!arma::inv_sympd(Vp, fit.H)) continue;
      arma::mat Fmat = Vp * fit.XtWX;
      const double edf_tot = std::max(1.0, std::min(static_cast<double>(p), arma::trace(Fmat)));
      arma::mat F_ss = Fmat.submat(1, 1, p - 1, p - 1);
      const double ref_df = std::min(static_cast<double>(p - 1), arma::trace(2.0 * F_ss - F_ss * F_ss));

      arma::vec beta_s = fit.beta.subvec(1, p - 1);
      arma::mat Vp_ss = Vp.submat(1, 1, p - 1, p - 1);
      const double pval = wood_smooth_pvalue(Vp_ss, beta_s, ref_df, 0.0, false);

      // NB deviance & exact NB intercept-only null deviance (with convergence guard)
      const double dev_fit = nb_deviance(y_row.data(), mu_buf.data(), n, final_th);
      double b0_nb = b0_null;
      const double inv_fth = 1.0 / final_th;
      bool null_conv = false;
      for (int it0 = 0; it0 < 15; ++it0) {
        double g0 = 0.0, h0 = 0.0;
        for (int i = 0; i < n; ++i) {
          double e0 = b0_nb + off_ptr[i];
          if (e0 > 18.0) e0 = 18.0; else if (e0 < -18.0) e0 = -18.0;
          const double m0 = std::exp(e0);
          const double inv_d = 1.0 / (1.0 + m0 * inv_fth);
          g0 += (y_row[i] - m0) * inv_d;
          h0 += m0 * inv_d;
        }
        if (h0 <= 1e-12) break;
        double d0 = g0 / h0;
        if (d0 > 2.0) d0 = 2.0; else if (d0 < -2.0) d0 = -2.0;
        b0_nb += d0;
        if (std::abs(d0) < 1e-7) {
          null_conv = true;
          break;
        }
      }
      if (!null_conv) continue;
      std::vector<double> mu_null(n);
      for (int i = 0; i < n; ++i) {
        double e0 = b0_nb + off_ptr[i];
        if (e0 > 18.0) e0 = 18.0; else if (e0 < -18.0) e0 = -18.0;
        mu_null[i] = std::exp(e0);
      }
      const double dev_null = nb_deviance(y_row.data(), mu_null.data(), n, final_th);
      const double dev_expl = dev_null > 0.0
        ? std::min(1.0, 1.0 - dev_fit / dev_null)
        : 0.0;
      double rss = 0.0;
      for (int i = 0; i < n; ++i) {
        const double d = y_row[i] - mu_buf[i];
        rss += d * d;
      }
      const double df_res = std::max(1.0, static_cast<double>(n) - edf_tot);
      const double rsq = sst > 0.0
        ? std::min(1.0, 1.0 - (rss / df_res) / (sst / std::max(1.0, static_cast<double>(n - 1))))
        : 0.0;

      // Reference-scale predictions (eta_ref = X * beta + log_ref_exposure)
      const double* bp = fit.beta.memptr();
      int pk_i = 0, vl_i = 0;
      double pk_v = -std::numeric_limits<double>::infinity();
      double vl_v = std::numeric_limits<double>::infinity();
      for (int i = 0; i < n; ++i) {
        const double* xi = X_row.data() + static_cast<std::size_t>(i) * p;
        double eta_r = log_ref_exposure;
        double var_i = 0.0;
        for (int r = 0; r < p; ++r) {
          eta_r += xi[r] * bp[r];
          double acc = 0.0;
          for (int c = 0; c < p; ++c) acc += Vp(r, c) * xi[c];
          var_i += xi[r] * acc;
        }
        const double se_i = std::sqrt(std::max(0.0, var_i));
        const double fi = std::exp(std::max(-18.0, std::min(18.0, eta_r)));
        const double lo = std::exp(std::max(-18.0, std::min(18.0, eta_r - 2.0 * se_i)));
        const double hi = std::exp(std::max(-18.0, std::min(18.0, eta_r + 2.0 * se_i)));
        fitted_out(g, i) = fi;
        lower_out(g, i) = lo;
        upper_out(g, i) = hi;
        if (fi > pk_v) { pk_v = fi; pk_i = i; }
        if (fi < vl_v) { vl_v = fi; vl_i = i; }
      }
      pvalue_out[g] = pval;
      rsq_out[g] = rsq;
      dev_out[g] = dev_expl;
      peak_out[g] = t_ptr[pk_i];
      valley_out[g] = t_ptr[vl_i];
      ok_out[g] = true;
    }
  }

  return List::create(
    _["fitted"] = fitted_out,
    _["lower"] = lower_out,
    _["upper"] = upper_out,
    _["pvalue"] = pvalue_out,
    _["r.sq"] = rsq_out,
    _["dev.expl"] = dev_out,
    _["peaktime"] = peak_out,
    _["valleytime"] = valley_out,
    _["n_above_min"] = n_above_out,
    _["ok"] = ok_out
  );
}
