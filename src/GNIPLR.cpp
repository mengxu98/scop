#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

namespace {

double gniplr_cor(const arma::rowvec& x, const arma::rowvec& y) {
  const double mx = arma::mean(x);
  const double my = arma::mean(y);
  const arma::rowvec xc = x - mx;
  const arma::rowvec yc = y - my;
  const double sx = std::sqrt(arma::dot(xc, xc));
  const double sy = std::sqrt(arma::dot(yc, yc));
  const double denom = sx * sy;
  if (!std::isfinite(denom) || denom <= 0.0) return 0.0;
  const double out = arma::dot(xc, yc) / denom;
  return std::isfinite(out) ? out : 0.0;
}

arma::mat gniplr_poly_raw(const arma::vec& x, int degree) {
  degree = std::max(1, degree);
  arma::mat out(x.n_elem, degree);
  for (int d = 1; d <= degree; ++d) {
    out.col(d - 1) = arma::pow(x, d);
  }
  return out;
}

double gniplr_soft_threshold(double x, double lambda) {
  if (x > lambda) return x - lambda;
  if (x < -lambda) return x + lambda;
  return 0.0;
}

auto gniplr_projector(const arma::vec& x, int degree, double alpha) {
  const arma::uword n = x.n_elem;
  arma::vec t(n);
  for (arma::uword i = 0; i < n; ++i) {
    t[i] = n <= 1 ? x[0] : x[0] + (x[n - 1] - x[0]) * static_cast<double>(i) /
      static_cast<double>(n - 1);
  }
  degree = std::min(std::max(1, degree), std::max(1, static_cast<int>(n) - 2));
  arma::mat X = gniplr_poly_raw(x, degree);
  arma::rowvec mu = arma::mean(X, 0);
  arma::rowvec sd(X.n_cols, arma::fill::ones);
  for (arma::uword j = 0; j < X.n_cols; ++j) {
    const arma::vec centered = X.col(j) - mu[j];
    const double s = std::sqrt(arma::mean(arma::square(centered)));
    sd[j] = (std::isfinite(s) && s > 0.0) ? s : 1.0;
    X.col(j) = (X.col(j) - mu[j]) / sd[j];
  }
  arma::vec beta(X.n_cols, arma::fill::zeros);
  const double intercept = arma::mean(t);
  arma::vec yc = t - intercept;
  arma::vec resid = yc;
  const double lambda = std::max(0.0, alpha);
  const double inv_n = 1.0 / static_cast<double>(n);
  const arma::rowvec norms = arma::sum(arma::square(X), 0);
  constexpr double relative_tol = 1e-4;
  const double gap_tol = relative_tol * arma::dot(yc, yc);
  for (int iter = 0; iter < 1000; ++iter) {
    double max_beta = 0.0;
    double max_delta = 0.0;
    for (arma::uword j = 0; j < X.n_cols; ++j) {
      const double old = beta[j];
      resid += X.col(j) * old;
      const double rho = arma::dot(X.col(j), resid) * inv_n;
      const double z = norms[j] * inv_n;
      beta[j] = z > 0.0 ? gniplr_soft_threshold(rho, lambda) / z : 0.0;
      resid -= X.col(j) * beta[j];
      max_delta = std::max(max_delta, std::abs(beta[j] - old));
      max_beta = std::max(max_beta, std::abs(beta[j]));
    }
    if (max_beta == 0.0 || max_delta / max_beta < relative_tol) {
      const double dual_norm = arma::abs(X.t() * resid).max() * inv_n;
      const double dual_scale = dual_norm > lambda ? lambda / dual_norm : 1.0;
      const double gap = .5 * arma::dot(resid, resid) * (1.0 + dual_scale * dual_scale) +
        lambda * n * arma::accu(arma::abs(beta)) - dual_scale * arma::dot(resid, yc);
      if (gap < gap_tol) break;
    }
  }
  return [degree, mu = std::move(mu), sd = std::move(sd),
          beta = std::move(beta), intercept](const arma::vec& values) {
    arma::mat P = gniplr_poly_raw(values, degree);
    for (arma::uword j = 0; j < P.n_cols; ++j)
      P.col(j) = (P.col(j) - mu[j]) / sd[j];
    arma::vec pred = intercept + P * beta;
    pred.replace(arma::datum::nan, 0.0);
    pred.replace(arma::datum::inf, 0.0);
    return pred;
  };
}

double gniplr_rss(const arma::vec& y, const arma::mat& X) {
  arma::vec beta = arma::pinv(X) * y;
  arma::vec resid = X * beta - y;
  const double rss = arma::dot(resid, resid);
  return std::isfinite(rss) ? rss : std::numeric_limits<double>::infinity();
}

double gniplr_granger_lag(const arma::vec& a, const arma::vec& b, int lag) {
  const int n = static_cast<int>(a.n_elem);
  if (lag < 1 || n <= (2 * lag + 1)) return 1.0;
  const int rows = n - lag;
  arma::vec y(rows);
  arma::mat full(rows, 1 + 2 * lag, arma::fill::ones);
  arma::mat restricted(rows, 1 + lag, arma::fill::ones);
  for (int r = 0; r < rows; ++r) {
    y[r] = b[r];
    for (int l = 1; l <= lag; ++l) {
      full(r, l) = a[r + l];
      full(r, lag + l) = b[r + l];
      restricted(r, l) = b[r + l];
    }
  }
  const double rssu = gniplr_rss(y, full);
  const double rssr = gniplr_rss(y, restricted);
  const double df2 = static_cast<double>(n - (2 * lag + 1));
  const double denom = rssu / df2;
  if (!std::isfinite(rssu) || !std::isfinite(rssr) || denom <= 0.0) return 1.0;
  const double fval = ((rssr - rssu) / static_cast<double>(lag)) / denom;
  if (!std::isfinite(fval) || fval < 0.0) return 1.0;
  const double p = R::pf(fval, static_cast<double>(lag), df2, false, false);
  return std::isfinite(p) ? p : 1.0;
}

double gniplr_granger(
  const arma::vec& aa,
  const arma::vec& b,
  const std::vector<arma::uword>& order,
  int max_lag
) {
  max_lag = std::max(1, std::min(3, max_lag));
  arma::vec bb(b.n_elem);
  for (arma::uword i = 0; i < b.n_elem; ++i)
    bb[i] = (300.0 * b[order[i]]) / 90001.0;
  double best = 1.0;
  for (int lag = 1; lag <= max_lag; ++lag) {
    best = std::min(best, gniplr_granger_lag(aa, bb, lag));
  }
  return best;
}

}

// [[Rcpp::export]]
List gniplr_cpp(
  arma::mat expression,
  IntegerVector target_idx,
  double correlation_threshold = 0.3,
  int lasso_degree = 30,
  double lasso_alpha = 0.1,
  int max_lag = 3
) {
  const int gene_num = static_cast<int>(expression.n_rows);
  const int cell_num = static_cast<int>(expression.n_cols);
  max_lag = std::max(1, std::min(3, max_lag));
  const int min_cells = max_lag == 1 ? 4 : (max_lag == 2 ? 6 : 8);
  if (cell_num < min_cells) {
    thisutils::log_message_fmt("error", "GNIPLR requires at least %d cells for max_lag=%d",  min_cells,  max_lag);
  }
  arma::mat corr(gene_num, gene_num, arma::fill::eye);
  for (int i = 0; i < gene_num; ++i) {
    for (int j = i + 1; j < gene_num; ++j) {
      const double c = gniplr_cor(expression.row(i), expression.row(j));
      corr(i, j) = c;
      corr(j, i) = c;
    }
  }
  std::vector<char> is_target(gene_num, 0);
  for (int k = 0; k < target_idx.size(); ++k) {
    const int idx = target_idx[k] - 1;
    if (idx >= 0 && idx < gene_num) is_target[idx] = 1;
  }
  arma::mat grn(gene_num, gene_num, arma::fill::zeros);
  std::vector<int> regulators;
  std::vector<int> targets;
  std::vector<double> pvalues;
  std::vector<double> importance;
  const std::size_t reserve_edges = std::min(
    static_cast<std::size_t>(gene_num) * static_cast<std::size_t>(gene_num),
    static_cast<std::size_t>(gene_num) * 64U
  );
  regulators.reserve(reserve_edges);
  targets.reserve(reserve_edges);
  pvalues.reserve(reserve_edges);
  importance.reserve(reserve_edges);
  std::vector<int> eligible;
  std::vector<arma::uword> order(cell_num), projected_order(cell_num);
  arma::vec sorted(cell_num), target(cell_num), aa(cell_num);
  for (int i = 0; i < gene_num; ++i) {
    double mpmax = 0.0;
    for (int j = 0; j < gene_num; ++j) {
      if (i != j) mpmax = std::max(mpmax, std::abs(corr(i, j)));
    }
    if (mpmax <= 0.0) continue;
    eligible.clear();
    for (int j = 0; j < gene_num; ++j) {
      if (i == j || !is_target[j]) continue;
      if (std::abs(corr(i, j)) < mpmax * correlation_threshold) continue;
      eligible.push_back(j);
    }
    if (eligible.empty()) continue;
    for (int c = 0; c < cell_num; ++c) order[c] = c;
    std::stable_sort(order.begin(), order.end(), [&](arma::uword a, arma::uword b) {
      return expression(i, a) < expression(i, b);
    });
    for (int c = 0; c < cell_num; ++c) sorted[c] = expression(i, order[c]);
    const auto project = gniplr_projector(sorted, lasso_degree, lasso_alpha);
    const arma::vec a = project(sorted);
    for (int c = 0; c < cell_num; ++c) projected_order[c] = c;
    std::stable_sort(projected_order.begin(), projected_order.end(),
      [&](arma::uword lhs, arma::uword rhs) { return a[lhs] < a[rhs]; });
    for (int c = 0; c < cell_num; ++c) aa[c] = (300.0 * a[projected_order[c]]) / 90001.0;
    for (const int j : eligible) {
      for (int c = 0; c < cell_num; ++c) target[c] = expression(j, order[c]);
      const arma::vec b = project(target);
      if (arma::approx_equal(a, b, "absdiff", 0.0)) continue;
      const double p = gniplr_granger(aa, b, projected_order, max_lag);
      if (!std::isfinite(p) || p <= 0.0) continue;
      grn(i, j) = p;
      regulators.push_back(i + 1);
      targets.push_back(j + 1);
      pvalues.push_back(p);
      importance.push_back(-std::log10(std::max(
        p,
        std::numeric_limits<double>::min()
      )));
    }
  }
  return List::create(
    _["adjacency"] = DataFrame::create(
      _["regulator"] = regulators,
      _["target"] = targets,
      _["importance"] = importance,
      _["pvalue"] = pvalues,
      _["stringsAsFactors"] = false
    ),
    _["grn_matrix"] = grn
  );
}
