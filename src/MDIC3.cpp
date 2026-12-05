#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include <cmath>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

namespace {

arma::mat mdic3_log10_positive(const arma::mat& x) {
  arma::mat out(x.n_rows, x.n_cols, arma::fill::zeros);
  for (arma::uword k = 0; k < x.n_elem; ++k) {
    const double value = x[k];
    if (value > 1.0 && std::isfinite(value)) out[k] = std::log10(value);
  }
  return out;
}

arma::mat mdic3_cellular_raw(const arma::mat& m) {
  arma::mat out(m.n_rows, m.n_cols, arma::fill::none);
  for (arma::uword j = 0; j < m.n_cols; ++j) {
    for (arma::uword i = 0; i < m.n_rows; ++i) {
      const double a = m(i, j), b = m(j, i);
      out(i,j) = (a > 0.0 && std::isfinite(a) ? a : 0.0) +
        (b < 0.0 && std::isfinite(b) ? -b : 0.0);
    }
  }
  return out;
}

arma::mat mdic3_type_raw(const arma::mat& cellular, const IntegerVector& group) {
  const int n_cells = static_cast<int>(cellular.n_rows);
  int n_groups = 0;
  for (int i = 0; i < group.size(); ++i) {
    if (IntegerVector::is_na(group[i]) || group[i] < 1) {
      thisutils::log_message("mdic3_score_cpp: group ids must be positive integers without NA", "error");
    }
    if (group[i] > n_groups) n_groups = group[i];
  }
  arma::mat out(n_groups, n_groups, arma::fill::zeros);
  for (int i = 0; i < n_cells; ++i) {
    const int gi = group[i] - 1;
    for (int j = 0; j < n_cells; ++j) {
      const int gj = group[j] - 1;
      const double value = cellular(i, j);
      if (!std::isfinite(value) || value == 0.0) continue;
      out(gi, gj) += value;
    }
  }
  return out;
}

}

// [[Rcpp::export]]
List mdic3_score_cpp(NumericMatrix expression, NumericMatrix grn, IntegerVector group) {
  const int n_genes = expression.nrow();
  const int n_cells = expression.ncol();
  if (grn.nrow() != n_genes || grn.ncol() != n_genes) {
    thisutils::log_message("mdic3_score_cpp: grn must be a square gene-by-gene matrix aligned to expression rows", "error");
  }
  if (group.size() != n_cells) {
    thisutils::log_message("mdic3_score_cpp: group length must match expression columns", "error");
  }
  if (n_genes < 1 || n_cells < 2) {
    thisutils::log_message("mdic3_score_cpp: expression must contain at least one gene and two cells", "error");
  }

  arma::mat aa = as<arma::mat>(expression);
  arma::mat grn_mat = as<arma::mat>(grn);
  aa.replace(arma::datum::nan, 0.0);
  grn_mat.replace(arma::datum::nan, 0.0);

  const char* svd_method = sizeof(arma::blas_int) < 8 &&
    std::min(n_genes, n_cells) > 23000 ? "std" : "dc";
  arma::mat u, v;
  arma::vec s;
  if (!arma::svd_econ(u, s, v, aa, "both", svd_method)) {
    thisutils::log_message("mdic3_score_cpp: SVD failed", "error");
  }
  arma::mat t_mat(n_genes, n_cells, arma::fill::zeros);
  if (grn_mat.is_finite() && s.is_finite()) {
    for (arma::uword j = 0; j < s.n_elem; ++j) {
      if (s[j] == 0.0) continue;
      const double* from = grn_mat.colptr(j);
      double* to = t_mat.colptr(j);
      for (int i = 0; i < n_genes; ++i) to[i] = 0.0 + from[i] * s[j];
    }
  } else {
    for (arma::uword j = 0; j < s.n_elem; ++j) t_mat(j, j) = s[j];
    t_mat = grn_mat * t_mat;
  }
  if (!arma::svd_econ(u, s, v, t_mat, "both", svd_method)) {
    thisutils::log_message("mdic3_score_cpp: pseudoinverse SVD failed", "error");
  }
  const double cutoff = 1e-15 * s[0];
  const arma::uword rank = arma::accu(s > cutoff);
  arma::mat m;
  if (rank == 0) {
    m.zeros(n_cells, n_cells);
  } else {
    const arma::vec reciprocal = 1.0 / s.head(rank);
    const arma::mat u_scaled = arma::diagmat(reciprocal) * u.head_cols(rank).t();
    const arma::mat inverse = v.head_cols(rank) * u_scaled;
    m = inverse * aa;
  }
  const arma::mat cellular = mdic3_cellular_raw(m);
  const arma::mat cellular_log = mdic3_log10_positive(cellular);
  const arma::mat type_raw = mdic3_type_raw(cellular, group);
  const arma::mat type_log = mdic3_log10_positive(type_raw);

  return List::create(
    _["mdic3_matrix"] = wrap(m),
    _["cellular_communication"] = wrap(cellular),
    _["cellular_communication_log"] = wrap(cellular_log),
    _["celltype_communication_raw"] = wrap(type_raw),
    _["celltype_communication"] = wrap(type_log)
  );
}
