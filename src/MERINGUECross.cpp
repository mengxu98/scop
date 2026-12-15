// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <limits>

// [[Rcpp::export(rng = false)]]
SEXP meringue_spatial_cross_cpp(arma::mat expression, arma::mat weight,
    Rcpp::Nullable<Rcpp::IntegerMatrix> pairs = R_NilValue) {
  if (expression.n_cols != weight.n_rows || weight.n_rows != weight.n_cols ||
      expression.is_empty() || !expression.is_finite() || !weight.is_finite() ||
      weight.min() < 0.0) return R_NilValue;
  arma::vec weights_by_row = arma::sum(weight, 1);
  weights_by_row.transform([](double value) { return value == 0.0 ? 1.0 : value; });
  weight.each_col() /= weights_by_row;
  const double total = arma::sum(arma::sum(weight));
  if (!(total > 0.0) || !std::isfinite(total)) return R_NilValue;
  arma::vec variance(expression.n_rows);
  for (arma::uword i = 0; i < expression.n_rows; ++i) {
    arma::vec row = arma::conv_to<arma::vec>::from(expression.row(i));
    row -= arma::mean(row);
    const arma::vec squared = arma::pow(row, 2);
    variance[i] = arma::sum(squared);
    if (!std::isfinite(variance[i]) || variance[i] > 1e150 ||
        (variance[i] > 0.0 && variance[i] < 1e-150)) return R_NilValue;
    expression.row(i) = row.t();
  }
  const arma::sp_mat sparse(weight);
  const double norm = static_cast<double>(weight.n_rows) / total;
  if (pairs.isNotNull()) {
    const Rcpp::IntegerMatrix pair_matrix(pairs);
    if (pair_matrix.ncol() != 2) return R_NilValue;
    Rcpp::NumericVector exact(pair_matrix.nrow());
    const arma::mat centered = expression.t();
    arma::vec column_sums(weight.n_cols);
    sparse.sync();
    for (int p = 0; p < pair_matrix.nrow(); ++p) {
      const int first = pair_matrix(p, 0), second = pair_matrix(p, 1);
      if (first < 1 || second < 1 || static_cast<arma::uword>(first) > expression.n_rows ||
          static_cast<arma::uword>(second) > expression.n_rows) return R_NilValue;
      const arma::uword i = first - 1, j = second - 1;
      if (p % 128 == 0) Rcpp::checkUserInterrupt();
      const double* x = centered.colptr(i);
      const double* y = centered.colptr(j);
      for (arma::uword col = 0; col < sparse.n_cols; ++col) {
        double even = 0.0, odd = 0.0;
        const double xc = x[col], yc = y[col];
        const auto end = sparse.col_ptrs[col+1];
        for (arma::uword w = sparse.col_ptrs[col]; w < end; ++w) {
          const auto row = sparse.row_indices[w];
          const volatile double a = x[row] * yc;
          const volatile double b = y[row] * xc;
          const volatile double value = sparse.values[w] * (a+b);
          if (row % 2 == 0) even += value;
          else odd += value;
        }
        column_sums[col] = even + odd;
      }
      exact[p] = norm * (arma::sum(column_sums) / std::sqrt(variance[i] * variance[j])) * .5;
    }
    return exact;
  }
  const arma::mat weighted = expression * sparse;
  const arma::mat product = weighted * expression.t();
  arma::mat result(expression.n_rows, expression.n_rows);
  for (arma::uword j = 0; j < expression.n_rows; ++j) {
    for (arma::uword i = 0; i <= j; ++i) {
      const double v = std::sqrt(variance[i] * variance[j]);
      const double value = norm * ((product(i, j) + product(j, i)) / v) * .5;
      result(i, j) = result(j, i) = value;
    }
  }
  const double max_column_sum = arma::max(arma::sum(weight, 0));
  const double rank_margin = 32.0 * std::numeric_limits<double>::epsilon() *
    weight.n_rows * std::max(1.0, norm * std::sqrt(max_column_sum));
  return Rcpp::List::create(Rcpp::_["scores"] = result, Rcpp::_["margin"] = rank_margin);
}
