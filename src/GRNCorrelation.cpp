#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {

template <typename Accumulator>
bool prepare_columns(const Rcpp::NumericMatrix& matrix,
                     std::vector<Accumulator>& means,
                     std::vector<Accumulator>& scales) {
  const int rows = matrix.nrow();
  for (int col = 0; col < matrix.ncol(); ++col) {
    const double* values = &matrix(0, col);
    Accumulator mean = 0;
    for (int row = 0; row < rows; ++row) {
      if (!std::isfinite(values[row])) return false;
      mean += values[row];
    }
    mean /= rows;
    Accumulator squared = 0;
    for (int row = 0; row < rows; ++row) {
      const Accumulator centered = values[row] - mean;
      squared += centered * centered;
    }
    means[col] = mean;
    scales[col] = std::sqrt(squared / (rows - 1));
  }
  return true;
}

template <typename Accumulator>
SEXP finite_cor_cov(const Rcpp::NumericMatrix& x, const Rcpp::NumericMatrix& y) {
  const int rows = x.nrow(), nx = x.ncol(), ny = y.ncol();
  if (rows < 2 || rows != y.nrow() || nx == 0 || ny == 0) return R_NilValue;
  std::vector<Accumulator> xmeans(nx), ymeans(ny), xs(nx), ys(ny), centered(rows);
  if (!prepare_columns(x, xmeans, xs) || !prepare_columns(y, ymeans, ys)) {
    return R_NilValue;
  }
  Rcpp::NumericMatrix correlation(nx, ny), covariance(nx, ny);
  for (int j = 0; j < ny; ++j) {
    if (j % 8 == 0) Rcpp::checkUserInterrupt();
    const double* yvalues = &y(0, j);
    for (int row = 0; row < rows; ++row) centered[row] = yvalues[row] - ymeans[j];
    for (int i = 0; i < nx; ++i) {
      const double* xvalues = &x(0, i);
      Accumulator product = 0;
      for (int row = 0; row < rows; ++row) {
        product += (xvalues[row] - xmeans[i]) * centered[row];
      }
      product /= rows - 1;
      covariance(i, j) = product;
      if (xs[i] == 0 || ys[j] == 0) {
        correlation(i, j) = NA_REAL;
      } else {
        const Accumulator value = product / (xs[i] * ys[j]);
        correlation(i, j) = value >= 1 ? 1 : value <= -1 ? -1 : value;
      }
    }
  }
  const Rcpp::List axes = Rcpp::List::create(Rcpp::colnames(x), Rcpp::colnames(y));
  if (!Rf_isNull(axes[0]) || !Rf_isNull(axes[1])) {
    correlation.attr("dimnames") = axes;
    covariance.attr("dimnames") = axes;
  }
  return Rcpp::List::create(Rcpp::_["correlation"] = correlation,
                            Rcpp::_["covariance"] = covariance);
}

}

// [[Rcpp::export(rng = false)]]
SEXP grn_finite_pearson_cpp(const Rcpp::NumericMatrix& x,
                            const Rcpp::NumericMatrix& y, bool long_double) {
  return long_double ? finite_cor_cov<long double>(x, y) : finite_cor_cov<double>(x, y);
}
