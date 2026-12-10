#include <Rcpp.h>
#include <algorithm>
#include <cmath>

using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
SEXP knn_projection_mean_cpp(const NumericMatrix& coordinates, int n_query,
                             int k) {
  if (n_query < 1 || k < 1 ||
      static_cast<R_xlen_t>(n_query) * k != coordinates.nrow()) {
    return R_NilValue;
  }

  NumericMatrix result(n_query, coordinates.ncol());
  constexpr int tile = 64;
  for (int dim = 0; dim < coordinates.ncol(); ++dim) {
    const double* x = REAL(coordinates) +
      static_cast<R_xlen_t>(dim) * coordinates.nrow();
    for (int start = 0; start < n_query;) {
      if (start % 65536 == 0) Rcpp::checkUserInterrupt();
      const int len = std::min(tile, n_query - start);
      long double means[tile] = {}, residuals[tile] = {};
      for (int neighbor = 0; neighbor < k; ++neighbor) {
        const double* lane = x + static_cast<R_xlen_t>(neighbor) * n_query + start;
        for (int i = 0; i < len; ++i) means[i] += lane[i];
      }
      for (int i = 0; i < len; ++i) {
        if (!std::isfinite(static_cast<double>(means[i]))) return R_NilValue;
        means[i] /= k;
      }
      for (int neighbor = 0; neighbor < k; ++neighbor) {
        const double* lane = x + static_cast<R_xlen_t>(neighbor) * n_query + start;
        for (int i = 0; i < len; ++i) residuals[i] += lane[i] - means[i];
      }
      for (int i = 0; i < len; ++i) {
        result(start + i, dim) = static_cast<double>(means[i] + residuals[i] / k);
      }
      start += len;
    }
  }
  return result;
}
