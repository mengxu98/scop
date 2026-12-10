#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <vector>
using namespace Rcpp;

template<typename Acc>
NumericVector sum_columns(const NumericMatrix& x, const NumericVector& w, int omit) {
  const int n = x.nrow();
  const int p = x.ncol();
  std::vector<int> active;
  active.reserve(n - 1);
  for (int i = 0; i < n; ++i) {
    if (i != omit && w[i] != 0.0) active.push_back(i);
  }
  NumericVector result(p);
  for (int j = 0; j < p; ++j) {
    const double* a = x.begin() + static_cast<std::ptrdiff_t>(j)*n;
    Acc out = 0.0;
    if (active.size() == static_cast<std::size_t>(n - 1)) {
      for (int i = 0; i < omit; ++i) {
        volatile double term = a[i]*w[i];
        out += term;
      }
      for (int i = omit + 1; i < n; ++i) {
        volatile double term = a[i]*w[i];
        out += term;
      }
    } else {
      for (int i : active) {
        volatile double term = a[i]*w[i];
        out += term;
      }
    }
    result[j] = static_cast<double>(out);
  }
  return result;
}

// [[Rcpp::export(rng = false)]]
NumericVector paraview_weighted_cols(NumericMatrix x, NumericVector w,
    int omitted, bool long_double) {
  if (w.size() != x.nrow() || omitted < 1 || omitted > x.nrow()) {
    thisutils::log_message("Weights and omitted row must match the expression matrix.", "error");
  }
  return long_double ? sum_columns<long double>(x,w,omitted-1) :
                       sum_columns<double>(x,w,omitted-1);
}
