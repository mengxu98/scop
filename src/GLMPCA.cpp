#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>

// [[Rcpp::export(rng = false)]]
Rcpp::List glmpca_poisson_devgrad_cpp(Rcpp::NumericMatrix y, Rcpp::NumericMatrix eta) {
#if defined(__linux__) && defined(__x86_64__) && !defined(__FAST_MATH__) && !defined(__FMA__)
  if (std::numeric_limits<long double>::digits != 64) return Rcpp::List::create();
  const R_xlen_t n = y.size();
  if (eta.nrow() != y.nrow() || eta.ncol() != y.ncol()) return Rcpp::List::create();
  Rcpp::NumericMatrix grad(y.nrow(), y.ncol());
  long double total = 0;
  const double eps = std::numeric_limits<double>::epsilon();
  for (R_xlen_t i = 0; i < n; ++i) {
    const double x = y[i], rr = eta[i];
    if (!(x >= 0) || !std::isfinite(x) || !std::isfinite(rr)) return Rcpp::List::create();
    const double m = std::max(eps, std::exp(rr));
    if (!std::isfinite(m)) return Rcpp::List::create();
    const double b = x - m;
    grad[i] = b;
    double d = m;
    if (x > 0) {
      const double ratio = x / m;
      if (!(ratio > 0) || !std::isfinite(ratio)) return Rcpp::List::create();
      const double a = x * std::log(ratio);
      d = a - b;
    }
    const double term = 2 * d;
    if (!std::isfinite(term)) return Rcpp::List::create();
    total += term;
  }
  if (Rf_getAttrib(y,R_DimNamesSymbol) != R_NilValue) grad.attr("dimnames") = y.attr("dimnames");
  else if (Rf_getAttrib(eta,R_DimNamesSymbol) != R_NilValue) grad.attr("dimnames") = eta.attr("dimnames");
  return Rcpp::List::create(Rcpp::Named("dev")=static_cast<double>(total),
                            Rcpp::Named("grad")=grad);
#else
  return Rcpp::List::create();
#endif
}

