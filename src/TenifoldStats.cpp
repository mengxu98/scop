#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
List tenifold_shifted_sums_cpp(const NumericMatrix& z2, const NumericVector& d,
                     const NumericVector& origin, const NumericVector& tau,
                     const IntegerVector& active, int split) {
  const int n = z2.nrow();
  const int m = active.size();
  NumericVector sa(m), va(m), sb(m), vb(m);
  const double* d0 = REAL(d);
  const double* x0 = REAL(z2);
  const double* o0 = REAL(origin);
  const double* t0 = REAL(tau);
  for (int j = 0; j < m; ++j) {
    const int c = active[j] - 1;
    const double* x = x0 + static_cast<R_xlen_t>(c) * n;
    const double shift = o0[c], local = t0[c];
    long double a = 0, b = 0, c1 = 0, e = 0;
    for (int i = 0; i < split; ++i) {
      const double gap = (d0[i] - shift) - local;
      const double term = x[i] / gap;
      const double slope = term / gap;
      a += term; b += slope;
    }
    for (int i = split; i < n; ++i) {
      const double gap = (d0[i] - shift) - local;
      const double term = x[i] / gap;
      const double slope = term / gap;
      c1 += term; e += slope;
    }
    sa[j] = a; va[j] = b; sb[j] = c1; vb[j] = e;
  }
  return List::create(sa, va, sb, vb);
}
