#include <Rcpp.h>
#include <cmath>
#include <cstdint>
#include "thread_utils.h"
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

static inline double column_total(const double* __restrict__ values, int begin, int end) {
  double total = 0.0;
  for (int offset = begin; offset < end; ++offset) {
    total += values[offset];
  }
  return total;
}

static inline void rescale_column_lut(const double* __restrict__ in_vals,
                                      double* __restrict__ out_vals,
                                      int begin, int end,
                                      double multiplier) {
  double lut[33];
  uint64_t mask = 0ULL;
  for (int offset = begin; offset < end; ++offset) {
    const double v = in_vals[offset];
    if (v >= 1.0 && v <= 32.0) {
      const int iv = static_cast<int>(v);
      if (static_cast<double>(iv) == v) {
        const uint64_t bit = 1ULL << iv;
        if (!(mask & bit)) {
          lut[iv] = ::log1p(v * multiplier);
          mask |= bit;
        }
        out_vals[offset] = lut[iv];
        continue;
      }
    }
    out_vals[offset] = ::log1p(v * multiplier);
  }
}

// [[Rcpp::export]]
void log_normalize_dgc(S4 mat, double scale_factor, int grain_size = 100, int n_threads = 0) {
  NumericVector x = mat.slot("x");
  IntegerVector p = mat.slot("p");
  const int columns = p.size() - 1;
  double* values = REAL(x);
  const int* colptr = INTEGER(p);
  const int threads = omp_thread_count(n_threads, columns);
  (void)grain_size;
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel for if(threads > 1) num_threads(threads) schedule(static)
#endif
  for (int col = 0; col < columns; ++col) {
    const int first = colptr[col];
    const int last = colptr[col + 1];
    const double total = column_total(values, first, last);
    if (total > 0.0) {
      rescale_column_lut(values, values, first, last, scale_factor / total);
    }
  }
}

// [[Rcpp::export]]
S4 log_normalize_dgc_out(S4 mat, double scale_factor, int grain_size = 100, int n_threads = 0) {
  NumericVector x_in = mat.slot("x");
  IntegerVector p = mat.slot("p");
  const int columns = p.size() - 1;
  const R_xlen_t nnz = x_in.size();
  NumericVector x_out = Rcpp::no_init(nnz);
  const double* __restrict__ in_vals = REAL(x_in);
  double* __restrict__ out_vals = REAL(x_out);
  const int* __restrict__ colptr = INTEGER(p);
  const int threads = omp_thread_count(n_threads, columns);
  (void)grain_size;
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel for if(threads > 1) num_threads(threads) schedule(static)
#endif
  for (int col = 0; col < columns; ++col) {
    const int first = colptr[col];
    const int last = colptr[col + 1];
    const double total = column_total(in_vals, first, last);
    if (total > 0.0) {
      rescale_column_lut(in_vals, out_vals, first, last, scale_factor / total);
    } else {
      for (int offset = first; offset < last; ++offset) {
        out_vals[offset] = in_vals[offset];
      }
    }
  }

  S4 out("dgCMatrix");
  out.slot("i") = mat.slot("i");
  out.slot("p") = p;
  out.slot("Dim") = mat.slot("Dim");
  out.slot("Dimnames") = mat.slot("Dimnames");
  out.slot("x") = x_out;
  out.slot("factors") = List::create();
  return out;
}
