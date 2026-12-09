#include <Rcpp.h>
#include "cytotrace_ordered_blas.h"
#if defined(CYTOTRACE_ORDERED_BLAS) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif
using namespace Rcpp;

#if defined(CYTOTRACE_ORDERED_BLAS) && (defined(__GNUC__) || defined(__clang__))
__attribute__((target("avx2,no-fma")))
static void ordered_product(double* out, const double* a, const double* b,
                            int m, int n, int k) {
  int j = 0;
  for (; j + 4 <= n; j += 4) {
    const double* c0 = b + static_cast<size_t>(j) * k;
    const double* c1 = c0 + k;
    const double* c2 = c1 + k;
    const double* c3 = c2 + k;
    for (int i = 0; i + 8 <= m; i += 8) {
      __m256d d00 = _mm256_setzero_pd(), d01 = d00;
      __m256d d10 = d00, d11 = d00, d20 = d00, d21 = d00, d30 = d00, d31 = d00;
      const double* p = a + i;
      for (int t = 0; t < k; ++t, p += m) {
        const __m256d x = _mm256_loadu_pd(p), y = _mm256_loadu_pd(p + 4);
        const __m256d r0 = _mm256_broadcast_sd(c0 + t), r1 = _mm256_broadcast_sd(c1 + t);
        const __m256d r2 = _mm256_broadcast_sd(c2 + t), r3 = _mm256_broadcast_sd(c3 + t);
        d00 = _mm256_add_pd(d00, _mm256_mul_pd(x, r0));
        d01 = _mm256_add_pd(d01, _mm256_mul_pd(y, r0));
        d10 = _mm256_add_pd(d10, _mm256_mul_pd(x, r1));
        d11 = _mm256_add_pd(d11, _mm256_mul_pd(y, r1));
        d20 = _mm256_add_pd(d20, _mm256_mul_pd(x, r2));
        d21 = _mm256_add_pd(d21, _mm256_mul_pd(y, r2));
        d30 = _mm256_add_pd(d30, _mm256_mul_pd(x, r3));
        d31 = _mm256_add_pd(d31, _mm256_mul_pd(y, r3));
      }
      double* dst = out + static_cast<size_t>(j) * m + i;
      _mm256_storeu_pd(dst, d00); _mm256_storeu_pd(dst + 4, d01);
      _mm256_storeu_pd(dst + m, d10); _mm256_storeu_pd(dst + m + 4, d11);
      _mm256_storeu_pd(dst + 2L * m, d20); _mm256_storeu_pd(dst + 2L * m + 4, d21);
      _mm256_storeu_pd(dst + 3L * m, d30); _mm256_storeu_pd(dst + 3L * m + 4, d31);
    }
  }
  for (int c = 0; c < n; ++c) {
    const int first = c < j ? m / 8 * 8 : 0;
    for (int i = first; i < m; ++i) {
      double value = 0.0;
      for (int t = 0; t < k; ++t) {
        value += a[static_cast<size_t>(t) * m + i] * b[static_cast<size_t>(c) * k + t];
      }
      out[static_cast<size_t>(c) * m + i] = value;
    }
  }
}

#endif

// [[Rcpp::export(rng = false)]]
SEXP leap_ordered_product(const NumericMatrix& a, const NumericMatrix& b) {
#if defined(CYTOTRACE_ORDERED_BLAS) && (defined(__GNUC__) || defined(__clang__))
  static const bool ready = cytotrace_ordered_blas() && __builtin_cpu_supports("avx2");
  if (ready && a.nrow() >= 64 && a.ncol() > 0 &&
      a.ncol() == b.nrow() && b.ncol() >= 64) {
    NumericMatrix out(no_init_matrix(a.nrow(), b.ncol()));
    ordered_product(out.begin(), a.begin(), b.begin(), a.nrow(), b.ncol(), a.ncol());
    return out;
  }
#endif
  return R_NilValue;
}
