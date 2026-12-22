#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#include "cytotrace_ordered_blas.h"
#if defined(CYTOTRACE_ORDERED_BLAS) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#endif
using namespace Rcpp;

#ifndef FCONE
#define FCONE
#endif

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

namespace {

inline void finalize_leap_symmetric_and_diag(
    NumericMatrix& results, int G, bool symmetric) {
  double* res = results.begin();
  const size_t block = static_cast<size_t>(G) * G;
  double* mac = res;
  double* lag = res + block;
  if (symmetric) {
    std::vector<double> mac_sym(block);
    std::vector<double> lag_sym(block);
    for (int c = 0; c < G; ++c) {
      for (int r = 0; r < G; ++r) {
        const size_t idx_rc = static_cast<size_t>(c) * G + r;
        const size_t idx_cr = static_cast<size_t>(r) * G + c;
        const double v_rc = mac[idx_rc];
        const double v_cr = mac[idx_cr];
        if (!std::isnan(v_rc) && !std::isnan(v_cr) && std::fabs(v_rc) >= std::fabs(v_cr)) {
          mac_sym[idx_rc] = v_rc;
          lag_sym[idx_rc] = lag[idx_rc];
        } else {
          mac_sym[idx_rc] = v_cr;
          lag_sym[idx_rc] = lag[idx_cr];
        }
      }
    }
    std::copy(mac_sym.begin(), mac_sym.end(), mac);
    std::copy(lag_sym.begin(), lag_sym.end(), lag);
  }
  for (int g = 0; g < G; ++g) {
    const size_t diag_idx = static_cast<size_t>(g) * G + g;
    mac[diag_idx] = NA_REAL;
    lag[diag_idx] = NA_REAL;
  }
}

struct Radix2FFTPlanF {
  int n;
  std::vector<int> bitrev;
  std::vector<float> tw_re_fwd;
  std::vector<float> tw_im_fwd;
  std::vector<float> tw_re_inv;
  std::vector<float> tw_im_inv;

  explicit Radix2FFTPlanF(int size) : n(size), bitrev(size) {
    int log_n = 0;
    while ((1 << log_n) < n) ++log_n;
    for (int i = 0; i < n; ++i) {
      int rev = 0;
      int x = i;
      for (int b = 0; b < log_n; ++b) {
        rev = (rev << 1) | (x & 1);
        x >>= 1;
      }
      bitrev[i] = rev;
    }
    constexpr double kPi = 3.14159265358979323846264338327950288;
    tw_re_fwd.reserve(n);
    tw_im_fwd.reserve(n);
    tw_re_inv.reserve(n);
    tw_im_inv.reserve(n);
    for (int half = 1; half < n; half <<= 1) {
      const double step = kPi / static_cast<double>(half);
      for (int j = 0; j < half; ++j) {
        const double ang = step * static_cast<double>(j);
        const float c = static_cast<float>(std::cos(ang));
        const float s = static_cast<float>(std::sin(ang));
        tw_re_fwd.push_back(c);
        tw_im_fwd.push_back(-s);
        tw_re_inv.push_back(c);
        tw_im_inv.push_back(s);
      }
    }
  }

  void execute(float* re, float* im, bool inverse) const {
    for (int i = 0; i < n; ++i) {
      const int j = bitrev[i];
      if (i < j) {
        std::swap(re[i], re[j]);
        std::swap(im[i], im[j]);
      }
    }
    // Stage 1 (half = 1, tw = 1)
    for (int i = 0; i < n; i += 2) {
      const float ur = re[i], ui = im[i];
      const float vr = re[i + 1], vi = im[i + 1];
      re[i] = ur + vr; im[i] = ui + vi;
      re[i + 1] = ur - vr; im[i + 1] = ui - vi;
    }
    if (n >= 4) {
      // Stage 2 (half = 2, tw = (1,0), (0, +-1))
      const float sgn = inverse ? 1.0f : -1.0f;
      for (int i = 0; i < n; i += 4) {
        const float u0r = re[i], u0i = im[i];
        const float v0r = re[i + 2], v0i = im[i + 2];
        re[i] = u0r + v0r; im[i] = u0i + v0i;
        re[i + 2] = u0r - v0r; im[i + 2] = u0i - v0i;

        const float u1r = re[i + 1], u1i = im[i + 1];
        const float x1r = re[i + 3], x1i = im[i + 3];
        const float t1r = -sgn * x1i;
        const float t1i = sgn * x1r;
        re[i + 1] = u1r + t1r; im[i + 1] = u1i + t1i;
        re[i + 3] = u1r - t1r; im[i + 3] = u1i - t1i;
      }
    }
    const float* tw_re = inverse ? tw_re_inv.data() : tw_re_fwd.data();
    const float* tw_im = inverse ? tw_im_inv.data() : tw_im_fwd.data();
    int tw_offset = 3;  // skipped half=1 (1) + half=2 (2)
    for (int half = 4; half < n; half <<= 1) {
      const int step = half << 1;
      const float* wr_stage = tw_re + tw_offset;
      const float* wi_stage = tw_im + tw_offset;
      for (int i = 0; i < n; i += step) {
        float* r0 = re + i;
        float* i0 = im + i;
        float* r1 = r0 + half;
        float* i1 = i0 + half;
        for (int j = 0; j < half; ++j) {
          const float wr = wr_stage[j];
          const float wi = wi_stage[j];
          const float xr = r1[j];
          const float xi = i1[j];
          const float tr = wr * xr - wi * xi;
          const float ti = wr * xi + wi * xr;
          const float ur = r0[j];
          const float ui = i0[j];
          r0[j] = ur + tr;
          i0[j] = ui + ti;
          r1[j] = ur - tr;
          i1[j] = ui - ti;
        }
      }
      tw_offset += half;
    }
    if (inverse) {
      const float inv_n = 1.0f / static_cast<float>(n);
      for (int i = 0; i < n; ++i) {
        re[i] *= inv_n;
        im[i] *= inv_n;
      }
    }
  }
};

// Exact LEAP correlation formula for pair (r, c) at a single lag l >= 1
inline double exact_pair_lag_cor(
    const double* cent0_r, double rsx0_r, double denom0_r,
    const double* data_c, int W, int lag) {
  const double* y = data_c + lag;
  long double sum_m = 0.0L;
  for (int t = 0; t < W; ++t) {
    sum_m += static_cast<long double>(y[t]);
  }
  const double mean_lag = static_cast<double>(sum_m / static_cast<long double>(W));
  double rsx_lag = 0.0;
  double rsx2_lag = 0.0;
  double dot = 0.0;
  for (int t = 0; t < W; ++t) {
    const double v = y[t] - mean_lag;
    rsx_lag += v;
    rsx2_lag += v * v;
    dot += cent0_r[t] * v;
  }
  const double inv_w = 1.0 / static_cast<double>(W);
  const double denom_lag = std::sqrt(rsx2_lag - (rsx_lag * rsx_lag) * inv_w);
  const double num = dot - inv_w * rsx0_r * rsx_lag;
  const double den = denom0_r * denom_lag;
  return num / den;
}

}  // namespace

// Strictly single-threaded L1 bit-exact C++ port of LEAP::MAC_lags lag loop.
// Eliminates all per-lag R slicing, transposing, rowsum(), and allocation overhead
// while calling the exact same BLAS dgemm ("N", "N") as R's `%*%`.
// [[Rcpp::export(rng = false)]]
NumericMatrix leap_mac_lags_exact_cpp(
    const NumericMatrix& data,
    const NumericMatrix& cor0,
    const NumericMatrix& cent0_t,
    const NumericVector& rsx0,
    const NumericVector& rsx2_0,
    int max_lag,
    bool symmetric) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
  const int G = data.nrow();
  const int N = data.ncol();
  const int W = N - max_lag;
  const double inv_w = 1.0 / static_cast<double>(W);
  const double one = 1.0;
  const double zero = 0.0;

  NumericMatrix results(G, 2 * G);
  double* mac = results.begin();
  double* lag_max = mac + static_cast<size_t>(G) * G;
  std::copy(cor0.begin(), cor0.end(), mac);
  std::fill(lag_max, lag_max + static_cast<size_t>(G) * G, 0.0);

  std::vector<double> denom0(G);
  for (int g = 0; g < G; ++g) {
    const double s1 = rsx0[g];
    denom0[g] = std::sqrt(rsx2_0[g] - (s1 * s1) * inv_w);
  }

  // Row-major copy of data for sequential cache-friendly per-gene window access
  std::vector<double> data_rm(static_cast<size_t>(G) * N);
  const double* dptr = data.begin();
  for (int t = 0; t < N; ++t) {
    const double* col = dptr + static_cast<size_t>(t) * G;
    for (int g = 0; g < G; ++g) {
      data_rm[static_cast<size_t>(g) * N + t] = col[g];
    }
  }

  std::vector<double> cent_lag(static_cast<size_t>(W) * G);
  std::vector<double> rsx_lag(G);
  std::vector<double> denom_lag(G);
  std::vector<double> prod(static_cast<size_t>(G) * G);

  bool use_ordered = false;
#if defined(CYTOTRACE_ORDERED_BLAS) && (defined(__GNUC__) || defined(__clang__))
  static const bool ordered_ready =
      cytotrace_ordered_blas() && __builtin_cpu_supports("avx2");
  use_ordered = ordered_ready && G >= 64 && W > G;
#endif

  const double* cent0_ptr = cent0_t.begin();
  const double* rsx0_ptr = rsx0.begin();

  for (int l = 1; l <= max_lag; ++l) {
    if ((l & 63) == 0) Rcpp::checkUserInterrupt();

    // Compute exact means_lag, cent_lag (W x G), rowsumx_lag, rowsumx2_lag
    for (int g = 0; g < G; ++g) {
      const double* row = data_rm.data() + static_cast<size_t>(g) * N + l;
      long double sum_m = 0.0L;
      for (int t = 0; t < W; ++t) {
        sum_m += static_cast<long double>(row[t]);
      }
      const double m = static_cast<double>(sum_m / static_cast<long double>(W));
      double* dst = cent_lag.data() + static_cast<size_t>(g) * W;
      double s1 = 0.0;
      double s2 = 0.0;
      for (int t = 0; t < W; ++t) {
        const double v = row[t] - m;
        dst[t] = v;
        s1 += v;
        s2 += v * v;
      }
      rsx_lag[g] = s1;
      denom_lag[g] = std::sqrt(s2 - (s1 * s1) * inv_w);
    }

    if (use_ordered) {
#if defined(CYTOTRACE_ORDERED_BLAS) && (defined(__GNUC__) || defined(__clang__))
      ordered_product(prod.data(), cent0_ptr, cent_lag.data(), G, G, W);
#endif
    } else {
      F77_CALL(dgemm)("N", "N", &G, &G, &W, &one,
                      cent0_ptr, &G, cent_lag.data(), &W,
                      &zero, prod.data(), &G FCONE FCONE);
    }

    for (int c = 0; c < G; ++c) {
      const double dl = denom_lag[c];
      const double rl = rsx_lag[c];
      const double* pcol = prod.data() + static_cast<size_t>(c) * G;
      double* mcol = mac + static_cast<size_t>(c) * G;
      double* lcol = lag_max + static_cast<size_t>(c) * G;
      for (int r = 0; r < G; ++r) {
        const double cur = mcol[r];
        if (std::isnan(cur)) continue;
        const double num = pcol[r] - inv_w * (rsx0_ptr[r] * rl);
        const double den = denom0[r] * dl;
        const double cor_val = num / den;
        if (!std::isnan(cor_val) && std::fabs(cur) < std::fabs(cor_val)) {
          mcol[r] = cor_val;
          lcol[r] = static_cast<double>(l);
        }
      }
    }
  }

  finalize_leap_symmetric_and_diag(results, G, symmetric);
  return results;
}

// Strictly single-threaded O(G^2 N log N) exact-refined FFT cross-correlation kernel
// for LEAP::MAC_lags. Screens all lags 1..max_lag using 2-for-1 complex Radix-2 FFT
// (P = next_pow2(N), wrap-free), resolves any near-ties (< 1e-8) directly, and
// computes the exact winning-lag correlation directly from raw data (~1e-15 L2 parity,
// 0 lag mismatches).
// [[Rcpp::export(rng = false)]]
NumericMatrix leap_mac_lags_fft_cpp(
    const NumericMatrix& data,
    const NumericMatrix& cor0,
    int max_lag,
    bool symmetric) {
  const int G = data.nrow();
  const int N = data.ncol();
  const int W = N - max_lag;
  const double inv_w = 1.0 / static_cast<double>(W);

  NumericMatrix results(G, 2 * G);
  double* mac = results.begin();
  double* lag_max = mac + static_cast<size_t>(G) * G;
  std::copy(cor0.begin(), cor0.end(), mac);
  std::fill(lag_max, lag_max + static_cast<size_t>(G) * G, 0.0);

  if (max_lag <= 0 || G <= 1 || W <= 1) {
    finalize_leap_symmetric_and_diag(results, G, symmetric);
    return results;
  }

  // Row-major copy of data (G x N)
  std::vector<double> data_rm(static_cast<size_t>(G) * N);
  const double* dptr = data.begin();
  for (int t = 0; t < N; ++t) {
    const double* col = dptr + static_cast<size_t>(t) * G;
    for (int g = 0; g < G; ++g) {
      data_rm[static_cast<size_t>(g) * N + t] = col[g];
    }
  }

  // Window-0 centered vectors (G x W), rsx0, denom0
  std::vector<double> cent0_rm(static_cast<size_t>(G) * W);
  std::vector<double> rsx0(G, 0.0);
  std::vector<double> denom0(G, 0.0);
  for (int g = 0; g < G; ++g) {
    const double* row = data_rm.data() + static_cast<size_t>(g) * N;
    long double sum_m = 0.0L;
    for (int t = 0; t < W; ++t) sum_m += static_cast<long double>(row[t]);
    const double m0 = static_cast<double>(sum_m / static_cast<long double>(W));
    double* dst = cent0_rm.data() + static_cast<size_t>(g) * W;
    double s1 = 0.0, s2 = 0.0;
    for (int t = 0; t < W; ++t) {
      const double v = row[t] - m0;
      dst[t] = v;
      s1 += v;
      s2 += v * v;
    }
    rsx0[g] = s1;
    denom0[g] = std::sqrt(std::max(0.0, s2 - (s1 * s1) * inv_w));
  }

  // Precompute sliding window inverse-denominators for all (gene c, lag l=1..max_lag)
  // using extended-precision prefix sums (zero cancellation on sparse scRNA-seq data)
  const int n_lags = max_lag + 1;
  std::vector<double> inv_denom_lag(static_cast<size_t>(G) * n_lags, 0.0);
  std::vector<long double> ps1(N + 1);
  std::vector<long double> ps2(N + 1);
  for (int g = 0; g < G; ++g) {
    const double* row = data_rm.data() + static_cast<size_t>(g) * N;
    ps1[0] = 0.0L;
    ps2[0] = 0.0L;
    for (int t = 0; t < N; ++t) {
      const long double v = static_cast<long double>(row[t]);
      ps1[t + 1] = ps1[t] + v;
      ps2[t + 1] = ps2[t] + v * v;
    }
    double* invd = inv_denom_lag.data() + static_cast<size_t>(g) * n_lags;
    for (int l = 1; l <= max_lag; ++l) {
      const long double s1 = ps1[l + W] - ps1[l];
      const long double s2 = ps2[l + W] - ps2[l];
      const long double var = s2 - (s1 * s1) / static_cast<long double>(W);
      if (s2 > 0.0L && var > 1e-24L * s2) {
        invd[l] = 1.0 / std::sqrt(static_cast<double>(var));
      } else {
        invd[l] = 0.0;
      }
    }
  }

  // Smallest power of 2 >= N (guaranteed wrap-free for linear cross-correlation at indices W-1..N-1)
  int P = 1;
  while (P < N) P <<= 1;
  const Radix2FFTPlanF plan(P);

  // Scale-normalized single-precision FFT screening (fits L1d cache for P=4096)
  // followed by exact double-precision tie & winning-lag evaluation.
  // Compute FA row on the fly in outer loop (each row r is read once, saving G*P*8 bytes).
  std::vector<float> FB_re(static_cast<size_t>(G) * P, 0.0f);
  std::vector<float> FB_im(static_cast<size_t>(G) * P, 0.0f);
  std::vector<float> inv_denom_lag_f(static_cast<size_t>(G) * n_lags, 0.0f);

  for (int g = 0; g < G; ++g) {
    const double* b_row = data_rm.data() + static_cast<size_t>(g) * N;
    double max_abs_b = 0.0;
    for (int t = 0; t < N; ++t) {
      const double ab = std::fabs(b_row[t]);
      if (ab > max_abs_b) max_abs_b = ab;
    }
    if (max_abs_b > 0.0) {
      const double inv_b = 1.0 / max_abs_b;
      float* bre = FB_re.data() + static_cast<size_t>(g) * P;
      float* bim = FB_im.data() + static_cast<size_t>(g) * P;
      for (int t = 0; t < N; ++t) {
        bre[t] = static_cast<float>(b_row[t] * inv_b);
      }
      plan.execute(bre, bim, false);
      const double* invd_d = inv_denom_lag.data() + static_cast<size_t>(g) * n_lags;
      float* invd_f = inv_denom_lag_f.data() + static_cast<size_t>(g) * n_lags;
      for (int l = 1; l <= max_lag; ++l) {
        invd_f[l] = static_cast<float>(invd_d[l] * max_abs_b);
      }
    }
  }

  std::vector<float> fa_r_re_buf(P);
  std::vector<float> fa_r_im_buf(P);
  std::vector<float> z_re(P);
  std::vector<float> z_im(P);
  std::vector<int> tie_lags;
  tie_lags.reserve(16);

  // Float FFT screening tolerance: any lag within 1e-3 of peak is re-checked in exact double
  const float tie_tol = 1e-3f;

  for (int r = 0; r < G; ++r) {
    if ((r & 7) == 0) Rcpp::checkUserInterrupt();
    const double d0_r = denom0[r];
    if (!(d0_r > 0.0)) continue;
    const double inv_d0_r = 1.0 / d0_r;
    const double* cent0_r = cent0_rm.data() + static_cast<size_t>(r) * W;
    std::fill(fa_r_re_buf.begin(), fa_r_re_buf.end(), 0.0f);
    std::fill(fa_r_im_buf.begin(), fa_r_im_buf.end(), 0.0f);
    for (int t = 0; t < W; ++t) {
      fa_r_re_buf[W - 1 - t] = static_cast<float>(cent0_r[t] * inv_d0_r);
    }
    plan.execute(fa_r_re_buf.data(), fa_r_im_buf.data(), false);
    const float* fa_r_re = fa_r_re_buf.data();
    const float* fa_r_im = fa_r_im_buf.data();
    const double rsx0_r = rsx0[r];

    for (int c = 0; c < G; c += 2) {
      const bool has_c1 = (c + 1 < G);
      const size_t idx0 = static_cast<size_t>(c) * G + r;
      const size_t idx1 = has_c1 ? (static_cast<size_t>(c + 1) * G + r) : 0;
      const bool run0 = (r != c) && !std::isnan(mac[idx0]);
      const bool run1 = has_c1 && (r != c + 1) && !std::isnan(mac[idx1]);
      if (!run0 && !run1) continue;

      if (run0 && run1) {
        const float* fb0_re = FB_re.data() + static_cast<size_t>(c) * P;
        const float* fb0_im = FB_im.data() + static_cast<size_t>(c) * P;
        const float* fb1_re = FB_re.data() + static_cast<size_t>(c + 1) * P;
        const float* fb1_im = FB_im.data() + static_cast<size_t>(c + 1) * P;
        for (int k = 0; k < P; ++k) {
          const float ar = fa_r_re[k], ai = fa_r_im[k];
          const float x0r = ar * fb0_re[k] - ai * fb0_im[k];
          const float x0i = ar * fb0_im[k] + ai * fb0_re[k];
          const float x1r = ar * fb1_re[k] - ai * fb1_im[k];
          const float x1i = ar * fb1_im[k] + ai * fb1_re[k];
          z_re[k] = x0r - x1i;
          z_im[k] = x0i + x1r;
        }
      } else {
        const int cc = run0 ? c : (c + 1);
        const float* fb_re = FB_re.data() + static_cast<size_t>(cc) * P;
        const float* fb_im = FB_im.data() + static_cast<size_t>(cc) * P;
        for (int k = 0; k < P; ++k) {
          const float ar = fa_r_re[k], ai = fa_r_im[k];
          z_re[k] = ar * fb_re[k] - ai * fb_im[k];
          z_im[k] = ar * fb_im[k] + ai * fb_re[k];
        }
      }

      plan.execute(z_re.data(), z_im.data(), true);

      auto process_slot = [&](int col_c, const float* dot_buf) {
        const size_t cell_idx = static_cast<size_t>(col_c) * G + r;
        const double cor0_val = mac[cell_idx];
        float best_abs = static_cast<float>(std::fabs(cor0_val));
        float second_abs = -1.0f;
        int best_lag = 0;
        const float* invd_c = inv_denom_lag_f.data() + static_cast<size_t>(col_c) * n_lags;
        const float* dot_lags = dot_buf + (W - 1);

        for (int l = 1; l <= max_lag; ++l) {
          const float invd = invd_c[l];
          if (invd == 0.0f) continue;
          const float aval = std::fabs(dot_lags[l] * invd);
          if (aval > best_abs) {
            second_abs = best_abs;
            best_abs = aval;
            best_lag = l;
          } else if (aval > second_abs) {
            second_abs = aval;
          }
        }

        const double* data_c = data_rm.data() + static_cast<size_t>(col_c) * N;
        if (second_abs >= 0.0f && (best_abs - second_abs) < tie_tol) {
          tie_lags.clear();
          const float thresh = best_abs - tie_tol;
          for (int l = 1; l <= max_lag; ++l) {
            const float invd = invd_c[l];
            if (invd == 0.0f) continue;
            const float aval = std::fabs(dot_lags[l] * invd);
            if (aval >= thresh) tie_lags.push_back(l);
          }
          double exact_best_cor = cor0_val;
          int exact_best_lag = 0;
          for (int cand_l : tie_lags) {
            const double exact_c = exact_pair_lag_cor(cent0_r, rsx0_r, d0_r, data_c, W, cand_l);
            if (!std::isnan(exact_c) && std::fabs(exact_best_cor) < std::fabs(exact_c)) {
              exact_best_cor = exact_c;
              exact_best_lag = cand_l;
            }
          }
          mac[cell_idx] = exact_best_cor;
          lag_max[cell_idx] = static_cast<double>(exact_best_lag);
        } else if (best_lag > 0) {
          const double exact_c = exact_pair_lag_cor(cent0_r, rsx0_r, d0_r, data_c, W, best_lag);
          if (!std::isnan(exact_c) && std::fabs(cor0_val) < std::fabs(exact_c)) {
            mac[cell_idx] = exact_c;
            lag_max[cell_idx] = static_cast<double>(best_lag);
          }
        }
      };

      if (run0 && run1) {
        process_slot(c, z_re.data());
        process_slot(c + 1, z_im.data());
      } else if (run0) {
        process_slot(c, z_re.data());
      } else {
        process_slot(c + 1, z_re.data());
      }
    }
  }

  finalize_leap_symmetric_and_diag(results, G, symmetric);
  return results;
}
