// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include "thread_utils.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <exception>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

inline uint64_t lsi_splitmix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

inline double lsi_sketch_normal(uint64_t seed, int64_t cell_idx, int col_j) {
  const uint64_t h1 = lsi_splitmix64(
      seed ^ (static_cast<uint64_t>(cell_idx) * 0x9e3779b97f4a7c15ULL) ^
      (static_cast<uint64_t>(col_j) * 0xbf58476d1ce4e5b9ULL));
  const uint64_t h2 = lsi_splitmix64(h1 ^ 0x94d049bb133111ebULL);
  const double u1 = (static_cast<double>(h1 >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  const double u2 = (static_cast<double>(h2 >> 11) + 0.5) * (1.0 / 9007199254740992.0);
  return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
}

inline void validate_csc_chunk(
    const IntegerVector& p,
    const IntegerVector& i,
    const NumericVector& x,
    int nrow,
    int ncol_chunk,
    const char* fn_name) {
  if (nrow < 1 || ncol_chunk < 0) {
    thisutils::log_message(std::string(fn_name) + ": invalid nrow or ncol_chunk", "error");
  }
  if (p.size() != ncol_chunk + 1) {
    thisutils::log_message(std::string(fn_name) + ": p length must equal ncol_chunk + 1", "error");
  }
  if (i.size() != x.size()) {
    thisutils::log_message(std::string(fn_name) + ": i and x lengths must match", "error");
  }
  const int nnz = i.size();
  if (p[0] != 0 || p[ncol_chunk] != nnz) {
    thisutils::log_message(std::string(fn_name) + ": invalid CSC pointer endpoints", "error");
  }
  for (int c = 0; c < ncol_chunk; ++c) {
    if (p[c] < 0 || p[c] > p[c + 1] || p[c + 1] > nnz) {
      thisutils::log_message(std::string(fn_name) + ": non-monotonic or out-of-bounds CSC pointers", "error");
    }
    int prev_r = -1;
    for (int k = p[c]; k < p[c + 1]; ++k) {
      const int r = i[k];
      if (r < 0 || r >= nrow) {
        thisutils::log_message(std::string(fn_name) + ": CSC row index out of bounds", "error");
      }
      if (r <= prev_r) {
        thisutils::log_message(std::string(fn_name) + ": CSC column row indices must be strictly sorted", "error");
      }
      prev_r = r;
    }
  }
}

inline void validate_row_map(
    const IntegerVector& row_map,
    int nrow,
    int n_kept,
    const char* fn_name) {
  if (row_map.size() != nrow || n_kept < 1 || n_kept > nrow) {
    thisutils::log_message(std::string(fn_name) + ": invalid row_map size or n_kept", "error");
  }
  std::vector<uint8_t> seen(static_cast<std::size_t>(n_kept), 0);
  int count = 0;
  for (int r = 0; r < nrow; ++r) {
    const int rk = row_map[r];
    if (rk == -1) continue;
    if (rk < 0 || rk >= n_kept) {
      thisutils::log_message(std::string(fn_name) + ": row_map entry out of bounds", "error");
    }
    if (seen[static_cast<std::size_t>(rk)]) {
      thisutils::log_message(std::string(fn_name) + ": duplicate target row in row_map", "error");
    }
    seen[static_cast<std::size_t>(rk)] = 1;
    ++count;
  }
  if (count != n_kept) {
    thisutils::log_message(std::string(fn_name) + ": row_map does not map exactly n_kept rows", "error");
  }
}

inline double tfidf_entry(
    double x,
    double inv_col_sum,
    double idf_val,
    int method,
    double scale_factor) {
  if (x == 0.0 || !std::isfinite(x) || idf_val <= 0.0 || !std::isfinite(idf_val)) {
    return 0.0;
  }
  double val = 0.0;
  if (method == 1) {
    if (inv_col_sum <= 0.0) return 0.0;
    val = std::log1p((x * inv_col_sum) * idf_val * scale_factor);
  } else if (method == 2) {
    if (inv_col_sum <= 0.0) return 0.0;
    val = (x * inv_col_sum) * idf_val;
  } else if (method == 3) {
    if (inv_col_sum <= 0.0) return 0.0;
    val = std::log1p((x * inv_col_sum) * scale_factor) * idf_val;
  } else {
    val = x * idf_val;
  }
  return std::isfinite(val) ? val : 0.0;
}

inline void find_row_band_range(
    const int* row_idx,
    int col_start,
    int col_end,
    int r_lo,
    int r_hi,
    int& k_beg,
    int& k_end) {
  const int* beg_ptr = std::lower_bound(row_idx + col_start, row_idx + col_end, r_lo);
  const int* end_ptr = std::lower_bound(beg_ptr, row_idx + col_end, r_hi);
  k_beg = static_cast<int>(beg_ptr - row_idx);
  k_end = static_cast<int>(end_ptr - row_idx);
}

} // namespace

// [[Rcpp::export]]
List lsi_marginals_chunk_cpp(
    IntegerVector p,
    IntegerVector i,
    NumericVector x,
    int nrow,
    int ncol_chunk) {
  validate_csc_chunk(p, i, x, nrow, ncol_chunk, "lsi_marginals_chunk_cpp");
  NumericVector col_sums(ncol_chunk, 0.0);
  NumericVector row_sums(nrow, 0.0);
  NumericVector row_nnz(nrow, 0.0);

  const int* pp = p.begin();
  const int* ip = i.begin();
  const double* xp = x.begin();
  double* cs = col_sums.begin();
  double* rs = row_sums.begin();
  double* rn = row_nnz.begin();

  for (int col = 0; col < ncol_chunk; ++col) {
    double csum = 0.0;
    for (int k = pp[col]; k < pp[col + 1]; ++k) {
      const int r = ip[k];
      const double v = xp[k];
      if (std::isfinite(v) && v != 0.0) {
        csum += v;
        rs[r] += v;
        if (v > 0.0) rn[r] += 1.0;
      }
    }
    cs[col] = csum;
  }

  return List::create(
      Named("col_sums") = col_sums,
      Named("row_sums") = row_sums,
      Named("row_nnz") = row_nnz);
}

// [[Rcpp::export]]
void lsi_tfidf_random_sketch_chunk_cpp(
    IntegerVector p,
    IntegerVector i,
    NumericVector x,
    int nrow,
    int ncol_chunk,
    int cell_offset,
    NumericVector col_sums_chunk,
    NumericVector idf_full,
    IntegerVector row_map,
    int n_kept,
    int method,
    double scale_factor,
    int seed,
    NumericMatrix Yt_acc,
    int n_threads = 0) {
  validate_csc_chunk(p, i, x, nrow, ncol_chunk, "lsi_tfidf_random_sketch_chunk_cpp");
  validate_row_map(row_map, nrow, n_kept, "lsi_tfidf_random_sketch_chunk_cpp");
  const int b = Yt_acc.nrow();
  if (col_sums_chunk.size() != ncol_chunk || idf_full.size() != nrow ||
      Yt_acc.ncol() != n_kept || b < 1) {
    thisutils::log_message("lsi_tfidf_random_sketch_chunk_cpp: dimension mismatch", "error");
  }

  const uint64_t seed64 = static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 1234567ULL;
  std::vector<double> omega(static_cast<std::size_t>(ncol_chunk) * b);
  const int threads = omp_thread_count(n_threads, std::max(ncol_chunk, nrow));

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int col = 0; col < ncol_chunk; ++col) {
    const int64_t gcell = static_cast<int64_t>(cell_offset) + col;
    double* orow = omega.data() + static_cast<std::size_t>(col) * b;
    for (int j = 0; j < b; ++j) {
      orow[j] = lsi_sketch_normal(seed64, gcell, j);
    }
  }

  const int* pp = p.begin();
  const int* ip = i.begin();
  const double* xp = x.begin();
  const double* csum = col_sums_chunk.begin();
  const double* idfp = idf_full.begin();
  const int* rmap = row_map.begin();
  double* ytm = Yt_acc.begin();

  std::vector<double> inv_csum(ncol_chunk, 0.0);
  for (int c = 0; c < ncol_chunk; ++c) {
    if (csum[c] > 0.0 && std::isfinite(csum[c])) inv_csum[c] = 1.0 / csum[c];
  }

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nth = omp_get_num_threads();
#else
    const int tid = 0;
    const int nth = 1;
#endif
    const int r_lo = static_cast<int>((static_cast<int64_t>(tid) * nrow) / nth);
    const int r_hi = static_cast<int>((static_cast<int64_t>(tid + 1) * nrow) / nth);

    for (int col = 0; col < ncol_chunk; ++col) {
      const double inv_c = inv_csum[col];
      if (method != 4 && inv_c <= 0.0) continue;
      const double* __restrict__ orow = omega.data() + static_cast<std::size_t>(col) * b;
      int k_beg = 0, k_end = 0;
      find_row_band_range(ip, pp[col], pp[col + 1], r_lo, r_hi, k_beg, k_end);
      for (int k = k_beg; k < k_end; ++k) {
        const int r = ip[k];
        const int rk = rmap[r];
        if (rk < 0) continue;
        const double a = tfidf_entry(xp[k], inv_c, idfp[r], method, scale_factor);
        if (a == 0.0) continue;
        double* __restrict__ yrow = ytm + static_cast<std::size_t>(rk) * b;
        for (int j = 0; j < b; ++j) {
          yrow[j] += a * orow[j];
        }
      }
    }
  }
}

// [[Rcpp::export]]
void lsi_tfidf_rmul_chunk_cpp(
    IntegerVector p,
    IntegerVector i,
    NumericVector x,
    int nrow,
    int ncol_chunk,
    NumericVector col_sums_chunk,
    NumericVector idf_full,
    IntegerVector row_map,
    int n_kept,
    int method,
    double scale_factor,
    NumericMatrix Vt_chunk,
    NumericMatrix Yt_acc,
    int n_threads = 0) {
  validate_csc_chunk(p, i, x, nrow, ncol_chunk, "lsi_tfidf_rmul_chunk_cpp");
  validate_row_map(row_map, nrow, n_kept, "lsi_tfidf_rmul_chunk_cpp");
  const int b = Vt_chunk.nrow();
  if (col_sums_chunk.size() != ncol_chunk || idf_full.size() != nrow ||
      Vt_chunk.ncol() != ncol_chunk || Yt_acc.nrow() != b || Yt_acc.ncol() != n_kept) {
    thisutils::log_message("lsi_tfidf_rmul_chunk_cpp: dimension mismatch", "error");
  }

  const int* pp = p.begin();
  const int* ip = i.begin();
  const double* xp = x.begin();
  const double* csum = col_sums_chunk.begin();
  const double* idfp = idf_full.begin();
  const int* rmap = row_map.begin();
  const double* vtm = Vt_chunk.begin();
  double* ytm = Yt_acc.begin();

  std::vector<double> inv_csum(ncol_chunk, 0.0);
  for (int c = 0; c < ncol_chunk; ++c) {
    if (csum[c] > 0.0 && std::isfinite(csum[c])) inv_csum[c] = 1.0 / csum[c];
  }

  const int threads = omp_thread_count(n_threads, nrow);

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nth = omp_get_num_threads();
#else
    const int tid = 0;
    const int nth = 1;
#endif
    const int r_lo = static_cast<int>((static_cast<int64_t>(tid) * nrow) / nth);
    const int r_hi = static_cast<int>((static_cast<int64_t>(tid + 1) * nrow) / nth);

    for (int col = 0; col < ncol_chunk; ++col) {
      const double inv_c = inv_csum[col];
      if (method != 4 && inv_c <= 0.0) continue;
      const double* __restrict__ vrow = vtm + static_cast<std::size_t>(col) * b;
      int k_beg = 0, k_end = 0;
      find_row_band_range(ip, pp[col], pp[col + 1], r_lo, r_hi, k_beg, k_end);
      for (int k = k_beg; k < k_end; ++k) {
        const int r = ip[k];
        const int rk = rmap[r];
        if (rk < 0) continue;
        const double a = tfidf_entry(xp[k], inv_c, idfp[r], method, scale_factor);
        if (a == 0.0) continue;
        double* __restrict__ yrow = ytm + static_cast<std::size_t>(rk) * b;
        for (int j = 0; j < b; ++j) {
          yrow[j] += a * vrow[j];
        }
      }
    }
  }
}

// [[Rcpp::export]]
void lsi_tfidf_fused_aat_chunk_cpp(
    IntegerVector p,
    IntegerVector i,
    NumericVector x,
    int nrow,
    int ncol_chunk,
    NumericVector col_sums_chunk,
    NumericVector idf_full,
    IntegerVector row_map,
    int n_kept,
    int method,
    double scale_factor,
    NumericMatrix Qt,
    NumericMatrix Zt_acc,
    int n_threads = 0) {
  validate_csc_chunk(p, i, x, nrow, ncol_chunk, "lsi_tfidf_fused_aat_chunk_cpp");
  validate_row_map(row_map, nrow, n_kept, "lsi_tfidf_fused_aat_chunk_cpp");
  const int b = Qt.nrow();
  if (col_sums_chunk.size() != ncol_chunk || idf_full.size() != nrow ||
      Qt.ncol() != n_kept || Zt_acc.nrow() != b || Zt_acc.ncol() != n_kept) {
    thisutils::log_message("lsi_tfidf_fused_aat_chunk_cpp: dimension mismatch", "error");
  }

  const int* pp = p.begin();
  const int* ip = i.begin();
  const double* xp = x.begin();
  const double* csum = col_sums_chunk.begin();
  const double* idfp = idf_full.begin();
  const int* rmap = row_map.begin();
  const double* qtm = Qt.begin();
  double* ztm = Zt_acc.begin();

  std::vector<double> inv_csum(ncol_chunk, 0.0);
  for (int c = 0; c < ncol_chunk; ++c) {
    if (csum[c] > 0.0 && std::isfinite(csum[c])) inv_csum[c] = 1.0 / csum[c];
  }

  std::vector<double> W(static_cast<std::size_t>(ncol_chunk) * b, 0.0);
  const int threads = omp_thread_count(n_threads, std::max(ncol_chunk, nrow));

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
#endif
  for (int col = 0; col < ncol_chunk; ++col) {
    const double inv_c = inv_csum[col];
    if (method != 4 && inv_c <= 0.0) continue;
    double* __restrict__ wrow = W.data() + static_cast<std::size_t>(col) * b;
    for (int k = pp[col]; k < pp[col + 1]; ++k) {
      const int r = ip[k];
      const int rk = rmap[r];
      if (rk < 0) continue;
      const double a = tfidf_entry(xp[k], inv_c, idfp[r], method, scale_factor);
      if (a == 0.0) continue;
      const double* __restrict__ qrow = qtm + static_cast<std::size_t>(rk) * b;
      for (int j = 0; j < b; ++j) {
        wrow[j] += a * qrow[j];
      }
    }
  }

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
#ifdef _OPENMP
    const int tid = omp_get_thread_num();
    const int nth = omp_get_num_threads();
#else
    const int tid = 0;
    const int nth = 1;
#endif
    const int r_lo = static_cast<int>((static_cast<int64_t>(tid) * nrow) / nth);
    const int r_hi = static_cast<int>((static_cast<int64_t>(tid + 1) * nrow) / nth);

    for (int col = 0; col < ncol_chunk; ++col) {
      const double inv_c = inv_csum[col];
      if (method != 4 && inv_c <= 0.0) continue;
      const double* __restrict__ wrow = W.data() + static_cast<std::size_t>(col) * b;
      int k_beg = 0, k_end = 0;
      find_row_band_range(ip, pp[col], pp[col + 1], r_lo, r_hi, k_beg, k_end);
      for (int k = k_beg; k < k_end; ++k) {
        const int r = ip[k];
        const int rk = rmap[r];
        if (rk < 0) continue;
        const double a = tfidf_entry(xp[k], inv_c, idfp[r], method, scale_factor);
        if (a == 0.0) continue;
        double* __restrict__ zrow = ztm + static_cast<std::size_t>(rk) * b;
        for (int j = 0; j < b; ++j) {
          zrow[j] += a * wrow[j];
        }
      }
    }
  }
}

// [[Rcpp::export]]
List lsi_tfidf_project_chunk_cpp(
    IntegerVector p,
    IntegerVector i,
    NumericVector x,
    int nrow,
    int ncol_chunk,
    NumericVector col_sums_chunk,
    NumericVector idf_full,
    IntegerVector row_map,
    int n_kept,
    int method,
    double scale_factor,
    NumericMatrix Qt,
    int n_threads = 0) {
  validate_csc_chunk(p, i, x, nrow, ncol_chunk, "lsi_tfidf_project_chunk_cpp");
  validate_row_map(row_map, nrow, n_kept, "lsi_tfidf_project_chunk_cpp");
  const int b = Qt.nrow();
  if (col_sums_chunk.size() != ncol_chunk || idf_full.size() != nrow || Qt.ncol() != n_kept) {
    thisutils::log_message("lsi_tfidf_project_chunk_cpp: dimension mismatch", "error");
  }

  const int* pp = p.begin();
  const int* ip = i.begin();
  const double* xp = x.begin();
  const double* csum = col_sums_chunk.begin();
  const double* idfp = idf_full.begin();
  const int* rmap = row_map.begin();
  const double* qtm = Qt.begin();

  NumericMatrix Bt_chunk(b, ncol_chunk);
  double* btm = Bt_chunk.begin();
  double frob2 = 0.0;

  const int threads = omp_thread_count(n_threads, ncol_chunk);

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64) reduction(+:frob2)
#endif
  for (int col = 0; col < ncol_chunk; ++col) {
    const double inv_c = (csum[col] > 0.0 && std::isfinite(csum[col])) ? (1.0 / csum[col]) : 0.0;
    if (method != 4 && inv_c <= 0.0) continue;
    double col_f2 = 0.0;
    double* __restrict__ brow = btm + static_cast<std::size_t>(col) * b;
    for (int k = pp[col]; k < pp[col + 1]; ++k) {
      const int r = ip[k];
      const int rk = rmap[r];
      if (rk < 0) continue;
      const double a = tfidf_entry(xp[k], inv_c, idfp[r], method, scale_factor);
      if (a == 0.0) continue;
      col_f2 += a * a;
      const double* __restrict__ qrow = qtm + static_cast<std::size_t>(rk) * b;
      for (int j = 0; j < b; ++j) {
        brow[j] += a * qrow[j];
      }
    }
    frob2 += col_f2;
  }

  return List::create(Named("Bt_chunk") = Bt_chunk, Named("frob2") = frob2);
}

// [[Rcpp::export]]
List lsi_wide_qr_cpp(NumericMatrix Mt, int n_threads = 0) {
  const int b = Mt.nrow();
  const int m = Mt.ncol();
  if (m < 1 || b < 1) {
    thisutils::log_message("lsi_wide_qr_cpp: invalid matrix dimensions", "error");
  }

  NumericMatrix Qt = clone(Mt);
  NumericMatrix R(b, b);
  double* qtm = Qt.begin();
  double* rm = R.begin();
  const int threads = omp_thread_count(n_threads, m);

  arma::mat Q_arma(qtm, b, m, false);
  arma::mat G = Q_arma * Q_arma.t();
  const double max_row_norm = std::sqrt(G.diag().max());
  const double rel_tol = std::max(1e-14, 1e-12 * max_row_norm);
  int eff_rank = 0;
  arma::mat R1;
  bool chol_ok = (max_row_norm > 0.0) && arma::chol(R1, G); // G = R1^T * R1
  if (chol_ok) {
    double min_d = R1.diag().min(), max_d = R1.diag().max();
    if (min_d > 1e-6 * max_d && std::isfinite(min_d) && std::isfinite(max_d)) {
      arma::mat Q1 = arma::solve(arma::trimatl(R1.t()), Q_arma);
      arma::mat G2 = Q1 * Q1.t();
      arma::mat R2;
      if (arma::chol(R2, G2)) {
        arma::mat Q2 = arma::solve(arma::trimatl(R2.t()), Q1);
        arma::mat R_tot = R2 * R1; // Q_orig = R_tot^T * Q2 -> t(Q_orig) = t(Q2) * R_tot!
        std::copy(Q2.memptr(), Q2.memptr() + Q2.n_elem, qtm);
        std::copy(R_tot.memptr(), R_tot.memptr() + R_tot.n_elem, rm);
        return List::create(Named("Qt") = Qt, Named("R") = R, Named("rank") = b);
      }
    }
  }

  if (m >= 8192 && m / b >= 4) {
    struct ScopedBlasSingleThread {
      int prev = 0;
      ScopedBlasSingleThread() : prev(blas_get_num_threads()) {
        if (prev > 1) blas_set_num_threads(1);
      }
      ~ScopedBlasSingleThread() {
        if (prev > 1) blas_set_num_threads(prev);
      }
    };
    const int panels = std::max(1, m / std::max(4096, 4 * b));
    arma::mat stacked(panels * b, b);
    std::vector<std::exception_ptr> errors(panels);
    auto panel_start = [&](int i) {
      return static_cast<int>(static_cast<int64_t>(i) * m / panels);
    };
    {
      ScopedBlasSingleThread blas_guard;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
      for (int i = 0; i < panels; ++i) {
        try {
          auto panel = Q_arma.cols(panel_start(i), panel_start(i + 1) - 1);
          arma::mat local_q, local_r;
          if (!arma::qr_econ(local_q, local_r, panel.t())) {
            throw std::runtime_error("LSI panel QR failed");
          }
          panel = local_q.t();
          stacked.rows(i * b, (i + 1) * b - 1) = local_r;
        } catch (...) {
          errors[i] = std::current_exception();
        }
      }
    }
    for (const auto& e : errors) if (e) std::rethrow_exception(e);
    arma::mat merge_q, factor;
    if (!arma::qr_econ(merge_q, factor, stacked)) {
      throw std::runtime_error("LSI merge QR failed");
    }
    arma::mat reduced_r(rm, b, b, false);
    for (int j = 0; j < b; ++j) {
      auto v = factor.col(j);
      for (int pass = 0; pass < 2; ++pass) {
        for (int k = 0; k < j; ++k) {
          if (reduced_r(k, k) == 0.0) continue;
          const double dot = arma::dot(factor.col(k), v);
          reduced_r(k, j) += dot;
          v -= dot * factor.col(k);
        }
      }
      const double norm = arma::norm(v, 2);
      if (norm > rel_tol) {
        reduced_r(j, j) = norm;
        v /= norm;
        ++eff_rank;
      } else {
        v.zeros();
      }
    }
    merge_q = merge_q * factor;
    {
      ScopedBlasSingleThread blas_guard;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
      for (int i = 0; i < panels; ++i) {
        try {
          auto panel = Q_arma.cols(panel_start(i), panel_start(i + 1) - 1);
          panel = (merge_q.rows(i * b, (i + 1) * b - 1).t() * panel).eval();
        } catch (...) {
          errors[i] = std::current_exception();
        }
      }
    }
    for (const auto& e : errors) if (e) std::rethrow_exception(e);
    return List::create(Named("Qt") = Qt, Named("R") = R, Named("rank") = eff_rank);
  }

  for (int j = 0; j < b; ++j) {
    for (int pass = 0; pass < 2; ++pass) {
      for (int k = 0; k < j; ++k) {
        if (rm[static_cast<std::size_t>(k) * b + k] == 0.0) continue;
        double dot = 0.0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) reduction(+:dot) schedule(static)
#endif
        for (int col = 0; col < m; ++col) {
          dot += qtm[static_cast<std::size_t>(col) * b + k] *
                 qtm[static_cast<std::size_t>(col) * b + j];
        }
        rm[static_cast<std::size_t>(j) * b + k] += dot;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
        for (int col = 0; col < m; ++col) {
          qtm[static_cast<std::size_t>(col) * b + j] -=
              dot * qtm[static_cast<std::size_t>(col) * b + k];
        }
      }
    }
    double norm2 = 0.0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) reduction(+:norm2) schedule(static)
#endif
    for (int col = 0; col < m; ++col) {
      const double v = qtm[static_cast<std::size_t>(col) * b + j];
      norm2 += v * v;
    }
    const double nrm = std::sqrt(norm2);
    if (nrm > rel_tol) {
      rm[static_cast<std::size_t>(j) * b + j] = nrm;
      const double inv = 1.0 / nrm;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
      for (int col = 0; col < m; ++col) {
        qtm[static_cast<std::size_t>(col) * b + j] *= inv;
      }
      ++eff_rank;
    } else {
      rm[static_cast<std::size_t>(j) * b + j] = 0.0;
      for (int col = 0; col < m; ++col) {
        qtm[static_cast<std::size_t>(col) * b + j] = 0.0;
      }
    }
  }

  return List::create(Named("Qt") = Qt, Named("R") = R, Named("rank") = eff_rank);
}
