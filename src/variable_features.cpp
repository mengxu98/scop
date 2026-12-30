#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;



// [[Rcpp::export]]
List sparse_row_mean_var(IntegerVector p, IntegerVector i, NumericVector x,
                                int nrow, int ncol) {
  (void)p;
  const int* __restrict__ ip = INTEGER(i);
  const double* __restrict__ xp = REAL(x);

  std::vector<double> sum(nrow, 0.0);
  std::vector<double> sumsq(nrow, 0.0);
  IntegerVector nnz_out(nrow, 0);
  int* __restrict__ nnzp = INTEGER(nnz_out);
  const R_xlen_t nnz_total = x.size();
  for (R_xlen_t k = 0; k < nnz_total; ++k) {
    const int row = ip[k];
    const double v = xp[k];
    sum[row] += v;
    sumsq[row] += v * v;
    ++nnzp[row];
  }

  NumericVector mu(nrow);
  NumericVector variance(nrow);
  double* mup = REAL(mu);
  double* varp = REAL(variance);
  const double n = static_cast<double>(ncol);
  const double inv_n = ncol > 0 ? (1.0 / n) : R_NaN;
  const double denom = n - 1.0;
  std::vector<unsigned char> need_recheck(nrow, 0);
  bool any_recheck = false;
  for (int row = 0; row < nrow; ++row) {
    const double m = sum[row] * inv_n;
    mup[row] = m;
    if (ncol <= 1) {
      varp[row] = R_NaN;
      continue;
    }
    if (!std::isfinite(sum[row]) || !std::isfinite(sumsq[row])) {
      need_recheck[row] = 1;
      any_recheck = true;
      continue;
    }
    const double rss = sumsq[row] - sum[row] * m;
    if (sumsq[row] > 0.0 && (!std::isfinite(rss) || rss < 1e-7 * sumsq[row])) {
      need_recheck[row] = 1;
      any_recheck = true;
    } else {
      varp[row] = (rss > 0.0) ? (rss / denom) : 0.0;
    }
  }
  if (any_recheck) {
    std::vector<double> rowvar(nrow, 0.0);
    for (R_xlen_t k = 0; k < nnz_total; ++k) {
      const int row = ip[k];
      if (need_recheck[row]) {
        const double diff = xp[k] - mup[row];
        rowvar[row] += diff * diff;
      }
    }
    for (int row = 0; row < nrow; ++row) {
      if (need_recheck[row]) {
        const int nzero = ncol - nnzp[row];
        const double v = (rowvar[row] + mup[row] * mup[row] * nzero) / denom;
        varp[row] = (std::isfinite(v) && v < 0.0) ? 0.0 : v;
      }
    }
  }

  return List::create(Named("mean") = mu, Named("variance") = variance,
                      Named("nnz") = nnz_out);
}




// [[Rcpp::export]]
NumericVector sparse_row_var_std(IntegerVector p, IntegerVector i, NumericVector x,
                                         int nrow, int ncol,
                                         NumericVector mu, NumericVector sd,
                                         double vmax, IntegerVector nnzPerRow) {
  (void)p;
  const double* __restrict__ mup = REAL(mu);
  const double* __restrict__ sdp = REAL(sd);
  const int* __restrict__ nnz = INTEGER(nnzPerRow);

  struct RowScale {
    double mu;
    double inv_sd;
    double raw_sd;
    unsigned char mode; // 0 = skip (sd == 0), 1 = fast mul inv_sd, 2 = exact div raw_sd
  };
  std::vector<RowScale> scales(nrow);
  for (int row = 0; row < nrow; ++row) {
    const double s = sdp[row];
    if (s == 0.0) {
      scales[row] = {mup[row], 0.0, 0.0, 0};
    } else if (std::isfinite(s) && s > 0.0 && std::isfinite(1.0 / s)) {
      scales[row] = {mup[row], 1.0 / s, s, 1};
    } else {
      scales[row] = {mup[row], 0.0, s, 2};
    }
  }

  std::vector<double> sumSq(nrow, 0.0);
  const int* __restrict__ ip = INTEGER(i);
  const double* __restrict__ xp = REAL(x);
  const R_xlen_t nnz_total = x.size();

  for (R_xlen_t pos = 0; pos < nnz_total; ++pos) {
    const int row = ip[pos];
    const RowScale& sc = scales[row];
    if (sc.mode == 0) continue;
    double z = (sc.mode == 1) ? ((xp[pos] - sc.mu) * sc.inv_sd) : ((xp[pos] - sc.mu) / sc.raw_sd);
    if (z > vmax) z = vmax;
    sumSq[row] += z * z;
  }

  NumericVector result(nrow);
  double* resp = REAL(result);
  const double denom = ncol - 1.0;
  for (int row = 0; row < nrow; ++row) {
    const RowScale& sc = scales[row];
    if (sc.mode == 0) {
      resp[row] = 0.0;
      continue;
    }
    const int nZero = ncol - nnz[row];
    const double zeroVal = (sc.mode == 1) ? (-sc.mu * sc.inv_sd) : ((0.0 - sc.mu) / sc.raw_sd);
    const double total = sumSq[row] + zeroVal * zeroVal * nZero;
    resp[row] = total / denom;
  }
  return result;
}

// Exact cancellation-free per-chunk moments (mean, M2 = sum (x - mean)^2, nnz)
// with exact constant-row detection and bounds/finiteness validation for Chan's
// [[Rcpp::export]]
List sparse_chunk_moments_cpp(IntegerVector i, NumericVector x, int nrow, int ncol) {
  if (nrow < 1 || ncol < 1 || i.size() != x.size()) {
    thisutils::log_message("sparse_chunk_moments_cpp: invalid dimensions", "error");
  }
  const int* __restrict__ ip = INTEGER(i);
  const double* __restrict__ xp = REAL(x);
  const R_xlen_t nnz_total = x.size();

  std::vector<double> sum(nrow, 0.0);
  std::vector<double> first_val(nrow, 0.0);
  std::vector<unsigned char> all_equal(nrow, 1);
  IntegerVector nnz_out(nrow, 0);
  int* __restrict__ nnzp = INTEGER(nnz_out);
  for (R_xlen_t k = 0; k < nnz_total; ++k) {
    const int row = ip[k];
    const double v = xp[k];
    if (row < 0 || row >= nrow || !std::isfinite(v)) {
      thisutils::log_message("sparse_chunk_moments_cpp: invalid index or non-finite entry", "error");
    }
    if (nnzp[row] == 0) {
      first_val[row] = v;
    } else if (v != first_val[row]) {
      all_equal[row] = 0;
    }
    sum[row] += v;
    ++nnzp[row];
  }

  NumericVector mu(nrow);
  double* mup = REAL(mu);
  const double ncol_d = static_cast<double>(ncol);
  for (int row = 0; row < nrow; ++row) {
    if (nnzp[row] == 0) {
      mup[row] = 0.0;
    } else if (nnzp[row] == ncol && all_equal[row]) {
      mup[row] = first_val[row];
    } else {
      mup[row] = sum[row] / ncol_d;
    }
  }

  NumericVector m2(nrow, 0.0);
  double* m2p = REAL(m2);
  for (R_xlen_t k = 0; k < nnz_total; ++k) {
    const int row = ip[k];
    if (nnzp[row] == ncol && all_equal[row]) continue;
    const double d = xp[k] - mup[row];
    m2p[row] += d * d;
  }
  for (int row = 0; row < nrow; ++row) {
    if (nnzp[row] == 0 || (nnzp[row] == ncol && all_equal[row])) {
      m2p[row] = 0.0;
      continue;
    }
    const int nzero = ncol - nnzp[row];
    const double m = mup[row];
    m2p[row] += m * m * static_cast<double>(nzero);
  }
  return List::create(Named("mean") = mu, Named("m2") = m2, Named("nnz") = nnz_out);
}

// Per-chunk sum of clipped squared standardized non-zeros for streaming VST HVG.
// [[Rcpp::export]]
NumericVector sparse_chunk_var_std_sumsq_cpp(IntegerVector i, NumericVector x,
                                             int nrow, NumericVector mu,
                                             NumericVector sd, double vmax) {
  if (nrow < 1 || i.size() != x.size() || mu.size() != nrow || sd.size() != nrow) {
    thisutils::log_message("sparse_chunk_var_std_sumsq_cpp: invalid dimensions", "error");
  }
  const double* __restrict__ mup = REAL(mu);
  const double* __restrict__ sdp = REAL(sd);
  struct RowScale {
    double mu;
    double inv_sd;
    double raw_sd;
    unsigned char mode;
  };
  std::vector<RowScale> scales(nrow);
  for (int row = 0; row < nrow; ++row) {
    const double s = sdp[row];
    if (s == 0.0) {
      scales[row] = {mup[row], 0.0, 0.0, 0};
    } else if (std::isfinite(s) && s > 0.0 && std::isfinite(1.0 / s)) {
      scales[row] = {mup[row], 1.0 / s, s, 1};
    } else {
      scales[row] = {mup[row], 0.0, s, 2};
    }
  }
  NumericVector sumSq(nrow, 0.0);
  double* ssp = REAL(sumSq);
  const int* __restrict__ ip = INTEGER(i);
  const double* __restrict__ xp = REAL(x);
  const R_xlen_t nnz_total = x.size();
  for (R_xlen_t pos = 0; pos < nnz_total; ++pos) {
    const int row = ip[pos];
    const double v = xp[pos];
    if (row < 0 || row >= nrow || !std::isfinite(v)) {
      thisutils::log_message("sparse_chunk_var_std_sumsq_cpp: invalid index or non-finite entry", "error");
    }
    const RowScale& sc = scales[row];
    if (sc.mode == 0) continue;
    double z = (sc.mode == 1) ? ((v - sc.mu) * sc.inv_sd) : ((v - sc.mu) / sc.raw_sd);
    if (z > vmax) z = vmax;
    ssp[row] += z * z;
  }
  return sumSq;
}

// [[Rcpp::export]]
bool validate_csc_chunk_cpp(IntegerVector p, IntegerVector i, int nrow, int ncol) {
  if (nrow < 0 || ncol < 0) return false;
  if (p.size() != static_cast<R_xlen_t>(ncol) + 1) return false;
  const int* __restrict__ pp = INTEGER(p);
  const int* __restrict__ ip = INTEGER(i);
  const R_xlen_t nnz = i.size();
  if (pp[0] != 0) return false;
  if (pp[ncol] == NA_INTEGER || static_cast<R_xlen_t>(pp[ncol]) != nnz) return false;
  for (int c = 0; c < ncol; ++c) {
    const int start = pp[c];
    const int end = pp[c + 1];
    if (start == NA_INTEGER || end == NA_INTEGER || start < 0 || end < start ||
        static_cast<R_xlen_t>(end) > nnz) {
      return false;
    }
    int prev = -1;
    for (int k = start; k < end; ++k) {
      const int row = ip[k];
      if (row == NA_INTEGER || row < 0 || row >= nrow || row <= prev) {
        return false;
      }
      prev = row;
    }
  }
  return true;
}
