// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <Rmath.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

struct DgCSlots {
  int n_rows;
  int n_cols;
  IntegerVector row_idx;
  IntegerVector col_ptr;
  NumericVector values;
};

DgCSlots get_dgc_slots(S4 mat, const char* arg_name) {
  IntegerVector dims = mat.slot("Dim");
  IntegerVector row_idx = mat.slot("i");
  IntegerVector col_ptr = mat.slot("p");
  NumericVector values = mat.slot("x");
  if (dims.size() != 2) {
    thisutils::log_message_fmt("error", "%s must have two dimensions.",  arg_name);
  }
  if (col_ptr.size() != dims[1] + 1) {
    thisutils::log_message_fmt("error", "%s must be a valid dgCMatrix.",  arg_name);
  }
  if (row_idx.size() != values.size()) {
    thisutils::log_message_fmt("error", "%s has inconsistent sparse matrix slots.",  arg_name);
  }
  return DgCSlots{
    dims[0],
    dims[1],
    row_idx,
    col_ptr,
    values
  };
}

inline bool is_positive_count(double value) {
  return std::isfinite(value) && value > 0.0;
}

void mark_positive_rows(const DgCSlots& mat, std::vector<unsigned char>& has_value) {
  for (int col = 0; col < mat.n_cols; ++col) {
    if ((col & 1023) == 0) {
      Rcpp::checkUserInterrupt();
    }
    for (int ptr = mat.col_ptr[col]; ptr < mat.col_ptr[col + 1]; ++ptr) {
      const int row = mat.row_idx[ptr];
      if (row < 0 || row >= mat.n_rows) {
        thisutils::log_message("dgCMatrix row index is out of bounds.", "error");
      }
      if (is_positive_count(mat.values[ptr])) {
        has_value[static_cast<std::size_t>(row)] = 1;
      }
    }
  }
}

NumericVector kept_column_sums(const DgCSlots& mat, const LogicalVector& keep_rows) {
  NumericVector sums(mat.n_cols);
  for (int col = 0; col < mat.n_cols; ++col) {
    if ((col & 1023) == 0) {
      Rcpp::checkUserInterrupt();
    }
    double total = 0.0;
    for (int ptr = mat.col_ptr[col]; ptr < mat.col_ptr[col + 1]; ++ptr) {
      const int row = mat.row_idx[ptr];
      if (keep_rows[row] && is_positive_count(mat.values[ptr])) {
        total += mat.values[ptr];
      }
    }
    sums[col] = total;
  }
  return sums;
}

}

// [[Rcpp::export]]
List rctd_sparse_quality_cpp(S4 st_counts, S4 ref_counts) {
  DgCSlots st = get_dgc_slots(st_counts, "st_counts");
  DgCSlots ref = get_dgc_slots(ref_counts, "ref_counts");
  if (st.n_rows != ref.n_rows) {
    thisutils::log_message("st_counts and ref_counts must have the same number of rows.", "error");
  }

  std::vector<unsigned char> st_has(static_cast<std::size_t>(st.n_rows), 0);
  std::vector<unsigned char> ref_has(static_cast<std::size_t>(ref.n_rows), 0);
  mark_positive_rows(st, st_has);
  mark_positive_rows(ref, ref_has);

  LogicalVector keep_features(st.n_rows);
  for (int row = 0; row < st.n_rows; ++row) {
    keep_features[row] = st_has[static_cast<std::size_t>(row)] &&
      ref_has[static_cast<std::size_t>(row)];
  }

  return List::create(
    _["keep_features"] = keep_features,
    _["st_numi"] = kept_column_sums(st, keep_features),
    _["ref_numi"] = kept_column_sums(ref, keep_features)
  );
}

static inline double rctd_count(SEXP y, R_xlen_t k) {
  if (TYPEOF(y) == REALSXP) return REAL_ELT(y,k);
  const int value = INTEGER_ELT(y,k);
  return value == NA_INTEGER ? NA_REAL : static_cast<double>(value);
}

// [[Rcpp::export(rng = false)]]
SEXP rctd_log_spline_cpp(SEXP y, SEXP lambda, const Rcpp::NumericMatrix& q,
                        const Rcpp::NumericMatrix& sq,
                        const Rcpp::NumericVector& knots, double cap) {
  if ((TYPEOF(y) != REALSXP && TYPEOF(y) != INTSXP) || TYPEOF(lambda) != REALSXP ||
      XLENGTH(y) != XLENGTH(lambda) || knots.size() != q.ncol() ||
      q.nrow() != sq.nrow() || q.ncol() != sq.ncol() || q.nrow() < 4) return R_NilValue;
  const R_xlen_t count = XLENGTH(y);
  const int nr = q.nrow();
  const int max_count = nr - 3;
  const double *q_data = REAL(q), *sq_data = REAL(sq), *x = REAL(knots);
  const double *pred = REAL(lambda);
  Rcpp::NumericVector out(count);
  double *ans = REAL(out);
  for (R_xlen_t i = 0; i < count; ++i) {
    const double yi = rctd_count(y, i);
    const double li = pred[i];
    if (ISNAN(yi) || ISNAN(li) || yi < 0.0 ||
        (yi < max_count && yi != std::trunc(yi))) return R_NilValue;
    const int row = static_cast<int>(std::min(yi, static_cast<double>(max_count)));
    const double clamped = std::min(std::max(1e-4, li), cap);
    const double l = std::floor(R_pow(clamped / 1e-6, 0.5));
    const double m_num = std::min(l - 9, 40.0) +
      std::max(std::ceil(std::sqrt(std::max(l - 48.7499, 0.0) * 4.0)) - 2.0, 0.0);
    if (!std::isfinite(m_num) || m_num < 1 || m_num >= q.ncol()) return R_NilValue;
    const int m = static_cast<int>(m_num);
    const R_xlen_t j0 = row + static_cast<R_xlen_t>(nr) * (m - 1);
    const R_xlen_t j1 = j0 + nr;
    const double x0 = x[m - 1], x1 = x[m];
    const double dx = x1 - x0, dx1 = clamped - x0, dx2 = x1 - clamped;
    const double z0 = sq_data[j0], z1 = sq_data[j1];
    const volatile double zhi1 = z1 * dx / 6.0, zhi0 = z0 * dx / 6.0;
    const double diff3 = q_data[j1] / dx - zhi1;
    const double diff4 = q_data[j0] / dx - zhi0;
    const volatile double a = (z1 / dx) * R_pow(dx1, 3.0) / 6.0;
    const volatile double b = (z0 / dx) * R_pow(dx2, 3.0) / 6.0;
    const volatile double c = diff3 * dx1, d = diff4 * dx2;
    ans[i] = -(((a + b) + c) + d);
  }
  return out;
}
