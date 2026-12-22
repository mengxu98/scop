#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <utility>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export]]
S4 sparse_subset_rows_cpp(
    const S4& mat,
    const IntegerVector& row_idx,
    const Nullable<CharacterVector>& new_rownames = R_NilValue) {
  IntegerVector dims = mat.slot("Dim");
  const int nrow_in = dims[0];
  const int ncol_in = dims[1];
  const int nrow_out = row_idx.size();

  IntegerVector p_in = mat.slot("p");
  IntegerVector i_in = mat.slot("i");
  NumericVector x_in = mat.slot("x");
  const int* p_ptr = INTEGER(p_in);
  const int* i_ptr = INTEGER(i_in);
  const double* x_ptr = REAL(x_in);
  const int* r_ptr = INTEGER(row_idx);

  std::vector<int> row_map(nrow_in, -1);
  bool is_sorted = true;
  int prev_r = -1;
  for (int k = 0; k < nrow_out; ++k) {
    const int r0 = r_ptr[k] - 1;
    if (r0 < 0 || r0 >= nrow_in) {
      thisutils::log_message("sparse_subset_rows_cpp: row index out of range", "error");
    }
    if (row_map[r0] != -1) {
      thisutils::log_message("sparse_subset_rows_cpp: duplicate row indices not supported", "error");
    }
    row_map[r0] = k;
    if (r0 < prev_r) is_sorted = false;
    prev_r = r0;
  }

  IntegerVector p_out = Rcpp::no_init(ncol_in + 1);
  int* po = INTEGER(p_out);
  po[0] = 0;
  std::size_t nnz_out = 0;
  for (int col = 0; col < ncol_in; ++col) {
    const int start = p_ptr[col];
    const int end = p_ptr[col + 1];
    int count = 0;
    for (int pos = start; pos < end; ++pos) {
      if (row_map[i_ptr[pos]] >= 0) ++count;
    }
    nnz_out += static_cast<std::size_t>(count);
    po[col + 1] = static_cast<int>(nnz_out);
  }

  IntegerVector i_out = Rcpp::no_init(nnz_out);
  NumericVector x_out = Rcpp::no_init(nnz_out);
  int* io = INTEGER(i_out);
  double* xo = REAL(x_out);

  if (is_sorted) {
    std::size_t dst = 0;
    for (int col = 0; col < ncol_in; ++col) {
      const int start = p_ptr[col];
      const int end = p_ptr[col + 1];
      for (int pos = start; pos < end; ++pos) {
        const int nr = row_map[i_ptr[pos]];
        if (nr >= 0) {
          io[dst] = nr;
          xo[dst] = x_ptr[pos];
          ++dst;
        }
      }
    }
  } else {
    std::vector<std::pair<int, double>> col_buf;
    col_buf.reserve(std::min(nrow_out, 512));
    for (int col = 0; col < ncol_in; ++col) {
      col_buf.clear();
      const int start = p_ptr[col];
      const int end = p_ptr[col + 1];
      for (int pos = start; pos < end; ++pos) {
        const int nr = row_map[i_ptr[pos]];
        if (nr >= 0) {
          col_buf.emplace_back(nr, x_ptr[pos]);
        }
      }
      if (col_buf.size() > 1) {
        std::sort(col_buf.begin(), col_buf.end(),
                  [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
                    return a.first < b.first;
                  });
      }
      int dst = po[col];
      for (const auto& kv : col_buf) {
        io[dst] = kv.first;
        xo[dst] = kv.second;
        ++dst;
      }
    }
  }

  List old_dn = mat.slot("Dimnames");
  RObject out_rn = R_NilValue;
  if (new_rownames.isNotNull()) {
    out_rn = CharacterVector(new_rownames);
  } else if (!Rf_isNull(old_dn[0])) {
    CharacterVector old_rn(old_dn[0]);
    CharacterVector sub_rn(nrow_out);
    for (int k = 0; k < nrow_out; ++k) {
      SET_STRING_ELT(sub_rn, k, STRING_ELT(old_rn, r_ptr[k] - 1));
    }
    out_rn = sub_rn;
  }

  S4 out("dgCMatrix");
  out.slot("i") = i_out;
  out.slot("p") = p_out;
  out.slot("x") = x_out;
  out.slot("Dim") = IntegerVector::create(nrow_out, ncol_in);
  out.slot("Dimnames") = List::create(out_rn, old_dn[1]);
  out.slot("factors") = List::create();
  return out;
}

// Zero-allocation check: which requested 1-based rows have any strictly positive entry in dgCMatrix.
// [[Rcpp::export]]
LogicalVector sparse_rows_any_positive_cpp(
    const S4& mat,
    const IntegerVector& row_idx) {
  IntegerVector dims = mat.slot("Dim");
  const int nrow_in = dims[0];
  const int n_sel = row_idx.size();
  LogicalVector found(n_sel, 0);
  if (n_sel == 0) return found;

  std::vector<int> row_map(nrow_in, -1);
  const int* rptr = INTEGER(row_idx);
  for (int k = 0; k < n_sel; ++k) {
    const int r0 = rptr[k] - 1;
    if (r0 >= 0 && r0 < nrow_in) row_map[r0] = k;
  }

  IntegerVector i_vec = mat.slot("i");
  NumericVector x_vec = mat.slot("x");
  const int* ip = INTEGER(i_vec);
  const double* xp = REAL(x_vec);
  const R_xlen_t nnz = i_vec.size();
  int* fp = LOGICAL(found);
  int remaining = n_sel;

  for (R_xlen_t pos = 0; pos < nnz; ++pos) {
    if (xp[pos] > 0.0) {
      const int k = row_map[ip[pos]];
      if (k >= 0 && fp[k] == 0) {
        fp[k] = 1;
        if (--remaining == 0) break;
      }
    }
  }
  return found;
}
