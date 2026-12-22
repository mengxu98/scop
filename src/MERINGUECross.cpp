// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <limits>
#include <vector>

// [[Rcpp::export(rng = false)]]
SEXP meringue_spatial_cross_cpp(const Rcpp::NumericMatrix& expression_in, SEXP weight_sexp,
    Rcpp::Nullable<Rcpp::IntegerMatrix> pairs = R_NilValue) {
  const arma::uword n_genes = static_cast<arma::uword>(expression_in.nrow());
  const arma::uword n = static_cast<arma::uword>(expression_in.ncol());
  if (n_genes == 0 || n == 0) return R_NilValue;

  arma::vec weights_by_row(n, arma::fill::zeros);
  arma::uvec rowind;
  arma::uvec colptr(n + 1, arma::fill::zeros);
  arma::vec sp_vals;
  double total = 0.0;
  double max_column_sum = 0.0;

  if (Rf_isS4(weight_sexp) && Rf_inherits(weight_sexp, "dgCMatrix")) {
    Rcpp::S4 w_s4(weight_sexp);
    Rcpp::IntegerVector dims = w_s4.slot("Dim");
    if (dims.size() != 2 || static_cast<arma::uword>(dims[0]) != n ||
        static_cast<arma::uword>(dims[1]) != n) {
      return R_NilValue;
    }
    Rcpp::IntegerVector i_vec = w_s4.slot("i");
    Rcpp::IntegerVector p_vec = w_s4.slot("p");
    Rcpp::NumericVector x_vec = w_s4.slot("x");
    const int* wi = i_vec.begin();
    const int* wp = p_vec.begin();
    const double* wx = x_vec.begin();

    arma::uword nnz_pos = 0;
    for (arma::uword col = 0; col < n; ++col) {
      const int start = wp[col];
      const int end = wp[col + 1];
      for (int k = start; k < end; ++k) {
        const double v = wx[k];
        if (!std::isfinite(v) || v < 0.0) return R_NilValue;
        weights_by_row[wi[k]] += v;
        if (v > 0.0) ++nnz_pos;
      }
    }
    for (arma::uword i = 0; i < n; ++i) {
      if (weights_by_row[i] == 0.0) weights_by_row[i] = 1.0;
    }
    rowind.set_size(nnz_pos);
    sp_vals.set_size(nnz_pos);
    arma::uword pos = 0;
    for (arma::uword col = 0; col < n; ++col) {
      colptr[col] = pos;
      double col_sum = 0.0;
      const int start = wp[col];
      const int end = wp[col + 1];
      for (int k = start; k < end; ++k) {
        const double v = wx[k];
        if (v > 0.0) {
          const int r = wi[k];
          const double nw = v / weights_by_row[r];
          rowind[pos] = static_cast<arma::uword>(r);
          sp_vals[pos] = nw;
          ++pos;
          col_sum += nw;
        }
      }
      total += col_sum;
      if (col_sum > max_column_sum) max_column_sum = col_sum;
    }
    colptr[n] = pos;
  } else if (Rf_isMatrix(weight_sexp) && (TYPEOF(weight_sexp) == REALSXP || TYPEOF(weight_sexp) == INTSXP)) {
    Rcpp::NumericMatrix weight_mat = Rcpp::as<Rcpp::NumericMatrix>(weight_sexp);
    if (static_cast<arma::uword>(weight_mat.nrow()) != n ||
        static_cast<arma::uword>(weight_mat.ncol()) != n) {
      return R_NilValue;
    }
    const double* wd = REAL(weight_mat);
    arma::uword nnz_pos = 0;
    for (arma::uword col = 0; col < n; ++col) {
      const std::size_t col_off = static_cast<std::size_t>(col) * n;
      for (arma::uword row = 0; row < n; ++row) {
        const double v = wd[col_off + row];
        if (!std::isfinite(v) || v < 0.0) return R_NilValue;
        if (v > 0.0) {
          weights_by_row[row] += v;
          ++nnz_pos;
        }
      }
    }
    for (arma::uword i = 0; i < n; ++i) {
      if (weights_by_row[i] == 0.0) weights_by_row[i] = 1.0;
    }
    rowind.set_size(nnz_pos);
    sp_vals.set_size(nnz_pos);
    arma::uword pos = 0;
    for (arma::uword col = 0; col < n; ++col) {
      colptr[col] = pos;
      double col_sum = 0.0;
      const std::size_t col_off = static_cast<std::size_t>(col) * n;
      for (arma::uword row = 0; row < n; ++row) {
        const double v = wd[col_off + row];
        if (v > 0.0) {
          const double nw = v / weights_by_row[row];
          rowind[pos] = row;
          sp_vals[pos] = nw;
          ++pos;
          col_sum += nw;
        }
      }
      total += col_sum;
      if (col_sum > max_column_sum) max_column_sum = col_sum;
    }
    colptr[n] = pos;
  } else {
    return R_NilValue;
  }

  if (!(total > 0.0) || !std::isfinite(total)) return R_NilValue;

  const double* expr_ptr = REAL(expression_in);
  std::vector<double> row_means(n_genes, 0.0);
  for (arma::uword col = 0; col < n; ++col) {
    const double* col_in = expr_ptr + static_cast<std::size_t>(col) * n_genes;
    for (arma::uword row = 0; row < n_genes; ++row) {
      const double v = col_in[row];
      if (!std::isfinite(v)) return R_NilValue;
      row_means[row] += v;
    }
  }
  const double n_d = static_cast<double>(n);
  for (arma::uword row = 0; row < n_genes; ++row) {
    row_means[row] /= n_d;
  }

  arma::mat expression(n_genes, n);
  arma::vec variance(n_genes, arma::fill::zeros);
  for (arma::uword col = 0; col < n; ++col) {
    const double* col_in = expr_ptr + static_cast<std::size_t>(col) * n_genes;
    double* col_out = expression.colptr(col);
    for (arma::uword row = 0; row < n_genes; ++row) {
      const double c = col_in[row] - row_means[row];
      col_out[row] = c;
      variance[row] += c * c;
    }
  }
  for (arma::uword i = 0; i < n_genes; ++i) {
    if (!std::isfinite(variance[i]) || variance[i] > 1e150 ||
        (variance[i] > 0.0 && variance[i] < 1e-150)) {
      return R_NilValue;
    }
  }

  const arma::sp_mat sparse(rowind, colptr, sp_vals, n, n);
  const double norm = static_cast<double>(n) / total;
  if (pairs.isNotNull()) {
    const Rcpp::IntegerMatrix pair_matrix(pairs);
    if (pair_matrix.ncol() != 2) return R_NilValue;
    Rcpp::NumericVector exact(pair_matrix.nrow());
    const arma::mat centered = expression.t();
    arma::vec column_sums(n);
    sparse.sync();
    for (int p = 0; p < pair_matrix.nrow(); ++p) {
      const int first = pair_matrix(p, 0), second = pair_matrix(p, 1);
      if (first < 1 || second < 1 || static_cast<arma::uword>(first) > n_genes ||
          static_cast<arma::uword>(second) > n_genes) return R_NilValue;
      const arma::uword i = first - 1, j = second - 1;
      if (p % 128 == 0) Rcpp::checkUserInterrupt();
      const double* x = centered.colptr(i);
      const double* y = centered.colptr(j);
      for (arma::uword col = 0; col < sparse.n_cols; ++col) {
        double even = 0.0, odd = 0.0;
        const double xc = x[col], yc = y[col];
        const auto end = sparse.col_ptrs[col + 1];
        for (arma::uword w = sparse.col_ptrs[col]; w < end; ++w) {
          const auto row = sparse.row_indices[w];
          const volatile double a = x[row] * yc;
          const volatile double b = y[row] * xc;
          const volatile double value = sparse.values[w] * (a + b);
          if (row % 2 == 0) even += value;
          else odd += value;
        }
        column_sums[col] = even + odd;
      }
      exact[p] = norm * (arma::sum(column_sums) / std::sqrt(variance[i] * variance[j])) * .5;
    }
    return exact;
  }
  const arma::mat weighted = expression * sparse;
  const arma::mat product = weighted * expression.t();
  arma::mat result(n_genes, n_genes);
  for (arma::uword j = 0; j < n_genes; ++j) {
    for (arma::uword i = 0; i <= j; ++i) {
      const double v = std::sqrt(variance[i] * variance[j]);
      const double value = norm * ((product(i, j) + product(j, i)) / v) * .5;
      result(i, j) = result(j, i) = value;
    }
  }
  const double rank_margin = 32.0 * std::numeric_limits<double>::epsilon() *
    static_cast<double>(n) * std::max(1.0, norm * std::sqrt(max_column_sum));
  return Rcpp::List::create(Rcpp::_["scores"] = result, Rcpp::_["margin"] = rank_margin);
}
