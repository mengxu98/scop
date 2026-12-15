#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <cmath>
#include <limits>
#if defined(__linux__) && R_VERSION >= R_Version(4,6,0)
#include <R_ext/Lapack.h>
#endif

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

namespace {

#if defined(__linux__) && R_VERSION >= R_Version(4,6,0)
bool mdic3_wide_values(arma::vec& s, const arma::mat& x) {
  if (x.n_rows < 2 || x.n_cols / 2 < x.n_rows || x.n_rows > 16000 ||
      x.n_cols > std::numeric_limits<La_INT>::max() || !x.is_finite()) return false;
  const double amax = arma::abs(x).max();
  if (amax < 1e-120 || amax > 1e120) return false;
  const La_INT m = x.n_rows, n = x.n_cols, query = -1;
  La_INT info = 0;
  double lq_work = 0, br_work = 0;
  arma::mat a(x);
  arma::mat l(m,m,arma::fill::zeros);
  arma::vec tau(m,arma::fill::none), e(m,arma::fill::none), p(m,arma::fill::none);
  s.set_size(m);
  F77_CALL(dgelqf)(&m,&n,a.memptr(),&m,tau.memptr(),&lq_work,&query,&info);
  if (info!=0 || lq_work<1) return false;
  F77_CALL(dgebrd)(&m,&m,l.memptr(),&m,s.memptr(),e.memptr(),tau.memptr(),p.memptr(),&br_work,&query,&info);
  if (info!=0 || br_work<1) return false;
  const La_INT nw=static_cast<La_INT>(std::max(lq_work,br_work));
  arma::vec work(nw,arma::fill::none);
  F77_CALL(dgelqf)(&m,&n,a.memptr(),&m,tau.memptr(),work.memptr(),&nw,&info);
  if (info!=0) return false;
  for (La_INT j=0;j<m;++j) std::copy(a.colptr(j)+j,a.colptr(j)+m,l.colptr(j)+j);
  a.reset();
  F77_CALL(dgebrd)(&m,&m,l.memptr(),&m,s.memptr(),e.memptr(),tau.memptr(),p.memptr(),work.memptr(),&nw,&info);
  if (info!=0) return false;
  l.reset();
  work.set_size(3*size_t(m)*m+4*size_t(m));
  arma::mat u(m,m,arma::fill::none),vt(m,m,arma::fill::none);
  std::vector<La_INT> iw(8*size_t(m));
  double q = 0; La_INT iq = 0, k=m;
  F77_CALL(dbdsdc)("U","I",&k,s.memptr(),e.memptr(),u.memptr(),&k,vt.memptr(),&k,&q,&iq,work.memptr(),iw.data(),&info FCONE FCONE);
  return info==0;
}
#endif

arma::mat mdic3_log10_positive(const arma::mat& x) {
  arma::mat out(x.n_rows, x.n_cols, arma::fill::zeros);
  for (arma::uword k = 0; k < x.n_elem; ++k) {
    const double value = x[k];
    if (value > 1.0 && std::isfinite(value)) out[k] = std::log10(value);
  }
  return out;
}

void mdic3_cellular_raw(const arma::mat& m, arma::mat& raw, NumericMatrix& logged, arma::uword active) {
  for (arma::uword j = 0; j < m.n_cols; ++j) {
    const arma::uword limit = j < active ? m.n_rows : active;
    double* raw_col = raw.colptr(j);
    double* log_col = logged.begin() + j * m.n_rows;
    for (arma::uword i = 0; i < limit; ++i) {
      const double a = m(i, j), b = m(j, i);
      const double value = (a > 0.0 && std::isfinite(a) ? a : 0.0) +
        (b < 0.0 && std::isfinite(b) ? -b : 0.0);
      raw_col[i] = value;
      log_col[i] = value > 1.0 && std::isfinite(value) ? std::log10(value) : 0.0;
    }
    std::fill(raw_col + limit, raw_col + m.n_rows, 0.0);
    std::fill(log_col + limit, log_col + m.n_rows, 0.0);
  }
}

arma::mat mdic3_type_raw(const arma::mat& cellular, const IntegerVector& group, int active) {
  const int n_cells = static_cast<int>(cellular.n_rows);
  int n_groups = 0;
  for (int i = 0; i < group.size(); ++i) {
    if (IntegerVector::is_na(group[i]) || group[i] < 1) {
      thisutils::log_message("mdic3_score_cpp: group ids must be positive integers without NA", "error");
    }
    if (group[i] > n_groups) n_groups = group[i];
  }
  arma::mat out(n_groups, n_groups, arma::fill::zeros);
  for (int i = 0; i < n_cells; ++i) {
    const int gi = group[i] - 1;
    const int limit = i < active ? n_cells : active;
    for (int j = 0; j < limit; ++j) {
      const int gj = group[j] - 1;
      const double value = cellular(i, j);
      if (!std::isfinite(value) || value == 0.0) continue;
      out(gi, gj) += value;
    }
  }
  return out;
}

}

// [[Rcpp::export(rng = false)]]
List mdic3_communication_cpp(NumericMatrix mdic3, IntegerVector group, int active) {
  const int n_cells = mdic3.ncol();
  if (mdic3.nrow() != n_cells || group.size() != n_cells || active < 0 || active > n_cells) {
    thisutils::log_message("Invalid MDIC3 projection dimensions", "error");
  }
  arma::mat m(mdic3.begin(), n_cells, n_cells, false, true);
  NumericMatrix cellular_raw = no_init_matrix(n_cells, n_cells);
  NumericMatrix cellular_log = no_init_matrix(n_cells, n_cells);
  arma::mat cellular(cellular_raw.begin(), n_cells, n_cells, false, true);
  mdic3_cellular_raw(m, cellular, cellular_log, active);
  const arma::mat type_raw = mdic3_type_raw(cellular, group, active);
  const arma::mat type_log = mdic3_log10_positive(type_raw);

  if (mdic3.hasAttribute("dimnames")) {
    const List names = mdic3.attr("dimnames");
    const SEXP cells = names[1];
    if (!Rf_isNull(cells)) {
      const List cell_dimnames = List::create(cells, cells);
      cellular_raw.attr("dimnames") = cell_dimnames;
      cellular_log.attr("dimnames") = cell_dimnames;
    }
  }

  return List::create(
    _["mdic3_matrix"] = mdic3,
    _["cellular_communication"] = cellular_raw,
    _["cellular_communication_log"] = cellular_log,
    _["celltype_communication_raw"] = wrap(type_raw),
    _["celltype_communication"] = wrap(type_log)
  );
}

// [[Rcpp::export]]
List mdic3_score_cpp(NumericMatrix expression, NumericMatrix grn, IntegerVector group) {
  const int n_genes = expression.nrow();
  const int n_cells = expression.ncol();
  if (grn.nrow() != n_genes || grn.ncol() != n_genes) {
    thisutils::log_message("mdic3_score_cpp: grn must be a square gene-by-gene matrix aligned to expression rows", "error");
  }
  if (group.size() != n_cells) {
    thisutils::log_message("mdic3_score_cpp: group length must match expression columns", "error");
  }
  if (n_genes < 1 || n_cells < 2) {
    thisutils::log_message("mdic3_score_cpp: expression must contain at least one gene and two cells", "error");
  }

  arma::mat aa = as<arma::mat>(expression);
  arma::mat grn_mat = as<arma::mat>(grn);
  aa.replace(arma::datum::nan, 0.0);
  grn_mat.replace(arma::datum::nan, 0.0);

  const char* svd_method = sizeof(arma::blas_int) < 8 &&
    std::min(n_genes, n_cells) > 23000 ? "std" : "dc";
  arma::mat u, v;
  arma::vec s;
  bool have_values = false;
#if defined(__linux__) && R_VERSION >= R_Version(4,6,0)
  have_values = *svd_method == 'd' && mdic3_wide_values(s, aa);
#endif
  if (!have_values && !arma::svd_econ(u, s, v, aa, "both", svd_method)) {
    thisutils::log_message("mdic3_score_cpp: SVD failed", "error");
  }
  arma::mat t_mat(n_genes, n_cells, arma::fill::zeros);
  if (grn_mat.is_finite() && s.is_finite()) {
    for (arma::uword j = 0; j < s.n_elem; ++j) {
      if (s[j] == 0.0) continue;
      const double* from = grn_mat.colptr(j);
      double* to = t_mat.colptr(j);
      for (int i = 0; i < n_genes; ++i) to[i] = 0.0 + from[i] * s[j];
    }
  } else {
    for (arma::uword j = 0; j < s.n_elem; ++j) t_mat(j, j) = s[j];
    t_mat = grn_mat * t_mat;
  }
  grn_mat.reset();
  if (!arma::svd_econ(u, s, v, t_mat, "both", svd_method)) {
    thisutils::log_message("mdic3_score_cpp: pseudoinverse SVD failed", "error");
  }
  t_mat.reset();
  const double cutoff = 1e-15 * s[0];
  const arma::uword rank = arma::accu(s > cutoff);
  NumericMatrix mdic3 = no_init_matrix(n_cells, n_cells);
  arma::mat m(mdic3.begin(), n_cells, n_cells, false, true);
  int active = n_cells;
  if (rank == 0) {
    active = 0;
    m.zeros(n_cells, n_cells);
  } else {
    const arma::vec reciprocal = 1.0 / s.head(rank);
    const arma::mat u_scaled = arma::diagmat(reciprocal) * u.head_cols(rank).t();
    bool zero_tail = n_genes <= n_cells / 2 && aa.is_finite() && u_scaled.is_finite();
    if (zero_tail) {
      for (arma::uword j = 0; j < rank && zero_tail; ++j) {
        const double* col = v.colptr(j);
        for (int i = n_genes; i < n_cells; ++i) {
          if (col[i] != 0.0) {
            zero_tail = false;
            break;
          }
        }
      }
    }
    if (zero_tail) {
      active = n_genes;
      const arma::mat inverse = v.submat(0, 0, n_genes - 1, rank - 1) * u_scaled;
      m.zeros();
      m.head_rows(n_genes) = inverse * aa;
    } else {
      const arma::mat inverse = v.head_cols(rank) * u_scaled;
      m = inverse * aa;
    }
  }
  aa.reset();
  u.reset();
  v.reset();
  if (expression.hasAttribute("dimnames")) {
    const List names = expression.attr("dimnames");
    const SEXP cells = names[1];
    if (!Rf_isNull(cells)) mdic3.attr("dimnames") = List::create(cells, cells);
  }
  return mdic3_communication_cpp(mdic3, group, active);
}
