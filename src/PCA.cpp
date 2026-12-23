#include <RcppArmadillo.h>
#include <RcppEigen.h>
#include <Spectra/MatOp/DenseSymMatProd.h>
#include <Spectra/SymEigsSolver.h>
#include <thisutils/log_message.h>
#include "dynload.h"
#include "pca_internal.h"
#include "thread_utils.h"

static int component_count(int requested, int features, int cells) {
  int limit = std::min(features, cells - 1);
  if (limit < 1) return 0;
  return std::max(1, std::min(requested, limit));
}

namespace {

class BlasThreadGuard {
 public:
  BlasThreadGuard(int requested, int previous) : previous_(previous) {
    if (requested > 0) {
      void* handle = open_dynamic_library(NULL);
      if (handle != nullptr) {
        auto parallel = reinterpret_cast<int (*)()>(find_dynamic_symbol(handle, "openblas_get_parallel"));
        if (parallel != nullptr && parallel() == 2) {
#ifndef _WIN32
          Dl_info provider;
          if (dladdr(reinterpret_cast<void*>(parallel), &provider) != 0) {
            dlclose(handle);
            handle = open_dynamic_library(provider.dli_fname);
          }
#endif
          auto get_omp = reinterpret_cast<int (*)()>(find_dynamic_symbol(handle, "omp_get_max_threads"));
          set_omp_ = reinterpret_cast<void (*)(int)>(find_dynamic_symbol(handle, "omp_set_num_threads"));
          if (get_omp != nullptr && set_omp_ != nullptr) {
            previous_omp_ = get_omp();
            set_omp_(requested);
          }
        }
#ifndef _WIN32
        if (handle != nullptr) {
          dlclose(handle);
        }
#endif
      }
      blas_set_num_threads(requested);
    }
  }

  ~BlasThreadGuard() {
    if (previous_ > 0) {
      blas_set_num_threads(previous_);
    }
    if (previous_omp_ > 0) {
      set_omp_(previous_omp_);
    }
  }

 private:
  int previous_;
  int previous_omp_ = 0;
  void (*set_omp_)(int) = nullptr;
};

enum {
  scop_cblas_col_major = 102,
  scop_cblas_no_trans = 111,
  scop_cblas_trans = 112,
  scop_cblas_lower = 122
};

using scop_dsyrk_ptr = void (*)(int, int, int, int, int, double,
                                const double*, int, double, double*, int);
using scop_dgemm_ptr = void (*)(int, int, int, int, int, int, double,
                                const double*, int, const double*, int,
                                double, double*, int);
using scop_dsymv_ptr = void (*)(int, int, int, double, const double*, int,
                                const double*, int, double, double*, int);
using scop_dgemv_ptr = void (*)(int, int, int, int, double, const double*, int,
                                const double*, int, double, double*, int);
using scop_dsyevr_ptr = void (*)(const char*, const char*, const char*, const int*,
                                 double*, const int*, const double*, const double*,
                                 const int*, const int*, const double*, int*,
                                 double*, double*, const int*, int*, double*,
                                 const int*, int*, const int*, int*);

struct PcaBlas {
  void* handle = nullptr;
  scop_dsyrk_ptr dsyrk = nullptr;
  scop_dgemm_ptr dgemm = nullptr;
  scop_dsymv_ptr dsymv = nullptr;
  scop_dgemv_ptr dgemv = nullptr;
  scop_dsyevr_ptr dsyevr = nullptr;
};

static PcaBlas scop_pca_blas;
static bool scop_pca_blas_checked = false;

static PcaBlas* resolve_pca_blas() {
  if (scop_pca_blas_checked) {
    return (scop_pca_blas.dsyrk && scop_pca_blas.dgemm) ? &scop_pca_blas : nullptr;
  }
  scop_pca_blas_checked = true;
  const char* candidates[] = {
    NULL,
    "/System/Library/Frameworks/Accelerate.framework/Accelerate",
    "libopenblas.so.0", "libopenblas.so", "libmkl_rt.so",
    "libblis.so.4", "libblis.so.3", "libblis.so",
    "libblas.so.3", "libblas.so",
    "Rblas.dll", "libopenblas.dll", "openblas.dll", "mkl_rt.dll", NULL
  };
  for (int i = 0; candidates[i] != NULL || i == 0; ++i) {
    void* handle = open_dynamic_library(candidates[i]);
    if (handle == nullptr) {
      continue;
    }
    auto dsyrk = reinterpret_cast<scop_dsyrk_ptr>(find_dynamic_symbol(handle, "cblas_dsyrk"));
    auto dgemm = reinterpret_cast<scop_dgemm_ptr>(find_dynamic_symbol(handle, "cblas_dgemm"));
    if (dsyrk == nullptr || dgemm == nullptr) {
      continue;
    }
    scop_pca_blas.handle = handle;
    scop_pca_blas.dsyrk = dsyrk;
    scop_pca_blas.dgemm = dgemm;
    scop_pca_blas.dsymv =
      reinterpret_cast<scop_dsymv_ptr>(find_dynamic_symbol(handle, "cblas_dsymv"));
    scop_pca_blas.dgemv =
      reinterpret_cast<scop_dgemv_ptr>(find_dynamic_symbol(handle, "cblas_dgemv"));
    scop_pca_blas.dsyevr =
      reinterpret_cast<scop_dsyevr_ptr>(find_dynamic_symbol(handle, "dsyevr_"));
    break;
  }
  return (scop_pca_blas.dsyrk && scop_pca_blas.dgemm) ? &scop_pca_blas : nullptr;
}

static bool fast_gram(const arma::mat& X, arma::mat& gram) {
  PcaBlas* blas = resolve_pca_blas();
  if (blas == nullptr) {
    return false;
  }
  const int features = X.n_rows;
  const int cells = X.n_cols;

  gram.set_size(features, features);
  blas->dsyrk(
    scop_cblas_col_major,
    scop_cblas_lower,
    scop_cblas_no_trans,
    features,
    cells,
    1.0,
    X.memptr(),
    features,
    0.0,
    gram.memptr(),
    features
  );
  for (int col = 0; col < features; ++col) {
    for (int row = col + 1; row < features; ++row) {
      gram(col, row) = gram(row, col);
    }
  }
  return true;
}

static bool fast_embeddings(const arma::mat& X,
                            const arma::mat& loadings,
                            arma::mat& embeddings) {
  PcaBlas* blas = resolve_pca_blas();
  if (blas == nullptr) {
    return false;
  }
  const int features = X.n_rows;
  const int cells = X.n_cols;
  const int keep = loadings.n_cols;
  embeddings.set_size(cells, keep);
  blas->dgemm(
    scop_cblas_col_major,
    scop_cblas_trans,
    scop_cblas_no_trans,
    cells,
    keep,
    features,
    1.0,
    X.memptr(),
    features,
    loadings.memptr(),
    features,
    0.0,
    embeddings.memptr(),
    cells
  );
  return true;
}

static bool fast_top_eigen(const arma::mat& gram,
                           int keep,
                           arma::vec& eigvals,
                           arma::mat& loadings) {
  PcaBlas* blas = resolve_pca_blas();
  if (blas == nullptr || blas->dsyevr == nullptr) {
    return false;
  }
  const int features = gram.n_rows;
  if (keep < 1 || keep > features) {
    return false;
  }
  // Work on a copy so dsyevr never corrupts gram's diagonal/lower triangle if it fails
  arma::mat gram_work = gram;

  const int il = features - keep + 1;
  const int iu = features;
  int m = 0;
  int info = 0;
  const int ldz = features;
  const double vl = 0.0;
  const double vu = 0.0;
  const double abstol = -1.0;
  std::vector<double> values(features);
  std::vector<double> vectors(static_cast<size_t>(features) * keep);
  std::vector<int> support(static_cast<size_t>(2) * keep);

  double work_query = 0.0;
  int iwork_query = 0;
  int lwork = -1;
  int liwork = -1;
  blas->dsyevr(
    "V", "I", "L",
    &features,
    gram_work.memptr(),
    &features,
    &vl,
    &vu,
    &il,
    &iu,
    &abstol,
    &m,
    values.data(),
    vectors.data(),
    &ldz,
    support.data(),
    &work_query,
    &lwork,
    &iwork_query,
    &liwork,
    &info
  );
  if (info != 0 || !std::isfinite(work_query) || iwork_query < 1) {
    return false;
  }
  lwork = static_cast<int>(work_query);
  liwork = iwork_query;
  std::vector<double> work(static_cast<size_t>(lwork));
  std::vector<int> iwork(static_cast<size_t>(liwork));
  blas->dsyevr(
    "V", "I", "L",
    &features,
    gram_work.memptr(),
    &features,
    &vl,
    &vu,
    &il,
    &iu,
    &abstol,
    &m,
    values.data(),
    vectors.data(),
    &ldz,
    support.data(),
    work.data(),
    &lwork,
    iwork.data(),
    &liwork,
    &info
  );
  if (info != 0 || m < keep) {
    return false;
  }

  eigvals.set_size(keep);
  loadings.set_size(features, keep);
  for (int j = 0; j < keep; ++j) {
    const int source = keep - 1 - j;
    eigvals[j] = values[static_cast<size_t>(source)];
    std::copy(
      vectors.begin() + static_cast<size_t>(source) * features,
      vectors.begin() + static_cast<size_t>(source + 1) * features,
      loadings.colptr(j)
    );
  }
  return true;
}
struct BlasSymMatProd {
  const double* G_;
  int n_;
  scop_dsymv_ptr dsymv_;
  BlasSymMatProd(const double* G, int n, scop_dsymv_ptr dsymv)
      : G_(G), n_(n), dsymv_(dsymv) {}
  int rows() const { return n_; }
  int cols() const { return n_; }
  void perform_op(const double* x_in, double* y_out) const {
    dsymv_(scop_cblas_col_major, scop_cblas_lower, n_, 1.0, G_, n_, x_in, 1, 0.0, y_out, 1);
  }
};

static bool fast_spectra_eigen(const arma::mat& gram,
                               int keep,
                               arma::vec& eigvals,
                               arma::mat& loadings) {
  const int features = static_cast<int>(gram.n_rows);
  if (features < 120 || keep < 1 || keep * 4 > features) {
    return false;
  }
  const int ncv = std::min(features, std::max(2 * keep + 10, keep + 30));
  if (ncv <= keep) {
    return false;
  }
  try {
    Eigen::VectorXd initial(features);
    for (int row = 0; row < features; ++row) {
      initial(row) = std::sin(0.5 * static_cast<double>(row + 1)) +
        std::cos(0.17 * static_cast<double>(row + 1));
    }
    PcaBlas* blas = resolve_pca_blas();
    Eigen::VectorXd vals;
    Eigen::MatrixXd vecs;
    if (blas != nullptr && blas->dsymv != nullptr) {
      BlasSymMatProd op(gram.memptr(), features, blas->dsymv);
      Spectra::SymEigsSolver<double, Spectra::LARGEST_ALGE, BlasSymMatProd> eigs(&op, keep, ncv);
      eigs.init(initial.data());
      const int nconv = eigs.compute(1000, 1e-8, Spectra::LARGEST_ALGE);
      if (eigs.info() != Spectra::SUCCESSFUL || nconv < keep) return false;
      vals = eigs.eigenvalues();
      vecs = eigs.eigenvectors();
    } else {
      Eigen::Map<const Eigen::MatrixXd> G(gram.memptr(), features, features);
      Spectra::DenseSymMatProd<double> op(G);
      Spectra::SymEigsSolver<
        double,
        Spectra::LARGEST_ALGE,
        Spectra::DenseSymMatProd<double>
      > eigs(&op, keep, ncv);
      eigs.init(initial.data());
      const int nconv = eigs.compute(1000, 1e-8, Spectra::LARGEST_ALGE);
      if (eigs.info() != Spectra::SUCCESSFUL || nconv < keep) return false;
      vals = eigs.eigenvalues();
      vecs = eigs.eigenvectors();
    }
    eigvals.set_size(keep);
    loadings.set_size(features, keep);
    for (int j = 0; j < keep; ++j) {
      eigvals[j] = vals[j];
      std::copy(
        vecs.col(j).data(),
        vecs.col(j).data() + features,
        loadings.colptr(j)
      );
    }
    return true;
  } catch (...) {
    return false;
  }
}
}

// [[Rcpp::export]]
Rcpp::List pca_backend_run(const Rcpp::NumericMatrix& X_mat,
                           int npcs,
                           bool weight_by_var = true,
                           int n_threads = 0) {
  const int features = X_mat.nrow();
  const int cells = X_mat.ncol();
  const int keep = component_count(npcs, features, cells);
  if (keep < 1) {
    thisutils::log_message("pca_backend_run: matrix is too small", "error");
  }

  const arma::mat X(
    const_cast<double*>(X_mat.begin()),
    features,
    cells,
    false,
    true
  );

  const int previous_blas = blas_get_num_threads();
  BlasThreadGuard blas_thread_guard(n_threads, previous_blas);

  arma::mat gram;
  if (!fast_gram(X, gram)) {
    gram = X * X.t();
  }

  double total_variance = 0.0;
  if (cells > 1) {
    std::vector<double> row_sums(static_cast<size_t>(features), 0.0);
    const double* xp = X.memptr();
    for (int col = 0; col < cells; ++col) {
      const double* cptr = xp + static_cast<size_t>(col) * features;
      for (int row = 0; row < features; ++row) {
        row_sums[static_cast<size_t>(row)] += cptr[row];
      }
    }
    const double inv_n = 1.0 / static_cast<double>(cells);
    const double inv_nm1 = 1.0 / static_cast<double>(cells - 1);
    for (int row = 0; row < features; ++row) {
      const double s = row_sums[static_cast<size_t>(row)];
      const double ss = gram(row, row);
      const double v = (ss - s * s * inv_n) * inv_nm1;
      if (std::isfinite(v)) {
        total_variance += (v > 0.0 ? v : 0.0);
      }
    }
  }

  arma::vec values;
  arma::mat vectors;
  arma::mat loadings(features, keep);
  arma::vec eigvals(keep);
  if (!fast_spectra_eigen(gram, keep, eigvals, loadings)) {
    if (!fast_top_eigen(gram, keep, eigvals, loadings)) {
      if (!arma::eig_sym(values, vectors, gram)) {
        thisutils::log_message("pca_backend_run: eigensolver failed", "error");
      }
      for (int j = 0; j < keep; ++j) {
        const arma::uword source = static_cast<arma::uword>(values.n_elem - 1 - j);
        eigvals[j] = values[source];
        loadings.col(j) = vectors.col(source);
      }
    }
  }

  arma::mat embeddings;
  if (!fast_embeddings(X, loadings, embeddings)) {
    embeddings = X.t() * loadings;
  }
  arma::vec singular = arma::sqrt(arma::clamp(eigvals, 0.0, arma::datum::inf));
  arma::vec sdev = singular / std::sqrt(static_cast<double>(std::max(1, cells - 1)));
  if (!weight_by_var) {
    for (int j = 0; j < keep; ++j) {
      if (singular[j] > 0.0) embeddings.col(j) /= singular[j];
    }
  }

  return Rcpp::List::create(
    Rcpp::_["embeddings"] = embeddings,
    Rcpp::_["loadings"] = loadings,
    Rcpp::_["sdev"] = sdev,
    Rcpp::_["eigvals"] = eigvals,
    Rcpp::_["total_variance"] = total_variance
  );
}

// [[Rcpp::export]]
arma::mat cca_crossprod_matrix(const Rcpp::NumericMatrix& X1_mat,
                               const Rcpp::NumericMatrix& X2_mat) {
  const arma::mat X1(const_cast<double*>(X1_mat.begin()), X1_mat.nrow(), X1_mat.ncol(), false, true);
  const arma::mat X2(const_cast<double*>(X2_mat.begin()), X2_mat.nrow(), X2_mat.ncol(), false, true);
  return X1.t() * X2;
}

// [[Rcpp::export]]
arma::mat matrix_product(const Rcpp::NumericMatrix& A_mat,
                         const Rcpp::NumericMatrix& B_mat) {
  const arma::mat A(const_cast<double*>(A_mat.begin()), A_mat.nrow(), A_mat.ncol(), false, true);
  const arma::mat B(const_cast<double*>(B_mat.begin()), B_mat.nrow(), B_mat.ncol(), false, true);
  return A * B;
}

namespace scop {

bool pca_cblas_dsyrk_accumulate(const arma::mat& X, arma::mat& gram, bool accumulate) {
  PcaBlas* blas = resolve_pca_blas();
  if (blas == nullptr) {
    return false;
  }
  const int features = static_cast<int>(X.n_rows);
  const int cells = static_cast<int>(X.n_cols);
  if (!accumulate || static_cast<int>(gram.n_rows) != features ||
      static_cast<int>(gram.n_cols) != features) {
    gram.set_size(features, features);
    accumulate = false;
  }
  blas->dsyrk(
    scop_cblas_col_major,
    scop_cblas_lower,
    scop_cblas_no_trans,
    features,
    cells,
    1.0,
    X.memptr(),
    features,
    accumulate ? 1.0 : 0.0,
    gram.memptr(),
    features
  );
  for (int col = 0; col < features; ++col) {
    for (int row = col + 1; row < features; ++row) {
      gram(col, row) = gram(row, col);
    }
  }
  return true;
}

bool pca_cblas_project(const arma::mat& X, const arma::mat& loadings, arma::mat& embeddings) {
  return fast_embeddings(X, loadings, embeddings);
}

void pca_solve_symmetric_top(const arma::mat& gram, int keep, arma::vec& eigvals, arma::mat& loadings) {
  const int features = static_cast<int>(gram.n_rows);
  eigvals.set_size(keep);
  loadings.set_size(features, keep);
  if (!fast_spectra_eigen(gram, keep, eigvals, loadings)) {
    if (!fast_top_eigen(gram, keep, eigvals, loadings)) {
      arma::vec values;
      arma::mat vectors;
      if (!arma::eig_sym(values, vectors, gram)) {
        thisutils::log_message("pca_solve_symmetric_top: eigensolver failed", "error");
      }
      for (int j = 0; j < keep; ++j) {
        const arma::uword source = static_cast<arma::uword>(values.n_elem - 1 - j);
        eigvals[j] = values[source];
        loadings.col(j) = vectors.col(source);
      }
    }
  }
}

namespace {
struct MatFreeGramOp {
  const double* X_;
  int p_;
  int n_;
  scop_dgemv_ptr dgemv_;
  mutable std::vector<double> tmp_;
  MatFreeGramOp(const double* X, int p, int n, scop_dgemv_ptr dgemv)
      : X_(X), p_(p), n_(n), dgemv_(dgemv), tmp_(static_cast<std::size_t>(n), 0.0) {}
  int rows() const { return p_; }
  int cols() const { return p_; }
  void perform_op(const double* x_in, double* y_out) const {
    // tmp = X^T * x_in  (n x 1)
    dgemv_(scop_cblas_col_major, scop_cblas_trans, p_, n_, 1.0, X_, p_, x_in, 1, 0.0, tmp_.data(), 1);
    // y_out = X * tmp   (p x 1)
    dgemv_(scop_cblas_col_major, scop_cblas_no_trans, p_, n_, 1.0, X_, p_, tmp_.data(), 1, 0.0, y_out, 1);
  }
};
}  // namespace

bool pca_solve_matfree_top(const arma::mat& X, int keep, arma::vec& eigvals, arma::mat& loadings) {
  PcaBlas* blas = resolve_pca_blas();
  const int p = static_cast<int>(X.n_rows);
  const int n = static_cast<int>(X.n_cols);
  if (blas == nullptr || blas->dgemv == nullptr || p < 60 || keep < 1 || keep * 4 > p) {
    return false;
  }
  const int ncv = std::min(p, std::max(2 * keep + 10, keep + 30));
  if (ncv <= keep) return false;
  try {
    Eigen::VectorXd initial(p);
    for (int row = 0; row < p; ++row) {
      initial(row) = std::sin(0.5 * static_cast<double>(row + 1)) +
        std::cos(0.17 * static_cast<double>(row + 1));
    }
    MatFreeGramOp op(X.memptr(), p, n, blas->dgemv);
    Spectra::SymEigsSolver<double, Spectra::LARGEST_ALGE, MatFreeGramOp> eigs(&op, keep, ncv);
    eigs.init(initial.data());
    const int nconv = eigs.compute(1000, 1e-8, Spectra::LARGEST_ALGE);
    if (eigs.info() != Spectra::SUCCESSFUL || nconv < keep) return false;
    Eigen::VectorXd vals = eigs.eigenvalues();
    Eigen::MatrixXd vecs = eigs.eigenvectors();
    eigvals.set_size(keep);
    loadings.set_size(p, keep);
    for (int j = 0; j < keep; ++j) {
      eigvals[j] = vals[j];
      std::copy(vecs.col(j).data(), vecs.col(j).data() + p, loadings.colptr(j));
    }
    return true;
  } catch (...) {
    return false;
  }
}

PcaBlasThreadGuard::PcaBlasThreadGuard(int requested) {
  previous_blas_ = blas_get_num_threads();
  if (requested > 0) {
    void* handle = open_dynamic_library(NULL);
    if (handle != nullptr) {
      auto parallel = reinterpret_cast<int (*)()>(find_dynamic_symbol(handle, "openblas_get_parallel"));
      if (parallel != nullptr && parallel() == 2) {
        void* omp_provider = handle;
#ifndef _WIN32
        Dl_info provider;
        if (dladdr(reinterpret_cast<void*>(parallel), &provider) != 0 &&
            provider.dli_fname != nullptr) {
          void* reopened = open_dynamic_library(provider.dli_fname);
          if (reopened != nullptr) {
            dlclose(handle);
            omp_provider = reopened;
          }
        }
#endif
        auto get_omp = reinterpret_cast<int (*)()>(find_dynamic_symbol(omp_provider, "omp_get_max_threads"));
        auto set_omp = reinterpret_cast<void (*)(int)>(find_dynamic_symbol(omp_provider, "omp_set_num_threads"));
        if (get_omp != nullptr && set_omp != nullptr) {
          previous_omp_ = get_omp();
          set_omp_ = set_omp;
          omp_handle_ = omp_provider;
          set_omp_(requested);
          omp_provider = nullptr;
        }
#ifndef _WIN32
        if (omp_provider != nullptr) {
          dlclose(omp_provider);
        }
#endif
      } else {
#ifndef _WIN32
        dlclose(handle);
#endif
      }
    }
    blas_set_num_threads(requested);
  }
}

PcaBlasThreadGuard::~PcaBlasThreadGuard() noexcept {
  if (previous_blas_ > 0) {
    blas_set_num_threads(previous_blas_);
  }
  if (previous_omp_ > 0 && set_omp_ != nullptr) {
    set_omp_(previous_omp_);
  }
#ifndef _WIN32
  if (omp_handle_ != nullptr) {
    dlclose(omp_handle_);
  }
#endif
}

}  // namespace scop

namespace {

// Validate sparse CSC chunk bounds and finiteness before materialization.
void validate_csc_chunk(
    const Rcpp::IntegerVector& p,
    const Rcpp::IntegerVector& i,
    const Rcpp::NumericVector& x,
    int nrow,
    int ncol_chunk) {
  if (nrow < 1 || ncol_chunk < 1 || p.size() != ncol_chunk + 1 || i.size() != x.size()) {
    thisutils::log_message("pca_streaming_chunk: invalid CSC dimensions", "error");
  }
  const int* pp = INTEGER(p);
  if (pp[0] != 0 || pp[ncol_chunk] != i.size()) {
    thisutils::log_message("pca_streaming_chunk: malformed CSC column pointers", "error");
  }
  for (int col = 0; col < ncol_chunk; ++col) {
    if (pp[col] > pp[col + 1]) {
      thisutils::log_message("pca_streaming_chunk: non-monotonic CSC column pointers", "error");
    }
  }
  const int* ip = INTEGER(i);
  const double* xp = REAL(x);
  const R_xlen_t nnz = x.size();
  for (R_xlen_t k = 0; k < nnz; ++k) {
    if (ip[k] < 0 || ip[k] >= nrow || !std::isfinite(xp[k])) {
      thisutils::log_message("pca_streaming_chunk: out-of-range row index or non-finite value", "error");
    }
  }
}

// Materialize scaled & upper-clipped dense block (n_features x n_cells) from sparse dgCMatrix chunk.
// Matches Seurat::ScaleData(scale.max) upper-only clipping semantics.
void materialize_scaled_chunk(
    const int* p,
    const int* row_i,
    const double* val_x,
    int n_features,
    int n_cells,
    const double* mu,
    const double* sd,
    bool do_center,
    bool do_scale,
    double scale_max,
    arma::mat& block) {
  std::vector<double> inv_sd(static_cast<std::size_t>(n_features), 1.0);
  std::vector<double> zero_val(static_cast<std::size_t>(n_features), 0.0);
  const bool do_clip = do_scale && std::isfinite(scale_max) && scale_max > 0.0;
  for (int r = 0; r < n_features; ++r) {
    const double m = do_center ? mu[r] : 0.0;
    const double s = (do_scale && sd[r] > 0.0 && std::isfinite(sd[r])) ? (1.0 / sd[r]) : 1.0;
    inv_sd[r] = s;
    double z0 = -m * s;
    if (do_clip && z0 > scale_max) {
      z0 = scale_max;
    }
    zero_val[r] = z0;
  }

  block.set_size(n_features, n_cells);
  for (int col = 0; col < n_cells; ++col) {
    double* dst = block.colptr(col);
    std::copy(zero_val.begin(), zero_val.end(), dst);
    const int c0 = p[col];
    const int c1 = p[col + 1];
    for (int idx = c0; idx < c1; ++idx) {
      const int r = row_i[idx];
      double z = (val_x[idx] - (do_center ? mu[r] : 0.0)) * inv_sd[r];
      if (do_clip && z > scale_max) {
        z = scale_max;
      }
      dst[r] = z;
    }
  }
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List pca_streaming_gram_chunk_cpp(
    const Rcpp::IntegerVector& p,
    const Rcpp::IntegerVector& i,
    const Rcpp::NumericVector& x,
    int nrow,
    int ncol_chunk,
    const Rcpp::NumericVector& mu,
    const Rcpp::NumericVector& sd,
    bool do_center = true,
    bool do_scale = true,
    double scale_max = 10.0,
    int n_threads = 1) {
  validate_csc_chunk(p, i, x, nrow, ncol_chunk);
  if (mu.size() != nrow || sd.size() != nrow) {
    thisutils::log_message("pca_streaming_gram_chunk_cpp: mu/sd length mismatch", "error");
  }
  scop::PcaBlasThreadGuard blas_thread_guard(n_threads);

  arma::mat block;
  materialize_scaled_chunk(
    INTEGER(p), INTEGER(i), REAL(x),
    nrow, ncol_chunk, REAL(mu), REAL(sd),
    do_center, do_scale, scale_max, block
  );

  arma::mat gram;
  if (!scop::pca_cblas_dsyrk_accumulate(block, gram, false)) {
    gram = block * block.t();
  }
  Rcpp::NumericVector row_sum(nrow, 0.0);
  double* rs = REAL(row_sum);
  for (int col = 0; col < ncol_chunk; ++col) {
    const double* cp = block.colptr(col);
    for (int r = 0; r < nrow; ++r) {
      rs[r] += cp[r];
    }
  }
  return Rcpp::List::create(
    Rcpp::_["gram"] = gram,
    Rcpp::_["row_sum"] = row_sum
  );
}

// [[Rcpp::export]]
Rcpp::List pca_gram_solve_cpp(
    const Rcpp::NumericMatrix& gram_mat,
    int npcs,
    int n_cells,
    double total_variance = NA_REAL,
    int n_threads = 1) {
  const int features = gram_mat.nrow();
  const int keep = component_count(npcs, features, n_cells);
  if (gram_mat.ncol() != features || keep < 1) {
    thisutils::log_message("pca_gram_solve_cpp: invalid dimensions", "error");
  }
  const double* gp = REAL(gram_mat);
  const std::size_t n_elem = static_cast<std::size_t>(features) * static_cast<std::size_t>(features);
  for (std::size_t k = 0; k < n_elem; ++k) {
    if (!std::isfinite(gp[k])) {
      thisutils::log_message("pca_gram_solve_cpp: Gram matrix contains non-finite values", "error");
    }
  }
  scop::PcaBlasThreadGuard blas_thread_guard(n_threads);

  const arma::mat gram(
    const_cast<double*>(gram_mat.begin()),
    features,
    features,
    false,
    true
  );
  arma::vec eigvals;
  arma::mat loadings;
  scop::pca_solve_symmetric_top(gram, keep, eigvals, loadings);

  arma::vec singular = arma::sqrt(arma::clamp(eigvals, 0.0, arma::datum::inf));
  arma::vec sdev = singular / std::sqrt(static_cast<double>(std::max(1, n_cells - 1)));
  return Rcpp::List::create(
    Rcpp::_["loadings"] = loadings,
    Rcpp::_["sdev"] = sdev,
    Rcpp::_["eigvals"] = eigvals,
    Rcpp::_["singular"] = singular,
    Rcpp::_["total_variance"] = total_variance
  );
}

// [[Rcpp::export]]
arma::mat pca_streaming_project_chunk_cpp(
    const Rcpp::IntegerVector& p,
    const Rcpp::IntegerVector& i,
    const Rcpp::NumericVector& x,
    int nrow,
    int ncol_chunk,
    const Rcpp::NumericVector& mu,
    const Rcpp::NumericVector& sd,
    bool do_center,
    bool do_scale,
    double scale_max,
    const Rcpp::NumericMatrix& loadings_mat,
    int n_threads = 1) {
  validate_csc_chunk(p, i, x, nrow, ncol_chunk);
  if (mu.size() != nrow || sd.size() != nrow || loadings_mat.nrow() != nrow) {
    thisutils::log_message("pca_streaming_project_chunk_cpp: mu/sd/loadings mismatch", "error");
  }
  scop::PcaBlasThreadGuard blas_thread_guard(n_threads);

  arma::mat block;
  materialize_scaled_chunk(
    INTEGER(p), INTEGER(i), REAL(x),
    nrow, ncol_chunk, REAL(mu), REAL(sd),
    do_center, do_scale, scale_max, block
  );
  const arma::mat loadings(
    const_cast<double*>(loadings_mat.begin()),
    loadings_mat.nrow(),
    loadings_mat.ncol(),
    false,
    true
  );
  arma::mat emb;
  if (!scop::pca_cblas_project(block, loadings, emb)) {
    emb = block.t() * loadings;
  }
  return emb;
}
