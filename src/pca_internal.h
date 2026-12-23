#ifndef SCOP_PCA_INTERNAL_H
#define SCOP_PCA_INTERNAL_H

#include <RcppArmadillo.h>

namespace scop {

// Computes lower-triangle symmetric rank-k update:
//   gram = (accumulate ? 1.0 : 0.0) * gram + X * X.t()
// and symmetrizes upper triangle from lower triangle.
bool pca_cblas_dsyrk_accumulate(const arma::mat& X, arma::mat& gram, bool accumulate);

// Computes embeddings = X.t() * loadings via cblas_dgemm (with Armadillo fallback).
bool pca_cblas_project(const arma::mat& X, const arma::mat& loadings, arma::mat& embeddings);

// Computes top `keep` eigenpairs of symmetric `gram` (descending order) using
// Spectra (dsymv) -> LAPACK dsyevr -> Armadillo eig_sym.
void pca_solve_symmetric_top(const arma::mat& gram, int keep, arma::vec& eigvals, arma::mat& loadings);

// Matrix-free top `keep` eigenpairs of X * X.t() via Spectra + cblas_dgemv
// (avoids O(P^2 N) Gram formation when P is large and X fits in memory).
// Returns true on convergence, false to fall back to Gram path.
bool pca_solve_matfree_top(const arma::mat& X, int keep, arma::vec& eigvals, arma::mat& loadings);

// Exception-safe RAII guard for BLAS/OpenMP thread count that keeps any
// dynamically opened OpenMP provider handle alive until restoration completes.
class PcaBlasThreadGuard {
 public:
  explicit PcaBlasThreadGuard(int requested);
  ~PcaBlasThreadGuard() noexcept;
  PcaBlasThreadGuard(const PcaBlasThreadGuard&) = delete;
  PcaBlasThreadGuard& operator=(const PcaBlasThreadGuard&) = delete;

 private:
  int previous_blas_ = 0;
  int previous_omp_ = 0;
  void* omp_handle_ = nullptr;
  void (*set_omp_)(int) = nullptr;
};

}  // namespace scop

#endif  // SCOP_PCA_INTERNAL_H
