#include <Rcpp.h>
#include <R_ext/BLAS.h>

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix ppcor_rank_covariance(Rcpp::NumericMatrix ranks, bool extended) {
  const int n = ranks.nrow();
  const int p = ranks.ncol();
  const double one = 1.0, zero = 0.0;
  Rcpp::NumericMatrix cov = Rcpp::no_init_matrix(p, p);
  F77_CALL(dsyrk)("U", "T", &p, &n, &one, ranks.begin(), &n, &zero,
                 cov.begin(), &p FCONE FCONE);
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i <= j; ++i) {
      const double sum = cov(i, j);
      const double value = extended
        ? static_cast<double>(static_cast<long double>(sum) / (n - 1))
        : sum / (n - 1);
      cov(i, j) = cov(j, i) = value;
    }
  }
  Rcpp::colnames(cov) = Rcpp::colnames(ranks);
  Rcpp::rownames(cov) = Rcpp::colnames(ranks);
  return cov;
}
