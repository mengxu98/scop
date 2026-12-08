#include <Rcpp.h>
#include <R_ext/Arith.h>
#include <thisutils/log_message.h>

using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
NumericMatrix gsva_sample_sums_cpp(const NumericMatrix& scores,
                                  const IntegerVector& columns,
                                  const IntegerVector& group, int n_groups) {
  if (group.size() != columns.size() || n_groups < 1) {
    thisutils::log_message("Invalid GSVA sample groups", "error");
  }
  const R_xlen_t n_terms = scores.nrow();
  NumericMatrix sums(n_terms, n_groups);
  const double* data = REAL(scores);
  double* out = REAL(sums);
  for (R_xlen_t j = 0; j < columns.size(); ++j) {
    if (j % 1024 == 0) Rcpp::checkUserInterrupt();
    const int col = columns[j];
    const int g = group[j];
    if (col < 1 || col > scores.ncol() || g < 1 || g > n_groups) {
      thisutils::log_message("Invalid GSVA score column or sample group", "error");
    }
    const double* x = data + (col - 1) * n_terms;
    double* target = out + (g - 1) * n_terms;
    for (R_xlen_t i = 0; i < n_terms; ++i) {
      const double value = x[i];
      if (!ISNAN(value)) target[i] += value;
    }
  }
  return sums;
}
