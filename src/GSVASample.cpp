#include <Rcpp.h>
#include <R_ext/Arith.h>
#include <thisutils/log_message.h>
#include <vector>

using namespace Rcpp;

namespace {

template <typename Add>
void gsva_visit_samples(const NumericMatrix& scores,
                        const IntegerVector& columns,
                        const IntegerVector& group, int n_groups, Add add) {
  if (group.size() != columns.size()) {
    thisutils::log_message("Invalid GSVA sample groups", "error");
  }
  const R_xlen_t n_terms = scores.nrow();
  const double* data = REAL(scores);
  for (R_xlen_t j = 0; j < columns.size(); ++j) {
    if (j % 1024 == 0) Rcpp::checkUserInterrupt();
    const int col = columns[j];
    const int g = group[j];
    if (col < 1 || col > scores.ncol() || g < 1 || g > n_groups) {
      thisutils::log_message("Invalid GSVA score column or sample group", "error");
    }
    const double* x = data + (col - 1) * n_terms;
    const R_xlen_t offset = (g - 1) * n_terms;
    for (R_xlen_t i = 0; i < n_terms; ++i) {
      const double value = x[i];
      if (!ISNAN(value)) add(offset + i, value);
    }
  }
}

}

// [[Rcpp::export(rng = false)]]
NumericMatrix gsva_sample_sums_cpp(const NumericMatrix& scores,
                                  const IntegerVector& columns,
                                  const IntegerVector& group, int n_groups) {
  if (n_groups < 1) thisutils::log_message("Invalid GSVA sample groups", "error");
  NumericMatrix sums(scores.nrow(), n_groups);
  double* out = REAL(sums);
  gsva_visit_samples(scores, columns, group, n_groups,
                     [&](R_xlen_t i, double value) { out[i] += value; });
  return sums;
}

// [[Rcpp::export(rng = false)]]
NumericMatrix gsva_group_means_cpp(const NumericMatrix& scores,
                                  const IntegerVector& columns,
                                  const IntegerVector& group, int n_groups) {
  if (n_groups < 1) thisutils::log_message("Invalid GSVA sample groups", "error");
  NumericMatrix means(scores.nrow(), n_groups);
  std::vector<long double> sums(means.size(), 0.0L);
  std::vector<int> counts(means.size(), 0);
  gsva_visit_samples(scores, columns, group, n_groups,
                     [&](R_xlen_t i, double value) {
                       sums[i] += value;
                       ++counts[i];
                     });
  double* out = REAL(means);
  for (R_xlen_t i = 0; i < means.size(); ++i) {
    out[i] = static_cast<double>(sums[i] / counts[i]);
  }
  return means;
}
