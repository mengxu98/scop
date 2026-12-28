#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <cmath>

// Compute the column-wise fallback CNV score in storage order. The denominator
// includes implicit zero bins and excludes only explicit NA/NaN entries.
// [[Rcpp::export]]
Rcpp::NumericVector cnv_abs_scores_cpp(
    const Rcpp::NumericVector& values, int bins, int cells,
    Rcpp::Nullable<Rcpp::IntegerVector> pointers = R_NilValue) {
  const bool sparse = pointers.isNotNull();
  Rcpp::IntegerVector offsets = sparse
    ? Rcpp::IntegerVector(pointers.get()) : Rcpp::IntegerVector();
  if (bins < 0 || cells < 0 ||
      (sparse && (offsets.size() != static_cast<R_xlen_t>(cells) + 1 ||
                  offsets[0] != 0 || offsets[cells] != values.size())) ||
      (!sparse && values.size() != static_cast<R_xlen_t>(bins) * cells)) {
    thisutils::log_message("Invalid CNV score matrix dimensions", "error");
  }
  const double* data = REAL(values);
  Rcpp::NumericVector scores(cells);
  R_xlen_t start = 0;
  for (int j = 0; j < cells; ++j) {
    if ((j & 1023) == 0) Rcpp::checkUserInterrupt();
    const R_xlen_t end = sparse ? offsets[j + 1] : start + bins;
    if (end < start || end > values.size() || end - start > bins) {
      thisutils::log_message("Invalid sparse CNV column offsets", "error");
    }
    long double sum = 0;
    int count = bins;
    for (R_xlen_t k = start; k < end; ++k) {
      const double value = data[k];
      if (std::isnan(value)) {
        --count;
      } else {
        sum += std::abs(value);
      }
    }
    scores[j] = count ? static_cast<double>(sum / count) : R_NaN;
    start = end;
  }
  return scores;
}
