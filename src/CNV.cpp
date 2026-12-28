#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <cmath>
#include <vector>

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


// A triangular window is the second difference of a double prefix sum.
// Truncate and renormalize both ends independently within each chromosome.
// [[Rcpp::export]]
Rcpp::NumericMatrix cnv_pyramid_cpp(
    const Rcpp::NumericMatrix& x, const Rcpp::IntegerVector& lengths,
    int window) {
  if (window < 3 || window % 2 == 0) {
    thisutils::log_message("CNV smoothing requires a positive odd width >= 3", "error");
  }
  const int rows = x.nrow();
  const int radius = window / 2;
  Rcpp::NumericMatrix out = Rcpp::no_init_matrix(rows, x.ncol());
  int offset = 0;
  for (const int n : lengths) {
    if (n <= 0 || n > rows - offset) {
      thisutils::log_message("Invalid chromosome lengths", "error");
    }
    std::vector<long double> integral(static_cast<size_t>(n) + 1, 0);
    std::vector<double> weight(n);
    for (int i = 0; i < n; ++i) {
      const double left = std::max(0, radius - i);
      const double right = std::max(0, radius - (n - 1 - i));
      weight[i] = (radius + 1.0) * (radius + 1.0) -
        (left * (left + 1) + right * (right + 1)) / 2;
    }
    for (int j = 0; j < x.ncol(); ++j) {
      if ((j & 1023) == 0) Rcpp::checkUserInterrupt();
      long double total = 0;
      for (int i = 0; i < n; ++i) {
        total += x(offset + i, j);
        integral[i + 1] = integral[i] + total;
      }
      for (int i = 0; i < n; ++i) {
        const int extra = std::max(0, radius - (n - 1 - i));
        const long double right = extra ? integral[n] + total * extra
                                        : integral[i + radius + 1];
        const long double left = integral[std::max(0, i - radius - 1)];
        out(offset + i, j) = static_cast<double>(
          (right - 2 * integral[i] + left) / weight[i]);
      }
    }
    offset += n;
  }
  if (offset != rows) {
    thisutils::log_message("Chromosome lengths must cover all features", "error");
  }
  out.attr("dimnames") = x.attr("dimnames");
  return out;
}

// fastCNV uses the same centered and clipped gene values for all overlapping
// windows of a cell. Keep that work vector local to one cell.
// [[Rcpp::export]]
Rcpp::NumericMatrix cnv_window_scores_cpp(
    const Rcpp::NumericMatrix& log_counts, const Rcpp::NumericVector& centers,
    const Rcpp::NumericVector& reference, const Rcpp::IntegerVector& genes,
    const Rcpp::IntegerVector& ends) {
  const int n = log_counts.nrow();
  if (centers.size() != log_counts.ncol() || reference.size() != n ||
      !ends.size() || ends[ends.size() - 1] != genes.size()) {
    thisutils::log_message("Invalid expression window dimensions", "error");
  }
  for (R_xlen_t w = 0; w < ends.size(); ++w) {
    if (ends[w] <= (w ? ends[w - 1] : 0)) {
      thisutils::log_message("CNV windows must be nonempty", "error");
    }
  }
  for (int gene : genes) {
    if (gene < 1 || gene > n) {
      thisutils::log_message("Window gene out of range", "error");
    }
  }
  std::vector<double> values(n);
  Rcpp::NumericMatrix scores = Rcpp::no_init_matrix(ends.size(), log_counts.ncol());
  for (int j = 0; j < log_counts.ncol(); ++j) {
    if ((j & 255) == 0) Rcpp::checkUserInterrupt();
    for (int i = 0; i < n; ++i) {
      const double v = log_counts(i, j) - centers[j] - reference[i];
      values[i] = std::max(-3.0, std::min(3.0, v));
    }
    int k = 0;
    for (R_xlen_t w = 0; w < ends.size(); ++w) {
      long double sum = 0;
      const int first = k;
      while (k < ends[w]) sum += values[genes[k++] - 1];
      scores(w, j) = static_cast<double>(sum / (k - first));
    }
  }
  return scores;
}
