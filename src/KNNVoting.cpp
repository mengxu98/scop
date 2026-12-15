#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export]]
List knn_vote_labels_cpp(const IntegerMatrix& labels, int n_levels,
                         bool keep_probability = true) {
  const int n = labels.nrow();
  const int k = labels.ncol();
  if (n_levels < 1) {
    thisutils::log_message("n_levels must be positive", "error");
  }

  IntegerVector best(n, NA_INTEGER);
  const auto checked_label = [&](int label) {
    if (label < 1 || label > n_levels) {
      thisutils::log_message("labels contains an out-of-range level code", "error");
    }
    return label - 1;
  };
  NumericMatrix probability(keep_probability ? n : 0,
                            keep_probability ? n_levels : 0);
  std::vector<int> count(n_levels, 0), touched, missing_rows;
  touched.reserve(std::min(k, n_levels));
  for (int i = 0; i < n; ++i) {
    int valid = 0;
    int top = 0;
    for (int j = 0; j < k; ++j) {
      const int label = labels(i, j);
      if (label == NA_INTEGER) continue;
      const int idx = checked_label(label);
      const int votes = ++count[idx];
      if (votes == 1) touched.push_back(idx);
      if (votes > top || (votes == top && label < best[i])) {
        top = votes;
        best[i] = label;
      }
      ++valid;
    }
    if (keep_probability && valid == 0) missing_rows.push_back(i);
    for (const int idx : touched) {
      if (keep_probability) {
        probability(i, idx) = static_cast<double>(count[idx]) / valid;
      }
      count[idx] = 0;
    }
    touched.clear();
  }
  if (!missing_rows.empty()) {
    for (int level = 0; level < n_levels; ++level) {
      for (const int row : missing_rows) probability(row, level) = NA_REAL;
    }
  }

  return List::create(
    _["probability"] = keep_probability ? static_cast<SEXP>(probability) : R_NilValue,
    _["best"] = best
  );
}
