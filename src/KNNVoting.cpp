#include <Rcpp.h>
#include <thisutils/log_message.h>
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
  if (!keep_probability) {
    std::vector<int> count(n_levels, 0), last_row(n_levels, -1);
    for (int i = 0; i < n; ++i) {
      int top = 0;
      for (int j = 0; j < k; ++j) {
        const int label = labels(i, j);
        if (label == NA_INTEGER) continue;
        const int idx = checked_label(label);
        if (last_row[idx] != i) {
          count[idx] = 0;
          last_row[idx] = i;
        }
        const int votes = ++count[idx];
        if (votes > top || (votes == top && label < best[i])) {
          top = votes;
          best[i] = label;
        }
      }
    }
    return List::create(_["probability"] = R_NilValue, _["best"] = best);
  }

  NumericMatrix probability(n, n_levels);
  std::vector<int> valid(n, 0), best_count(n, 0);
  for (int j = 0; j < k; ++j) {
    for (int i = 0; i < n; ++i) {
      const int label = labels(i, j);
      if (label == NA_INTEGER) continue;
      probability(i, checked_label(label)) += 1.0;
      ++valid[i];
    }
  }
  for (int level = 0; level < n_levels; ++level) {
    for (int i = 0; i < n; ++i) {
      double& value = probability(i, level);
      if (valid[i] == 0) {
        value = NA_REAL;
        continue;
      }
      if (value > best_count[i]) {
        best_count[i] = static_cast<int>(value);
        best[i] = level + 1;
      }
      value /= static_cast<double>(valid[i]);
    }
  }

  return List::create(
    _["probability"] = probability,
    _["best"] = best
  );
}
