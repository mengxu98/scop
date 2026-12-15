#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <cmath>
#include <utility>
#include <limits>
#include <vector>

// [[Rcpp::export(rng = false)]]
Rcpp::IntegerMatrix graph_knn_double(Rcpp::NumericMatrix coordinates, int k) {
  using Neighbor = std::pair<double, int>;
  const int n = coordinates.nrow(), d = coordinates.ncol();
  if (n < 2 || d < 1 || k < 1 || k >= n) {
    thisutils::log_message("Invalid dimensions or neighbor count", "error");
  }
  std::vector<double> values(static_cast<std::size_t>(n) * d);
  for (int p = 0; p < d; ++p)
    for (int i = 0; i < n; ++i)
      values[static_cast<std::size_t>(i) * d + p] = coordinates(i, p);
  std::vector<std::vector<Neighbor>> near(n);
  for (int i = 0; i < n; ++i) {
    near[i].reserve(k);
    near[i].push_back({std::numeric_limits<double>::infinity(), i});
  }
  auto insert = [k](std::vector<Neighbor>& h, Neighbor x) {
    if (static_cast<int>(h.size()) == k) {
      if (!(x < h.front())) return;
      std::pop_heap(h.begin(), h.end());
      h.back() = x;
    } else {
      h.push_back(x);
    }
    std::push_heap(h.begin(), h.end());
  };
  for (int i = 0; i < n; ++i) {
    if ((i & 31) == 0) Rcpp::checkUserInterrupt();
    const double* a = values.data() + static_cast<std::size_t>(i) * d;
    for (int j = i + 1; j < n; ++j) {
      const double* b = values.data() + static_cast<std::size_t>(j) * d;
      double sum = 0;
      for (int p = 0; p < d; ++p) {
        const double delta = a[p] - b[p];
        sum += delta * delta;
      }
      double dist = std::sqrt(sum);
      insert(near[i], {dist, j});
      insert(near[j], {dist, i});
    }
  }
  Rcpp::IntegerMatrix out(n, k);
  for (int i = 0; i < n; ++i) {
    std::sort_heap(near[i].begin(), near[i].end());
    for (int j = 0; j < k; ++j) out(i, j) = near[i][j].second + 1;
  }
  return out;
}
