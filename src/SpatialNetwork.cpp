#include <Rcpp.h>
#include <algorithm>
#include <limits>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export(rng = false)]]
SEXP spatial_undirected_edges_cpp(const IntegerVector& from, const IntegerVector& to,
                                  const NumericVector& distance, int n) {
  if (n < 1 || n == std::numeric_limits<int>::max() ||
      from.size() > std::numeric_limits<int>::max() ||
      to.size() != from.size() || distance.size() != from.size()) {
    return R_NilValue;
  }
  const int m = from.size();
  const int* sources = INTEGER(from);
  const int* targets = INTEGER(to);
  const double* dist = REAL(distance);
  std::vector<int> offsets(n + 1, 0);
  for (int i = 0; i < m; ++i) {
    const int a = sources[i], b = targets[i];
    if (a < 1 || a > n || b < 1 || b > n || !R_finite(dist[i])) {
      return R_NilValue;
    }
    ++offsets[std::min(a, b)];
  }
  for (int i = 1; i <= n; ++i) offsets[i] += offsets[i - 1];
  auto positions = offsets;

  struct Edge { int to; int i; };
  std::vector<Edge> edges(m);
  for (int i = 0; i < m; ++i) {
    const int left = std::min(sources[i], targets[i]);
    const int right = std::max(sources[i], targets[i]);
    edges[positions[left - 1]++] = {right, i};
  }
  int count = 0;
  for (int i = 0; i < n; ++i) {
    if ((i & 65535) == 0) checkUserInterrupt();
    auto first = edges.begin() + offsets[i], last = edges.begin() + offsets[i + 1];
    std::sort(first, last, [dist](const Edge& a, const Edge& b) {
      if (a.to != b.to) return a.to < b.to;
      if (dist[a.i] != dist[b.i]) return dist[a.i] < dist[b.i];
      return a.i < b.i;
    });
    count += std::unique(first, last, [](const Edge& a, const Edge& b) {
      return a.to == b.to;
    }) - first;
    positions[i] = count;
  }

  IntegerVector a(count), b(count);
  NumericVector d(count);
  int output = 0;
  for (int i = 0; i < n; ++i) {
    int start = offsets[i];
    for (int j = 0; output < positions[i]; ++j, ++output) {
      const Edge& edge = edges[start + j];
      a[output] = i + 1;
      b[output] = edge.to;
      d[output] = dist[edge.i];
    }
  }
  return List::create(_["from"] = a, _["to"] = b, _["distance"] = d);
}
