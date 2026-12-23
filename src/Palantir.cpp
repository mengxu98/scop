// [[Rcpp::depends(RcppArmadillo, RcppEigen)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include <RcppEigen.h>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <random>
#include <set>
#include <limits>
#include <cstdint>
#include <cstring>

using namespace Rcpp;


// [[Rcpp::export]]
List palantir_compute_kernel_cpp(
    NumericMatrix data,
    IntegerMatrix knn_idx,
    NumericMatrix knn_dist,
    int knn,
    double alpha = 0.0)
{
  int n = data.nrow();
  int k = knn_idx.ncol();

  int adaptive_k = std::max(1, (int)std::floor(knn / 3.0) - 1);
  adaptive_k = std::min(adaptive_k, k - 1);
  NumericVector adaptive_std(n);
  for (int i = 0; i < n; ++i) {
    std::vector<double> row_dists(k);
    for (int j = 0; j < k; ++j) row_dists[j] = knn_dist(i, j);
    std::nth_element(row_dists.begin(), row_dists.begin() + adaptive_k, row_dists.end());
    adaptive_std[i] = row_dists[adaptive_k];
    if (adaptive_std[i] < 1e-10) adaptive_std[i] = 1e-10;
  }

  const std::size_t est_triplets = static_cast<std::size_t>(n) * static_cast<std::size_t>(k) * 2;
  std::vector<int> rows, cols;
  std::vector<double> vals;
  rows.reserve(est_triplets);
  cols.reserve(est_triplets);
  vals.reserve(est_triplets);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < k; ++j) {
      int nb = knn_idx(i, j) - 1;
      if (nb < 0 || nb >= n) continue;
      double dij = knn_dist(i, j);
      double w = std::exp(-dij / adaptive_std[i]);
      if (w > 1e-10) {
        rows.push_back(i + 1);
        cols.push_back(nb + 1);
        vals.push_back(w);
      }
    }
  }

  int ntriplets = vals.size();
  for (int t = 0; t < ntriplets; ++t) {
    int i = rows[t], j = cols[t];
    rows.push_back(j);
    cols.push_back(i);
    vals.push_back(vals[t]);
  }

  if (alpha > 0.0) {
    NumericVector degree(n, 0.0);
    for (int t = 0; t < (int)vals.size(); ++t) degree[rows[t] - 1] += vals[t];
    for (int i = 0; i < n; ++i)
      if (degree[i] > 0.0) degree[i] = std::pow(degree[i], -alpha);
    for (int t = 0; t < (int)vals.size(); ++t) {
      int i = rows[t] - 1, j = cols[t] - 1;
      vals[t] *= degree[i] * degree[j];
    }
  }

  return List::create(
    _["i"] = rows,
    _["j"] = cols,
    _["x"] = vals,
    _["n"] = n,
    _["adaptive_std"] = adaptive_std
  );
}


// [[Rcpp::export]]
List palantir_normalize_kernel_cpp(
    IntegerVector kernel_i,
    IntegerVector kernel_j,
    NumericVector kernel_x,
    int n,
    bool compute_laplacian = true)
{
  int nnz = kernel_i.size();
  NumericVector row_sum(n, 0.0);
  const int* ki = INTEGER(kernel_i);
  const int* kj = INTEGER(kernel_j);
  const double* kx = REAL(kernel_x);
  double* rs = REAL(row_sum);
  for (int t = 0; t < nnz; ++t) {
    rs[ki[t] - 1] += kx[t];
  }
  for (int i = 0; i < n; ++i)
    if (rs[i] < 1e-10) rs[i] = 1.0;

  std::vector<int> T_i, T_j;
  std::vector<double> T_x;
  T_i.reserve(nnz);
  T_j.reserve(nnz);
  T_x.reserve(nnz);
  for (int t = 0; t < nnz; ++t) {
    int i = ki[t] - 1;
    double w = kx[t] / rs[i];
    if (w > 1e-12) {
      T_i.push_back(i + 1);
      T_j.push_back(kj[t]);
      T_x.push_back(w);
    }
  }

  if (!compute_laplacian) {
    return List::create(
      _["T_i"] = T_i,
      _["T_j"] = T_j,
      _["T_x"] = T_x,
      _["n"] = n,
      _["row_sum"] = row_sum
    );
  }

  NumericVector sqrt_inv_row(n);
  for (int i = 0; i < n; ++i)
    sqrt_inv_row[i] = 1.0 / std::sqrt(rs[i]);

  std::vector<int> L_i, L_j;
  std::vector<double> L_x;
  L_i.reserve(nnz);
  L_j.reserve(nnz);
  L_x.reserve(nnz);
  for (int t = 0; t < nnz; ++t) {
    int i = ki[t] - 1, j = kj[t] - 1;
    double w = kx[t] * sqrt_inv_row[i] * sqrt_inv_row[j];
    if (w > 1e-12) {
      L_i.push_back(i + 1);
      L_j.push_back(j + 1);
      L_x.push_back(w);
    }
  }

  return List::create(
    _["T_i"] = T_i,
    _["T_j"] = T_j,
    _["T_x"] = T_x,
    _["L_i"] = L_i,
    _["L_j"] = L_j,
    _["L_x"] = L_x,
    _["n"] = n,
    _["row_sum"] = row_sum
  );
}


// [[Rcpp::export]]
NumericMatrix palantir_multiscale_space_cpp(
    NumericMatrix eigenvectors,
    NumericVector eigenvalues)
{
  int n = eigenvectors.nrow();
  int n_eigs = eigenvectors.ncol();

  std::vector<std::pair<double, int> > gaps;
  for (int i = 0; i < n_eigs - 1; ++i) {
    gaps.push_back(std::make_pair(eigenvalues[i] - eigenvalues[i + 1], i));
  }
  std::sort(gaps.begin(), gaps.end(), std::greater<std::pair<double, int> >());
  int n_use = gaps.empty() ? n_eigs : gaps[0].second + 1;
  if (n_use < 3 && gaps.size() > 1) n_use = gaps[1].second + 1;
  if (n_use < 3) n_use = 3;
  n_use = std::min(n_use, n_eigs);

  NumericMatrix ms(n, n_use - 1);
  for (int i = 0; i < n; ++i)
    for (int j = 1; j < n_use; ++j)
      ms(i, j - 1) = eigenvectors(i, j) * eigenvalues[j] / (1.0 - eigenvalues[j]);

  return ms;
}


static uint32_t numpy_random_bounded_uint32(std::mt19937& rng, uint32_t max_value) {
  uint32_t mask = max_value;
  mask |= mask >> 1;
  mask |= mask >> 2;
  mask |= mask >> 4;
  mask |= mask >> 8;
  mask |= mask >> 16;
  uint32_t value;
  do {
    value = rng() & mask;
  } while (value > max_value);
  return value;
}

// [[Rcpp::export]]
NumericVector palantir_numpy_random_sample_cpp(int n, int seed = 0) {
  std::mt19937 rng(seed);
  NumericVector out(n);
  const double scale = 1.0 / 9007199254740992.0;
  for (int i = 0; i < n; ++i) {
    uint32_t a = rng() >> 5;
    uint32_t b = rng() >> 6;
    out[i] = (static_cast<double>(a) * 67108864.0 + static_cast<double>(b)) * scale;
  }
  return out;
}

// [[Rcpp::export]]
IntegerVector palantir_maxmin_waypoints_cpp(
    NumericMatrix ms_data,
    int num_waypoints,
    int seed = 20)
{
  int n = ms_data.nrow();
  int n_cols = ms_data.ncol();
  int min_waypoints = std::max(3, n_cols);
  if (num_waypoints < min_waypoints) num_waypoints = min_waypoints;

  std::mt19937 rng(seed);
  std::set<int> wp_set;

  int per_col = (int)std::floor((double)num_waypoints / n_cols);
  if (per_col < 1) per_col = 1;

  for (int col = 0; col < n_cols; ++col) {
    std::vector<double> vec(n);
    for (int i = 0; i < n; ++i) vec[i] = ms_data(i, col);

    int current = static_cast<int>(numpy_random_bounded_uint32(
      rng,
      static_cast<uint32_t>(n - 1)
    ));
    std::vector<int> iter_set;
    iter_set.push_back(current);
    std::vector<double> min_dists(n);
    for (int i = 0; i < n; ++i) min_dists[i] = std::abs(vec[i] - vec[current]);

    for (int k = 1; k < per_col; ++k) {
      double max_min_dist = -1.0;
      int best = current;
      for (int i = 0; i < n; ++i) {
        double min_dist = min_dists[i];
        if (min_dist > max_min_dist) {
          max_min_dist = min_dist;
          best = i;
        }
      }
      if (best != current) {
        iter_set.push_back(best);
        current = best;
        for (int i = 0; i < n; ++i) {
          double d = std::abs(vec[i] - vec[current]);
          if (d < min_dists[i]) min_dists[i] = d;
        }
      }
    }
    for (int w : iter_set) wp_set.insert(w);
  }

  IntegerVector result(wp_set.begin(), wp_set.end());
  for (int i = 0; i < result.size(); ++i) result[i] += 1;
  return result;
}


using PalantirEdge = std::pair<int, double>;

struct PalantirAdjacency {
  std::vector<int> to;
  std::vector<double> w;
  std::vector<std::size_t> offsets;
  std::vector<int> perm;      // old_id -> bfs_id
  std::vector<int> inv_perm;  // bfs_id -> old_id
  bool all_nonneg = true;

  PalantirAdjacency(const std::vector<std::vector<PalantirEdge>>& graph, int root)
      : offsets(graph.size() + 1, 0),
        perm(graph.size(), -1),
        inv_perm(graph.size(), 0) {
    const int n = static_cast<int>(graph.size());
    int next_id = 0;
    std::vector<int> queue;
    queue.reserve(n);
    auto bfs_from = [&](int start) {
      if (start < 0 || start >= n || perm[start] >= 0) return;
      perm[start] = next_id;
      inv_perm[next_id] = start;
      ++next_id;
      queue.clear();
      queue.push_back(start);
      std::size_t qh = 0;
      while (qh < queue.size()) {
        const int u = queue[qh++];
        for (const auto& edge : graph[u]) {
          const int v = edge.first;
          if (v >= 0 && v < n && perm[v] < 0) {
            perm[v] = next_id;
            inv_perm[next_id] = v;
            ++next_id;
            queue.push_back(v);
          }
        }
      }
    };
    bfs_from(root);
    for (int i = 0; i < n; ++i) {
      if (perm[i] < 0) bfs_from(i);
    }

    std::size_t total_edges = 0;
    for (int nu = 0; nu < n; ++nu) {
      const int ou = inv_perm[nu];
      total_edges += graph[ou].size();
      offsets[nu + 1] = total_edges;
    }
    to.resize(total_edges);
    w.resize(total_edges);
    std::size_t pos = 0;
    for (int nu = 0; nu < n; ++nu) {
      const int ou = inv_perm[nu];
      for (const auto& edge : graph[ou]) {
        to[pos] = perm[edge.first];
        w[pos] = edge.second;
        if (!(edge.second >= 0.0) || !std::isfinite(edge.second)) {
          all_nonneg = false;
        }
        ++pos;
      }
    }
  }
};

// Monotone 64-bit IEEE-754 Radix Heap for non-negative finite double keys.
// IEEE-754 bit patterns of non-negative doubles (+0.0 normalized) preserve strict numerical order.
struct PalantirRadixHeap {
  struct Entry {
    uint64_t key;
    int node;
  };
  std::vector<Entry> buckets[65];
  uint64_t last_key = 0;
  std::size_t sz = 0;

  static inline uint64_t encode_nonneg(double d) {
    if (d == 0.0) d = 0.0;  // normalize -0.0 to +0.0
    uint64_t bits = 0;
    std::memcpy(&bits, &d, sizeof(bits));
    return bits;
  }

  static inline double decode_nonneg(uint64_t bits) {
    double d = 0.0;
    std::memcpy(&d, &bits, sizeof(d));
    return d;
  }

  static inline int bucket_index(uint64_t key, uint64_t last) {
    const uint64_t x = key ^ last;
    if (x == 0ULL) return 0;
#if defined(__GNUC__) || defined(__clang__)
    return 64 - __builtin_clzll(x);
#else
    int b = 0;
    uint64_t v = x;
    while (v != 0ULL) {
      v >>= 1;
      ++b;
    }
    return b;
#endif
  }

  void clear() {
    for (int b = 0; b < 65; ++b) buckets[b].clear();
    last_key = 0;
    sz = 0;
  }

  bool empty() const { return sz == 0; }

  void push(double d, int node) {
    const uint64_t k = encode_nonneg(d);
    buckets[bucket_index(k, last_key)].push_back({k, node});
    ++sz;
  }

  std::pair<double, int> pop() {
    if (buckets[0].empty()) {
      int b = 1;
      while (b < 65 && buckets[b].empty()) ++b;
      uint64_t min_k = buckets[b][0].key;
      for (std::size_t i = 1; i < buckets[b].size(); ++i) {
        if (buckets[b][i].key < min_k) min_k = buckets[b][i].key;
      }
      last_key = min_k;
      for (const Entry& e : buckets[b]) {
        buckets[bucket_index(e.key, last_key)].push_back(e);
      }
      buckets[b].clear();
    }
    const Entry top = buckets[0].back();
    buckets[0].pop_back();
    --sz;
    return {decode_nonneg(top.key), top.node};
  }
};

static void dijkstra_soa_radix(
    int n,
    const PalantirAdjacency& graph,
    int source_bfs,
    std::vector<double>& dist,
    PalantirRadixHeap& heap)
{
  dist.assign(n, std::numeric_limits<double>::infinity());
  dist[source_bfs] = 0.0;
  heap.clear();
  heap.push(0.0, source_bfs);
  const std::size_t* offsets = graph.offsets.data();
  const int* to = graph.to.data();
  const double* w = graph.w.data();
  double* dp = dist.data();
  while (!heap.empty()) {
    const auto [d, u] = heap.pop();
    if (d > dp[u]) continue;
    const std::size_t e0 = offsets[u];
    const std::size_t e1 = offsets[u + 1];
    for (std::size_t e = e0; e < e1; ++e) {
      const int v = to[e];
      const double nd = d + w[e];
      if (nd < dp[v]) {
        dp[v] = nd;
        heap.push(nd, v);
      }
    }
  }
}

static void dijkstra_soa_fallback(
    int n,
    const PalantirAdjacency& graph,
    int source_bfs,
    std::vector<double>& dist,
    std::vector<int>& pos,
    std::vector<std::pair<double, int>>& heap)
{
  constexpr std::size_t arity = 4;
  dist.assign(n, std::numeric_limits<double>::infinity());
  dist[source_bfs] = 0.0;
  pos.assign(n, -1);
  heap.clear();
  if (heap.capacity() < static_cast<std::size_t>(n)) heap.reserve(n);
  heap.emplace_back(0.0, source_bfs);
  pos[source_bfs] = 0;
  const std::size_t* offsets = graph.offsets.data();
  const int* to = graph.to.data();
  const double* w = graph.w.data();
  while (!heap.empty()) {
    const auto [d, u] = heap.front();
    pos[u] = -1;
    const auto last = heap.back();
    heap.pop_back();
    if (!heap.empty()) {
      std::size_t hole = 0;
      for (std::size_t child = 1; child < heap.size(); child = hole * arity + 1) {
        std::size_t best = child;
        const std::size_t end = std::min(child + arity, heap.size());
        for (++child; child < end; ++child) {
          if (heap[child].first < heap[best].first) best = child;
        }
        if (!(heap[best].first < last.first)) break;
        heap[hole] = heap[best];
        pos[heap[hole].second] = hole;
        hole = best;
      }
      heap[hole] = last;
      pos[last.second] = hole;
    }
    const std::size_t e0 = offsets[u];
    const std::size_t e1 = offsets[u + 1];
    for (std::size_t e = e0; e < e1; ++e) {
      const int v = to[e];
      const double nd = d + w[e];
      if (!(nd < dist[v])) continue;
      dist[v] = nd;
      std::size_t hole;
      if (pos[v] < 0) {
        hole = heap.size();
        heap.emplace_back(nd, v);
      } else {
        hole = pos[v];
      }
      while (hole > 0) {
        const std::size_t parent = (hole - 1) / arity;
        if (!(nd < heap[parent].first)) break;
        heap[hole] = heap[parent];
        pos[heap[hole].second] = hole;
        hole = parent;
      }
      heap[hole] = {nd, v};
      pos[v] = hole;
    }
  }
}

template<class Adjacency>
static void dijkstra_graph_buf(
    int n,
    const Adjacency& graph,
    int source,
    std::vector<double>& dist,
    std::vector<int>& pos,
    std::vector<std::pair<double, int>>& heap)
{
  constexpr std::size_t arity = 4;
  dist.assign(n, std::numeric_limits<double>::infinity());
  dist[source] = 0.0;
  pos.assign(n, -1);
  heap.clear();
  if (heap.capacity() < static_cast<std::size_t>(n)) heap.reserve(n);
  heap.emplace_back(0.0, source);
  pos[source] = 0;
  while (!heap.empty()) {
    const auto [d, u] = heap.front();
    pos[u] = -1;
    const auto last = heap.back();
    heap.pop_back();
    if (!heap.empty()) {
      std::size_t hole = 0;
      for (std::size_t child = 1; child < heap.size(); child = hole * arity + 1) {
        std::size_t best = child;
        const std::size_t end = std::min(child + arity, heap.size());
        for (++child; child < end; ++child) {
          if (heap[child].first < heap[best].first) best = child;
        }
        if (!(heap[best].first < last.first)) break;
        heap[hole] = heap[best];
        pos[heap[hole].second] = hole;
        hole = best;
      }
      heap[hole] = last;
      pos[last.second] = hole;
    }
    for (const auto& [v, weight] : graph[u]) {
      const double nd = d + weight;
      if (!(nd < dist[v])) continue;
      dist[v] = nd;
      std::size_t hole;
      if (pos[v] < 0) {
        hole = heap.size();
        heap.emplace_back(nd, v);
      } else {
        hole = pos[v];
      }
      while (hole > 0) {
        const std::size_t parent = (hole - 1) / arity;
        if (!(nd < heap[parent].first)) break;
        heap[hole] = heap[parent];
        pos[heap[hole].second] = hole;
        hole = parent;
      }
      heap[hole] = {nd, v};
      pos[v] = hole;
    }
  }
}

template<class Adjacency>
static void dijkstra_graph(
    int n,
    const Adjacency& graph,
    int source,
    std::vector<double>& dist)
{
  std::vector<int> pos;
  std::vector<std::pair<double, int>> heap;
  dijkstra_graph_buf(n, graph, source, dist, pos, heap);
}

// [[Rcpp::export]]
List palantir_pseudotime_cpp(
    NumericMatrix ms_data,
    int start_cell,
    IntegerVector waypoints,
    int knn,
    int max_iterations = 25,
    int n_jobs = 1,
    IntegerMatrix knn_idx = IntegerMatrix(),
    NumericMatrix knn_dist = NumericMatrix())
{
  int n = ms_data.nrow();
  int d = ms_data.ncol();
  if (start_cell < 0 || start_cell >= n)
    thisutils::log_message("start_cell out of range", "error");

  int n_wp = waypoints.size();
  if (n_wp <= 0)
    thisutils::log_message("waypoints must be non-empty", "error");

  bool use_precomputed = knn_idx.nrow() == n && knn_idx.ncol() == knn &&
    knn_dist.nrow() == n && knn_dist.ncol() == knn;

  if (!use_precomputed) {
    knn_idx = IntegerMatrix(n, knn);
    knn_dist = NumericMatrix(n, knn);
#ifdef _OPENMP
    const int omp_threads = n_jobs > 0 ? n_jobs : 1;
#pragma omp parallel for num_threads(omp_threads) schedule(dynamic)
#endif
    for (int i = 0; i < n; ++i) {
      std::vector<std::pair<double,int>> dists;
      dists.reserve(n);
      for (int j = 0; j < n; ++j) {
        double dd = 0.0;
        for (int dim = 0; dim < d; ++dim) {
          double diff = ms_data(i, dim) - ms_data(j, dim);
          dd += diff * diff;
        }
        dists.push_back({dd, j});
      }
      int m = std::min(knn, (int)dists.size());
      std::nth_element(dists.begin(), dists.begin() + m - 1, dists.end());
      std::sort(dists.begin(), dists.begin() + m);
      for (int k = 0; k < m; ++k) {
        knn_idx(i, k) = dists[k].second + 1;
        knn_dist(i, k) = std::sqrt(dists[k].first);
      }
      for (int k = m; k < knn; ++k) {
        knn_idx(i, k) = NA_INTEGER;
        knn_dist(i, k) = NA_REAL;
      }
    }
  }

  std::vector<std::vector<std::pair<int,double>>> graph(n);
  for (int i = 0; i < n; ++i) {
    for (int k_idx = 0; k_idx < knn; ++k_idx) {
      const int j = knn_idx(i, k_idx);
      if (j <= 0) continue;
      const double w = knn_dist(i, k_idx);
      if (j - 1 == i && w >= 0) continue;
      graph[i].push_back({j - 1, w});
      graph[j - 1].push_back({i, w});
    }
  }
  std::vector<int> seen(n, -1);
  std::vector<double> first(n);
  for (int i = 0; i < n; ++i) {
    auto& edges = graph[i];
    std::size_t kept = 0;
    for (const auto& edge : edges) {
      const int j = edge.first;
      if (seen[j] != i) {
        seen[j] = i;
        first[j] = edge.second;
      } else if (first[j] == edge.second) {
        continue;
      }
      edges[kept++] = edge;
    }
    edges.resize(kept);
  }

  std::vector<int> wp_offsets(n_wp);
  for (int w = 0; w < n_wp; ++w) wp_offsets[w] = waypoints[w] - 1;

  std::vector<double> reach_dists;
  dijkstra_graph(n, graph, start_cell, reach_dists);
  auto has_unreachable = [](const std::vector<double>& distances) {
    return std::any_of(distances.begin(), distances.end(),
        [](double value) { return !std::isfinite(value); });
  };
  bool bridge = has_unreachable(reach_dists);
  if (bridge && std::find(wp_offsets.begin(), wp_offsets.end(), start_cell) == wp_offsets.end()) {
    std::vector<double> waypoint_dists;
    bridge = std::any_of(wp_offsets.begin(), wp_offsets.end(), [&](int wp) {
      dijkstra_graph(n, graph, wp, waypoint_dists);
      return has_unreachable(waypoint_dists);
    });
  }
  if (bridge) {
    while (true) {
      bool any_unreachable = false;
      int farthest_reachable = -1;
      double farthest_d = -1.0;
      for (int i = 0; i < n; ++i) {
        if (!std::isfinite(reach_dists[i])) {
          any_unreachable = true;
          continue;
        }
        if (reach_dists[i] > farthest_d) {
          farthest_d = reach_dists[i];
          farthest_reachable = i;
        }
      }
      if (!any_unreachable) break;
      int nearest_unreachable = -1;
      double nearest_sq = std::numeric_limits<double>::infinity();
      for (int i = 0; i < n; ++i) {
        if (std::isfinite(reach_dists[i])) continue;
        double dd = 0.0;
        for (int dim = 0; dim < d; ++dim) {
          const double diff = ms_data(farthest_reachable, dim) - ms_data(i, dim);
          dd += diff * diff;
        }
        if (dd < nearest_sq) {
          nearest_sq = dd;
          nearest_unreachable = i;
        }
      }
      const double bridge_weight = std::sqrt(nearest_sq);
      graph[farthest_reachable].push_back({nearest_unreachable, bridge_weight});
      graph[nearest_unreachable].push_back({farthest_reachable, bridge_weight});
      dijkstra_graph(n, graph, start_cell, reach_dists);
    }
  }

  const PalantirAdjacency compact(graph, start_cell);
  decltype(graph){}.swap(graph);

  // Store D row-major by waypoint in BFS node order (n_wp x n) for sequential writes & scans.
  const std::size_t total_dn = static_cast<std::size_t>(n_wp) * static_cast<std::size_t>(n);
  std::vector<double> D_wp(total_dn);
  const int threads = n_jobs > 0 ? n_jobs : 1;
  (void)threads;
  const bool use_radix = compact.all_nonneg;
  if (threads <= 1) {
    std::vector<double> distances;
    PalantirRadixHeap radix_heap;
    std::vector<int> pos_buf;
    std::vector<std::pair<double, int>> heap_buf;
    for (int s = 0; s < n_wp; ++s) {
      double* dst_row = D_wp.data() + static_cast<std::size_t>(s) * n;
      if (wp_offsets[s] == start_cell) {
        for (int u = 0; u < n; ++u) {
          dst_row[u] = reach_dists[compact.inv_perm[u]];
        }
      } else {
        const int src_bfs = compact.perm[wp_offsets[s]];
        if (use_radix) {
          dijkstra_soa_radix(n, compact, src_bfs, distances, radix_heap);
        } else {
          dijkstra_soa_fallback(n, compact, src_bfs, distances, pos_buf, heap_buf);
        }
        std::memcpy(dst_row, distances.data(), static_cast<std::size_t>(n) * sizeof(double));
      }
    }
  } else {
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
    {
      std::vector<double> distances;
      PalantirRadixHeap radix_heap;
      std::vector<int> pos_buf;
      std::vector<std::pair<double, int>> heap_buf;
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
      for (int s = 0; s < n_wp; ++s) {
        double* dst_row = D_wp.data() + static_cast<std::size_t>(s) * n;
        if (wp_offsets[s] == start_cell) {
          for (int u = 0; u < n; ++u) {
            dst_row[u] = reach_dists[compact.inv_perm[u]];
          }
        } else {
          const int src_bfs = compact.perm[wp_offsets[s]];
          if (use_radix) {
            dijkstra_soa_radix(n, compact, src_bfs, distances, radix_heap);
          } else {
            dijkstra_soa_fallback(n, compact, src_bfs, distances, pos_buf, heap_buf);
          }
          std::memcpy(dst_row, distances.data(), static_cast<std::size_t>(n) * sizeof(double));
        }
      }
    }
  }
  std::vector<double>().swap(reach_dists);

  const double d_count = static_cast<double>(total_dn);
  double d_mean = 0.0;
  for (std::size_t idx = 0; idx < total_dn; ++idx) {
    d_mean += D_wp[idx];
  }
  d_mean /= d_count;
  double d_var = 0.0;
  for (std::size_t idx = 0; idx < total_dn; ++idx) {
    const double diff = D_wp[idx] - d_mean;
    d_var += diff * diff;
  }
  d_var /= d_count;
  const double sdv = std::sqrt(d_var) * 1.06 * std::pow(d_count, -0.2);
  const double inv_2sdv2 = (sdv > 0.0) ? (-0.5 / (sdv * sdv)) : 0.0;

  int start_row = -1;
  for (int w = 0; w < n_wp; ++w)
    if (wp_offsets[w] == start_cell) { start_row = w; break; }
  if (start_row < 0) {
    double min_d = std::numeric_limits<double>::infinity();
    const int sc_bfs = compact.perm[start_cell];
    for (int w = 0; w < n_wp; ++w) {
      const double dv = D_wp[static_cast<std::size_t>(w) * n + sc_bfs];
      if (dv < min_d) { min_d = dv; start_row = w; }
    }
    if (start_row < 0) start_row = 0;
  }

  NumericVector pseudotime = Rcpp::no_init(n);
  double* pt_ptr = REAL(pseudotime);
  const double* start_d_row = D_wp.data() + static_cast<std::size_t>(start_row) * n;
  for (int i = 0; i < n; ++i) {
    pt_ptr[i] = start_d_row[compact.perm[i]];
  }

  // Build sparse CSC W (n_wp x n) in cache-friendly tiles of 64 cells, skipping negligible
  // tail exp() evaluations (< 3e-20 relative to column peak) and retaining sparse W_d_vec
  // so the 200+ MB dense D_wp matrix can be freed before the convergence loop.
  IntegerVector W_p = Rcpp::no_init(n + 1);
  int* wp_ptr = INTEGER(W_p);
  wp_ptr[0] = 0;
  std::vector<int> W_i_vec;
  std::vector<double> W_x_vec;
  std::vector<double> W_d_vec;
  const std::size_t est_w_nnz = static_cast<std::size_t>(n) * std::min(n_wp, 128);
  W_i_vec.reserve(est_w_nnz);
  W_x_vec.reserve(est_w_nnz);
  W_d_vec.reserve(est_w_nnz);

  constexpr int cell_tile = 64;
  std::vector<double> D_tile(static_cast<std::size_t>(cell_tile) * n_wp);
  std::vector<double> min_d2(cell_tile);
  std::vector<int> perm_blk(cell_tile);
  std::vector<double> col_w(n_wp);
  std::vector<int> col_nz;
  col_nz.reserve(n_wp);

  for (int i0 = 0; i0 < n;) {
    const int blk_sz = std::min(cell_tile, n - i0);
    for (int b = 0; b < blk_sz; ++b) {
      perm_blk[b] = compact.perm[i0 + b];
      min_d2[b] = std::numeric_limits<double>::infinity();
    }
    for (int s = 0; s < n_wp; ++s) {
      const double* wp_row = D_wp.data() + static_cast<std::size_t>(s) * n;
      for (int b = 0; b < blk_sz; ++b) {
        const double v = wp_row[perm_blk[b]];
        D_tile[static_cast<std::size_t>(b) * n_wp + s] = v;
        const double v2 = v * v;
        if (v2 < min_d2[b]) min_d2[b] = v2;
      }
    }
    for (int b = 0; b < blk_sz; ++b) {
      const int i = i0 + b;
      const double* d_col = D_tile.data() + static_cast<std::size_t>(b) * n_wp;
      double denom = 0.0;
      col_nz.clear();
      if (sdv > 0.0 && std::isfinite(min_d2[b])) {
        const double md2 = min_d2[b];
        for (int s = 0; s < n_wp; ++s) {
          const double v = d_col[s];
          const double v2 = v * v;
          const double exponent = inv_2sdv2 * (v2 - md2);
          if (exponent < -45.0) continue;
          const double w = std::exp(exponent);
          col_w[s] = w;
          col_nz.push_back(s);
          denom += w;
        }
      } else {
        for (int s = 0; s < n_wp; ++s) {
          col_w[s] = 1.0;
          col_nz.push_back(s);
        }
        denom = static_cast<double>(n_wp);
      }
      if (denom > 0.0) {
        const double inv_denom = 1.0 / denom;
        const double thresh = 1e-16 * denom;
        for (int s : col_nz) {
          if (col_w[s] >= thresh) {
            W_i_vec.push_back(s);
            W_x_vec.push_back(col_w[s] * inv_denom);
            W_d_vec.push_back(d_col[s]);
          }
        }
      }
      wp_ptr[i + 1] = static_cast<int>(W_i_vec.size());
    }
    i0 += blk_sz;
  }

  std::vector<double>().swap(D_wp);

  std::vector<double> new_pt(n, 0.0);
  std::vector<double> wp_pt(n_wp);
  bool converged = false;
  int iteration = 1;
  while (!converged && iteration < max_iterations) {
    for (int s = 0; s < n_wp; ++s) {
      wp_pt[s] = (s == start_row) ? 0.0 : pt_ptr[wp_offsets[s]];
    }
    for (int i = 0; i < n; ++i) {
      const double pt_i = pt_ptr[i];
      double t_i = 0.0;
      const int start_p = wp_ptr[i];
      const int end_p = wp_ptr[i + 1];
      for (int pos = start_p; pos < end_p; ++pos) {
        const int s = W_i_vec[pos];
        const double t_wp = wp_pt[s];
        const double sign = (s == start_row || pt_i >= t_wp) ? 1.0 : -1.0;
        t_i += (W_d_vec[pos] * sign + t_wp) * W_x_vec[pos];
      }
      new_pt[i] = t_i;
    }

    double mx = 0.0, my = 0.0;
    for (int i = 0; i < n; ++i) { mx += pt_ptr[i]; my += new_pt[i]; }
    mx /= n; my /= n;
    double corr_num = 0.0, corr_den_x = 0.0, corr_den_y = 0.0;
    for (int i = 0; i < n; ++i) {
      const double dx = pt_ptr[i] - mx;
      const double dy = new_pt[i] - my;
      corr_num += dx * dy;
      corr_den_x += dx * dx;
      corr_den_y += dy * dy;
    }
    const double corr = corr_num / (std::sqrt(corr_den_x) * std::sqrt(corr_den_y) + 1e-12);
    if (corr > 0.9999) converged = true;

    std::copy(new_pt.begin(), new_pt.end(), pt_ptr);
    ++iteration;
  }

  std::vector<double>().swap(W_d_vec);

  double pt_min = pt_ptr[0], pt_max = pt_ptr[0];
  for (int i = 0; i < n; ++i) {
    if (pt_ptr[i] < pt_min) pt_min = pt_ptr[i];
    if (pt_ptr[i] > pt_max) pt_max = pt_ptr[i];
  }
  const double pt_range = pt_max - pt_min;
  if (pt_range > 0) {
    const double inv_range = 1.0 / pt_range;
    for (int i = 0; i < n; ++i) pt_ptr[i] = (pt_ptr[i] - pt_min) * inv_range;
  }

  IntegerVector W_i(W_i_vec.begin(), W_i_vec.end());
  NumericVector W_x(W_x_vec.begin(), W_x_vec.end());
  S4 W_sparse("dgCMatrix");
  W_sparse.slot("i") = W_i;
  W_sparse.slot("p") = W_p;
  W_sparse.slot("x") = W_x;
  W_sparse.slot("Dim") = IntegerVector::create(n_wp, n);
  W_sparse.slot("Dimnames") = List::create(R_NilValue, R_NilValue);
  W_sparse.slot("factors") = List::create();

  return List::create(
    _["pseudotime"] = pseudotime,
    _["W"] = W_sparse
  );
}


// [[Rcpp::export]]
List palantir_markov_chain_cpp(
    NumericMatrix wp_data,
    int knn,
    NumericVector pseudotime)
{
  int n = wp_data.nrow();
  int d = wp_data.ncol();

  IntegerMatrix knn_idx(n, knn);
  NumericMatrix knn_dist(n, knn);

  NumericMatrix wp_transposed = transpose(wp_data);
  const double* coords = wp_transposed.begin();
  std::vector<std::pair<double, int>> dists(n);
  for (int i = 0; i < n; ++i) {
    const double* from = d ? coords + static_cast<size_t>(i) * d : coords;
    for (int j = 0; j < n; ++j) {
      const double* to = d ? coords + static_cast<size_t>(j) * d : coords;
      double dd = 0.0;
      for (int dim = 0; dim < d; ++dim) {
        double diff = from[dim] - to[dim];
        dd += diff * diff;
      }
      dists[j] = {dd, j};
    }
    int m = std::min(knn, (int)dists.size());
    std::nth_element(dists.begin(), dists.begin() + m - 1, dists.end());
    std::sort(dists.begin(), dists.begin() + m);
    for (int k = 0; k < m; ++k) {
      knn_idx(i, k) = dists[k].second + 1;
      knn_dist(i, k) = std::sqrt(dists[k].first);
    }
    for (int k = m; k < knn; ++k) {
      knn_idx(i, k) = NA_INTEGER;
      knn_dist(i, k) = NA_REAL;
    }
  }

  int adaptive_k = std::min(std::max(1, knn / 3 - 1), std::min(30, knn - 1));
  NumericVector adaptive_std(n);
  std::vector<double> inv_var(n);
  std::vector<double> row_dists(knn);
  const int* idx_ptr = INTEGER(knn_idx);
  const double* dist_ptr = REAL(knn_dist);
  const double* pt_ptr = REAL(pseudotime);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < knn; ++j) {
      double dj = dist_ptr[i + static_cast<std::size_t>(j) * n];
      row_dists[j] = std::isfinite(dj) ? dj : 1e10;
    }
    std::nth_element(row_dists.begin(), row_dists.begin() + adaptive_k, row_dists.end());
    double s = row_dists[adaptive_k];
    if (s < 1e-10) s = 1e-10;
    adaptive_std[i] = s;
    inv_var[i] = 1.0 / (s * s);
  }

  const std::size_t est_nnz = static_cast<std::size_t>(n) * static_cast<std::size_t>(knn);
  std::vector<int> T_i, T_j;
  std::vector<double> T_x;
  T_i.reserve(est_nnz);
  T_j.reserve(est_nnz);
  T_x.reserve(est_nnz);

  std::vector<double> local_w;
  std::vector<int> local_j;
  local_w.reserve(knn);
  local_j.reserve(knn);

  for (int i = 0; i < n; ++i) {
    const double pt_i = pt_ptr[i];
    const double cutoff = pt_i - adaptive_std[i];
    const double inv_var_i = inv_var[i];
    double row_sum = 0.0;

    local_w.clear();
    local_j.clear();

    for (int k_idx = 0; k_idx < knn; ++k_idx) {
      const std::size_t pos = i + static_cast<std::size_t>(k_idx) * n;
      const int raw_j = idx_ptr[pos];
      if (raw_j == NA_INTEGER) continue;
      const int j = raw_j - 1;
      if (j < 0) continue;
      const double dist_ij = dist_ptr[pos];
      if (knn >= 6 && dist_ij == 0.0) continue;

      if (pt_ptr[j] < cutoff) continue;

      const double w = std::exp(-0.5 * dist_ij * dist_ij * (inv_var_i + inv_var[j]));
      local_w.push_back(w);
      local_j.push_back(j);
      row_sum += w;
    }

    if (row_sum > 0.0) {
      const double inv_row_sum = 1.0 / row_sum;
      for (size_t t = 0; t < local_w.size(); ++t) {
        T_i.push_back(i + 1);
        T_j.push_back(local_j[t] + 1);
        T_x.push_back(local_w[t] * inv_row_sum);
      }
    } else {
      T_i.push_back(i + 1);
      T_j.push_back(i + 1);
      T_x.push_back(1.0);
    }
  }

  return List::create(
    _["T_i"] = T_i,
    _["T_j"] = T_j,
    _["T_x"] = T_x,
    _["n"] = n
  );
}

// [[Rcpp::export]]
NumericVector palantir_row_entropy_cpp(NumericMatrix probabilities)
{
  const int n_rows = probabilities.nrow();
  const int n_cols = probabilities.ncol();
  const double* p_ptr = REAL(probabilities);
  std::vector<int> selected(n_rows, 0);
  std::vector<unsigned char> missing_selected(n_rows, 0);
  std::vector<double> entropy(n_rows, 0.0);
  for (int j = 0; j < n_cols; ++j) {
    const double* col = p_ptr + static_cast<std::size_t>(j) * n_rows;
    for (int i = 0; i < n_rows; ++i) {
      const double probability = col[i];
      if (R_IsNA(probability) || R_IsNaN(probability)) {
        ++selected[i];
        missing_selected[i] = 1;
      } else if (probability > 0.0) {
        ++selected[i];
        entropy[i] += probability * std::log(probability);
      }
    }
  }
  NumericVector out(n_rows);
  double* out_ptr = REAL(out);
  for (int i = 0; i < n_rows; ++i) {
    if (selected[i] < 2) {
      out_ptr[i] = 0.0;
    } else if (missing_selected[i]) {
      out_ptr[i] = NA_REAL;
    } else {
      out_ptr[i] = -entropy[i];
    }
  }
  return out;
}
