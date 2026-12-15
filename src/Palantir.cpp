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

  std::vector<int> rows, cols;
  std::vector<double> vals;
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
    int n)
{
  int nnz = kernel_i.size();
  NumericVector row_sum(n, 0.0);
  for (int t = 0; t < nnz; ++t) {
    int i = kernel_i[t] - 1;
    row_sum[i] += kernel_x[t];
  }
  for (int i = 0; i < n; ++i)
    if (row_sum[i] < 1e-10) row_sum[i] = 1.0;

  std::vector<int> T_i, T_j;
  std::vector<double> T_x;
  for (int t = 0; t < nnz; ++t) {
    int i = kernel_i[t] - 1;
    double w = kernel_x[t] / row_sum[i];
    if (w > 1e-12) {
      T_i.push_back(i + 1);
      T_j.push_back(kernel_j[t]);
      T_x.push_back(w);
    }
  }

  NumericVector sqrt_inv_row(n);
  for (int i = 0; i < n; ++i)
    sqrt_inv_row[i] = 1.0 / std::sqrt(row_sum[i]);

  std::vector<int> L_i, L_j;
  std::vector<double> L_x;
  for (int t = 0; t < nnz; ++t) {
    int i = kernel_i[t] - 1, j = kernel_j[t] - 1;
    double w = kernel_x[t] * sqrt_inv_row[i] * sqrt_inv_row[j];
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
  struct Row {
    std::vector<PalantirEdge>::const_iterator first, last;
    auto begin() const { return first; }
    auto end() const { return last; }
  };
  std::vector<PalantirEdge> edges;
  std::vector<std::size_t> offsets;
  explicit PalantirAdjacency(const std::vector<std::vector<PalantirEdge>>& graph)
      : offsets(graph.size() + 1, 0) {
    for (std::size_t i = 0; i < graph.size(); ++i)
      offsets[i + 1] = offsets[i] + graph[i].size();
    edges.reserve(offsets.back());
    for (const auto& row : graph) edges.insert(edges.end(), row.begin(), row.end());
  }
  Row operator[](int i) const {
    return {edges.begin() + offsets[i], edges.begin() + offsets[i + 1]};
  }
};

template<class Adjacency>
static void dijkstra_graph(
    int n,
    const Adjacency& graph,
    int source,
    std::vector<double>& dist)
{
  using Entry = std::pair<double, int>;
  constexpr std::size_t arity = 4;
  dist.assign(n, std::numeric_limits<double>::infinity());
  dist[source] = 0.0;
  std::vector<int> pos(n, -1);
  std::vector<Entry> heap;
  heap.reserve(n);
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
    for (const auto edge : edges) {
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

  NumericMatrix D(n_wp, n);
  NumericMatrix W(n_wp, n);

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

  const PalantirAdjacency compact(graph);
  decltype(graph){}.swap(graph);
#ifdef _OPENMP
  const int threads = n_jobs > 0 ? n_jobs : 1;
#pragma omp parallel for num_threads(threads) schedule(dynamic)
#endif
  for (int s = 0; s < n_wp; ++s) {
    std::vector<double> distances;
    if (wp_offsets[s] != start_cell) {
      dijkstra_graph(n, compact, wp_offsets[s], distances);
    }
    const auto& row = wp_offsets[s] == start_cell ? reach_dists : distances;
    for (int i = 0; i < n; ++i) D(s, i) = row[i];
  }

  double d_mean = 0.0;
  const double d_count = static_cast<double>(n_wp) * static_cast<double>(n);
  for (int s = 0; s < n_wp; ++s)
    for (int i = 0; i < n; ++i)
      d_mean += D(s, i);
  d_mean /= d_count;
  double d_var = 0.0;
  for (int s = 0; s < n_wp; ++s) {
    for (int i = 0; i < n; ++i) {
      double diff = D(s, i) - d_mean;
      d_var += diff * diff;
    }
  }
  d_var /= d_count;
  double sdv = std::sqrt(d_var) * 1.06 * std::pow(d_count, -0.2);

  for (int i = 0; i < n; ++i) {
    double denom = 0.0;
    for (int s = 0; s < n_wp; ++s) {
      const double value = D(s, i);
      const double w = std::exp(-0.5 * value * value / (sdv * sdv));
      W(s, i) = w;
      denom += w;
    }
    if (denom > 0.0) {
      for (int s = 0; s < n_wp; ++s) W(s, i) /= denom;
    }
  }

  int start_row = -1;
  for (int w = 0; w < n_wp; ++w)
    if (wp_offsets[w] == start_cell) { start_row = w; break; }
  if (start_row < 0) {
    double min_d = 1e100;
    for (int w = 0; w < n_wp; ++w) {
      if (D(w, start_cell) < min_d) { min_d = D(w, start_cell); start_row = w; }
    }
  }

  NumericVector pseudotime(n);
  for (int i = 0; i < n; ++i) pseudotime[i] = D(start_row, i);

  bool converged = false;
  int iteration = 1;
  while (!converged && iteration < max_iterations) {
    NumericVector new_pt(n, 0.0);
    for (int i = 0; i < n; ++i) {
      double t_i = 0.0;
      for (int s = 0; s < n_wp; ++s) {
        double t_wp = pseudotime[wp_offsets[s]];
        double sign = (pseudotime[i] < t_wp) ? -1.0 : 1.0;
        if (s == start_row) {
          sign = 1.0;
          t_wp = 0.0;
        }
        double P_si = D(s, i) * sign + t_wp;
        t_i += P_si * W(s, i);
      }
      new_pt[i] = t_i;
    }

    double corr_num = 0.0, corr_den_x = 0.0, corr_den_y = 0.0;
    double mx = 0.0, my = 0.0;
    for (int i = 0; i < n; ++i) { mx += pseudotime[i]; my += new_pt[i]; }
    mx /= n; my /= n;
    for (int i = 0; i < n; ++i) {
      double dx = pseudotime[i] - mx;
      double dy = new_pt[i] - my;
      corr_num += dx * dy;
      corr_den_x += dx * dx;
      corr_den_y += dy * dy;
    }
    double corr = corr_num / (std::sqrt(corr_den_x) * std::sqrt(corr_den_y) + 1e-12);
    if (corr > 0.9999) converged = true;

    pseudotime = new_pt;
    ++iteration;
  }

  double pt_min = pseudotime[0], pt_max = pseudotime[0];
  for (int i = 0; i < n; ++i) {
    if (pseudotime[i] < pt_min) pt_min = pseudotime[i];
    if (pseudotime[i] > pt_max) pt_max = pseudotime[i];
  }
  double pt_range = pt_max - pt_min;
  if (pt_range > 0)
    for (int i = 0; i < n; ++i) pseudotime[i] = (pseudotime[i] - pt_min) / pt_range;

  return List::create(
    _["pseudotime"] = pseudotime,
    _["W"] = W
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
  for (int i = 0; i < n; ++i) {
    std::vector<double> row_dists(knn);
    for (int j = 0; j < knn; ++j) {
      row_dists[j] = knn_dist(i, j);
      if (!std::isfinite(row_dists[j])) row_dists[j] = 1e10;
    }
    std::nth_element(row_dists.begin(), row_dists.begin() + adaptive_k, row_dists.end());
    adaptive_std[i] = row_dists[adaptive_k];
    if (adaptive_std[i] < 1e-10) adaptive_std[i] = 1e-10;
  }

  std::vector<int> T_i, T_j;
  std::vector<double> T_x;

  for (int i = 0; i < n; ++i) {
    double pt_i = pseudotime[i];
    double cutoff = pt_i - adaptive_std[i];
    double row_sum = 0.0;

    std::vector<double> local_w;
    std::vector<int> local_j;

    for (int k_idx = 0; k_idx < knn; ++k_idx) {
      if (knn_idx(i, k_idx) == NA_INTEGER) continue;
      int j = knn_idx(i, k_idx) - 1;
      if (j < 0) continue;
      double dist_ij = knn_dist(i, k_idx);
      if (knn >= 6 && dist_ij == 0.0) continue;

      double pt_j = pseudotime[j];
      if (pt_j < cutoff) continue;

      double w = std::exp(-0.5 * dist_ij * dist_ij *
        (1.0 / (adaptive_std[i] * adaptive_std[i]) +
         1.0 / (adaptive_std[j] * adaptive_std[j])));
      local_w.push_back(w);
      local_j.push_back(j);
      row_sum += w;
    }

    if (row_sum > 0) {
      for (size_t t = 0; t < local_w.size(); ++t) {
        T_i.push_back(i + 1);
        T_j.push_back(local_j[t] + 1);
        T_x.push_back(local_w[t] / row_sum);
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
  NumericVector out(n_rows);
  for (int i = 0; i < n_rows; ++i) {
    int selected = 0;
    bool missing_selected = false;
    double entropy = 0.0;
    for (int j = 0; j < n_cols; ++j) {
      const double probability = probabilities(i, j);
      if (R_IsNA(probability) || R_IsNaN(probability)) {
        ++selected;
        missing_selected = true;
      } else if (probability > 0.0) {
        ++selected;
        entropy += probability * std::log(probability);
      }
    }
    if (selected < 2) {
      out[i] = 0.0;
    } else if (missing_selected) {
      out[i] = NA_REAL;
    } else {
      out[i] = -entropy;
    }
  }
  return out;
}
