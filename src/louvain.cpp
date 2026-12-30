#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

using namespace Rcpp;

namespace {

struct LouvainGraph {
  int n = 0;
  std::vector<int> head;
  std::vector<int> to;
  std::vector<double> w;
  std::vector<double> self_w;
  std::vector<double> deg;
  double two_m = 0.0;
};

static double compute_modularity(const LouvainGraph& g,
                                 const std::vector<int>& comm,
                                 double gamma) {
  if (g.two_m <= 0.0) return 0.0;
  int max_c = 0;
  for (int c : comm) if (c > max_c) max_c = c;
  std::vector<double> tot_deg(max_c + 1, 0.0);
  double internal = 0.0;
  for (int u = 0; u < g.n; ++u) {
    const int cu = comm[u];
    tot_deg[cu] += g.deg[u];
    internal += g.self_w[u];
    for (int e = g.head[u]; e < g.head[u + 1]; ++e) {
      if (comm[g.to[e]] == cu) {
        internal += g.w[e];
      }
    }
  }
  double sq_sum = 0.0;
  for (double kd : tot_deg) sq_sum += kd * kd;
  return (internal - gamma * sq_sum / g.two_m) / g.two_m;
}

static double compute_modularity_coarse(const LouvainGraph& cg, double gamma) {
  if (cg.two_m <= 0.0) return 0.0;
  double internal = 0.0;
  double sq_sum = 0.0;
  for (int c = 0; c < cg.n; ++c) {
    internal += cg.self_w[c];
    sq_sum += cg.deg[c] * cg.deg[c];
  }
  return (internal - gamma * sq_sum / cg.two_m) / cg.two_m;
}

static bool louvain_local_move(const LouvainGraph& g,
                               std::vector<int>& comm,
                               int n_comm_cur,
                               double gamma,
                               std::mt19937_64& rng,
                               std::vector<int>& order,
                               std::vector<int>& queue,
                               std::vector<unsigned char>& in_queue,
                               std::vector<double>& tot_deg,
                               std::vector<double>& comm_w,
                               std::vector<int>& touched) {
  const int n = g.n;
  const int c_cap = std::max(n_comm_cur, 1);
  const double inv_2m = 1.0 / g.two_m;
  const double gamma_inv_2m = gamma * inv_2m;

  tot_deg.assign(c_cap, 0.0);
  for (int u = 0; u < n; ++u) {
    tot_deg[comm[u]] += g.deg[u];
  }

  order.resize(n);
  std::iota(order.begin(), order.end(), 0);
  for (int i = n; i > 1; --i) {
    const auto bound = static_cast<uint64_t>(i);
    const uint64_t threshold = (uint64_t{0} - bound) % bound;
    uint64_t draw;
    do {
      draw = rng();
    } while (draw < threshold);
    std::swap(order[i - 1], order[draw % bound]);
  }

  // Fixed-size circular ring buffer of capacity n (zero reallocations)
  queue.resize(n);
  in_queue.assign(n, 1);
  for (int i = 0; i < n; ++i) queue[i] = order[i];
  int q_head = 0;
  int q_tail = 0;
  int q_count = n;

  comm_w.assign(c_cap, 0.0);
  bool any_moved = false;
  // Bound move count to guarantee termination even if called on an asymmetric graph
  const std::size_t max_moves = std::max<std::size_t>(100000u, static_cast<std::size_t>(n) * 50u);
  std::size_t moves = 0;

  while (q_count > 0 && moves < max_moves) {
    const int u = queue[q_head];
    if (++q_head == n) q_head = 0;
    --q_count;
    in_queue[u] = 0;
    const int cur_c = comm[u];
    const double ku = g.deg[u];
    const int e0 = g.head[u];
    const int e1 = g.head[u + 1];
    if (e0 == e1) continue;

    touched.clear();
    comm_w[cur_c] = 0.0;
    touched.push_back(cur_c);
    for (int e = e0; e < e1; ++e) {
      const int c = comm[g.to[e]];
      if (comm_w[c] == 0.0 && c != cur_c) {
        touched.push_back(c);
      }
      comm_w[c] += g.w[e];
    }

    tot_deg[cur_c] -= ku;
    const double cur_gain = comm_w[cur_c] - ku * tot_deg[cur_c] * gamma_inv_2m;
    int best_c = cur_c;
    double best_gain = cur_gain;

    for (int c : touched) {
      if (c == cur_c) continue;
      const double gain = comm_w[c] - ku * tot_deg[c] * gamma_inv_2m;
      if (gain > best_gain + 1e-14) {
        best_gain = gain;
        best_c = c;
      }
    }

    for (int c : touched) comm_w[c] = 0.0;
    tot_deg[best_c] += ku;

    if (best_c != cur_c) {
      comm[u] = best_c;
      any_moved = true;
      ++moves;
      for (int e = e0; e < e1; ++e) {
        const int v = g.to[e];
        if (!in_queue[v] && comm[v] != best_c) {
          in_queue[v] = 1;
          queue[q_tail] = v;
          if (++q_tail == n) q_tail = 0;
          ++q_count;
        }
      }
    }
  }
  return any_moved;
}

static int renumber_communities(std::vector<int>& comm, std::vector<int>& remap) {
  int max_c = 0;
  for (int c : comm) if (c > max_c) max_c = c;
  remap.assign(max_c + 1, -1);
  int next_id = 0;
  for (int& c : comm) {
    if (remap[c] < 0) remap[c] = next_id++;
    c = remap[c];
  }
  return next_id;
}

struct AggScratch {
  std::vector<int> c_head;
  std::vector<int> c_nodes;
  std::vector<int> c_pos;
  std::vector<double> acc;
  std::vector<int> touched;
  std::vector<double> dense_w;
  std::vector<std::vector<int>> dense_order;
};

static void aggregate_graph_into(const LouvainGraph& g,
                                 const std::vector<int>& comm,
                                 int n_comm,
                                 LouvainGraph& cg,
                                 AggScratch& sc) {
  cg.n = n_comm;
  cg.two_m = g.two_m;
  cg.self_w.assign(n_comm, 0.0);
  cg.deg.assign(n_comm, 0.0);
  cg.head.assign(n_comm + 1, 0);
  cg.to.clear();
  cg.w.clear();

  // Sequential dense L1/L2 aggregation for compact coarse graphs, preserving exact
  // first-visit neighbor order per community (bit-exact to sparse gather).
  if (n_comm <= 512) {
    const std::size_t mat_sz = static_cast<std::size_t>(n_comm) * static_cast<std::size_t>(n_comm);
    sc.dense_w.assign(mat_sz, 0.0);
    if (static_cast<int>(sc.dense_order.size()) < n_comm) {
      sc.dense_order.resize(n_comm);
    }
    for (int c = 0; c < n_comm; ++c) sc.dense_order[c].clear();
    double* dw = sc.dense_w.data();
    for (int u = 0; u < g.n; ++u) {
      const int cu = comm[u];
      cg.deg[cu] += g.deg[u];
      cg.self_w[cu] += g.self_w[u];
      double* row = dw + static_cast<std::size_t>(cu) * n_comm;
      auto& ord = sc.dense_order[cu];
      for (int e = g.head[u]; e < g.head[u + 1]; ++e) {
        const int cv = comm[g.to[e]];
        if (cv == cu) {
          cg.self_w[cu] += g.w[e];
        } else {
          if (row[cv] == 0.0) ord.push_back(cv);
          row[cv] += g.w[e];
        }
      }
    }
    for (int c = 0; c < n_comm; ++c) {
      const double* row = dw + static_cast<std::size_t>(c) * n_comm;
      for (int cv : sc.dense_order[c]) {
        cg.to.push_back(cv);
        cg.w.push_back(row[cv]);
      }
      cg.head[c + 1] = static_cast<int>(cg.to.size());
    }
    return;
  }

  sc.c_head.assign(n_comm + 1, 0);
  for (int u = 0; u < g.n; ++u) {
    ++sc.c_head[comm[u] + 1];
    cg.deg[comm[u]] += g.deg[u];
  }
  for (int c = 0; c < n_comm; ++c) sc.c_head[c + 1] += sc.c_head[c];
  sc.c_nodes.resize(g.n);
  sc.c_pos.assign(sc.c_head.begin(), sc.c_head.begin() + n_comm);
  for (int u = 0; u < g.n; ++u) sc.c_nodes[sc.c_pos[comm[u]]++] = u;

  sc.acc.assign(n_comm, 0.0);
  sc.touched.clear();

  for (int c = 0; c < n_comm; ++c) {
    sc.touched.clear();
    double sw = 0.0;
    for (int idx = sc.c_head[c]; idx < sc.c_head[c + 1]; ++idx) {
      const int u = sc.c_nodes[idx];
      sw += g.self_w[u];
      for (int e = g.head[u]; e < g.head[u + 1]; ++e) {
        const int cv = comm[g.to[e]];
        if (cv == c) {
          sw += g.w[e];
        } else {
          if (sc.acc[cv] == 0.0) sc.touched.push_back(cv);
          sc.acc[cv] += g.w[e];
        }
      }
    }
    cg.self_w[c] = sw;
    for (int cv : sc.touched) {
      cg.to.push_back(cv);
      cg.w.push_back(sc.acc[cv]);
      sc.acc[cv] = 0.0;
    }
    cg.head[c + 1] = static_cast<int>(cg.to.size());
  }
}

} // namespace

// Zero-copy CSR multi-start Louvain clustering with Traag active-node queue + C++ GroupSingletons.
// [[Rcpp::export]]
List louvain_csr_cpp(const S4& snn,
                     double resolution = 0.8,
                     int n_start = 10,
                     int n_iter = 10,
                     int random_seed = 0,
                     bool group_singletons = true) {
  IntegerVector dims = snn.slot("Dim");
  const int n = dims[0];
  if (n < 1 || dims[1] != n) {
    thisutils::log_message("louvain_csr_cpp: SNN matrix must be square", "error");
  }
  IntegerVector p_vec = snn.slot("p");
  IntegerVector i_vec = snn.slot("i");
  NumericVector x_vec = snn.slot("x");
  const int* pp = INTEGER(p_vec);
  const int* ip = INTEGER(i_vec);
  const double* xp = REAL(x_vec);

  // Build undirected CSR excluding self-loops (matching Seurat's RunModularityClustering)
  LouvainGraph base;
  base.n = n;
  base.head.assign(n + 1, 0);
  base.self_w.assign(n, 0.0);
  base.deg.assign(n, 0.0);

  // Count strict off-diagonal entries per column (SNN is symmetric)
  for (int col = 0; col < n; ++col) {
    int cnt = 0;
    for (int pos = pp[col]; pos < pp[col + 1]; ++pos) {
      if (ip[pos] != col && xp[pos] > 0.0) ++cnt;
    }
    base.head[col + 1] = base.head[col] + cnt;
  }
  base.to.resize(base.head[n]);
  base.w.resize(base.head[n]);
  double total_w = 0.0;
  for (int col = 0; col < n; ++col) {
    int dst = base.head[col];
    double d_sum = 0.0;
    for (int pos = pp[col]; pos < pp[col + 1]; ++pos) {
      const int row = ip[pos];
      const double val = xp[pos];
      if (row != col && val > 0.0) {
        base.to[dst] = row;
        base.w[dst] = val;
        d_sum += val;
        ++dst;
      }
    }
    base.deg[col] = d_sum;
    total_w += d_sum;
  }
  base.two_m = total_w;

  if (total_w <= 0.0) {
    IntegerVector zero_clusters(n, 0);
    return List::create(_["clusters"] = zero_clusters, _["modularity"] = 0.0);
  }

  std::vector<int> best_comm(n, 0);
  double best_Q = -1e100;

  std::vector<int> order, queue, touched, remap;
  std::vector<unsigned char> in_queue;
  std::vector<double> tot_deg, comm_w;
  LouvainGraph coarse_a, coarse_b;
  AggScratch agg_scratch;
  std::vector<int> global_comm(n);
  std::vector<int> level_comm;

  for (int start = 0; start < n_start; ++start) {
    std::mt19937_64 rng(static_cast<uint64_t>(random_seed) * 6364136223846793005ULL +
                        static_cast<uint64_t>(start) + 1ULL);
    std::iota(global_comm.begin(), global_comm.end(), 0);
    int global_n_comm = n;
    double cur_Q = -1e100;

    for (int iter = 0; iter < n_iter; ++iter) {
      // Multilevel Louvain starting on the fine base graph from current global_comm
      const LouvainGraph* g_ptr = &base;
      LouvainGraph* cur_coarse = &coarse_a;
      LouvainGraph* next_coarse = &coarse_b;
      level_comm = global_comm;
      int cur_n_comm = global_n_comm;
      bool on_base = true;
      bool has_coarse_q = false;

      bool any_level_moved = false;
      while (true) {
        const bool moved = louvain_local_move(
          *g_ptr, level_comm, cur_n_comm, resolution, rng,
          order, queue, in_queue, tot_deg, comm_w, touched
        );
        if (!moved) break;
        any_level_moved = true;
        const int n_c = renumber_communities(level_comm, remap);
        if (on_base) {
          global_comm = level_comm;
        } else {
          for (int u = 0; u < n; ++u) {
            global_comm[u] = level_comm[global_comm[u]];
          }
        }
        global_n_comm = n_c;
        if (n_c >= g_ptr->n) {
          has_coarse_q = false;
          break;
        }
        aggregate_graph_into(*g_ptr, level_comm, n_c, *next_coarse, agg_scratch);
        std::swap(cur_coarse, next_coarse);
        g_ptr = cur_coarse;
        on_base = false;
        has_coarse_q = true;
        level_comm.resize(n_c);
        std::iota(level_comm.begin(), level_comm.end(), 0);
        cur_n_comm = n_c;
      }
      if (!any_level_moved) {
        if (cur_Q < -1e99) {
          cur_Q = compute_modularity(base, global_comm, resolution);
        }
        break;
      }
      const double new_Q = has_coarse_q
        ? compute_modularity_coarse(*cur_coarse, resolution)
        : compute_modularity(base, global_comm, resolution);
      if (new_Q <= cur_Q + 1e-14) {
        cur_Q = new_Q;
        break;
      }
      cur_Q = new_Q;
    }

    if (cur_Q > best_Q) {
      best_Q = cur_Q;
      best_comm = global_comm;
    }
  }

  // Relabel in descending community size (0, 1, 2, ...) matching Seurat
  auto sort_by_size = [&](std::vector<int>& cvec) -> int {
    int nc = renumber_communities(cvec, remap);
    std::vector<int> sz(nc, 0);
    for (int c : cvec) ++sz[c];
    std::vector<int> perm(nc);
    std::iota(perm.begin(), perm.end(), 0);
    std::stable_sort(perm.begin(), perm.end(), [&](int a, int b) {
      return sz[a] > sz[b];
    });
    std::vector<int> inv(nc);
    for (int i = 0; i < nc; ++i) inv[perm[i]] = i;
    for (int& c : cvec) c = inv[c];
    return nc;
  };

  int n_comm = sort_by_size(best_comm);

  if (group_singletons && n_comm > 1) {
    std::vector<int> sz(n_comm, 0);
    for (int c : best_comm) ++sz[c];
    std::vector<double> conn_w(n_comm, 0.0);
    std::vector<int> conn_cnt(n_comm, 0);
    std::vector<int> seen_c;
    bool merged_any = false;
    for (int u = 0; u < n; ++u) {
      if (sz[best_comm[u]] != 1) continue;
      seen_c.clear();
      for (int e = base.head[u]; e < base.head[u + 1]; ++e) {
        const int cv = best_comm[base.to[e]];
        if (cv == best_comm[u]) continue;
        if (conn_cnt[cv] == 0) seen_c.push_back(cv);
        conn_w[cv] += base.w[e];
        ++conn_cnt[cv];
      }
      if (!seen_c.empty()) {
        int target_c = -1;
        double best_score = -1.0;
        for (int cv : seen_c) {
          // Match Seurat:::GroupSingletons average connectivity to cluster
          const double score = conn_w[cv] / static_cast<double>(sz[cv]);
          if (score > best_score) {
            best_score = score;
            target_c = cv;
          }
          conn_w[cv] = 0.0;
          conn_cnt[cv] = 0;
        }
        if (target_c >= 0) {
          --sz[best_comm[u]];
          best_comm[u] = target_c;
          ++sz[target_c];
          merged_any = true;
        }
      }
    }
    if (merged_any) {
      sort_by_size(best_comm);
      best_Q = compute_modularity(base, best_comm, resolution);
    }
  }

  IntegerVector out_clusters(best_comm.begin(), best_comm.end());
  return List::create(
    _["clusters"] = out_clusters,
    _["modularity"] = best_Q
  );
}
