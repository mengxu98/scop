#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "numeric_utils.h"
#include "thread_utils.h"
#include <R_ext/Random.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct SpatialCsrGraph {
  int n_spots = 0;
  int n_edges = 0;
  std::vector<int> adj_ptr;
  std::vector<int> adj_to;
  std::vector<int> deg_out;
  std::vector<int> deg_in;
  std::vector<int64_t> deg_sum;

  void build(int n_spots_, const int* edge_from, const int* edge_to, int n_edges_) {
    n_spots = n_spots_;
    n_edges = n_edges_;
    adj_ptr.assign(static_cast<std::size_t>(n_spots) + 1, 0);
    deg_out.assign(n_spots, 0);
    deg_in.assign(n_spots, 0);
    deg_sum.assign(n_spots, 0);
    for (int e = 0; e < n_edges; ++e) {
      const int u = edge_from[e];
      const int v = edge_to[e];
      ++adj_ptr[static_cast<std::size_t>(u) + 1];
      ++deg_out[u];
      ++deg_in[v];
    }
    for (int u = 0; u < n_spots; ++u) {
      adj_ptr[static_cast<std::size_t>(u) + 1] += adj_ptr[u];
      deg_sum[u] = static_cast<int64_t>(deg_out[u]) + static_cast<int64_t>(deg_in[u]);
    }
    adj_to.resize(n_edges);
    std::vector<int> cursor(adj_ptr.begin(), adj_ptr.begin() + n_spots);
    for (int e = 0; e < n_edges; ++e) {
      adj_to[cursor[edge_from[e]]++] = edge_to[e];
    }
  }
};

// Exact O(s_g * k) sparse Moran's I / Geary's C scorer for finite sparse genes with n_permutations == 0.
// Returns true if scored cleanly via the sparse fast path; false to fall back to dense score_row.
inline bool score_sparse_csr_row(
    const double* row_vals,
    const int* active_spots,
    int n_active,
    const SpatialCsrGraph& csr,
    int method,
    double& statistic,
    double& score,
    std::vector<int>& in_from_active,
    std::vector<int>& active_mark,
    int mark_stamp) {
  const int n_spots = csr.n_spots;
  const int n_edges = csr.n_edges;
  if (n_spots < 3 || n_edges == 0 || n_active == 0) {
    return true;
  }

  double sum = 0.0;
  for (int k = 0; k < n_active; ++k) {
    sum += row_vals[active_spots[k]];
  }
  double mean_extended = sum / static_cast<double>(n_spots);
  double mean_correction = -mean_extended * static_cast<double>(n_spots - n_active);
  for (int k = 0; k < n_active; ++k) {
    mean_correction += row_vals[active_spots[k]] - mean_extended;
  }
  mean_extended += mean_correction / static_cast<double>(n_spots);
  const double mean = mean_extended;

  double denominator = static_cast<double>(n_spots - n_active) * mean * mean;
  for (int k = 0; k < n_active; ++k) {
    const double centered = row_vals[active_spots[k]] - mean;
    denominator += centered * centered;
  }
  if (!std::isfinite(denominator) || denominator <= 0.0) {
    return true;
  }

  const int* adj_ptr = csr.adj_ptr.data();
  const int* adj_to = csr.adj_to.data();

  if (method == 1) {
    // Guard against offset cancellation when |mean| >> sd.
    if (mean * mean > 100.0 * (denominator / static_cast<double>(n_spots))) {
      return false;
    }
    const int64_t* deg_sum = csr.deg_sum.data();
    double sum_edge_prod = 0.0;
    double sum_deg_x = 0.0;
    for (int k = 0; k < n_active; ++k) {
      const int u = active_spots[k];
      const double xu = row_vals[u];
      sum_deg_x += static_cast<double>(deg_sum[u]) * xu;
      double nb_sum = 0.0;
      const int e0 = adj_ptr[u];
      const int e1 = adj_ptr[u + 1];
      for (int e = e0; e < e1; ++e) {
        nb_sum += row_vals[adj_to[e]];
      }
      sum_edge_prod += xu * nb_sum;
    }
    const double numerator = sum_edge_prod - mean * sum_deg_x +
      static_cast<double>(n_edges) * mean * mean;
    const double stat_val = static_cast<double>(n_spots) /
      static_cast<double>(n_edges) * numerator / denominator;
    if (!std::isfinite(numerator) || !std::isfinite(stat_val)) {
      return false;
    }
    statistic = stat_val;
    score = stat_val;
    return true;
  } else {
    // Cancellation-free Geary's C: sum of non-negative squared differences.
    const int* deg_in = csr.deg_in.data();
    double numerator = 0.0;
    for (int k = 0; k < n_active; ++k) {
      const int u = active_spots[k];
      const double xu = row_vals[u];
      const int e0 = adj_ptr[u];
      const int e1 = adj_ptr[u + 1];
      for (int e = e0; e < e1; ++e) {
        const int v = adj_to[e];
        const double diff = xu - row_vals[v];
        numerator += diff * diff;
        if (active_mark[v] == mark_stamp) {
          ++in_from_active[v];
        }
      }
    }
    for (int k = 0; k < n_active; ++k) {
      const int u = active_spots[k];
      const int zero_in = deg_in[u] - in_from_active[u];
      in_from_active[u] = 0;
      if (zero_in > 0) {
        const double xu = row_vals[u];
        numerator += static_cast<double>(zero_in) * xu * xu;
      }
    }
    const double stat_val = static_cast<double>(n_spots - 1) /
      (2.0 * static_cast<double>(n_edges)) * numerator / denominator;
    if (!std::isfinite(numerator) || !std::isfinite(stat_val)) {
      return false;
    }
    statistic = stat_val;
    score = 1.0 - stat_val;
    return true;
  }
}

template<bool CacheMoran = false, bool KnownFinite = false>
inline void score_row(
    const double* values,
    int n_values,
    const int* edge_from,
    const int* edge_to,
    int n_edges,
    int method,
    double& statistic,
    double& score,
    double* centered_values = nullptr,
    const SpatialCsrGraph* csr = nullptr) {
  int n_finite = 0;
  double sum = 0.0;
  for (int j = 0; j < n_values; ++j) {
    if (KnownFinite || std::isfinite(values[j])) {
      ++n_finite;
      sum += values[j];
    }
  }
  if (n_finite < 3) {
    return;
  }

  double mean_extended = sum / static_cast<double>(n_finite);
  double mean_correction = 0.0;
  for (int j = 0; j < n_values; ++j) {
    if (KnownFinite || std::isfinite(values[j])) {
      mean_correction += values[j] - mean_extended;
    }
  }
  mean_extended += mean_correction / static_cast<double>(n_finite);
  const double mean = mean_extended;
  double denominator_sum = 0.0;
  for (int j = 0; j < n_values; ++j) {
    if (KnownFinite || std::isfinite(values[j])) {
      const double centered = values[j] - mean;
      denominator_sum += centered * centered;
      if (CacheMoran) {
        centered_values[j] = centered;
      }
    }
  }
  const double denominator = denominator_sum;
  if (!std::isfinite(denominator) || denominator <= 0.0) {
    return;
  }

  int finite_edges = KnownFinite ? n_edges : 0;
  double numerator_sum = 0.0;
  if (csr != nullptr && n_finite == n_values) {
    finite_edges = n_edges;
    const int* adj_ptr = csr->adj_ptr.data();
    const int* adj_to = csr->adj_to.data();
    if (CacheMoran) {
      for (int u = 0; u < n_values; ++u) {
        const double cu = centered_values[u];
        double nb = 0.0;
        for (int e = adj_ptr[u]; e < adj_ptr[u + 1]; ++e) {
          nb += centered_values[adj_to[e]];
        }
        numerator_sum += cu * nb;
      }
    } else if (method == 1) {
      for (int u = 0; u < n_values; ++u) {
        const double cu = values[u] - mean;
        double nb = 0.0;
        for (int e = adj_ptr[u]; e < adj_ptr[u + 1]; ++e) {
          nb += values[adj_to[e]] - mean;
        }
        numerator_sum += cu * nb;
      }
    } else {
      for (int u = 0; u < n_values; ++u) {
        const double xu = values[u];
        for (int e = adj_ptr[u]; e < adj_ptr[u + 1]; ++e) {
          const double diff = xu - values[adj_to[e]];
          numerator_sum += diff * diff;
        }
      }
    }
  } else if (CacheMoran && n_finite == n_values) {
    finite_edges = n_edges;
    for (int edge = 0; edge < n_edges; ++edge) {
      numerator_sum += centered_values[edge_from[edge]] * centered_values[edge_to[edge]];
    }
  } else {
    for (int edge = 0; edge < n_edges; ++edge) {
      const double from_value = values[edge_from[edge]];
      const double to_value = values[edge_to[edge]];
      if (!KnownFinite) {
        if (!std::isfinite(from_value) || !std::isfinite(to_value)) {
          continue;
        }
        ++finite_edges;
      }
      if (CacheMoran) {
        numerator_sum += centered_values[edge_from[edge]] * centered_values[edge_to[edge]];
      } else if (method == 1) {
        numerator_sum += (from_value - mean) * (to_value - mean);
      } else {
        const double difference = from_value - to_value;
        numerator_sum += difference * difference;
      }
    }
  }
  if (finite_edges == 0) {
    return;
  }

  const double numerator = numerator_sum;
  if (method == 1) {
    statistic = static_cast<double>(n_finite) /
      static_cast<double>(finite_edges) * numerator / denominator;
    score = statistic;
  } else {
    statistic = static_cast<double>(n_finite - 1) /
      (2.0 * static_cast<double>(finite_edges)) * numerator / denominator;
    score = 1.0 - statistic;
  }
}

inline void score_row_with_permutations(
    const double* values,
    int n_values,
    const int* edge_from,
    const int* edge_to,
    int n_edges,
    int method,
    int n_permutations,
    double& statistic,
    double& score,
    double& p_value,
    std::vector<double>& pool,
    std::vector<double>& permuted,
    int initial_mask,
    const SpatialCsrGraph* csr = nullptr) {
  if (method == 1 && n_permutations == 0 && n_edges >= n_values) {
    pool.resize(n_values);
    score_row<true>(
      values, n_values, edge_from, edge_to, n_edges, method, statistic, score, pool.data(), csr
    );
  } else {
    score_row(values, n_values, edge_from, edge_to, n_edges, method, statistic, score, nullptr, csr);
  }
  if (n_permutations <= 0 || !std::isfinite(statistic)) {
    return;
  }

  const bool all_finite = std::all_of(
    values, values + n_values, [](double value) { return std::isfinite(value); }
  );
  // Precompute permutation-invariant mean & denominator when all values are finite,
  // preserving identical multiply/divide order to observed score_row for exact tie handling.
  double perm_denom = 0.0;
  std::vector<double> base_src;
  if (all_finite && n_values >= 3 && n_edges > 0) {
    double sum = 0.0;
    for (int j = 0; j < n_values; ++j) sum += values[j];
    double mean_ext = sum / static_cast<double>(n_values);
    double corr = 0.0;
    for (int j = 0; j < n_values; ++j) corr += values[j] - mean_ext;
    mean_ext += corr / static_cast<double>(n_values);
    double denom = 0.0;
    base_src.resize(n_values);
    for (int j = 0; j < n_values; ++j) {
      const double c = values[j] - mean_ext;
      denom += c * c;
      base_src[j] = (method == 1) ? c : values[j];
    }
    if (std::isfinite(denom) && denom > 0.0) {
      perm_denom = denom;
    }
  }
  const bool fast_perm = all_finite && perm_denom > 0.0 && csr != nullptr;
  const double* src_ptr = fast_perm ? base_src.data() : values;

  int valid = 0;
  int extreme = 0;
  pool.resize(n_values);
  permuted.resize(n_values);
  const int* adj_ptr = csr != nullptr ? csr->adj_ptr.data() : nullptr;
  const int* adj_to = csr != nullptr ? csr->adj_to.data() : nullptr;

  for (int permutation = 0; permutation < n_permutations; ++permutation) {
    std::copy(src_ptr, src_ptr + n_values, pool.begin());
    int remaining = n_values;
    int mask = initial_mask;
    for (int position = 0; position < n_values; ++position) {
      int selected;
      if (mask < 0) {
        selected = static_cast<int>(R_unif_index(static_cast<double>(remaining)));
      } else {
        if (remaining - 1 <= (mask >> 1)) mask >>= 1;
        do {
          unsigned int bits = mask >= 65535
            ? static_cast<unsigned int>(unif_rand() * 65536.0) << 16 : 0u;
          bits += static_cast<unsigned int>(unif_rand() * 65536.0);
          selected = bits & static_cast<unsigned int>(mask);
        } while (selected >= remaining);
      }
      permuted[position] = pool[selected];
      pool[selected] = pool[remaining - 1];
      --remaining;
    }
    double permutation_statistic = NA_REAL;
    double permutation_score = NA_REAL;
    if (fast_perm) {
      double num = 0.0;
      const double* pv = permuted.data();
      if (method == 1) {
        for (int u = 0; u < n_values; ++u) {
          const double cu = pv[u];
          double nb = 0.0;
          for (int e = adj_ptr[u]; e < adj_ptr[u + 1]; ++e) {
            nb += pv[adj_to[e]];
          }
          num += cu * nb;
        }
        permutation_statistic = static_cast<double>(n_values) /
          static_cast<double>(n_edges) * num / perm_denom;
      } else {
        for (int u = 0; u < n_values; ++u) {
          const double xu = pv[u];
          for (int e = adj_ptr[u]; e < adj_ptr[u + 1]; ++e) {
            const double diff = xu - pv[adj_to[e]];
            num += diff * diff;
          }
        }
        permutation_statistic = static_cast<double>(n_values - 1) /
          (2.0 * static_cast<double>(n_edges)) * num / perm_denom;
      }
    } else if (method == 1) {
      score_row<true>(
        permuted.data(), n_values, edge_from, edge_to, n_edges, method,
        permutation_statistic, permutation_score, pool.data(), csr
      );
    } else {
      score_row(
        permuted.data(),
        n_values,
        edge_from,
        edge_to,
        n_edges,
        method,
        permutation_statistic,
        permutation_score,
        nullptr,
        csr
      );
    }
    if (!std::isfinite(permutation_statistic)) {
      continue;
    }
    ++valid;
    if (
      (method == 1 && permutation_statistic >= statistic) ||
      (method == 2 && permutation_statistic <= statistic)
    ) {
      ++extreme;
    }
  }
  if (valid > 0) {
    p_value = static_cast<double>(extreme + 1) /
      static_cast<double>(valid + 1);
  }
}

}

// [[Rcpp::export]]
Rcpp::List spatial_variable_score_cpp(
    SEXP expr,
    Rcpp::IntegerVector edge_from,
    Rcpp::IntegerVector edge_to,
    int method,
    int n_permutations = 0,
    int n_threads = 0) {
  if (edge_from.size() != edge_to.size()) {
    thisutils::log_message("`edge_from` and `edge_to` must have the same length.", "error");
  }
  if (method != 1 && method != 2) {
    thisutils::log_message("`method` must be 1 (Moran) or 2 (Geary).", "error");
  }
  if (n_permutations < 0) {
    thisutils::log_message("`n_permutations` must be non-negative.", "error");
  }

  const bool is_sparse = Rf_inherits(expr, "dgCMatrix");
  const bool is_dense = Rf_isMatrix(expr) && TYPEOF(expr) == REALSXP;
  if (!is_sparse && !is_dense) {
    thisutils::log_message("`expr` must be a numeric matrix or a `dgCMatrix`.", "error");
  }

  int n_features = 0;
  int n_spots = 0;
  if (is_sparse) {
    Rcpp::S4 sparse(expr);
    Rcpp::IntegerVector dimensions = sparse.slot("Dim");
    n_features = dimensions[0];
    n_spots = dimensions[1];
  } else {
    Rcpp::NumericMatrix dense(expr);
    n_features = dense.nrow();
    n_spots = dense.ncol();
  }

  const int n_edges = edge_from.size();
  for (int edge = 0; edge < n_edges; ++edge) {
    if (edge_from[edge] < 0 || edge_from[edge] >= n_spots ||
        edge_to[edge] < 0 || edge_to[edge] >= n_spots) {
      thisutils::log_message("Edge indices are outside the expression matrix columns.", "error");
    }
  }

  Rcpp::NumericVector statistic(n_features, NA_REAL);
  Rcpp::NumericVector score(n_features, NA_REAL);
  Rcpp::NumericVector p_value(n_features, NA_REAL);
  double* statistic_ptr = statistic.begin();
  double* score_ptr = score.begin();
  double* p_value_ptr = p_value.begin();
  const int* edge_from_ptr = edge_from.begin();
  const int* edge_to_ptr = edge_to.begin();
  const int threads = omp_thread_count(n_threads, n_features);
  (void)threads;
  int initial_mask = -1;
  if (n_permutations > 0 && n_spots > 0 && R_sample_kind() == REJECTION) {
    unsigned int mask = 0;
    while (mask < static_cast<unsigned int>(n_spots - 1)) mask = (mask << 1) | 1u;
    initial_mask = static_cast<int>(mask);
  }


  SpatialCsrGraph csr;
  const SpatialCsrGraph* csr_ptr = nullptr;
  if (n_spots >= 3 && n_edges > 0) {
    csr.build(n_spots, edge_from_ptr, edge_to_ptr, n_edges);
    csr_ptr = &csr;
  }

  if (!is_sparse) {
    Rcpp::NumericMatrix dense(expr);
    const double* dense_ptr = dense.begin();

#ifdef _OPENMP
#pragma omp parallel if(n_permutations == 0) num_threads(threads)
#endif
    {
      std::vector<double> row(n_spots);
      std::vector<double> pool;
      std::vector<double> permuted;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int feature = 0; feature < n_features; ++feature) {
        for (int spot = 0; spot < n_spots; ++spot) {
          row[spot] = dense_ptr[feature + n_features * spot];
        }
        score_row_with_permutations(
          row.data(),
          n_spots,
          edge_from_ptr,
          edge_to_ptr,
          n_edges,
          method,
          n_permutations,
          statistic_ptr[feature],
          score_ptr[feature],
          p_value_ptr[feature],
          pool,
          permuted,
          initial_mask,
          csr_ptr
        );
      }
    }
  } else {
    Rcpp::S4 sparse(expr);
    Rcpp::IntegerVector column_ptr = sparse.slot("p");
    Rcpp::IntegerVector row_index = sparse.slot("i");
    Rcpp::NumericVector sparse_value = sparse.slot("x");
    const int nnz = sparse_value.size();

    std::vector<int> row_ptr(n_features + 1, 0);
    for (int index = 0; index < nnz; ++index) {
      ++row_ptr[row_index[index] + 1];
    }
    for (int feature = 0; feature < n_features; ++feature) {
      row_ptr[feature + 1] += row_ptr[feature];
    }

    std::vector<int> cursor(row_ptr);
    std::vector<int> spot_index(nnz);
    std::vector<double> values(nnz);
    for (int spot = 0; spot < n_spots; ++spot) {
      for (int index = column_ptr[spot]; index < column_ptr[spot + 1]; ++index) {
        const int feature = row_index[index];
        const int destination = cursor[feature]++;
        spot_index[destination] = spot;
        values[destination] = sparse_value[index];
      }
    }

    const int sparse_cutoff = n_spots / 4;
#ifdef _OPENMP
#pragma omp parallel if(n_permutations == 0) num_threads(threads)
#endif
    {
      std::vector<double> row(n_spots, 0.0);
      std::vector<double> pool;
      std::vector<double> permuted;
      std::vector<int> active_spots;
      std::vector<int> active_mark(n_spots, 0);
      std::vector<int> in_from_active(n_spots, 0);
      int mark_stamp = 0;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int feature = 0; feature < n_features; ++feature) {
        const int row_start = row_ptr[feature];
        const int row_end = row_ptr[feature + 1];
        const int row_nnz = row_end - row_start;
        bool scored_sparse = false;

        if (n_permutations == 0 && csr_ptr != nullptr && row_nnz > 0 && row_nnz <= sparse_cutoff) {
          if (++mark_stamp == 0) {
            std::fill(active_mark.begin(), active_mark.end(), 0);
            mark_stamp = 1;
          }
          active_spots.clear();
          bool all_finite = true;
          for (int index = row_start; index < row_end; ++index) {
            const int sp = spot_index[index];
            const double val = values[index];
            if (!std::isfinite(val)) {
              all_finite = false;
            }
            if (active_mark[sp] != mark_stamp) {
              active_mark[sp] = mark_stamp;
              active_spots.push_back(sp);
            }
            row[sp] += val;
          }
          if (all_finite) {
            scored_sparse = score_sparse_csr_row(
              row.data(),
              active_spots.data(),
              static_cast<int>(active_spots.size()),
              *csr_ptr,
              method,
              statistic_ptr[feature],
              score_ptr[feature],
              in_from_active,
              active_mark,
              mark_stamp
            );
          }
          if (!scored_sparse) {
            score_row_with_permutations(
              row.data(),
              n_spots,
              edge_from_ptr,
              edge_to_ptr,
              n_edges,
              method,
              n_permutations,
              statistic_ptr[feature],
              score_ptr[feature],
              p_value_ptr[feature],
              pool,
              permuted,
              initial_mask,
              csr_ptr
            );
          }
          for (int sp : active_spots) {
            row[sp] = 0.0;
          }
        } else {
          for (int index = row_start; index < row_end; ++index) {
            row[spot_index[index]] += values[index];
          }
          score_row_with_permutations(
            row.data(),
            n_spots,
            edge_from_ptr,
            edge_to_ptr,
            n_edges,
            method,
            n_permutations,
            statistic_ptr[feature],
            score_ptr[feature],
            p_value_ptr[feature],
            pool,
            permuted,
            initial_mask,
            csr_ptr
          );
          for (int index = row_start; index < row_end; ++index) {
            row[spot_index[index]] = 0.0;
          }
        }
      }
    }
  }

  return Rcpp::List::create(
    Rcpp::_["statistic"] = statistic,
    Rcpp::_["score"] = score,
    Rcpp::_["p_value"] = p_value
  );
}

// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector spatial_variable_expressed_spots_cpp(
    const Rcpp::IntegerVector& row_index,
    const Rcpp::NumericVector& values,
    int n_features) {
  if (n_features < 0 || row_index.size() != values.size()) {
    thisutils::log_message("Sparse detection indices and values do not match.", "error");
  }
  Rcpp::IntegerVector count(n_features);
  for (R_xlen_t i = 0; i < values.size(); ++i) {
    const int r = row_index[i];
    if (r < 0 || r >= n_features) {
      thisutils::log_message("Sparse feature index is outside the expression matrix rows.", "error");
    }
    const double value = values[i];
    if (std::isfinite(value) && value != 0.0) ++count[r];
  }
  return count;
}
