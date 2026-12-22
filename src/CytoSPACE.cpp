// [[Rcpp::depends(RcppArmadillo, cli)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include <thisutils/cli_progress.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <set>
#include <vector>

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define CYTOSPACE_AVX2_MASK 1
#endif

using namespace Rcpp;

namespace {

#if defined(CYTOSPACE_AVX2_MASK)
__attribute__((target("avx2")))
void improving_spots(
    const long long* key, const int* weight, long long base,
    int words, std::uint64_t* mask) {
  const auto bb = _mm256_set1_epi64x(base);
  for (int w = 0; w < words; ++w) {
    std::uint64_t bits = 0;
    const int start = w * 64;
    for (unsigned offset = 0; offset < 64; offset += 4) {
      const int j = start + offset;
      const auto x = _mm_loadu_si128(reinterpret_cast<const __m128i*>(weight + j));
      const auto candidate = _mm256_add_epi64(bb, _mm256_cvtepi32_epi64(x));
      const auto before = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(key + j));
      const auto better = _mm256_cmpgt_epi64(before, candidate);
      bits |= static_cast<std::uint64_t>(_mm256_movemask_pd(_mm256_castsi256_pd(better))) << offset;
    }
    mask[w] = bits;
  }
}
#endif


long long assign_cells(
    const std::vector<int>& cost,
    IntegerVector capacities,
    std::vector<int>& matches,
    bool verbose) {
  const long long infinity = std::numeric_limits<long long>::max() / 4;
  const int n_cells = matches.size();
  const int n_spots = capacities.size();
  const int spot_start = n_cells + 1;
  const int sink = spot_start + n_spots;
  std::vector<long long> potential(sink + 1, 0), key(sink + 1);
  std::vector<int> previous(sink + 1);
  std::vector<std::set<int> > spot_cells(n_spots);
  using QueueNode = std::pair<long long, int>;
  std::vector<QueueNode> queue;
  queue.reserve(sink + 1);
  std::vector<int> where(sink + 1, -1);
  const auto push = [&](long long cost, int node) {
    int i = where[node];
    if (i < 0) {
      i = static_cast<int>(queue.size());
      queue.emplace_back(cost, node);
    }
    const QueueNode entry(cost, node);
    while (i > 0) {
      const int parent = (i - 1) / 2;
      if (!(entry < queue[parent])) break;
      queue[i] = queue[parent];
      where[queue[i].second] = i;
      i = parent;
    }
    queue[i] = entry;
    where[node] = i;
  };
  const auto pop = [&]() {
    const QueueNode entry = queue.front();
    const QueueNode last = queue.back();
    queue.pop_back();
    where[entry.second] = -1;
    if (!queue.empty()) {
      int i = 0;
      for (std::size_t child = 1; child < queue.size(); child = 2 * static_cast<std::size_t>(i) + 1) {
        if (child + 1 < queue.size() && queue[child + 1] < queue[child]) ++child;
        if (!(queue[child] < last)) break;
        queue[i] = queue[child];
        where[queue[i].second] = i;
        i = static_cast<int>(child);
      }
      queue[i] = last;
      where[last.second] = i;
    }
    return entry;
  };
  thisutils::cli_progress progress(
    n_cells, verbose, "Assign sampled reference cells to spatial spots"
  );
  std::vector<int> best_cell(n_spots, -1), best_cost(n_spots);
  std::vector<int> refresh;
  refresh.reserve(n_spots);
  std::vector<std::uint64_t> open_spots((n_spots + 63) / 64);
  const int remainder = n_spots % 64;
#if defined(CYTOSPACE_AVX2_MASK)
  const bool use_avx2 = n_spots >= 128 && __builtin_cpu_supports("avx2");
  std::vector<std::uint64_t> improving(n_spots / 64);
#endif
  long long total_cost = 0;
  for (int pushed = 0; pushed < n_cells; ++pushed) {
    if (thisutils::should_check_interrupt(pushed, n_cells, verbose)) {
      Rcpp::checkUserInterrupt();
    }
    progress.set(pushed);
    std::fill(key.begin(), key.end(), infinity);
    key[0] = 0;
    refresh.clear();
    std::fill(open_spots.begin(), open_spots.end(), UINT64_MAX);
    if (remainder != 0) open_spots.back() = (UINT64_C(1) << remainder) - 1;
    int n_open = n_spots;
    for (int spot = 0; spot < n_spots; ++spot) {
      if (best_cell[spot] < 0 || matches[best_cell[spot]] >= 0) {
        best_cost[spot] = std::numeric_limits<int>::max();
        refresh.push_back(spot);
      }
    }
    for (int cell = 0; cell < n_cells; ++cell) {
      if (matches[cell] >= 0) continue;
      key[cell + 1] = 0;
      previous[cell + 1] = 0;
      const int* weights = cost.data() + static_cast<std::size_t>(cell) * n_spots;
      for (int spot : refresh) {
        if (weights[spot] < best_cost[spot]) {
          best_cost[spot] = weights[spot];
          best_cell[spot] = cell;
        }
      }
    }
    for (int spot = 0; spot < n_spots; ++spot) {
      const int to = spot_start + spot;
      key[to] = best_cost[spot];
      previous[to] = best_cell[spot] + 1;
      push(key[to] - potential[to], to);
    }

    while (!queue.empty()) {
      const QueueNode current = pop();
      const int node = current.second;
      const long long base = current.first + potential[node];
      if (base != key[node]) continue;
      const auto relax = [&](int to, int weight) {
        const long long proposed = base + weight;
        if (proposed < key[to]) {
          key[to] = proposed;
          previous[to] = node;
          push(proposed - potential[to], to);
        }
      };
      if (node < spot_start) {
        const int cell = node - 1;
        const int matched = matches[cell];
        const int* weights = cost.data() + static_cast<std::size_t>(cell) * n_spots;
        if (n_open > n_spots / 2) {
          int spot = 0;
#if defined(CYTOSPACE_AVX2_MASK)
          if (use_avx2) {
            improving_spots(key.data() + spot_start, weights, base,
                            static_cast<int>(improving.size()), improving.data());
            for (std::size_t w = 0; w < improving.size(); ++w) {
              for (std::uint64_t bits = improving[w]; bits; bits &= bits - 1) {
                const int candidate = static_cast<int>(64 * w + __builtin_ctzll(bits));
                if (candidate != matched) relax(spot_start + candidate, weights[candidate]);
              }
            }
            spot = static_cast<int>(improving.size()) * 64;
          }
#endif
          for (; spot <= n_spots - 4; spot += 4) {
            const long long* distance = key.data() + spot_start + spot;
            const int* weight = weights + spot;
            unsigned mask = static_cast<unsigned>(base + weight[0] < distance[0]) |
              (static_cast<unsigned>(base + weight[1] < distance[1]) << 1U) |
              (static_cast<unsigned>(base + weight[2] < distance[2]) << 2U) |
              (static_cast<unsigned>(base + weight[3] < distance[3]) << 3U);
            for (; mask; mask &= mask - 1) {
              const int candidate = spot + __builtin_ctz(mask);
              if (candidate != matched) relax(spot_start + candidate, weights[candidate]);
            }
          }
          for (; spot < n_spots; ++spot) {
            if (spot != matched) relax(spot_start + spot, weights[spot]);
          }
        } else {
          for (std::size_t word = 0; word < open_spots.size(); ++word) {
            for (std::uint64_t mask = open_spots[word]; mask; mask &= mask - 1) {
              const int spot = static_cast<int>(64 * word + __builtin_ctzll(mask));
              if (spot != matched) relax(spot_start + spot, weights[spot]);
            }
          }
        }
      } else if (node < sink) {
        const int spot = node - spot_start;
        open_spots[spot / 64] &= ~(UINT64_C(1) << (spot % 64));
        --n_open;
        if (spot_cells[spot].size() < static_cast<std::size_t>(capacities[spot])) relax(sink, 0);
        for (int cell : spot_cells[spot]) {
          relax(cell + 1, -cost[static_cast<std::size_t>(cell) * n_spots + spot]);
        }
      } else {
        for (int spot = 0; spot < n_spots; ++spot) {
          if (!spot_cells[spot].empty()) relax(spot_start + spot, 0);
        }
      }
    }

    if (key[sink] == infinity) {
      thisutils::log_message("Unable to find a complete CytoSPACE assignment for the current target counts.", "error");
    }
    for (int node = 0; node <= sink; ++node) {
      if (key[node] != infinity) potential[node] = key[node];
    }
    for (int node = previous[sink]; node != 0;) {
      const int spot = node - spot_start;
      const int cell = previous[node] - 1;
      const int old = matches[cell];
      const int* weights = cost.data() + static_cast<std::size_t>(cell) * n_spots;
      total_cost += weights[spot];
      if (old >= 0) {
        spot_cells[old].erase(cell);
        total_cost -= weights[old];
      }
      matches[cell] = spot;
      spot_cells[spot].insert(cell);
      node = previous[cell + 1];
    }
  }
  progress.set(n_cells, true);
  return total_cost;
}

arma::mat normalize_log_cpm(const NumericMatrix& input) {
  arma::mat out(input.nrow(), input.ncol());
  for (int j = 0; j < input.ncol(); ++j) {
    for (int i = 0; i < input.nrow(); ++i) {
      out(i, j) = input(i, j);
    }
  }
  for (arma::uword j = 0; j < out.n_cols; ++j) {
    double total = arma::accu(out.col(j));
    if (!std::isfinite(total) || total <= 0.0) {
      out.col(j).zeros();
      continue;
    }
    out.col(j) = arma::log2((out.col(j) * (1000000.0 / total)) + 1.0);
    out.col(j).replace(arma::datum::nan, 0.0);
    out.col(j).replace(arma::datum::inf, 0.0);
  }
  return out;
}

void standardize_columns_inplace(arma::mat& x) {
  for (arma::uword j = 0; j < x.n_cols; ++j) {
    double mean = arma::mean(x.col(j));
    x.col(j) -= mean;
    double ss = arma::dot(x.col(j), x.col(j));
    if (!std::isfinite(ss) || ss <= 0.0) {
      x.col(j).zeros();
    } else {
      x.col(j) /= std::sqrt(ss);
    }
  }
}

arma::mat pearson_cor_matrix(arma::mat x, arma::mat y) {
  standardize_columns_inplace(x);
  standardize_columns_inplace(y);
  arma::mat out = x.t() * y;
  out.transform([](double value) {
    if (!std::isfinite(value)) {
      return 0.0;
    }
    if (value > 1.0) {
      return 1.0;
    }
    if (value < -1.0) {
      return -1.0;
    }
    return value;
  });
  return out;
}

int scaled_cost(double value, int distance_code, double jitter = 0.0) {
  double cost = distance_code == 1 ? value : 1.0 - value;
  if (!std::isfinite(cost) || cost < 0.0) {
    cost = 0.0;
  }
  return static_cast<int>(std::floor(cost * 1000000.0 + jitter + 1.0));
}

double numpy_random_sample(std::mt19937& rng) {
  unsigned long a = static_cast<unsigned long>(rng()) >> 5;
  unsigned long b = static_cast<unsigned long>(rng()) >> 6;
  return (a * 67108864.0 + b) / 9007199254740992.0;
}

}

// [[Rcpp::export]]
List cytospace_assign(
  NumericMatrix sc_expr,
  NumericMatrix st_expr,
  IntegerVector spot_capacities,
  int seed = 1,
  bool upstream_tie_break = true,
  bool verbose = false
) {
  if (sc_expr.nrow() != st_expr.nrow()) {
    thisutils::log_message("sc_expr and st_expr must have the same number of genes.", "error");
  }
  if (spot_capacities.size() != st_expr.ncol()) {
    thisutils::log_message("spot_capacities must have one value per spatial spot.", "error");
  }

  arma::mat sc_norm = normalize_log_cpm(sc_expr);
  arma::mat st_norm = normalize_log_cpm(st_expr);
  arma::mat cor_mat = pearson_cor_matrix(sc_norm, st_norm);

  const int n_cells = sc_expr.ncol();
  const int n_spots = st_expr.ncol();
  int total_capacity = 0;
  std::vector<int> active_spots;
  for (int spot = 0; spot < n_spots; ++spot) {
    if (spot_capacities[spot] < 0) {
      thisutils::log_message("spot_capacities cannot contain negative values.", "error");
    }
    if (spot_capacities[spot] > 0) {
      active_spots.push_back(spot);
      total_capacity += spot_capacities[spot];
    }
  }
  if (total_capacity != n_cells) {
    thisutils::log_message("spot_capacities must sum to the number of sampled reference cells.", "error");
  }

  const int active_count = active_spots.size();
  IntegerVector capacities = spot_capacities;
  if (active_count != n_spots) {
    capacities = IntegerVector(active_count);
    for (int k = 0; k < active_count; ++k) capacities[k] = spot_capacities[active_spots[k]];
  }
  std::vector<int> costs(static_cast<std::size_t>(n_cells) * active_count);
  std::mt19937 rng(static_cast<unsigned int>(seed));
  int next_spot = 0;
  for (int k = 0; k < active_count; ++k) {
    const int spot = active_spots[k];
    if (upstream_tie_break && spot != next_spot) {
      rng.discard(2ULL * n_cells * (spot - next_spot));
    }
    next_spot = spot + 1;
    for (int cell = 0; cell < n_cells; ++cell) {
      const double jitter = upstream_tie_break ?
        std::floor(numpy_random_sample(rng) * 10.0) : 0.0;
      costs[static_cast<std::size_t>(cell) * active_count + k] =
        scaled_cost(cor_mat(cell, spot), 0, jitter);
    }
  }
  std::vector<int> matches(n_cells, -1);
  const long long total_cost = assign_cells(costs, capacities, matches, verbose);
  IntegerVector cell_index(n_cells), spot_index(n_cells);
  NumericVector score(n_cells);
  for (int cell = 0; cell < n_cells; ++cell) {
    cell_index[cell] = cell + 1;
    const int original = active_spots[matches[cell]];
    spot_index[cell] = original + 1;
    score[cell] = cor_mat(cell, original);
  }
  return List::create(
    _["cell_index"] = cell_index,
    _["spot_index"] = spot_index,
    _["score"] = score,
    _["total_cost"] = static_cast<double>(total_cost)
  );
}

inline double log_cpm_value(double value, double total) {
  if (!R_finite(value) || !R_finite(total) || total <= 0.0) {
    return 0.0;
  }
  return std::log(value / total * 1e6 + 1.0) / std::log(2.0);
}

// [[Rcpp::export]]
NumericVector cytospace_estimate_fractions_cpp(
    const NumericMatrix& st_expr,
    const NumericMatrix& ref_expr,
    const IntegerVector& labels,
    int n_types,
    const NumericVector& spot_weights) {
  const int genes = st_expr.nrow();
  const int spots = st_expr.ncol();
  const int cells = ref_expr.ncol();
  if (ref_expr.nrow() != genes || labels.size() != cells ||
      spot_weights.size() != spots || n_types < 1) {
    thisutils::log_message("invalid CytoSPACE fraction kernel dimensions", "error");
  }

  std::vector<double> st_totals(spots, 0.0);
  std::vector<double> ref_totals(cells, 0.0);
  for (int j = 0; j < spots; ++j) {
    for (int g = 0; g < genes; ++g) {
      st_totals[j] += st_expr(g, j);
    }
  }
  for (int j = 0; j < cells; ++j) {
    if (labels[j] < 1 || labels[j] > n_types) {
      thisutils::log_message("labels contains an out-of-range cell type code", "error");
    }
    for (int g = 0; g < genes; ++g) {
      ref_totals[j] += ref_expr(g, j);
    }
  }

  std::vector<int> type_counts(n_types, 0);
  NumericMatrix profiles(genes, n_types);
  for (int j = 0; j < cells; ++j) {
    const int type = labels[j] - 1;
    ++type_counts[type];
    for (int g = 0; g < genes; ++g) {
      profiles(g, type) += log_cpm_value(ref_expr(g, j), ref_totals[j]);
    }
  }
  for (int type = 0; type < n_types; ++type) {
    if (type_counts[type] == 0) {
      thisutils::log_message("every cell type must contain at least one reference cell", "error");
    }
    for (int g = 0; g < genes; ++g) {
      profiles(g, type) /= static_cast<double>(type_counts[type]);
    }
  }

  std::vector<double> profile_mean(n_types, 0.0);
  std::vector<double> profile_ss(n_types, 0.0);
  for (int type = 0; type < n_types; ++type) {
    for (int g = 0; g < genes; ++g) {
      profile_mean[type] += profiles(g, type);
    }
    profile_mean[type] /= static_cast<double>(genes);
    for (int g = 0; g < genes; ++g) {
      const double centered = profiles(g, type) - profile_mean[type];
      profile_ss[type] += centered * centered;
    }
  }

  NumericVector fractions(n_types);
  double total_weight = 0.0;
  std::vector<double> spot_values(genes);
  std::vector<double> score(n_types);
  for (int spot = 0; spot < spots; ++spot) {
    double spot_mean = 0.0;
    for (int g = 0; g < genes; ++g) {
      spot_values[g] =
          log_cpm_value(st_expr(g, spot), st_totals[spot]);
      spot_mean += spot_values[g];
    }
    spot_mean /= static_cast<double>(genes);
    double spot_ss = 0.0;
    for (int g = 0; g < genes; ++g) {
      const double centered = spot_values[g] - spot_mean;
      spot_ss += centered * centered;
    }

    double score_sum = 0.0;
    for (int type = 0; type < n_types; ++type) {
      double covariance = 0.0;
      for (int g = 0; g < genes; ++g) {
        covariance += (spot_values[g] - spot_mean) *
                      (profiles(g, type) - profile_mean[type]);
      }
      const double denominator = std::sqrt(spot_ss * profile_ss[type]);
      const double correlation =
          denominator > 0.0 ? covariance / denominator : 0.0;
      score[type] =
          R_finite(correlation) ? std::max(correlation, 0.0) : 0.0;
      score_sum += score[type];
    }
    if (score_sum <= 0.0) {
      std::fill(score.begin(), score.end(), 1.0 / n_types);
    } else {
      for (int type = 0; type < n_types; ++type) {
        score[type] /= score_sum;
      }
    }
    const double weight =
        R_finite(spot_weights[spot]) ? spot_weights[spot] : 0.0;
    total_weight += weight;
    for (int type = 0; type < n_types; ++type) {
      fractions[type] += score[type] * weight;
    }
  }
  if (total_weight <= 0.0) {
    thisutils::log_message("spot_weights must have a positive finite sum", "error");
  }
  for (int type = 0; type < n_types; ++type) {
    fractions[type] /= total_weight;
  }
  return fractions;
}
