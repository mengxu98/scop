// [[Rcpp::depends(RcppArmadillo, RcppEigen, RSpectra, cli)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include <thisutils/cli_progress.h>
#include "numeric_utils.h"
#include "thread_utils.h"
#ifdef _OPENMP
#include <omp.h>
#endif
#include <Spectra/MatOp/DenseSymMatProd.h>
#include <Spectra/SymEigsSolver.h>
#include <algorithm>
#include <atomic>
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(__FAST_MATH__) && !defined(__FMA__)
#include <immintrin.h>
#define GSVA_EXACT_AVX
#endif

#include <cstdint>
#include <cmath>
#include <map>
#include <numeric>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace Rcpp;

struct AucEntry {
  int gene;
  double value;
  double tiebreak;
};

struct UCellEntry {
  int gene;
  double value;
};

static bool ucell_entry_before(const UCellEntry& a, const UCellEntry& b) {
  if (a.value > b.value) {
    return true;
  }
  if (a.value < b.value) {
    return false;
  }
  return a.gene < b.gene;
}

static inline double ucell_group_rank(
  int start_rank,
  int end_rank,
  int tie_method,
  int dense_rank
) {
  if (tie_method == 2) {
    return static_cast<double>(start_rank);
  }
  if (tie_method == 3) {
    return static_cast<double>(end_rank);
  }
  if (tie_method == 4) {
    return static_cast<double>(dense_rank);
  }
  return (static_cast<double>(start_rank) +
    static_cast<double>(end_rank)) / 2.0;
}

static double ucell_signature_score(
  const std::vector<int>& genes,
  int missing,
  const std::vector<double>& ranks,
  int max_rank
) {
  const int signature_size = static_cast<int>(genes.size()) + missing;
  if (signature_size <= 0) {
    return 0.0;
  }
  double rank_sum = static_cast<double>(missing) *
    static_cast<double>(max_rank);
  for (std::vector<int>::const_iterator it = genes.begin();
       it != genes.end(); ++it) {
    const double rank = ranks[*it];
    rank_sum += rank >= static_cast<double>(max_rank) ?
      static_cast<double>(max_rank) : rank;
  }
  const double minimum = static_cast<double>(signature_size) *
    static_cast<double>(signature_size + 1) / 2.0;
  const double denominator = static_cast<double>(signature_size) *
    static_cast<double>(max_rank) - minimum;
  if (denominator <= 0.0) {
    return denominator == 0.0 ? R_NaN : NA_REAL;
  }
  return 1.0 - (rank_sum - minimum) / denominator;
}

static inline double gene_hash_tiebreak(int gene, int seed = 0) {
  if (seed < 0) {
    return static_cast<double>(gene);
  }
  unsigned long long x = static_cast<unsigned long long>(gene) +
    (static_cast<unsigned long long>(seed) << 32) +
    0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  x = x ^ (x >> 31);
  return static_cast<double>(x & 0x7fffffffffffffffULL) / static_cast<double>(0x8000000000000000ULL);
}

class NumpyLegacyMT19937 {
 public:
  explicit NumpyLegacyMT19937(std::uint32_t seed) : pos_(624) {
    state_[0] = seed;
    for (int i = 1; i < 624; ++i) {
      state_[i] = static_cast<std::uint32_t>(
        1812433253U * (state_[i - 1] ^ (state_[i - 1] >> 30)) +
        static_cast<std::uint32_t>(i)
      );
    }
  }

  std::uint32_t next_uint32() {
    if (pos_ >= 624) {
      twist();
    }
    std::uint32_t y = state_[pos_++];
    y ^= y >> 11;
    y ^= (y << 7) & 0x9d2c5680U;
    y ^= (y << 15) & 0xefc60000U;
    y ^= y >> 18;
    return y;
  }

  std::uint32_t interval(std::uint32_t max_value) {
    std::uint32_t mask = max_value;
    mask |= mask >> 1;
    mask |= mask >> 2;
    mask |= mask >> 4;
    mask |= mask >> 8;
    mask |= mask >> 16;
    std::uint32_t value;
    do {
      value = next_uint32() & mask;
    } while (value > max_value);
    return value;
  }

 private:
  void twist() {
    static const std::uint32_t matrix_a = 0x9908b0dfU;
    static const std::uint32_t upper_mask = 0x80000000U;
    static const std::uint32_t lower_mask = 0x7fffffffU;
    for (int i = 0; i < 624; ++i) {
      const std::uint32_t y =
        (state_[i] & upper_mask) |
        (state_[(i + 1) % 624] & lower_mask);
      state_[i] = state_[(i + 397) % 624] ^ (y >> 1);
      if ((y & 1U) != 0U) {
        state_[i] ^= matrix_a;
      }
    }
    pos_ = 0;
  }

  std::uint32_t state_[624];
  int pos_;
};

static std::vector<double> aucell_tiebreaks(int n_genes, int seed) {
  std::vector<double> out(n_genes);
  if (seed <= -2) {
    const std::uint32_t numpy_seed =
      static_cast<std::uint32_t>(-(static_cast<long long>(seed) + 2LL));
    NumpyLegacyMT19937 rng(numpy_seed);
    std::vector<int> permutation(n_genes);
    std::iota(permutation.begin(), permutation.end(), 0);
    for (int i = n_genes - 1; i > 0; --i) {
      const int j = static_cast<int>(
        rng.interval(static_cast<std::uint32_t>(i))
      );
      std::swap(permutation[i], permutation[j]);
    }
    for (int position = 0; position < n_genes; ++position) {
      out[permutation[position]] = static_cast<double>(position);
    }
    return out;
  }
  for (int gene = 0; gene < n_genes; ++gene) {
    out[gene] = gene_hash_tiebreak(gene, seed);
  }
  return out;
}

static bool aucell_entry_before(const AucEntry& a, const AucEntry& b) {
  if (a.value > b.value) {
    return true;
  }
  if (a.value < b.value) {
    return false;
  }
  return a.tiebreak < b.tiebreak;
}

static double aucell_max_auc(int n_genes, int auc_threshold, bool norm_auc) {
  if (!norm_auc) {
    return static_cast<double>(auc_threshold) * static_cast<double>(n_genes);
  }

  const int m = std::min(n_genes, auc_threshold - 1);
  if (m <= 0) {
    return 0.0;
  }

  double out = 0.0;
  for (int i = 1; i < m; ++i) {
    out += static_cast<double>(i);
  }
  out += static_cast<double>(auc_threshold - m) * static_cast<double>(m);
  return out;
}

template <typename RankAt>
static double aucell_auc_from_ranks(
  const std::vector<int>& genes,
  int auc_threshold,
  double max_auc,
  RankAt rank_at
) {
  if (max_auc <= 0.0) {
    return R_NaN;
  }

  std::size_t hits = 0;
  double rank_sum = 0.0;
  for (int gene : genes) {
    const int rank = rank_at(gene);
    if (rank > 0 && rank < auc_threshold) {
      ++hits;
      rank_sum += static_cast<double>(rank);
    }
  }
  if (hits == 0) return 0.0;
  const double auc = static_cast<double>(hits) *
    static_cast<double>(auc_threshold) - rank_sum;
  return auc / max_auc;
}

template <typename RankAt>
static double ctxcore_auc_from_ranks(
  const std::vector<int>& genes,
  int auc_threshold,
  int n_genes,
  RankAt rank_at
) {
  const int rank_cutoff = std::max(0, auc_threshold - 1);
  if (rank_cutoff <= 0 || genes.empty()) {
    return 0.0;
  }

  std::size_t hits = 0;
  double rank_sum = 0.0;
  for (int gene : genes) {
    const int rank = rank_at(gene);
    if (rank > 0 && rank - 1 < rank_cutoff) {
      ++hits;
      rank_sum += static_cast<double>(rank - 1);
    }
  }
  if (hits == 0) return 0.0;
  const double auc = static_cast<double>(hits) *
    static_cast<double>(rank_cutoff) - rank_sum;
  const double max_auc = static_cast<double>(rank_cutoff + 1) * static_cast<double>(n_genes);
  return max_auc > 0.0 ? auc / max_auc : R_NaN;
}

// [[Rcpp::export]]
NumericMatrix aucell_auc_sparse(
  S4 expr,
  List gene_sets,
  int auc_max_rank,
  bool norm_auc = true,
  int strategy = 1,
  int algorithm = 1,
  int seed = 0,
  int n_threads = 0,
  bool raw_auc = false
) {
  IntegerVector dims = expr.slot("Dim");
  const int n_genes = dims[0];
  const int n_cells = dims[1];
  const int n_sets = gene_sets.size();
  const int auc_threshold = std::max(1, auc_max_rank);

  IntegerVector row_idx = expr.slot("i");
  IntegerVector col_ptr = expr.slot("p");
  NumericVector values = expr.slot("x");

  std::vector<std::vector<int> > sets(n_sets);
  std::vector<double> max_auc(n_sets);
  std::vector<int> set_gene_union;
  set_gene_union.reserve(n_sets * 64);
  std::vector<int> zero_order;

  for (int set_i = 0; set_i < n_sets; ++set_i) {
    IntegerVector genes = gene_sets[set_i];
    sets[set_i].reserve(genes.size());
    for (int gene_i = 0; gene_i < genes.size(); ++gene_i) {
      const int gene = genes[gene_i] - 1;
      if (gene >= 0 && gene < n_genes) {
        sets[set_i].push_back(gene);
        set_gene_union.push_back(gene);
      }
    }
    std::sort(sets[set_i].begin(), sets[set_i].end());
    sets[set_i].erase(std::unique(sets[set_i].begin(), sets[set_i].end()), sets[set_i].end());
    max_auc[set_i] = raw_auc ? 1.0 : aucell_max_auc(static_cast<int>(sets[set_i].size()), auc_threshold, norm_auc);
  }
  std::sort(set_gene_union.begin(), set_gene_union.end());
  set_gene_union.erase(std::unique(set_gene_union.begin(), set_gene_union.end()), set_gene_union.end());

  NumericMatrix scores = Rcpp::no_init_matrix(n_cells, n_sets);
  const int top_n = std::max(0, std::min(n_genes, auc_threshold - 1));
  const bool fast_topk_first = (strategy == 1 && algorithm == 1 && seed == -1 &&
    top_n > 0 && top_n == auc_threshold - 1 && std::all_of(max_auc.begin(), max_auc.end(),
      [](double value) { return value > 0.0; }));

  if (fast_topk_first) {
    std::vector<int> gene_set_ptr(static_cast<std::size_t>(n_genes) + 1, 0);
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      for (int gene : sets[set_i]) {
        ++gene_set_ptr[static_cast<std::size_t>(gene) + 1];
      }
    }
    for (int gene = 0; gene < n_genes; ++gene) {
      gene_set_ptr[static_cast<std::size_t>(gene) + 1] += gene_set_ptr[static_cast<std::size_t>(gene)];
    }
    std::vector<int> gene_set_ids(static_cast<std::size_t>(gene_set_ptr.back()));
    std::vector<int> write_pos(gene_set_ptr.begin(), gene_set_ptr.end() - 1);
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      for (int gene : sets[set_i]) {
        gene_set_ids[static_cast<std::size_t>(write_pos[gene]++)] = set_i;
      }
    }

    const int* row_p = INTEGER(row_idx);
    const int* col_p = INTEGER(col_ptr);
    const double* val_p = REAL(values);
    const int* gptr = gene_set_ptr.data();
    const int* gids = gene_set_ids.data();
    const double* max_auc_p = max_auc.data();
    double* out_p = REAL(scores);

    const int threads = omp_thread_count(n_threads, n_cells);
#ifdef _OPENMP
#pragma omp parallel if(threads > 1) num_threads(threads)
#endif
    {
      std::vector<int> seen_gen(static_cast<std::size_t>(n_genes), 0);
      int cur_gen = 0;
      std::vector<UCellEntry> pos_entries;
      pos_entries.reserve(std::min(n_genes, 4096));
      std::vector<UCellEntry> neg_entries;
      std::vector<double> cumulative(static_cast<std::size_t>(n_sets), 0.0);
      constexpr int kMaxBucket = 63;
      int bucket_cnt[kMaxBucket + 1];
      int bucket_off[kMaxBucket + 1];

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int cell = 0; cell < n_cells; ++cell) {
        pos_entries.clear();
        int n_neg = 0;
        int n_pos = 0;
        int max_bucket = 0;
        bool use_buckets = true;
        int prev_gene = -1;
        std::fill(bucket_cnt, bucket_cnt + kMaxBucket + 1, 0);

        const int c_start = col_p[cell];
        const int c_end = col_p[cell + 1];
        for (int ptr = c_start; ptr < c_end; ++ptr) {
          const double value = val_p[ptr];
          if (!R_finite(value) || value == 0.0) {
            continue;
          }
          const int gene = row_p[ptr];
          if (gene <= prev_gene) {
            use_buckets = false;
          }
          prev_gene = gene;
          if (value > 0.0) {
            ++n_pos;
            if (use_buckets && value <= static_cast<double>(kMaxBucket)) {
              const int iv = static_cast<int>(value);
              if (static_cast<double>(iv) == value && iv >= 1) {
                ++bucket_cnt[iv];
                if (iv > max_bucket) max_bucket = iv;
              } else {
                use_buckets = false;
              }
            } else if (value > static_cast<double>(kMaxBucket)) {
              pos_entries.push_back(UCellEntry{gene, value});
            }
          } else {
            ++n_neg;
          }
        }

        if (use_buckets && max_bucket > 0) {
          const int n_hi = static_cast<int>(pos_entries.size());
          if (n_hi >= top_n) {
            if (n_hi > top_n) {
              std::nth_element(
                pos_entries.begin(),
                pos_entries.begin() + top_n,
                pos_entries.end(),
                ucell_entry_before
              );
              pos_entries.resize(static_cast<std::size_t>(top_n));
            }
            std::sort(pos_entries.begin(), pos_entries.end(), ucell_entry_before);
            for (int r = 0; r < top_n; ++r) {
              const int gene = pos_entries[static_cast<std::size_t>(r)].gene;
              const int b0 = gptr[gene];
              const int b1 = gptr[gene + 1];
              if (b0 != b1) {
                const double contrib = static_cast<double>(top_n - r);
                for (int k = b0; k < b1; ++k) {
                  cumulative[static_cast<std::size_t>(gids[k])] += contrib;
                }
              }
            }
          } else {
            if (n_hi > 1) {
              std::sort(pos_entries.begin(), pos_entries.end(), ucell_entry_before);
            }
            for (int r = 0; r < n_hi; ++r) {
              const int gene = pos_entries[static_cast<std::size_t>(r)].gene;
              const int b0 = gptr[gene];
              const int b1 = gptr[gene + 1];
              if (b0 != b1) {
                const double contrib = static_cast<double>(top_n - r);
                for (int k = b0; k < b1; ++k) {
                  cumulative[static_cast<std::size_t>(gids[k])] += contrib;
                }
              }
            }
            int running = n_hi;
            int min_bucket = 1;
            for (int b = max_bucket; b >= 1; --b) {
              bucket_off[b] = running;
              running += bucket_cnt[b];
              if (running >= top_n) {
                min_bucket = b;
                break;
              }
            }
            const double min_b_d = static_cast<double>(min_bucket);
            const double max_b_d = static_cast<double>(max_bucket);
            for (int ptr = c_start; ptr < c_end; ++ptr) {
              const double value = val_p[ptr];
              if (!R_finite(value) || value < min_b_d || value > max_b_d) {
                continue;
              }
              const int iv = static_cast<int>(value);
              const int r = bucket_off[iv]++;
              if (r < top_n) {
                const int gene = row_p[ptr];
                const int b0 = gptr[gene];
                const int b1 = gptr[gene + 1];
                if (b0 != b1) {
                  const double contrib = static_cast<double>(top_n - r);
                  for (int k = b0; k < b1; ++k) {
                    cumulative[static_cast<std::size_t>(gids[k])] += contrib;
                  }
                }
              }
            }
          }
        } else {
          if (max_bucket > 0 || !use_buckets) {
            pos_entries.clear();
            pos_entries.reserve(static_cast<std::size_t>(n_pos));
            for (int ptr = c_start; ptr < c_end; ++ptr) {
              const double value = val_p[ptr];
              if (R_finite(value) && value > 0.0) {
                pos_entries.push_back(UCellEntry{row_p[ptr], value});
              }
            }
          }
          if (n_pos >= top_n) {
            if (n_pos > top_n) {
              std::nth_element(
                pos_entries.begin(),
                pos_entries.begin() + top_n,
                pos_entries.end(),
                ucell_entry_before
              );
              pos_entries.resize(static_cast<std::size_t>(top_n));
            }
            std::sort(pos_entries.begin(), pos_entries.end(), ucell_entry_before);
            for (int r = 0; r < top_n; ++r) {
              const int gene = pos_entries[static_cast<std::size_t>(r)].gene;
              const int b0 = gptr[gene];
              const int b1 = gptr[gene + 1];
              if (b0 != b1) {
                const double contrib = static_cast<double>(top_n - r);
                for (int k = b0; k < b1; ++k) {
                  cumulative[static_cast<std::size_t>(gids[k])] += contrib;
                }
              }
            }
          } else {
            std::sort(pos_entries.begin(), pos_entries.end(), ucell_entry_before);
            for (int r = 0; r < n_pos; ++r) {
              const int gene = pos_entries[static_cast<std::size_t>(r)].gene;
              const int b0 = gptr[gene];
              const int b1 = gptr[gene + 1];
              if (b0 != b1) {
                const double contrib = static_cast<double>(top_n - r);
                for (int k = b0; k < b1; ++k) {
                  cumulative[static_cast<std::size_t>(gids[k])] += contrib;
                }
              }
            }
          }
        }

        if (n_pos < top_n) {
          int rank_pos = n_pos;
          const int available_zeros = n_genes - n_pos - n_neg;
          const int zeros_to_take = std::min(top_n - n_pos, available_zeros);
          if (zeros_to_take > 0) {
            // Lazy generation mark: populated ONLY when n_pos < top_n!
            if (++cur_gen == std::numeric_limits<int>::max()) {
              std::fill(seen_gen.begin(), seen_gen.end(), 0);
              cur_gen = 1;
            }
            for (int ptr = c_start; ptr < c_end; ++ptr) {
              const double value = val_p[ptr];
              if (R_finite(value) && value != 0.0) {
                seen_gen[static_cast<std::size_t>(row_p[ptr])] = cur_gen;
              }
            }
            int zeros_seen = 0;
            for (int gene = 0; gene < n_genes; ++gene) {
              if (seen_gen[static_cast<std::size_t>(gene)] != cur_gen) {
                const int b0 = gptr[gene];
                const int b1 = gptr[gene + 1];
                if (b0 != b1) {
                  const double contrib = static_cast<double>(top_n - rank_pos);
                  for (int k = b0; k < b1; ++k) {
                    cumulative[static_cast<std::size_t>(gids[k])] += contrib;
                  }
                }
                ++rank_pos;
                if (++zeros_seen == zeros_to_take) break;
              }
            }
          }

          if (rank_pos < top_n && n_neg > 0) {
            neg_entries.clear();
            neg_entries.reserve(static_cast<std::size_t>(n_neg));
            for (int ptr = c_start; ptr < c_end; ++ptr) {
              const double value = val_p[ptr];
              if (R_finite(value) && value < 0.0) {
                neg_entries.push_back(UCellEntry{row_p[ptr], value});
              }
            }
            const int need_neg = std::min(top_n - rank_pos, static_cast<int>(neg_entries.size()));
            if (need_neg < static_cast<int>(neg_entries.size())) {
              std::nth_element(
                neg_entries.begin(),
                neg_entries.begin() + need_neg,
                neg_entries.end(),
                ucell_entry_before
              );
              neg_entries.resize(static_cast<std::size_t>(need_neg));
            }
            std::sort(neg_entries.begin(), neg_entries.end(), ucell_entry_before);
            for (int i = 0; i < need_neg; ++i) {
              const int gene = neg_entries[static_cast<std::size_t>(i)].gene;
              const int b0 = gptr[gene];
              const int b1 = gptr[gene + 1];
              if (b0 != b1) {
                const double contrib = static_cast<double>(top_n - rank_pos);
                for (int k = b0; k < b1; ++k) {
                  cumulative[static_cast<std::size_t>(gids[k])] += contrib;
                }
              }
              ++rank_pos;
            }
          }
        }

        for (int set_i = 0; set_i < n_sets; ++set_i) {
          double& acc = cumulative[static_cast<std::size_t>(set_i)];
          out_p[static_cast<std::size_t>(set_i) * n_cells + cell] = acc / max_auc_p[set_i];
          acc = 0.0;
        }
      }
    }

    return scores;
  }

  const std::vector<double> tie_by_gene = aucell_tiebreaks(n_genes, seed);
  std::size_t n_memberships = 0;
  for (const auto& set : sets) n_memberships += set.size();
  const bool indexed = strategy == 1 && algorithm != 2 && top_n > 0 &&
    top_n <= n_genes / 4 && top_n <= 67108864 &&
    n_memberships >= 4096 && std::all_of(max_auc.begin(), max_auc.end(),
      [](double value) { return value > 0.0; });
  std::vector<std::vector<int> > sets_by_gene;
  if (indexed) {
    std::fill(scores.begin(), scores.end(), 0.0);
    sets_by_gene.resize(n_genes);
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      for (int gene : sets[set_i]) sets_by_gene[gene].push_back(set_i);
    }
  }
  const bool collect_nonzero = strategy == 2 || (strategy == 1 && top_n > 0);
  if ((strategy == 1 || strategy == 2) && top_n > 0) {
    zero_order.resize(n_genes);
    std::iota(zero_order.begin(), zero_order.end(), 0);
    std::sort(zero_order.begin(), zero_order.end(), [&tie_by_gene](int a, int b) {
      return tie_by_gene[a] < tie_by_gene[b];
    });
  }

  const int threads = omp_thread_count(n_threads, n_cells);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<int> rank_by_gene(indexed ? 0 : n_genes, 0);
    std::vector<double> cumulative(indexed ? n_sets : 0, 0.0);
    std::vector<int> touched_sets;
    if (indexed) touched_sets.reserve(n_sets);
    std::vector<double> value_by_gene(n_genes, 0.0);
    std::vector<int> touched_values;
    std::vector<int> touched_ranks;
    std::vector<AucEntry> entries;
    entries.reserve(n_genes);
    touched_values.reserve(n_genes);
    touched_ranks.reserve(n_genes);

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int cell = 0; cell < n_cells; ++cell) {
      touched_values.clear();
      touched_ranks.clear();
      entries.clear();

      int n_positive = 0;
      for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
        const int gene = row_idx[ptr];
        const double value = values[ptr];
        if (!R_finite(value) || value == 0.0) {
          continue;
        }
        n_positive += (value > 0.0);
        if (collect_nonzero) {
          entries.push_back(AucEntry{gene, value, tie_by_gene[gene]});
        }
        if (strategy != 2) {
          value_by_gene[gene] = value;
          touched_values.push_back(gene);
        }
      }

      if (strategy == 2) {
        std::sort(entries.begin(), entries.end(), aucell_entry_before);

        const int n_zero = n_genes - static_cast<int>(entries.size());
        for (std::size_t rank_i = 0; rank_i < entries.size(); ++rank_i) {
          const int gene = entries[rank_i].gene;
          rank_by_gene[gene] = static_cast<int>(rank_i) + 1 +
            (entries[rank_i].value < 0.0 ? n_zero : 0);
          touched_ranks.push_back(gene);
        }

        if (n_zero > 0 && n_positive < top_n) {
          int zero_rank = n_positive + 1;
          for (std::vector<int>::const_iterator it = zero_order.begin();
               it != zero_order.end() && zero_rank < auc_threshold; ++it) {
            const int gene = *it;
            if (rank_by_gene[gene] == 0) {
              if (std::binary_search(
                    set_gene_union.begin(), set_gene_union.end(), gene)) {
                rank_by_gene[gene] = zero_rank;
                touched_ranks.push_back(gene);
              }
              ++zero_rank;
            }
          }
        }
      } else {
        if (strategy == 1) {
          if (top_n > 0) {
            const int available_zeros = n_genes - static_cast<int>(entries.size());
            if (seed == -1 && n_positive < top_n && top_n - n_positive <= available_zeros) {
              entries.erase(std::remove_if(entries.begin(), entries.end(),
                [](const AucEntry& item) { return item.value < 0.0; }), entries.end());
              std::sort(entries.begin(), entries.end(), aucell_entry_before);
              for (int gene : zero_order) {
                if (static_cast<int>(entries.size()) == top_n) break;
                if (value_by_gene[gene] == 0.0) entries.push_back(AucEntry{gene, 0.0, tie_by_gene[gene]});
              }
            } else {
              int zeros_needed = std::min(top_n - n_positive, available_zeros);
              for (int gene : zero_order) {
                if (zeros_needed <= 0) break;
                if (value_by_gene[gene] == 0.0) {
                  entries.push_back(AucEntry{gene, 0.0, tie_by_gene[gene]});
                  --zeros_needed;
                }
              }
              if (top_n < static_cast<int>(entries.size())) {
                std::nth_element(entries.begin(), entries.begin() + top_n, entries.end(), aucell_entry_before);
                entries.resize(top_n);
              }
              std::sort(entries.begin(), entries.end(), aucell_entry_before);
            }
          }
        } else {
          for (int gene = 0; gene < n_genes; ++gene) {
            entries.push_back(AucEntry{gene, value_by_gene[gene], tie_by_gene[gene]});
          }
          std::sort(entries.begin(), entries.end(), aucell_entry_before);
        }

        if (indexed) {
          for (std::size_t i = 0; i < entries.size(); ++i) {
            const double contribution = auc_threshold - 1 - static_cast<int>(i);
            for (int set_i : sets_by_gene[entries[i].gene]) {
              if (cumulative[set_i] == 0.0) touched_sets.push_back(set_i);
              cumulative[set_i] += contribution;
            }
          }
          for (int set_i : touched_sets) {
            scores(cell, set_i) = cumulative[set_i] / max_auc[set_i];
            cumulative[set_i] = 0.0;
          }
          touched_sets.clear();
        } else {
          for (std::size_t rank_i = 0; rank_i < entries.size(); ++rank_i) {
            const int gene = entries[rank_i].gene;
            rank_by_gene[gene] = static_cast<int>(rank_i) + 1;
            touched_ranks.push_back(gene);
          }
        }
      }

      if (!indexed) {
        const auto rank_at = [&](int gene) { return rank_by_gene[gene]; };
        for (int set_i = 0; set_i < n_sets; ++set_i) {
          if (algorithm == 2) {
            scores(cell, set_i) = ctxcore_auc_from_ranks(
              sets[set_i], auc_threshold,
              static_cast<int>(sets[set_i].size()), rank_at
            );
          } else {
            scores(cell, set_i) = aucell_auc_from_ranks(
              sets[set_i], auc_threshold, max_auc[set_i], rank_at
            );
          }
        }
      }

      for (std::vector<int>::const_iterator it = touched_ranks.begin(); it != touched_ranks.end(); ++it) {
        rank_by_gene[*it] = 0;
      }
      for (std::vector<int>::const_iterator it = touched_values.begin(); it != touched_values.end(); ++it) {
        value_by_gene[*it] = 0.0;
      }
    }
  }

  return scores;
}

static void ucell_rank_requested(const int* rows, const double* values, int count, int genes,
    int tie_method, const std::vector<int>& requested, std::vector<double>& ranks,
    std::vector<double>& query, std::vector<double>& bounds, std::vector<int>& bins,
    std::vector<int>& equal) {
  bounds.clear();
  for (std::size_t q = 0; q < requested.size(); ++q) {
    const auto hit = std::lower_bound(rows, rows + count, requested[q]);
    query[q] = hit != rows + count && *hit == requested[q] ? values[hit - rows] : 0.;
    if (!ISNAN(query[q])) bounds.push_back(query[q]);
  }
  std::sort(bounds.begin(), bounds.end());
  bounds.erase(std::unique(bounds.begin(), bounds.end()), bounds.end());
  bins.assign(bounds.size() + 1, 0);
  equal.assign(bounds.size(), 0);
  const auto record = [&](double v, int weight) {
    const auto it = std::lower_bound(bounds.begin(), bounds.end(), v);
    const auto i = it - bounds.begin();
    bins[i] += weight;
    if (it != bounds.end() && *it == v) equal[i] += weight;
  };
  int n_na = 0, n_nan = 0, n_nonzero = 0;
  for (int i = 0; i < count; ++i) {
    const double v = values[i];
    if (ISNAN(v)) {
      if (R_IsNA(v)) ++n_na; else ++n_nan;
    } else if (v != 0.) {
      ++n_nonzero;
      record(v, 1);
    }
  }
  const int complete = genes - n_na - n_nan;
  record(0., complete - n_nonzero);
  int remaining = complete;
  for (std::size_t i = 0; i < bounds.size(); ++i) {
    remaining -= bins[i];
    bins[i] = remaining;
  }
  for (std::size_t q = 0; q < requested.size(); ++q) {
    const double v = query[q];
    if (ISNAN(v)) {
      ranks[requested[q]] = R_IsNA(v)
        ? ucell_group_rank(complete + n_nan + 1, genes, tie_method, 0)
        : ucell_group_rank(complete + 1, complete + n_nan, tie_method, 0);
    } else {
      const auto i = std::lower_bound(bounds.begin(), bounds.end(), v) - bounds.begin();
      ranks[requested[q]] = ucell_group_rank(bins[i] + 1, bins[i] + equal[i], tie_method, 0);
    }
  }
}

// [[Rcpp::export]]
NumericMatrix ucell_scores_sparse(
  S4 expr,
  List positive_sets,
  IntegerVector positive_missing,
  List negative_sets,
  IntegerVector negative_missing,
  int max_rank = 1500,
  double negative_weight = 1.0,
  int tie_method = 1,
  int n_threads = 0
) {
  IntegerVector dims = expr.slot("Dim");
  const int n_genes = dims[0];
  const int n_cells = dims[1];
  const int n_sets = positive_sets.size();
  if (negative_sets.size() != n_sets ||
      positive_missing.size() != n_sets ||
      negative_missing.size() != n_sets) {
    thisutils::log_message("UCell signature inputs must have matching lengths.", "error");
  }
  if (max_rank <= 0 || !R_finite(negative_weight) ||
      negative_weight < 0.0) {
    thisutils::log_message("Invalid UCell max rank or negative signature weight.", "error");
  }
  if (tie_method < 1 || tie_method > 6) {
    thisutils::log_message("Unsupported UCell tie method.", "error");
  }
  max_rank = std::min(max_rank, n_genes);

  std::vector<std::vector<int> > positive(n_sets);
  std::vector<std::vector<int> > negative(n_sets);
  for (int set_index = 0; set_index < n_sets; ++set_index) {
    IntegerVector positive_index = positive_sets[set_index];
    IntegerVector negative_index = negative_sets[set_index];
    positive[set_index].reserve(positive_index.size());
    negative[set_index].reserve(negative_index.size());
    for (int index = 0; index < positive_index.size(); ++index) {
      const int gene = positive_index[index] - 1;
      if (gene >= 0 && gene < n_genes) {
        positive[set_index].push_back(gene);
      }
    }
    for (int index = 0; index < negative_index.size(); ++index) {
      const int gene = negative_index[index] - 1;
      if (gene >= 0 && gene < n_genes) {
        negative[set_index].push_back(gene);
      }
    }
  }

  IntegerVector row_index = expr.slot("i");
  IntegerVector column_ptr = expr.slot("p");
  NumericVector sparse_value = expr.slot("x");
  NumericMatrix scores(n_cells, n_sets);
  double* score_ptr = scores.begin();
  const int* row_ptr = row_index.begin();
  const int* col_ptr = column_ptr.begin();
  const double* value_ptr = sparse_value.begin();

  std::vector<int> requested;
  if (tie_method <= 3) {
    for (int i = 0; i < n_sets; ++i) {
      if (requested.size() + positive[i].size() + negative[i].size() > 64) {
        requested.clear();
        break;
      }
      requested.insert(requested.end(), positive[i].begin(), positive[i].end());
      requested.insert(requested.end(), negative[i].begin(), negative[i].end());
    }
    std::sort(requested.begin(), requested.end());
    requested.erase(std::unique(requested.begin(), requested.end()), requested.end());
  }
  const int threads = omp_thread_count(n_threads, n_cells);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<double> ranks(n_genes);
    std::vector<UCellEntry> entries;
    std::vector<int> nan_rows;
    std::vector<int> na_rows;
    std::vector<double> query(requested.size()), bounds;
    std::vector<int> bins, equal;
    if (requested.empty()) entries.reserve(n_genes);
    const bool ordered_ties = tie_method == 5 || tie_method == 6;
    const auto score_cell = [&](int cell) {
      for (int set_index = 0; set_index < n_sets; ++set_index) {
        const double positive_score = ucell_signature_score(
          positive[set_index],
          positive_missing[set_index],
          ranks,
          max_rank
        );
        const double negative_score = ucell_signature_score(
          negative[set_index],
          negative_missing[set_index],
          ranks,
          max_rank
        );
        double combined = positive_score - negative_weight * negative_score;
        if (R_finite(combined) && combined < 0.0) {
          combined = 0.0;
        }
        score_ptr[cell + n_cells * set_index] = combined;
      }
    };

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int cell = 0; cell < n_cells; ++cell) {
      const int start = col_ptr[cell];
      const int count = col_ptr[cell + 1] - start;
      if (!requested.empty() && count > 0) {
        ucell_rank_requested(row_ptr + start, value_ptr + start, count, n_genes,
          tie_method, requested, ranks, query, bounds, bins, equal);
        score_cell(cell);
        continue;
      }
      entries.clear();
      nan_rows.clear();
      na_rows.clear();
      int positive_count = 0;
      for (int pointer = col_ptr[cell]; pointer < col_ptr[cell + 1]; ++pointer) {
        const double value = value_ptr[pointer];
        if (ISNAN(value)) {
          (R_IsNA(value) ? na_rows : nan_rows).push_back(row_ptr[pointer]);
        } else if (value != 0.0) {
          entries.push_back(UCellEntry{row_ptr[pointer], value});
          positive_count += value > 0.0;
        }
      }
      std::sort(entries.begin(), entries.end(), ucell_entry_before);
      const int entry_count = static_cast<int>(entries.size());
      const int zero_count = n_genes - entry_count - static_cast<int>(nan_rows.size() + na_rows.size());
      int zero_dense_rank = 1;
      if (tie_method == 4 && zero_count > 0) {
        for (int i = 0; i < positive_count; ++i) {
          zero_dense_rank += i == 0 || entries[i].value != entries[i - 1].value;
        }
      }
      std::fill(ranks.begin(), ranks.end(), ordered_ties ? 0.0 : ucell_group_rank(
        positive_count + 1, positive_count + zero_count, tie_method, zero_dense_rank
      ));

      int dense_rank = 0;
      for (int start = 0; start < entry_count;) {
        int end = start + 1;
        while (end < entry_count && entries[end].value == entries[start].value) {
          ++end;
        }
        dense_rank += 1 + (start == positive_count && zero_count > 0);
        const int rank_start = start + 1 + (start >= positive_count ? zero_count : 0);
        if (ordered_ties) {
          for (int offset = 0; offset < end - start; ++offset) {
            const int index = tie_method == 5 ? start + offset : end - 1 - offset;
            ranks[entries[index].gene] = static_cast<double>(rank_start + offset);
          }
        } else {
          const double rank = ucell_group_rank(
            rank_start, rank_start + end - start - 1, tie_method, dense_rank
          );
          for (int i = start; i < end; ++i) {
            ranks[entries[i].gene] = rank;
          }
        }
        start = end;
      }
      int missing_offset = entry_count + zero_count;
      dense_rank += zero_count > 0 && positive_count == entry_count;
      for (const auto* rows : {&nan_rows, &na_rows}) {
        if (rows->empty()) {
          continue;
        }
        const int count = static_cast<int>(rows->size());
        const double group_rank = ucell_group_rank(
          missing_offset + 1, missing_offset + count, tie_method, ++dense_rank
        );
        for (int i = 0; i < count; ++i) {
          ranks[(*rows)[i]] = ordered_ties ?
            missing_offset + (tie_method == 5 ? i + 1 : count - i) : group_rank;
        }
        missing_offset += count;
      }

      if (ordered_ties && zero_count > 0) {
        int rank = tie_method == 5 ? positive_count + 1 : positive_count + zero_count;
        for (double& value : ranks) {
          if (value == 0.0) {
            value = static_cast<double>(rank);
            rank += tie_method == 5 ? 1 : -1;
          }
        }
      }

      score_cell(cell);
    }
  }

  return scores;
}

// [[Rcpp::export]]
NumericMatrix aucell_auc_ranked(
  SEXP rankings,
  List gene_sets,
  int auc_max_rank
) {
  const int n_cells = Rf_nrows(rankings);
  const int n_genes = Rf_ncols(rankings);
  const int n_sets = gene_sets.size();
  const int auc_threshold = std::max(1, auc_max_rank);

  NumericMatrix scores(n_cells, n_sets);
  const int cutoff = auc_threshold - 1;
  if (cutoff == 0 || n_cells == 0) return scores;

  const auto fill_scores = [&](const auto* values, const auto& rank_at) {
    std::vector<int> hits(n_cells);
    std::vector<double> rank_sum(n_cells);
    std::vector<int> features;
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      const IntegerVector genes = gene_sets[set_i];
      features.clear();
      features.reserve(genes.size());
      for (int gene : genes) {
        if (gene > 0 && gene <= n_genes) features.push_back(gene - 1);
      }
      std::sort(features.begin(), features.end());
      features.erase(std::unique(features.begin(), features.end()), features.end());
      if (features.empty()) continue;
      std::fill(hits.begin(), hits.end(), 0);
      std::fill(rank_sum.begin(), rank_sum.end(), 0.0);
      for (int gene : features) {
        const auto* column = values + static_cast<std::size_t>(n_cells) * gene;
        for (int cell = 0; cell < n_cells; ++cell) {
          const int rank = rank_at(column[cell]);
          const bool hit = rank >= 0 && rank < cutoff;
          hits[cell] += hit;
          rank_sum[cell] += hit ? rank : 0;
        }
      }
      const double max_auc = static_cast<double>(auc_threshold) * features.size();
      for (int cell = 0; cell < n_cells; ++cell) {
        scores(cell, set_i) = (static_cast<double>(hits[cell]) * cutoff - rank_sum[cell]) / max_auc;
      }
    }
  };
  if (TYPEOF(rankings) == INTSXP) {
    const IntegerMatrix x(rankings);
    fill_scores(x.begin(), [](int rank) { return rank; });
  } else {
    const NumericMatrix x(rankings);
    fill_scores(x.begin(), [](double rank) {
      return R_finite(rank) ? static_cast<int>(rank) : -1;
    });
  }
  return scores;
}

// [[Rcpp::export]]
NumericMatrix aucell_auc_ranked_full(
  SEXP rankings,
  List gene_sets,
  int auc_max_rank,
  bool norm_auc = true
) {
  const int n_genes = Rf_nrows(rankings);
  const int n_cells = Rf_ncols(rankings);
  const int n_sets = gene_sets.size();
  const int auc_threshold = std::max(1, auc_max_rank);

  std::vector<std::vector<int> > sets(n_sets);
  std::vector<double> max_auc(n_sets);
  for (int set_i = 0; set_i < n_sets; ++set_i) {
    IntegerVector genes = gene_sets[set_i];
    sets[set_i].reserve(genes.size());
    for (int gene_i = 0; gene_i < genes.size(); ++gene_i) {
      const int gene = genes[gene_i] - 1;
      if (gene >= 0 && gene < n_genes) {
        sets[set_i].push_back(gene);
      }
    }
    std::sort(sets[set_i].begin(), sets[set_i].end());
    sets[set_i].erase(std::unique(sets[set_i].begin(), sets[set_i].end()), sets[set_i].end());
    max_auc[set_i] = aucell_max_auc(
      static_cast<int>(sets[set_i].size()), auc_threshold, norm_auc
    );
  }

  NumericMatrix scores(n_cells, n_sets);
  const auto fill_scores = [&](const auto& values, const auto& rank_at) {
    for (int cell = 0; cell < n_cells; ++cell) {
      const std::size_t offset = static_cast<std::size_t>(n_genes) * cell;
      for (int set_i = 0; set_i < n_sets; ++set_i) {
        scores(cell, set_i) = aucell_auc_from_ranks(
          sets[set_i], auc_threshold, max_auc[set_i],
          [&](int gene) { return rank_at(values[offset + gene]); }
        );
      }
    }
  };
  if (TYPEOF(rankings) == INTSXP) {
    const IntegerMatrix x(rankings);
    fill_scores(x.begin(), [](int rank) { return rank; });
  } else {
    const NumericMatrix x(rankings);
    fill_scores(x.begin(), [](double rank) {
      return R_finite(rank) ? static_cast<int>(std::round(rank)) : 0;
    });
  }
  return scores;
}

struct OraDatabase {
  std::unordered_map<std::string, std::vector<std::pair<int, int>>> gene_terms;
  std::unordered_map<std::string, std::string> term_to_name;
  std::vector<std::string> term_order;
  std::vector<int> term_sizes;

  OraDatabase(CharacterVector term_ids, CharacterVector term_genes,
              CharacterVector term_name_ids, CharacterVector term_names) {
    if (term_ids.size() != term_genes.size()) {
      thisutils::log_message("term_ids and term_genes must have the same length", "error");
    }

    for (int i = 0; i < term_name_ids.size() && i < term_names.size(); ++i) {
      if (CharacterVector::is_na(term_name_ids[i]) || CharacterVector::is_na(term_names[i])) {
        continue;
      }
      term_to_name[as<std::string>(term_name_ids[i])] = as<std::string>(term_names[i]);
    }

    std::unordered_map<std::string, int> term_index;
    for (int i = 0; i < term_ids.size(); ++i) {
      if (CharacterVector::is_na(term_ids[i]) || CharacterVector::is_na(term_genes[i])) {
        continue;
      }
      const std::string term = as<std::string>(term_ids[i]);
      const std::string gene = as<std::string>(term_genes[i]);
      if (term.empty() || gene.empty()) {
        continue;
      }
      const auto index = term_index.emplace(term, term_order.size());
      if (index.second) {
        term_order.push_back(term);
      }
      gene_terms[gene].emplace_back(index.first->second, i);
    }
    term_sizes.resize(term_order.size());
    for (auto& gene : gene_terms) {
      auto& terms = gene.second;
      std::sort(terms.begin(), terms.end());
      terms.erase(std::unique(terms.begin(), terms.end(), [](const auto& a, const auto& b) {
        return a.first == b.first;
      }), terms.end());
      for (const auto& term : terms) {
        ++term_sizes[term.first];
      }
    }
  }

  DataFrame test(CharacterVector genes, int min_size, int max_size,
                 Nullable<CharacterVector> universe = R_NilValue) const {
    std::unordered_set<std::string> allowed;
    std::vector<int> filtered_sizes, first_term;
    if (universe.isNotNull()) {
      filtered_sizes.resize(term_order.size());
      first_term.assign(term_order.size(), std::numeric_limits<int>::max());
      for (const auto& value : CharacterVector(universe)) {
        if (CharacterVector::is_na(value)) {
          continue;
        }
        const std::string gene = as<std::string>(value);
        const auto found = gene_terms.find(gene);
        if (found == gene_terms.end() || !allowed.insert(gene).second) {
          continue;
        }
        for (const auto& entry : found->second) {
          ++filtered_sizes[entry.first];
          first_term[entry.first] = std::min(first_term[entry.first], entry.second);
        }
      }
    }
    const bool filtered = universe.isNotNull();
    const std::vector<int>& sizes = filtered ? filtered_sizes : term_sizes;
    std::unordered_set<std::string> query_seen;
    std::vector<int> counts(term_order.size());
    std::vector<std::string> hit_text(term_order.size());
    const int universe_size = static_cast<int>(filtered ? allowed.size() : gene_terms.size());
    for (R_xlen_t i = 0; i < genes.size(); ++i) {
      if (CharacterVector::is_na(genes[i])) {
        continue;
      }
      const std::string gene = as<std::string>(genes[i]);
      const auto found = gene_terms.find(gene);
      if (found == gene_terms.end() || (filtered && !allowed.count(gene)) || !query_seen.insert(gene).second) {
        continue;
      }
      for (const auto& entry : found->second) {
        const int term = entry.first;
        const int size = sizes[term];
        if (size < min_size || size > max_size) {
          continue;
        }
        if (counts[term]++ > 0) {
          hit_text[term] += "/";
        }
        hit_text[term] += gene;
      }
    }

    const int query_size = static_cast<int>(query_seen.size());
    std::vector<std::string> out_id;
    std::vector<std::string> out_description;
    std::vector<std::string> out_gene_id;
    std::vector<int> out_count;
    std::vector<int> out_query_size;
    std::vector<int> out_term_size;
    std::vector<int> out_universe_size;
    std::vector<double> out_pvalue;

    std::vector<int> hit_terms;
    for (std::size_t i = 0; i < term_order.size(); ++i) {
      if (counts[i] != 0) {
        hit_terms.push_back(i);
      }
    }
    if (filtered) {
      std::sort(hit_terms.begin(), hit_terms.end(), [&](int a, int b) {
        return first_term[a] < first_term[b];
      });
    }
    for (int i : hit_terms) {
      const int count = counts[i];
      const auto& term = term_order[i];
      const int term_size = sizes[i];
      const double pvalue = R::phyper(
        static_cast<double>(count - 1),
        static_cast<double>(term_size),
        static_cast<double>(universe_size - term_size),
        static_cast<double>(query_size),
        false,
        false
      );

      out_id.push_back(term);
      std::unordered_map<std::string, std::string>::const_iterator name_it = term_to_name.find(term);
      out_description.push_back(name_it == term_to_name.end() ? term : name_it->second);
      out_gene_id.push_back(std::move(hit_text[i]));
      out_count.push_back(count);
      out_query_size.push_back(query_size);
      out_term_size.push_back(term_size);
      out_universe_size.push_back(universe_size);
      out_pvalue.push_back(pvalue);
    }

    return DataFrame::create(
      _["ID"] = out_id,
      _["Description"] = out_description,
      _["geneID"] = out_gene_id,
      _["Count"] = out_count,
      _["query_size"] = out_query_size,
      _["term_size"] = out_term_size,
      _["universe_size"] = out_universe_size,
      _["pvalue"] = out_pvalue,
      _["stringsAsFactors"] = false
    );
  }
};

// [[Rcpp::export]]
DataFrame ora_hypergeom(
  CharacterVector genes,
  CharacterVector term_ids,
  CharacterVector term_genes,
  CharacterVector term_name_ids,
  CharacterVector term_names,
  int min_size = 10,
  int max_size = 2147483647
) {
  const OraDatabase database(term_ids, term_genes, term_name_ids, term_names);
  return database.test(genes, min_size, max_size);
}

// [[Rcpp::export]]
List ora_hypergeom_batch(
  List genes,
  CharacterVector term_ids,
  CharacterVector term_genes,
  CharacterVector term_name_ids,
  CharacterVector term_names,
  int min_size = 10,
  int max_size = 2147483647,
  Nullable<List> universe = R_NilValue
) {
  const OraDatabase database(term_ids, term_genes, term_name_ids, term_names);
  const List backgrounds = universe.isNotNull() ? List(universe) : List();
  if (universe.isNotNull() && backgrounds.size() != genes.size()) {
    thisutils::log_message("Group-specific backgrounds must match the number of queries", "error");
  }
  List results(genes.size());
  for (R_xlen_t i = 0; i < genes.size(); ++i) {
    results[i] = database.test(as<CharacterVector>(genes[i]), min_size, max_size,
      universe.isNotNull() ? static_cast<SEXP>(backgrounds[i]) : R_NilValue);
  }
  results.attr("names") = genes.attr("names");
  return results;
}


static inline double module_score_difference(
  double feature_sum, double inv_features, double control_sum, double inv_controls
) {
  const volatile double feature_mean = feature_sum * inv_features;
  const volatile double control_mean = control_sum * inv_controls;
  return feature_mean - control_mean;
}

// [[Rcpp::export]]
NumericMatrix module_score_sparse(
  S4 expr,
  List feature_sets,
  List control_sets,
  int n_threads = 0
) {
  IntegerVector dims = expr.slot("Dim");
  const int n_genes = dims[0];
  const int n_cells = dims[1];
  const int n_sets = feature_sets.size();
  if (control_sets.size() != n_sets) {
    thisutils::log_message("feature_sets and control_sets must have the same length", "error");
  }

  IntegerVector row_idx = expr.slot("i");
  IntegerVector col_ptr = expr.slot("p");
  NumericVector values = expr.slot("x");

  NumericMatrix scores(n_cells, n_sets);
  std::vector<std::vector<int> > gene_to_slots(n_genes);
  std::vector<double> feat_sizes(n_sets, 0.0);
  std::vector<double> ctrl_sizes(n_sets, 0.0);
  std::vector<unsigned char> valid_sets(n_sets, 1);
  for (int set_i = 0; set_i < n_sets; ++set_i) {
    IntegerVector feature_idx = feature_sets[set_i];
    IntegerVector control_idx = control_sets[set_i];
    std::vector<int> features;
    std::vector<int> controls;
    features.reserve(feature_idx.size());
    controls.reserve(control_idx.size());
    for (int i = 0; i < feature_idx.size(); ++i) {
      const int gene = feature_idx[i] - 1;
      if (gene >= 0 && gene < n_genes) {
        features.push_back(gene);
      }
    }
    for (int i = 0; i < control_idx.size(); ++i) {
      const int gene = control_idx[i] - 1;
      if (gene >= 0 && gene < n_genes) {
        controls.push_back(gene);
      }
    }
    if (features.empty() || controls.empty()) {
      valid_sets[set_i] = 0;
      continue;
    }
    feat_sizes[set_i] = static_cast<double>(features.size());
    ctrl_sizes[set_i] = static_cast<double>(controls.size());
    const int feat_slot = 2 * set_i;
    const int ctrl_slot = feat_slot + 1;
    for (int gene : features) {
      gene_to_slots[gene].push_back(feat_slot);
    }
    for (int gene : controls) {
      gene_to_slots[gene].push_back(ctrl_slot);
    }
  }

  std::vector<size_t> boundaries(static_cast<size_t>(n_genes) + 1, 0u);
  const size_t n_words = (static_cast<size_t>(n_genes) + 63u) / 64u;
  std::vector<uint64_t> active_bits(n_words, 0ULL);
  for (int gene = 0; gene < n_genes; ++gene) {
    const size_t cnt = gene_to_slots[gene].size();
    boundaries[gene + 1] = boundaries[gene] + cnt;
    if (cnt > 0) {
      active_bits[static_cast<size_t>(gene) >> 6] |= (1ULL << (static_cast<unsigned>(gene) & 63u));
    }
  }
  std::vector<int> memberships;
  memberships.reserve(boundaries.back());
  for (const auto& entries : gene_to_slots) {
    memberships.insert(memberships.end(), entries.begin(), entries.end());
  }
  std::vector<std::vector<int> >().swap(gene_to_slots);

  std::vector<double> inv_feat_sizes(n_sets, 0.0);
  std::vector<double> inv_ctrl_sizes(n_sets, 0.0);
  for (int set_i = 0; set_i < n_sets; ++set_i) {
    if (valid_sets[set_i]) {
      inv_feat_sizes[set_i] = 1.0 / feat_sizes[set_i];
      inv_ctrl_sizes[set_i] = 1.0 / ctrl_sizes[set_i];
    }
  }

  const int* row_ptr = INTEGER(row_idx);
  const int* col_p = INTEGER(col_ptr);
  const double* val_ptr = REAL(values);
  const size_t* bound_ptr = boundaries.data();
  const uint64_t* bits_ptr = active_bits.data();
  const int* mem_ptr = memberships.data();
  double* out_ptr = REAL(scores);

  const int threads = omp_thread_count(n_threads, n_cells);
  const bool use_tiling = (n_sets > 4);
  constexpr int tile_cells = 64;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<double> cell_sums(static_cast<size_t>(2) * n_sets);
    std::vector<double> tile_buf(use_tiling ? static_cast<size_t>(n_sets) * tile_cells : 0u);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int tile_start = 0; tile_start < n_cells; tile_start += tile_cells) {
      const int tile_end = std::min(n_cells, tile_start + tile_cells);
      const int tile_len = tile_end - tile_start;
      for (int c_off = 0; c_off < tile_len; ++c_off) {
        const int cell = tile_start + c_off;
        std::fill(cell_sums.begin(), cell_sums.end(), 0.0);
        const int start = col_p[cell];
        const int end = col_p[cell + 1];
        for (int ptr = start; ptr < end; ++ptr) {
          const int gene = row_ptr[ptr];
          if (gene < 0 || gene >= n_genes) continue;
          if (!(bits_ptr[static_cast<size_t>(gene) >> 6] & (1ULL << (static_cast<unsigned>(gene) & 63u)))) {
            continue;
          }
          const double value = val_ptr[ptr];
          if (!R_finite(value) || value == 0.0) {
            continue;
          }
          const size_t b0 = bound_ptr[gene];
          const size_t b1 = bound_ptr[gene + 1];
          for (size_t k = b0; k < b1; ++k) {
            cell_sums[mem_ptr[k]] += value;
          }
        }
        if (use_tiling) {
          for (int set_i = 0; set_i < n_sets; ++set_i) {
            tile_buf[static_cast<size_t>(set_i) * tile_len + c_off] = valid_sets[set_i]
              ? module_score_difference(cell_sums[2 * set_i], inv_feat_sizes[set_i],
                                        cell_sums[2 * set_i + 1], inv_ctrl_sizes[set_i])
              : R_NaN;
          }
        } else {
          for (int set_i = 0; set_i < n_sets; ++set_i) {
            out_ptr[static_cast<size_t>(set_i) * n_cells + cell] = valid_sets[set_i]
              ? module_score_difference(cell_sums[2 * set_i], inv_feat_sizes[set_i],
                                        cell_sums[2 * set_i + 1], inv_ctrl_sizes[set_i])
              : R_NaN;
          }
        }
      }
      if (use_tiling) {
        for (int set_i = 0; set_i < n_sets; ++set_i) {
          std::memcpy(
            out_ptr + static_cast<size_t>(set_i) * n_cells + tile_start,
            tile_buf.data() + static_cast<size_t>(set_i) * tile_len,
            static_cast<size_t>(tile_len) * sizeof(double)
          );
        }
      }
    }
  }

  return scores;
}

static double quantile_type7(const std::vector<double>& x, double prob) {
  if (x.empty()) {
    return R_NaN;
  }
  if (x.size() == 1) {
    return x[0];
  }
  const double h = 1.0 + (static_cast<double>(x.size()) - 1.0) * prob;
  const int h_floor = static_cast<int>(std::floor(h));
  const double frac = h - static_cast<double>(h_floor);
  const double lower = x[static_cast<std::size_t>(h_floor - 1)];
  if (h_floor >= static_cast<int>(x.size())) {
    return lower;
  }
  const double upper = x[static_cast<std::size_t>(h_floor)];
  return lower + frac * (upper - lower);
}

static double log2_fraction_diff(
  int count_1,
  int total_1,
  int count_2,
  int total_2,
  double pseudocount
) {
  const double frac_1 = static_cast<double>(count_1) / static_cast<double>(total_1);
  const double frac_2 = static_cast<double>(count_2) / static_cast<double>(total_2);
  return std::log((frac_1 + pseudocount) / (frac_2 + pseudocount)) / std::log(2.0);
}

// [[Rcpp::export]]
DataFrame proportion_permutation(
  IntegerVector sample_ids,
  IntegerVector cluster_ids,
  CharacterVector cluster_levels,
  int n_permutations,
  double pseudocount = 1e-8,
  bool verbose = false
) {
  if (sample_ids.size() != cluster_ids.size()) {
    thisutils::log_message("sample_ids and cluster_ids must have the same length", "error");
  }
  const int n_cells = sample_ids.size();
  const int n_clusters = cluster_levels.size();
  if (n_cells == 0 || n_clusters == 0) {
    return DataFrame::create(
      _["clusters"] = CharacterVector(0),
      _["fraction_1"] = NumericVector(0),
      _["fraction_2"] = NumericVector(0),
      _["obs_log2FD"] = NumericVector(0),
      _["pval"] = NumericVector(0),
      _["boot_mean_log2FD"] = NumericVector(0),
      _["boot_CI_2.5"] = NumericVector(0),
      _["boot_CI_97.5"] = NumericVector(0),
      _["stringsAsFactors"] = false
    );
  }

  std::vector<unsigned char> labels(n_cells);
  std::vector<int> clusters(n_cells);
  std::vector<int> group1_clusters;
  std::vector<int> group2_clusters;
  int total_1 = 0;
  int total_2 = 0;
  std::vector<int> obs_1(n_clusters, 0);
  std::vector<int> obs_2(n_clusters, 0);
  for (int i = 0; i < n_cells; ++i) {
    const int label = sample_ids[i];
    const int cluster = cluster_ids[i] - 1;
    if ((label != 1 && label != 2) || cluster < 0 || cluster >= n_clusters) {
      thisutils::log_message("sample_ids must be 1/2 and cluster_ids must be within cluster_levels", "error");
    }
    labels[i] = label;
    clusters[i] = cluster;
    if (label == 1) {
      ++total_1;
      ++obs_1[cluster];
      group1_clusters.push_back(cluster);
    } else {
      ++total_2;
      ++obs_2[cluster];
      group2_clusters.push_back(cluster);
    }
  }
  if (total_1 == 0 || total_2 == 0) {
    thisutils::log_message("Both comparison groups must contain cells", "error");
  }

  std::vector<double> obs_log2(n_clusters);
  std::vector<int> increased(n_clusters, 0);
  std::vector<int> decreased(n_clusters, 0);
  for (int k = 0; k < n_clusters; ++k) {
    obs_log2[k] = log2_fraction_diff(obs_1[k], total_1, obs_2[k], total_2, pseudocount);
  }

  std::vector<unsigned char> perm_labels(labels);
  std::vector<int> perm_1(n_clusters, 0);
  std::vector<int> cluster_total(n_clusters);
  for (int k = 0; k < n_clusters; ++k) {
    cluster_total[k] = obs_1[k] + obs_2[k];
  }
  thisutils::cli_progress progress(
    2 * n_permutations,
    verbose,
    "Run proportion permutation and bootstrap"
  );
  for (int perm = 0; perm < n_permutations; ++perm) {
    if (thisutils::should_check_interrupt(perm, 2 * n_permutations, verbose)) {
      Rcpp::checkUserInterrupt();
    }
    progress.set(perm);
    perm_labels = labels;
    for (int i = n_cells - 1; i > 0; --i) {
      const int j = static_cast<int>(unif_rand() * static_cast<double>(i + 1));
      std::swap(perm_labels[i], perm_labels[j]);
    }
    std::fill(perm_1.begin(), perm_1.end(), 0);
    for (int i = 0; i < n_cells; ++i) {
      perm_1[clusters[i]] += (perm_labels[i] == 1);
    }
    for (int k = 0; k < n_clusters; ++k) {
      const double perm_log2 = log2_fraction_diff(
        perm_1[k], total_1, cluster_total[k] - perm_1[k], total_2, pseudocount
      );
      if (obs_log2[k] <= perm_log2) {
        ++increased[k];
      }
      if (obs_log2[k] >= perm_log2) {
        ++decreased[k];
      }
    }
  }
  progress.set(n_permutations);

  std::vector<double> boot_values(static_cast<std::size_t>(n_clusters) * std::max(1, n_permutations), R_NaN);
  std::vector<int> boot_1(n_clusters, 0);
  std::vector<int> boot_2(n_clusters, 0);
  for (int perm = 0; perm < n_permutations; ++perm) {
    const int progress_value = n_permutations + perm;
    if (thisutils::should_check_interrupt(progress_value, 2 * n_permutations, verbose)) {
      Rcpp::checkUserInterrupt();
    }
    progress.set(progress_value);
    std::fill(boot_1.begin(), boot_1.end(), 0);
    std::fill(boot_2.begin(), boot_2.end(), 0);
    for (int i = 0; i < total_1; ++i) {
      const int draw = static_cast<int>(unif_rand() * static_cast<double>(total_1));
      ++boot_1[group1_clusters[draw]];
    }
    for (int i = 0; i < total_2; ++i) {
      const int draw = static_cast<int>(unif_rand() * static_cast<double>(total_2));
      ++boot_2[group2_clusters[draw]];
    }
    for (int k = 0; k < n_clusters; ++k) {
      boot_values[static_cast<std::size_t>(k) * n_permutations + perm] =
        log2_fraction_diff(boot_1[k], total_1, boot_2[k], total_2, pseudocount);
    }
  }
  progress.set(2 * n_permutations, true);

  NumericVector fraction_1(n_clusters);
  NumericVector fraction_2(n_clusters);
  NumericVector pval(n_clusters);
  NumericVector boot_mean(n_clusters);
  NumericVector boot_low(n_clusters);
  NumericVector boot_high(n_clusters);

  for (int k = 0; k < n_clusters; ++k) {
    fraction_1[k] = static_cast<double>(obs_1[k]) / static_cast<double>(total_1);
    fraction_2[k] = static_cast<double>(obs_2[k]) / static_cast<double>(total_2);
    pval[k] = obs_log2[k] > 0.0 ?
      (static_cast<double>(increased[k] + 1) / static_cast<double>(n_permutations + 1)) :
      (static_cast<double>(decreased[k] + 1) / static_cast<double>(n_permutations + 1));

    std::vector<double> one_cluster;
    one_cluster.reserve(n_permutations);
    double sum = 0.0;
    for (int perm = 0; perm < n_permutations; ++perm) {
      const double value = boot_values[static_cast<std::size_t>(k) * n_permutations + perm];
      if (R_finite(value)) {
        one_cluster.push_back(value);
        sum += value;
      }
    }
    if (one_cluster.empty()) {
      boot_mean[k] = R_NaN;
      boot_low[k] = R_NaN;
      boot_high[k] = R_NaN;
    } else {
      boot_mean[k] = sum / static_cast<double>(one_cluster.size());
      std::sort(one_cluster.begin(), one_cluster.end());
      boot_low[k] = quantile_type7(one_cluster, 0.025);
      boot_high[k] = quantile_type7(one_cluster, 0.975);
    }
  }

  return DataFrame::create(
    _["clusters"] = cluster_levels,
    _["fraction_1"] = fraction_1,
    _["fraction_2"] = fraction_2,
    _["obs_log2FD"] = obs_log2,
    _["pval"] = pval,
    _["boot_mean_log2FD"] = boot_mean,
    _["boot_CI_2.5"] = boot_low,
    _["boot_CI_97.5"] = boot_high,
    _["stringsAsFactors"] = false
  );
}

// [[Rcpp::export]]
NumericMatrix ssgsea_rank_dense(
  S4 expr,
  List gene_sets,
  double alpha = 0.25,
  bool normalize = true,
  int n_threads = 1
) {
  IntegerVector dims = expr.slot("Dim");
  const int n_genes = dims[0];
  const int n_cells = dims[1];
  const int n_sets = gene_sets.size();

  IntegerVector row_idx_vec = expr.slot("i");
  IntegerVector col_ptr_vec = expr.slot("p");
  NumericVector values_vec = expr.slot("x");

  const auto* row_idx = row_idx_vec.begin();
  const auto* col_ptr = col_ptr_vec.begin();
  const auto* values = values_vec.begin();
  std::vector<std::vector<int> > sets(n_sets);
  std::vector<int> set_sizes(n_sets, 0);
  std::vector<unsigned char> valid_sets(n_sets, 0);
  std::vector<int> set_gene_union;
  set_gene_union.reserve(n_sets * 64);
  for (int set_i = 0; set_i < n_sets; ++set_i) {
    IntegerVector genes = gene_sets[set_i];
    sets[set_i].reserve(genes.size());
    for (int gene_i = 0; gene_i < genes.size(); ++gene_i) {
      const int gene = genes[gene_i] - 1;
      if (gene >= 0 && gene < n_genes) {
        sets[set_i].push_back(gene);
        set_gene_union.push_back(gene);
      }
    }
    std::sort(sets[set_i].begin(), sets[set_i].end());
    sets[set_i].erase(std::unique(sets[set_i].begin(), sets[set_i].end()), sets[set_i].end());
    set_sizes[set_i] = static_cast<int>(sets[set_i].size());
    valid_sets[set_i] = (set_sizes[set_i] > 0 && set_sizes[set_i] < n_genes) ? 1 : 0;
  }
  std::sort(set_gene_union.begin(), set_gene_union.end());
  set_gene_union.erase(std::unique(set_gene_union.begin(), set_gene_union.end()), set_gene_union.end());

  NumericMatrix scores(n_cells, n_sets);
  std::vector<double> rank_weights(n_genes + 1);
  for (int rank = 0; rank <= n_genes; ++rank) {
    rank_weights[rank] = std::pow(static_cast<double>(rank), alpha);
  }
  double min_score = R_PosInf;
  double max_score = R_NegInf;

  const double total_position_sum = static_cast<double>(n_genes) *
    static_cast<double>(n_genes + 1) / 2.0;

  const int threads = omp_thread_count(n_threads, n_cells);
  auto* out = scores.begin();
  const double missing = R_NaN;
  struct Workspace {
    std::vector<int> position_by_gene, nonzero_genes, nz_order;
    std::vector<double> rank_weight_by_gene, nonzero_values;
    std::vector<unsigned char> is_nonzero;
  };
  std::vector<Workspace> work(threads);
  for (auto& w : work) {
    w.position_by_gene.resize(n_genes);
    w.rank_weight_by_gene.resize(n_genes);
    w.is_nonzero.resize(n_genes);
    w.nonzero_genes.reserve(n_genes);
    w.nonzero_values.reserve(n_genes);
    w.nz_order.reserve(n_genes);
  }
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int t = 0; t < threads; ++t) {
    auto& w = work[t];
    auto& position_by_gene = w.position_by_gene;
    auto& rank_weight_by_gene = w.rank_weight_by_gene;
    auto& is_nonzero = w.is_nonzero;
    auto& nonzero_genes = w.nonzero_genes;
    auto& nonzero_values = w.nonzero_values;
    auto& nz_order = w.nz_order;
    for (int cell = t; cell < n_cells; cell += threads) {
      nonzero_genes.clear();
      nonzero_values.clear();
      int n_negative = 0;
      int freq[256] = {};
      bool discrete = true;

      for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
        const int gene = row_idx[ptr];
        const double value = values[ptr];
        if (!std::isfinite(value) || value == 0.0) {
          continue;
        }
        nonzero_genes.push_back(gene);
        nonzero_values.push_back(value);
        is_nonzero[gene] = 1;
        n_negative += value < 0.0;
        if (value > 0 && value < 256 && static_cast<int>(value) == value) {
          ++freq[static_cast<int>(value)];
        } else {
          discrete = false;
        }
      }

      const int n_nonzero = static_cast<int>(nonzero_genes.size());
      const int n_zero = n_genes - n_nonzero;

      if (n_nonzero > 0) {
        nz_order.resize(n_nonzero);
        if (discrete) {
          int offset = 0;
          for (int& count : freq) {
            const int size = count;
            count = offset;
            offset += size;
          }
          for (int i = 0; i < n_nonzero; ++i) {
            nz_order[freq[static_cast<int>(nonzero_values[i])]++] = i;
          }
        } else {
          std::iota(nz_order.begin(), nz_order.end(), 0);
          std::sort(
            nz_order.begin(),
            nz_order.end(),
            [&](int a, int b) {
              if (nonzero_values[a] < nonzero_values[b]) return true;
              if (nonzero_values[a] > nonzero_values[b]) return false;
              return nonzero_genes[a] < nonzero_genes[b];
            }
          );
        }

        int tie_start = 0;
        while (tie_start < n_nonzero) {
          int tie_end = tie_start + 1;
          const double tie_value = nonzero_values[nz_order[tie_start]];
          while (
            tie_end < n_nonzero &&
            nonzero_values[nz_order[tie_end]] == tie_value
          ) {
            ++tie_end;
          }
          const double zero_offset = (tie_value > 0.0) ? static_cast<double>(n_zero) : 0.0;
          const double rank_val = zero_offset +
            (static_cast<double>(tie_start + 1) + static_cast<double>(tie_end)) / 2.0;
          const int rank_int = static_cast<int>(rank_val);
          const int first_position = n_genes - static_cast<int>(zero_offset) - tie_end + 1;
          for (int pos = tie_start; pos < tie_end; ++pos) {
            const int gene = nonzero_genes[nz_order[pos]];
            position_by_gene[gene] = first_position + pos - tie_start;
            rank_weight_by_gene[gene] = rank_weights[rank_int];
          }
          tie_start = tie_end;
        }

      }

      if (n_zero > 0) {
        const int zero_start = n_nonzero - n_negative;
        const int zero_rank = n_negative + (n_zero + 1) / 2;
        int nonzero_leq = 0;
        for (int gene : set_gene_union) {
          while (nonzero_leq < n_nonzero && nonzero_genes[nonzero_leq] <= gene) {
            ++nonzero_leq;
          }
          if (is_nonzero[gene] == 0) {
            position_by_gene[gene] = zero_start + gene + 1 - nonzero_leq;
            rank_weight_by_gene[gene] = rank_weights[zero_rank];
          }
        }
      }

      for (int set_i = 0; set_i < n_sets; ++set_i) {
        const std::vector<int>& set = sets[set_i];
        const int set_size = set_sizes[set_i];
        if (!valid_sets[set_i]) {
          out[cell + static_cast<std::size_t>(set_i) * n_cells] = missing;
          continue;
        }

        double in_weight_sum = 0.0;
        double in_weighted_position_sum = 0.0;
        double in_position_sum = 0.0;
        for (std::vector<int>::const_iterator it = set.begin(); it != set.end(); ++it) {
          const int gene = *it;
          const double inverse_position = static_cast<double>(n_genes - position_by_gene[gene] + 1);
          const double gene_weight = rank_weight_by_gene[gene];
          in_weight_sum += gene_weight;
          in_weighted_position_sum += gene_weight * inverse_position;
          in_position_sum += inverse_position;
        }

        if (in_weight_sum <= 0.0 || n_genes == set_size) {
          out[cell + static_cast<std::size_t>(set_i) * n_cells] = missing;
          continue;
        }

        const double in_step = in_weighted_position_sum / in_weight_sum;
        const double out_step = (total_position_sum - in_position_sum) /
          static_cast<double>(n_genes - set_size);
        const double score = in_step - out_step;
        out[cell + static_cast<std::size_t>(set_i) * n_cells] = score;

      }

      for (int i = 0; i < n_nonzero; ++i) {
        is_nonzero[nonzero_genes[i]] = 0;
      }
    }

  }
  if (normalize) {
    for (double score : scores) {
      if (std::isfinite(score)) {
        min_score = std::min(min_score, score);
        max_score = std::max(max_score, score);
      }
    }
    const double range = max_score - min_score;
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      for (int cell = 0; cell < n_cells; ++cell) {
        scores(cell, set_i) = scores(cell, set_i) / range;
      }
    }
  }

  return scores;
}

// [[Rcpp::export]]
NumericMatrix zscore_dense(
  S4 expr,
  List gene_sets,
  int min_size = 1,
  int max_size = 2147483647,
  bool sparse_standardize = false,
  bool sparse_standardize_full = false
) {
  IntegerVector dims = expr.slot("Dim");
  const int n_genes = dims[0];
  const int n_cells = dims[1];
  const int n_sets = gene_sets.size();

  IntegerVector row_idx = expr.slot("i");
  IntegerVector col_ptr = expr.slot("p");
  NumericVector values = expr.slot("x");

  std::vector<std::vector<int> > gene_to_sets(n_genes);
  std::vector<unsigned char> gene_needed(n_genes, 0);
  std::vector<int> set_sizes(n_sets, 0);
  std::vector<double> inv_sqrt_size(n_sets, 1.0);
  for (int set_i = 0; set_i < n_sets; ++set_i) {
    IntegerVector genes = gene_sets[set_i];
    std::vector<int> seen;
    seen.reserve(genes.size());
    for (int gene_i = 0; gene_i < genes.size(); ++gene_i) {
      const int gene = genes[gene_i] - 1;
      if (gene >= 0 && gene < n_genes) {
        seen.push_back(gene);
      }
    }
    std::sort(seen.begin(), seen.end());
    seen.erase(std::unique(seen.begin(), seen.end()), seen.end());
    for (std::vector<int>::const_iterator it = seen.begin(); it != seen.end(); ++it) {
      const int gene = *it;
      gene_to_sets[gene].push_back(set_i);
      gene_needed[gene] = 1;
      ++set_sizes[set_i];
    }
    if (set_sizes[set_i] > 0) {
      inv_sqrt_size[set_i] = 1.0 / std::sqrt(static_cast<double>(set_sizes[set_i]));
    }
  }

  std::vector<double> gene_sums(n_genes, 0.0);
  std::vector<double> gene_sq_sums(n_genes, 0.0);
  std::vector<int> gene_nonzero_counts(n_genes, 0);
  std::vector<double> gene_nonzero_mins(n_genes, R_PosInf);
  std::vector<double> gene_nonzero_maxs(n_genes, R_NegInf);

  for (int cell = 0; cell < n_cells; ++cell) {
    for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
      const int gene = row_idx[ptr];
      const double value = values[ptr];
      if (gene_needed[gene] && R_finite(value)) {
        gene_sums[gene] += value;
        gene_sq_sums[gene] += value * value;
        if (value != 0.0) {
          ++gene_nonzero_counts[gene];
          gene_nonzero_mins[gene] = std::min(gene_nonzero_mins[gene], value);
          gene_nonzero_maxs[gene] = std::max(gene_nonzero_maxs[gene], value);
        }
      }
    }
  }

  std::vector<double> gene_means(n_genes, 0.0);
  std::vector<double> gene_sds(n_genes, 1.0);
  if (n_cells > 1) {
    for (int gene = 0; gene < n_genes; ++gene) {
      if (!gene_needed[gene]) {
        gene_means[gene] = R_NaN;
        gene_sds[gene] = R_NaN;
        continue;
      }
      const int standardize_count = sparse_standardize ? gene_nonzero_counts[gene] : n_cells;
      const bool constant_nonzero = gene_nonzero_counts[gene] > 0 &&
        gene_nonzero_mins[gene] == gene_nonzero_maxs[gene];
      if (standardize_count <= 1 || (sparse_standardize_full && constant_nonzero)) {
        gene_means[gene] = R_NaN;
        gene_sds[gene] = R_NaN;
        continue;
      }
      gene_means[gene] = gene_sums[gene] / static_cast<double>(standardize_count);
      double var_val = (gene_sq_sums[gene] -
        static_cast<double>(standardize_count) * gene_means[gene] * gene_means[gene]) /
        static_cast<double>(standardize_count - 1);
      if (var_val < 0.0 && var_val > -1e-12) {
        var_val = 0.0;
      }
      if (R_finite(var_val) && var_val > 0.0) {
        gene_sds[gene] = std::sqrt(var_val);
      } else {
        gene_means[gene] = R_NaN;
        gene_sds[gene] = R_NaN;
      }
    }
  }
  std::vector<double>().swap(gene_sums);
  std::vector<double>().swap(gene_sq_sums);
  std::vector<int>().swap(gene_nonzero_counts);
  std::vector<double>().swap(gene_nonzero_mins);
  std::vector<double>().swap(gene_nonzero_maxs);

  NumericMatrix scores(n_cells, n_sets);
  std::vector<double> zero_sum(n_sets, 0.0);
  std::vector<int> valid_set_sizes(n_sets, 0);
  for (int gene = 0; gene < n_genes; ++gene) {
    if (!R_finite(gene_means[gene]) || !R_finite(gene_sds[gene]) || gene_sds[gene] <= 0.0) {
      continue;
    }
    const std::vector<int>& sets_for_gene = gene_to_sets[gene];
    if (sets_for_gene.empty()) continue;
    const double zero_contrib = sparse_standardize
      ? 0.0 : -gene_means[gene] / gene_sds[gene];
    for (std::vector<int>::const_iterator it = sets_for_gene.begin(); it != sets_for_gene.end(); ++it) {
      zero_sum[*it] += zero_contrib;
      ++valid_set_sizes[*it];
    }
  }
  for (int cell = 0; cell < n_cells; ++cell) {
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      scores(cell, set_i) = (valid_set_sizes[set_i] >= min_size && valid_set_sizes[set_i] <= max_size)
        ? zero_sum[set_i] : R_NaN;
    }
  }
  for (int cell = 0; cell < n_cells; ++cell) {
    for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
      const int gene = row_idx[ptr];
      const double value = values[ptr];
      if (!R_finite(value) || !R_finite(gene_sds[gene]) || gene_sds[gene] <= 0.0) continue;
      const std::vector<int>& sets_for_gene = gene_to_sets[gene];
      if (sets_for_gene.empty()) continue;
      const double contrib = sparse_standardize
        ? (value - gene_means[gene]) / gene_sds[gene]
        : value / gene_sds[gene];
      for (std::vector<int>::const_iterator it = sets_for_gene.begin(); it != sets_for_gene.end(); ++it) {
        scores(cell, *it) += contrib;
      }
    }
  }
  for (int cell = 0; cell < n_cells; ++cell) {
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      if (R_finite(scores(cell, set_i))) {
        scores(cell, set_i) *= (valid_set_sizes[set_i] > 0)
          ? 1.0 / std::sqrt(static_cast<double>(valid_set_sizes[set_i]))
          : inv_sqrt_size[set_i];
      }
    }
  }

  return scores;
}

// [[Rcpp::export]]
NumericMatrix plage_dense(
  S4 expr,
  List gene_sets,
  int min_size = 1,
  int max_size = 2147483647,
  bool dense_standardize = false
) {
  IntegerVector dims = expr.slot("Dim");
  const int n_genes = dims[0];
  const int n_cells = dims[1];
  const int n_sets = gene_sets.size();

  IntegerVector row_idx = expr.slot("i");
  IntegerVector col_ptr = expr.slot("p");
  NumericVector values = expr.slot("x");

  std::vector<std::vector<int> > sets(n_sets);
  std::vector<unsigned char> row_needed(n_genes, 0);
  for (int set_i = 0; set_i < n_sets; ++set_i) {
    IntegerVector genes = gene_sets[set_i];
    sets[set_i].reserve(genes.size());
    for (int gene_i = 0; gene_i < genes.size(); ++gene_i) {
      const int gene = genes[gene_i] - 1;
      if (gene >= 0 && gene < n_genes) {
        sets[set_i].push_back(gene);
      }
    }
    std::sort(sets[set_i].begin(), sets[set_i].end());
    sets[set_i].erase(std::unique(sets[set_i].begin(), sets[set_i].end()), sets[set_i].end());
    for (std::vector<int>::const_iterator it = sets[set_i].begin(); it != sets[set_i].end(); ++it) {
      row_needed[*it] = 1;
    }
  }

  std::vector<int> row_counts(n_genes, 0);
  std::vector<double> row_sums(n_genes, 0.0);
  std::vector<double> row_sq_sums(n_genes, 0.0);
  std::vector<double> row_nonzero_mins(n_genes, R_PosInf);
  std::vector<double> row_nonzero_maxs(n_genes, R_NegInf);

  for (int cell = 0; cell < n_cells; ++cell) {
    for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
      const int gene = row_idx[ptr];
      const double value = values[ptr];
      if (row_needed[gene] && R_finite(value) && value != 0.0) {
        ++row_counts[gene];
        row_sums[gene] += value;
        row_sq_sums[gene] += value * value;
        row_nonzero_mins[gene] = std::min(row_nonzero_mins[gene], value);
        row_nonzero_maxs[gene] = std::max(row_nonzero_maxs[gene], value);
      }
    }
  }

  std::vector<int> row_ptr(n_genes + 1, 0);
  for (int gene = 0; gene < n_genes; ++gene) {
    row_ptr[gene + 1] = row_ptr[gene] + row_counts[gene];
  }
  const int nnz = row_ptr[n_genes];
  std::vector<int> row_cursor(row_ptr);
  std::vector<int> row_cells(nnz);
  std::vector<double> row_values(nnz);

  for (int cell = 0; cell < n_cells; ++cell) {
    for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
      const int gene = row_idx[ptr];
      const double value = values[ptr];
      if (row_needed[gene] && R_finite(value) && value != 0.0) {
        const int out = row_cursor[gene]++;
        row_cells[out] = cell;
        row_values[out] = value;
      }
    }
  }
  std::vector<int>().swap(row_cursor);

  std::vector<double> row_means(n_genes, R_NaN);
  std::vector<double> row_sds(n_genes, R_NaN);
  std::vector<unsigned char> row_valid(n_genes, 0);
  std::vector<double> orient_row_means(n_genes, R_NaN);
  std::vector<double> orient_row_sds(n_genes, R_NaN);
  std::vector<unsigned char> orient_row_valid(n_genes, 0);
  if (n_cells > 1) {
    for (int gene = 0; gene < n_genes; ++gene) {
      if (!row_needed[gene]) {
        continue;
      }
      if (row_counts[gene] > 0 && row_nonzero_mins[gene] == row_nonzero_maxs[gene]) {
        continue;
      }
      const int standardize_count = dense_standardize ? n_cells : row_counts[gene];
      if (standardize_count > 1) {
        const double mean = row_sums[gene] / static_cast<double>(standardize_count);
        double var = (row_sq_sums[gene] - static_cast<double>(standardize_count) * mean * mean) /
          static_cast<double>(standardize_count - 1);
        if (var < 0.0 && var > -1e-12) {
          var = 0.0;
        }
        if (R_finite(var) && var > 0.0) {
          row_means[gene] = mean;
          row_sds[gene] = std::sqrt(var);
          row_valid[gene] = 1;
        }
      }

      const double orient_mean = row_sums[gene] / static_cast<double>(n_cells);
      double orient_var = (row_sq_sums[gene] -
        static_cast<double>(n_cells) * orient_mean * orient_mean) /
        static_cast<double>(n_cells - 1);
      if (orient_var < 0.0 && orient_var > -1e-12) {
        orient_var = 0.0;
      }
      if (R_finite(orient_var) && orient_var > 0.0) {
        orient_row_means[gene] = orient_mean;
        orient_row_sds[gene] = std::sqrt(orient_var);
        orient_row_valid[gene] = 1;
      }
    }
  }
  std::vector<int>().swap(row_counts);
  std::vector<double>().swap(row_nonzero_mins);
  std::vector<double>().swap(row_nonzero_maxs);

  NumericMatrix scores(n_cells, n_sets);
  for (int set_i = 0; set_i < n_sets; ++set_i) {
    const std::vector<int>& set = sets[set_i];
    std::vector<int> valid_genes;
    valid_genes.reserve(set.size());
    for (std::vector<int>::const_iterator it = set.begin(); it != set.end(); ++it) {
      if (row_valid[*it]) {
        valid_genes.push_back(*it);
      }
    }

    const int effective_size = static_cast<int>(valid_genes.size());
    if (effective_size < min_size || effective_size > max_size || n_cells <= 1) {
      for (int cell = 0; cell < n_cells; ++cell) {
        scores(cell, set_i) = R_NaN;
      }
      continue;
    }

    arma::mat z(
      static_cast<arma::uword>(effective_size),
      static_cast<arma::uword>(n_cells),
      arma::fill::none
    );
    if (dense_standardize) {
      for (int row = 0; row < effective_size; ++row) {
        const int gene = valid_genes[row];
        z(row, 0) = -row_means[gene] / row_sds[gene];
      }
      const double* zeros = z.colptr(0);
      for (int cell = 1; cell < n_cells; ++cell) {
        std::copy_n(zeros, effective_size, z.colptr(cell));
      }
    } else {
      z.zeros();
    }
    for (int row = 0; row < effective_size; ++row) {
      const int gene = valid_genes[row];
      const int row_start = row_ptr[gene];
      const int row_end = row_ptr[gene + 1];
      for (int ptr = row_start; ptr < row_end; ++ptr) {
        const int cell = row_cells[ptr];
        z(static_cast<arma::uword>(row), static_cast<arma::uword>(cell)) =
          (row_values[ptr] - row_means[gene]) / row_sds[gene];
      }
    }

    arma::vec first_v;
    bool ok = false;
    if (effective_size < n_cells && effective_size <= 1024) {
      arma::mat gene_cov = z * z.t();
      arma::vec u;
      bool leading_ok = false;
      if (effective_size >= 64) {
        Eigen::Map<const Eigen::MatrixXd> gene_cov_eigen(
          gene_cov.memptr(), effective_size, effective_size
        );
        Spectra::DenseSymMatProd<double> op(gene_cov_eigen);
        const int n_eigen = 2;
        const int ncv = std::min(effective_size, 10);
        Spectra::SymEigsSolver<
          double,
          Spectra::LARGEST_ALGE,
          Spectra::DenseSymMatProd<double>
        > eigs(&op, n_eigen, ncv);
        Eigen::VectorXd initial(effective_size);
        for (int row = 0; row < effective_size; ++row) {
          initial(row) = std::sin(0.5 * static_cast<double>(row + 1)) +
            std::cos(0.17 * static_cast<double>(row + 1));
        }
        eigs.init(initial.data());
        const int nconv = eigs.compute(
          3000, 1e-14, Spectra::LARGEST_ALGE
        );
        if (eigs.info() == Spectra::SUCCESSFUL && nconv >= n_eigen) {
          const Eigen::VectorXd values_top = eigs.eigenvalues();
          const double gap_scale = std::max(1.0, std::abs(values_top(0)));
          if (R_finite(values_top(0)) && R_finite(values_top(1)) &&
              values_top(0) - values_top(1) > 1e-12 * gap_scale) {
            const Eigen::VectorXd u_top = eigs.eigenvectors().col(0);
            u.set_size(static_cast<arma::uword>(effective_size));
            for (int row = 0; row < effective_size; ++row) {
              u(static_cast<arma::uword>(row)) = u_top(row);
            }
            leading_ok = true;
          }
        }
      }
      if (!leading_ok) {
        arma::vec eigval;
        arma::mat eigvec;
        leading_ok = arma::eig_sym(eigval, eigvec, gene_cov);
        if (leading_ok && eigvec.n_cols > 0) {
          u = eigvec.col(eigvec.n_cols - 1);
        }
      }
      if (leading_ok && u.n_elem > 0) {
        first_v = z.t() * u;
        double norm_val = arma::norm(first_v, 2);
        if (norm_val > 0.0) {
          first_v /= norm_val;
          ok = true;
        }
      }
    } else if (n_cells <= 256) {
      arma::mat crossprod = z.t() * z;
      arma::vec eigval;
      arma::mat eigvec;
      ok = arma::eig_sym(eigval, eigvec, crossprod);
      if (ok && eigvec.n_cols > 0) {
        first_v = eigvec.col(eigvec.n_cols - 1);
      }
    } else {
      arma::mat u;
      arma::vec s;
      arma::mat v;
      ok = arma::svd_econ(
        u,
        s,
        v,
        z,
        "right",
        "dc"
      );
      if (ok && v.n_cols > 0) {
        first_v = v.col(0);
      }
    }

    if (!ok || first_v.n_elem == 0) {
      for (int cell = 0; cell < n_cells; ++cell) {
        scores(cell, set_i) = R_NaN;
      }
      continue;
    }

    double direction = 1.0;
    double dot = 0.0;
    std::vector<double> mean_z_by_cell(n_cells, 0.0);
    int orient_size = 0;
    for (std::vector<int>::const_iterator it = set.begin(); it != set.end(); ++it) {
      const int gene = *it;
      if (!orient_row_valid[gene]) {
        continue;
      }
      ++orient_size;
      const double zero_contrib = -orient_row_means[gene] / orient_row_sds[gene];
      for (int cell = 0; cell < n_cells; ++cell) {
        mean_z_by_cell[cell] += zero_contrib;
      }
      const int row_start = row_ptr[gene];
      const int row_end = row_ptr[gene + 1];
      for (int ptr = row_start; ptr < row_end; ++ptr) {
        mean_z_by_cell[row_cells[ptr]] +=
          row_values[ptr] / orient_row_sds[gene];
      }
    }
    if (orient_size > 0) {
      for (int cell = 0; cell < n_cells; ++cell) {
        const double mean_z = mean_z_by_cell[cell] / static_cast<double>(orient_size);
        dot += first_v(static_cast<arma::uword>(cell)) * mean_z;
      }
    }
    if (R_finite(dot) && dot < 0.0) {
      direction = -1.0;
    }

    for (int cell = 0; cell < n_cells; ++cell) {
      scores(cell, set_i) = direction * first_v(static_cast<arma::uword>(cell));
    }
  }

  return scores;
}

// [[Rcpp::export(rng = false)]]
Rcpp::LogicalVector gsva_constant_stored_rows(Rcpp::S4 x) {
  const Rcpp::IntegerVector dim = x.slot("Dim");
  const Rcpp::IntegerVector row = x.slot("i");
  const Rcpp::NumericVector values = x.slot("x");
  const int rows = dim[0];
  std::vector<double> first(rows);
  std::vector<unsigned char> state(rows);
  for (R_xlen_t k = 0; k < values.size(); ++k) {
    const int gene = row[k];
    if (gene < 0 || gene >= rows) {
      continue;
    }
    if (state[gene] == 0) {
      first[gene] = values[k];
      state[gene] = ISNAN(values[k]) ? 2 : 1;
    } else if (state[gene] == 1 && values[k] != first[gene]) {
      state[gene] = 2;
    }
  }
  Rcpp::LogicalVector constant(rows);
  for (int gene = 0; gene < rows; ++gene) {
    constant[gene] = state[gene] == 1;
  }
  return constant;
}

static const std::vector<double>& gsva_gaussian_pnorm_table() {
  static std::vector<double> table;
  if (table.empty()) {
    table.reserve(10001);
    for (int i = 0; i <= 10000; ++i) {
      table.push_back(R::pnorm(
        10.0 * static_cast<double>(i) / 10000.0,
        0.0,
        1.0,
        true,
        false
      ));
    }
  }
  return table;
}

static double gsva_precomputed_cdf(
  double x,
  double sigma,
  const std::vector<double>& table
) {
  const double v = x / sigma;
  if (v < -10.0) {
    return 0.0;
  }
  if (v > 10.0) {
    return 1.0;
  }
  const int idx = static_cast<int>(std::fabs(v) / 10.0 * 10000.0);
  const double cdf = table[idx];
  return (v < 0) ? (1.0 - cdf) : cdf;
}

static double gsva_binned_cdf(
  double x,
  double bandwidth,
  double multiplier,
  const std::vector<double>& table
) {
  constexpr double rounding_band = 1e-9;
  const double scaled = x * multiplier;
  if (scaled > 10000.0 + rounding_band) {
    return 1.0;
  }
  if (scaled >= 0.0 && scaled < 10000.0) {
    const int bin = static_cast<int>(scaled);
    const double fraction = scaled - bin;
    if (fraction > rounding_band && fraction < 1.0 - rounding_band) {
      return table[bin];
    }
  }
  return gsva_precomputed_cdf(x, bandwidth, table);
}

#ifdef GSVA_EXACT_AVX
template<bool Approx>
__attribute__((target("avx2,no-fma")))
static std::size_t gsva_bounded_kde_lanes(const double* uniq, const double* cnt,
    double* cdf_vals, const double* pnorm, double reference, double count,
    double inv_bw, double bandwidth, std::size_t j, std::size_t end, double& acc) {
  const __m256d origin = _mm256_set1_pd(reference), count4 = _mm256_set1_pd(count);
  const __m256d bw = _mm256_set1_pd(bandwidth), scaled_bw = _mm256_set1_pd(inv_bw);
  const __m256d ten = _mm256_set1_pd(10.0), scale = _mm256_set1_pd(10000.0);
  const __m256d one = _mm256_set1_pd(1.0), margin = _mm256_set1_pd(1e-9);
  const __m256d upper = _mm256_set1_pd(1.0 - 1e-9);
  for (; end - j >= 4; j += 4) {
    const __m256d delta = _mm256_sub_pd(_mm256_loadu_pd(uniq + j), origin);
    __m128i indices;
    if constexpr (Approx) {
      const __m256d x = _mm256_mul_pd(delta, scaled_bw);
      indices = _mm256_cvttpd_epi32(x);
      const __m256d frac = _mm256_sub_pd(x, _mm256_cvtepi32_pd(indices));
      const unsigned good = _mm256_movemask_pd(_mm256_and_pd(
        _mm256_cmp_pd(frac, margin, _CMP_GT_OQ), _mm256_cmp_pd(frac, upper, _CMP_LT_OQ)));
      if (good != 15) {
        int bins[4];
        _mm_storeu_si128(reinterpret_cast<__m128i*>(bins), indices);
        for (unsigned bad = ~good & 15; bad; bad &= bad - 1) {
          const int lane = __builtin_ctz(bad);
          bins[lane] = static_cast<int>((uniq[j + lane] - reference) / bandwidth / 10.0 * 10000.0);
        }
        indices = _mm_loadu_si128(reinterpret_cast<const __m128i*>(bins));
      }
    } else {
      indices = _mm256_cvttpd_epi32(_mm256_mul_pd(_mm256_div_pd(_mm256_div_pd(delta, bw), ten), scale));
    }
    const __m256d cdf = _mm256_i32gather_pd(pnorm, indices, 8);
    const __m256d less = _mm256_mul_pd(_mm256_loadu_pd(cnt + j), _mm256_sub_pd(one, cdf));
    double add[4];
    _mm256_storeu_pd(add, less);
    acc += add[0];
    acc += add[1];
    acc += add[2];
    acc += add[3];
    const __m256d greater = _mm256_mul_pd(count4, cdf);
    _mm256_storeu_pd(cdf_vals + j, _mm256_add_pd(_mm256_loadu_pd(cdf_vals + j), greater));
  }
  return j;
}
#endif

static double gsva_sample_sd_gaussian(const double* values, int n) {
  if (n < 2) {
    return NA_REAL;
  }
  long double sum = 0.0L;
  for (int i = 0; i < n; ++i) {
    sum += static_cast<long double>(values[i]);
  }
  long double mean = sum / static_cast<long double>(n);
  if (R_finite(static_cast<double>(mean))) {
    sum = 0.0L;
    for (int i = 0; i < n; ++i) {
      sum += static_cast<long double>(values[i]) - mean;
    }
    mean += sum / static_cast<long double>(n);
  }
  const double center = static_cast<double>(mean);
  sum = 0.0L;
  for (int i = 0; i < n; ++i) {
    const double diff = values[i] - center;
    sum += diff * diff;
  }
  return std::sqrt(static_cast<double>(sum / static_cast<long double>(n - 1)));
}

static void gaussian_levels(std::vector<double>& uniq, const std::vector<double>& cnt,
                            std::vector<double>& cdf_vals, int nnz_g, double bw,
                            const std::vector<double>& pnorm_table, double saturated_ratio,
                            double* grid_origin, double* grid_inverse, const double* row) {
  if (uniq.size() <= 256 && std::isfinite(bw) && bw > 0.0) {
    const int levels = static_cast<int>(uniq.size());
    std::vector<double> lookup(levels * levels);
    for (int x = 0; x < levels; ++x) {
      lookup[x * levels + x] = pnorm_table[0];
      for (int y = x + 1; y < levels; ++y) {
        const double value = gsva_precomputed_cdf(uniq[y] - uniq[x], bw, pnorm_table);
        lookup[x * levels + y] = value;
        lookup[y * levels + x] = 1.0 - value;
      }
    }
    for (int i = 0; i < nnz_g; ++i) {
      const auto x = std::lower_bound(uniq.begin(), uniq.end(), row[i]) - uniq.begin();
      const double* values = lookup.data() + x * levels;
      for (int y = 0; y < levels; ++y) cdf_vals[y] += values[y];
    }
    for (double& value : cdf_vals) value /= nnz_g;
    return;
  }
  bool used_grid_kde = false;
  if (std::isnormal(bw) && bw > 0.0 && uniq.size() > 256) {
    const double u_min = uniq.front();
    const double u_max = uniq.back();
    const double span_bw = (u_max - u_min) / bw;
    constexpr int bins_per_bw = 20;
    const double inv_h = static_cast<double>(bins_per_bw) / bw;
    const double scaled_span = (u_max - u_min) * inv_h;
    if (std::isfinite(span_bw) && span_bw > 0.0 && span_bw <= 256.0 &&
        std::isfinite(inv_h) && std::isfinite(scaled_span)) {
      const int n_grid = static_cast<int>(std::ceil(scaled_span)) + 2;
      const int half_w = std::min(
        n_grid - 1,
        static_cast<int>(std::ceil(saturated_ratio * static_cast<double>(bins_per_bw)))
      );
      const std::size_t grid_ops =
        static_cast<std::size_t>(n_grid) * static_cast<std::size_t>(2 * half_w + 1);
      const std::size_t exact_ops = (uniq.size() * uniq.size()) / 2;
      if (n_grid >= 4 && grid_ops * 2 < exact_ops) {
        std::vector<double> g_cnt(n_grid, 0.0);
        for (std::size_t i = 0; i < uniq.size(); ++i) {
          const double pos = (uniq[i] - u_min) * inv_h;
          int idx = static_cast<int>(pos);
          if (idx < 0) {
            idx = 0;
          } else if (idx > n_grid - 2) {
            idx = n_grid - 2;
          }
          const double frac = pos - static_cast<double>(idx);
          g_cnt[idx] += cnt[i] * (1.0 - frac);
          g_cnt[idx + 1] += cnt[i] * frac;
        }
        std::vector<double> g_pref(n_grid + 1, 0.0);
        for (int m = 0; m < n_grid; ++m) {
          g_pref[m + 1] = g_pref[m] + g_cnt[m];
        }
        std::vector<double> kern(half_w + 1);
        const int step_tbl = 1000 / bins_per_bw;
        for (int d = 0; d <= half_w; ++d) {
          const int tbl_idx = std::min(10000, d * step_tbl);
          kern[d] = pnorm_table[tbl_idx];
        }
        std::vector<double> g_cdf(n_grid, 0.0);
        const double inv_nnz = 1.0 / static_cast<double>(nnz_g);
        for (int m = 0; m < n_grid; ++m) {
          const int lo = std::max(0, m - half_w);
          const int hi = std::min(n_grid - 1, m + half_w);
          double acc = g_pref[lo];
          for (int t = lo; t <= m; ++t) {
            acc += g_cnt[t] * kern[m - t];
          }
          for (int t = m + 1; t <= hi; ++t) {
            acc += g_cnt[t] * (1.0 - kern[t - m]);
          }
          g_cdf[m] = acc * inv_nnz;
        }
        if (grid_inverse) {
          *grid_origin = u_min;
          *grid_inverse = inv_h;
          uniq.resize(n_grid);
          cdf_vals.swap(g_cdf);
          return;
        }
        for (std::size_t i = 0; i < uniq.size(); ++i) {
          const double pos = (uniq[i] - u_min) * inv_h;
          int idx = static_cast<int>(pos);
          if (idx < 0) {
            idx = 0;
          } else if (idx > n_grid - 2) {
            idx = n_grid - 2;
          }
          const double frac = pos - static_cast<double>(idx);
          cdf_vals[i] = g_cdf[idx] * (1.0 - frac) + g_cdf[idx + 1] * frac;
        }
        used_grid_kde = true;
      }
    }
  }
  if (!used_grid_kde && std::isfinite(bw) && bw > 0.0) {
    const double threshold = saturated_ratio * bw;
    const bool bounded = saturated_ratio < 9.0 && std::isnormal(bw) && std::isnormal(threshold);
    const double cutoff = std::isnormal(threshold) ? threshold : R_PosInf;
    const double scaled_inverse = 1000.0 / bw;
    const bool approximate = uniq.size() >= 2048 && std::isnormal(bw) && std::isnormal(scaled_inverse);
#ifdef GSVA_EXACT_AVX
    static const bool has_avx = __builtin_cpu_supports("avx2");
#endif
    const auto accumulate = [&](const auto& cdf_for_difference) {
      std::size_t end = 0;
      double prefix = 0.0;
      for (std::size_t i = 0; i < uniq.size(); ++i) {
        const double count = cnt[i];
        double acc = (i < end ? cdf_vals[i] : prefix) +
          count * pnorm_table[0];
        end = std::max(end, i + 1);
        while (end < uniq.size() && uniq[end] - uniq[i] < cutoff) {
          cdf_vals[end++] = prefix;
        }
        std::size_t j = i + 1;
#ifdef GSVA_EXACT_AVX
        if (has_avx && bounded && end - j >= 16) {
          if (approximate) {
            j = gsva_bounded_kde_lanes<true>(uniq.data(), cnt.data(), cdf_vals.data(),
              pnorm_table.data(), uniq[i], count, scaled_inverse, bw, j, end, acc);
          } else {
            j = gsva_bounded_kde_lanes<false>(uniq.data(), cnt.data(), cdf_vals.data(),
              pnorm_table.data(), uniq[i], count, scaled_inverse, bw, j, end, acc);
          }
        }
#endif
        for (; j < end; ++j) {
          const double cdf = cdf_for_difference(uniq[j] - uniq[i]);
          acc += cnt[j] * (1.0 - cdf);
          cdf_vals[j] += count * cdf;
        }
        cdf_vals[i] = acc / static_cast<double>(nnz_g);
        prefix += cnt[i];
      }
    };
    if (approximate) {
      if (bounded) {
        accumulate([&](double difference) {
          const double scaled = difference * scaled_inverse;
          const int bin = static_cast<int>(scaled);
          const double fraction = scaled - bin;
          if (fraction > 1e-9 && fraction < 1.0 - 1e-9) {
            return pnorm_table[bin];
          }
          return pnorm_table[static_cast<int>(difference / bw / 10.0 * 10000.0)];
        });
      } else {
        accumulate([&](double difference) {
          return gsva_binned_cdf(difference, bw, scaled_inverse, pnorm_table);
        });
      }
    } else if (bounded) {
      accumulate([&](double difference) {
        return pnorm_table[static_cast<int>(difference / bw / 10.0 * 10000.0)];
      });
    } else {
      accumulate([&](double difference) {
        return gsva_precomputed_cdf(difference, bw, pnorm_table);
      });
    }
  } else if (!used_grid_kde) {
    for (std::size_t y_i = 0; y_i < uniq.size(); ++y_i) {
      double acc = 0.0;
      for (std::size_t x_i = 0; x_i < uniq.size(); ++x_i) {
        acc += cnt[x_i] *
          gsva_precomputed_cdf(uniq[y_i] - uniq[x_i], bw, pnorm_table);
      }
      cdf_vals[y_i] = acc / static_cast<double>(nnz_g);
    }
  }
}

static List ordered_gsva(List band, bool poisson, int requested) {
  IntegerVector p = band["p"];
  NumericVector values = band["x"];
  if (!p.size() || p[0] != 0 || p[p.size() - 1] != values.size() ||
      !std::is_sorted(p.begin(), p.end())) stop("Invalid GSVA band");
  const int n = p.size() - 1;
  const int threads = omp_thread_count(requested);
  const int* ptr = p.begin();
  const double* data = values.begin();
  const auto& table = gsva_gaussian_pnorm_table();
  const double ratio = (std::lower_bound(table.begin(), table.end(), 1.0) - table.begin() + 2.0) / 1000.0;
  std::vector<std::vector<double>> keys(n), probs(n);
  NumericVector start(n), inverse(n);
  double* lower = start.begin();
  double* step = inverse.begin();
  std::vector<std::exception_ptr> errors(n);
  if (poisson) {
    static const std::vector<double> table_small = [] {
      std::vector<double> result(256 * 256);
      for (int x = 0; x < 256; ++x) {
        for (int y = 0; y < 256; ++y) {
          result[256 * x + y] = R::ppois(y, x + 0.5, true, false);
        }
      }
      return result;
    }();
    std::vector<unsigned char> large(n);
    auto accumulate = [](const int* code, int size, const double* lookup,
                         int count, int j, double* result) {
      double acc[16] = {};
      const int lanes = std::min(16, count - j);
      if (lanes == 16) {
        for (int i = 0; i < size; ++i) {
          const double* q = lookup + code[i] * count + j;
          for (int l = 0; l < 16; ++l) acc[l] += q[l];
        }
      } else {
        for (int i = 0; i < size; ++i) {
          const double* q = lookup + code[i] * count + j;
          for (int l = 0; l < lanes; ++l) acc[l] += q[l];
        }
      }
      for (int l = 0; l < lanes; ++l) result[j + l] = acc[l] / size;
    };
    Rcpp::checkUserInterrupt();
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic)
#endif
    for (int r = 0; r < n; ++r) {
      try {
        const int size = ptr[r + 1] - ptr[r];
        if (size < 2) continue;
        const double* row = data + ptr[r];
        int codebook[256] = {};
        for (int k = 0; k < size; ++k) {
          const double v = row[k];
          if (!(v >= 0 && v < 256 && static_cast<int>(v) == v)) {
            large[r] = 1;
            break;
          }
          codebook[static_cast<int>(v)] = 1;
        }
        if (large[r]) continue;
        auto& u = keys[r];
        for (int k = 0; k < 256; ++k) {
          if (codebook[k]) {
            codebook[k] = u.size();
            u.push_back(k);
          }
        }
        const int m = u.size();
        probs[r].resize(m);
        if (m < 2) continue;
        std::vector<int> code(size);
        for (int k = 0; k < size; ++k) code[k] = codebook[static_cast<int>(row[k])];
        std::vector<double> lookup(m * m);
        for (int x = 0; x < m; ++x) {
          const double* source = table_small.data() + 256 * static_cast<int>(u[x]);
          for (int y = 0; y < m; ++y) lookup[x * m + y] = source[static_cast<int>(u[y])];
        }
        for (int j = 0; j < m; j += 16)
          accumulate(code.data(), size, lookup.data(), m, j, probs[r].data());
      } catch (...) {
        errors[r] = std::current_exception();
      }
    }
    for (const auto& err : errors) if (err) std::rethrow_exception(err);
    for (int r = 0; r < n; ++r) {
      if (!large[r]) continue;
      Rcpp::checkUserInterrupt();
      const int size = ptr[r + 1] - ptr[r];
      const double* row = data + ptr[r];
      auto& u = keys[r];
      std::vector<int> code(size);
      const double maximum = *std::max_element(row, row + size);
      if (maximum <= 65535 && std::all_of(row, row + size, [](double v) {
            return v >= 0 && v <= 65535 && static_cast<int>(v) == v;
          })) {
        std::vector<int> map(static_cast<int>(maximum) + 1);
        for (int k = 0; k < size; ++k) map[static_cast<int>(row[k])] = 1;
        for (std::size_t k = 0; k < map.size(); ++k) {
          if (map[k]) {
            map[k] = u.size();
            u.push_back(k);
          }
        }
        for (int k = 0; k < size; ++k) code[k] = map[static_cast<int>(row[k])];
      } else {
        u.assign(row, row + size);
        std::sort(u.begin(), u.end());
        u.erase(std::unique(u.begin(), u.end()), u.end());
        for (int k = 0; k < size; ++k)
          code[k] = std::lower_bound(u.begin(), u.end(), row[k]) - u.begin();
      }
      const int m = u.size();
      probs[r].resize(m);
      if (m < 2) continue;
      const int width = std::min(m, std::max(1, 8388608 / m));
      std::vector<int> small(m, -1);
      for (int k = 0; k < m; ++k) {
        if (u[k] >= 0 && u[k] < 256 && static_cast<int>(u[k]) == u[k])
          small[k] = static_cast<int>(u[k]);
      }
      std::vector<double> lookup(static_cast<std::size_t>(width) * m);
      for (int first = 0; first < m; first += width) {
        const int count = std::min(width, m - first);
        for (int x = 0; x < m; ++x) {
          for (int j = 0; j < count; ++j) {
            const int q = small[first + j];
            lookup[x * count + j] = small[x] >= 0 && q >= 0
              ? table_small[256 * small[x] + q]
              : R::ppois(u[first + j], u[x] + 0.5, true, false);
          }
        }
        double* result = probs[r].data() + first;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) if(count >= 32 && size >= 32768)
#endif
        for (int j = 0; j < count; j += 16)
          accumulate(code.data(), size, lookup.data(), count, j, result);
      }
    }
  } else {
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic)
#endif
    for (int r = 0; r < n; ++r) {
      try {
        const int size = ptr[r + 1] - ptr[r];
        if (size < 2) continue;
        const double* row = data + ptr[r];
        std::vector<double> sorted(row, row + size);
        std::sort(sorted.begin(), sorted.end());
        auto& u = keys[r];
        std::vector<double> cnt;
        for (double v : sorted) {
          if (u.empty() || u.back() != v) {
            u.push_back(v);
            cnt.push_back(1);
          } else ++cnt.back();
        }
        probs[r].resize(u.size());
        if (u.size() < 2) continue;
        double bw = gsva_sample_sd_gaussian(row, size) / 4.0;
        if (std::isnan(bw) || bw == 0.0) bw = 0.001;
        gaussian_levels(u, cnt, probs[r], size, bw, table, ratio, lower + r, step + r, row);
      } catch (...) {
        errors[r] = std::current_exception();
      }
    }
    for (const auto& err : errors) if (err) std::rethrow_exception(err);
  }
  IntegerVector sizes(n);
  std::size_t total = 0;
  for (int r = 0; r < n; ++r) {
    sizes[r] = keys[r].size();
    total += keys[r].size();
  }
  NumericVector level(total), prob(total);
  std::size_t at = 0;
  for (int r = 0; r < n; ++r) {
    std::copy(keys[r].begin(), keys[r].end(), level.begin() + at);
    std::copy(probs[r].begin(), probs[r].end(), prob.begin() + at);
    at += keys[r].size();
  }
  return List::create(Named("sizes") = sizes, Named("value") = level,
                      Named("cdf") = prob, Named("start") = start, Named("inverse") = inverse);
}

RCPP_MODULE(ordered_gsva_kernel) {
  Rcpp::function("levels", &ordered_gsva);
}

static std::vector<double> gsva_sparse_cdf(
    int n_genes, int n_cells, const IntegerVector& row_idx,
    const IntegerVector& col_ptr, const NumericVector& values,
    int n_threads, bool poisson, bool empirical) {
  std::vector<int> row_counts(n_genes, 0);
  for (int cell = 0; cell < n_cells; ++cell) {
    for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
      const int gene = row_idx[ptr];
      const double value = values[ptr];
      if (R_finite(value) && value != 0.0) {
        ++row_counts[gene];
      }
    }
  }

  std::vector<int> row_ptr(n_genes + 1, 0);
  for (int gene = 0; gene < n_genes; ++gene) {
    row_ptr[gene + 1] = row_ptr[gene] + row_counts[gene];
  }
  const int nnz_total = row_ptr[n_genes];
  std::vector<int> row_cursor(row_ptr);
  std::vector<double> row_values(nnz_total);
  std::vector<int> row_positions(nnz_total);

  for (int cell = 0; cell < n_cells; ++cell) {
    for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
      const int gene = row_idx[ptr];
      const double value = values[ptr];
      if (R_finite(value) && value != 0.0) {
        const int out = row_cursor[gene]++;
        row_values[out] = value;
        row_positions[out] = ptr;
      }
    }
  }
  std::vector<int>().swap(row_counts);
  std::vector<int>().swap(row_cursor);

  const std::vector<double>& pnorm_table = gsva_gaussian_pnorm_table();
  const auto saturated_bin = std::lower_bound(pnorm_table.begin(), pnorm_table.end(), 1.0);
  const double saturated_ratio =
    (static_cast<double>(saturated_bin - pnorm_table.begin()) + 2.0) / 1000.0;

  std::vector<double> cdf_at_position(values.size());
  const int kde_threads = poisson ? 1 : omp_thread_count(n_threads, n_genes);
#ifdef _OPENMP
#pragma omp parallel for num_threads(kde_threads) schedule(dynamic, 16)
#endif
  for (int gene = 0; gene < n_genes; ++gene) {
    const int row_start = row_ptr[gene];
    const int row_end = row_ptr[gene + 1];
    const int nnz_g = row_end - row_start;
    if (nnz_g == 0) {
      continue;
    }
    double bw = gsva_sample_sd_gaussian(&row_values[row_start], nnz_g) / 4.0;
    if (ISNA(bw) || bw == 0.0) {
      bw = 0.001;
    }
    std::vector<double> uniq;
    std::vector<double> cnt;
    std::vector<std::pair<double, int>> sorted;
    sorted.reserve(nnz_g);
    for (int i = row_start; i < row_end; ++i) {
      sorted.emplace_back(row_values[i], row_positions[i]);
    }
    std::sort(sorted.begin(), sorted.end(),
      [](const auto& a, const auto& b) { return a.first < b.first; });
    for (std::size_t k = 0; k < sorted.size();) {
      std::size_t e = k + 1;
      while (e < sorted.size() && sorted[e].first == sorted[k].first) {
        ++e;
      }
      uniq.push_back(sorted[k].first);
      cnt.push_back(static_cast<double>(e - k));
      k = e;
    }
    std::vector<double> cdf_vals(uniq.size(), 0.0);
    if (poisson) {
      std::vector<std::size_t> levels(nnz_g);
      for (int i = 0; i < nnz_g; ++i) {
        levels[i] = std::lower_bound(uniq.begin(), uniq.end(),
                                     row_values[row_start + i]) - uniq.begin();
      }
      std::vector<double> probabilities(uniq.size());
      for (std::size_t y = 0; y < uniq.size(); ++y) {
        for (std::size_t x = 0; x < uniq.size(); ++x) {
          probabilities[x] = R::ppois(uniq[y], uniq[x] + 0.5, true, false);
        }
        double sum = 0.0;
        for (std::size_t level : levels) sum += probabilities[level];
        cdf_vals[y] = sum / nnz_g;
      }
    } else if (empirical) {
      double cumulative = 0;
      for (std::size_t i = 0; i < cnt.size(); ++i) {
        cumulative += cnt[i];
        cdf_vals[i] = cumulative / nnz_g;
      }
    } else {
      gaussian_levels(uniq, cnt, cdf_vals, nnz_g, bw, pnorm_table, saturated_ratio, nullptr, nullptr, &row_values[row_start]);
    }
    std::size_t offset = 0;
    for (std::size_t i = 0; i < cnt.size(); ++i) {
      const std::size_t end = offset + static_cast<std::size_t>(cnt[i]);
      while (offset < end) {
        cdf_at_position[sorted[offset++].second] = cdf_vals[i];
      }
    }
  }
  return cdf_at_position;
}

// [[Rcpp::export]]
NumericMatrix gsva_gaussian_dense(
  S4 expr,
  List gene_sets,
  bool max_diff = true,
  bool abs_ranking = false,
  double tau = 1.0,
  int chunk_size = 0,
  int n_threads = 0,
  bool legacy_zero_walk = false,
  std::string operation = "score",
  Nullable<List> distribution = R_NilValue,
  bool reciprocal_walk = false
) {

  IntegerVector dims = expr.slot("Dim");
  int n_genes = dims[0];
  const int n_cells = dims[1];
  const int n_sets = gene_sets.size();

  IntegerVector row_idx = expr.slot("i");
  IntegerVector col_ptr = expr.slot("p");
  NumericVector values = expr.slot("x");

  IntegerVector offsets;
  NumericVector levels, probability, origin, inverse;
  const double* grid_start = nullptr;
  const double* grid_step = nullptr;
  std::vector<int> projection;
  const bool lookup = distribution.isNotNull();
  if (lookup) {
    List info(distribution);
    offsets = info["p"];
    levels = info["value"];
    probability = info["cdf"];
    if (info.containsElementNamed("inverse")) {
      origin = info["start"];
      inverse = info["inverse"];
      if (origin.size() != n_genes || inverse.size() != n_genes) stop("Invalid GSVA grid");
      grid_start = origin.begin();
      grid_step = inverse.begin();
    }
    if (operation != "walk" || offsets.size() != static_cast<R_xlen_t>(n_genes) + 1 ||
        levels.size() != probability.size() || offsets[0] != 0 ||
        offsets[n_genes] != levels.size() || !std::is_sorted(offsets.begin(), offsets.end())) {
      stop("Invalid count distribution");
    }
    projection.resize(n_genes, -1);
    int kept = 0;
    for (int r = 0; r < n_genes; ++r) {
      if (offsets[r + 1] - offsets[r] > 1) projection[r] = kept++;
    }
    n_genes = kept;
  }
  const int* offset = offsets.begin();
  const double* level = levels.begin();
  const double* prob = probability.begin();
  std::atomic<bool> mismatch(false);
  std::vector<double> cdf;
  if (operation != "walk") {
    cdf = gsva_sparse_cdf(n_genes, n_cells, row_idx, col_ptr, values,
                          n_threads, operation == "Poisson", operation == "none");
    if (operation != "score") {
      return NumericMatrix(values.size(), 1, cdf.begin());
    }
  }
  const double* cdf_at_position = operation == "walk" ? values.begin() : cdf.data();
  std::vector<std::vector<int> > sets(n_sets);
  const bool weighted = tau != 1.0;
  std::vector<char> weight_needed(weighted ? n_genes : 0, 0);
  {
    std::vector<char> set_seen(n_genes, 0);
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      IntegerVector genes = gene_sets[set_i];
      sets[set_i].reserve(genes.size());
      for (int gene_i = 0; gene_i < genes.size(); ++gene_i) {
        const int gene = genes[gene_i] - 1;
        if (gene >= 0 && gene < n_genes && !set_seen[gene]) {
          set_seen[gene] = 1;
          sets[set_i].push_back(gene);
          if (weighted) {
            weight_needed[gene] = 1;
          }
        }
      }
      for (std::size_t gene_i = 0; gene_i < sets[set_i].size(); ++gene_i) {
        set_seen[sets[set_i][gene_i]] = 0;
      }
    }
  }

  std::vector<unsigned char> requested_gene(n_genes);
  int requested_count = 0;
  for (const auto& set : sets) {
    for (int gene : set) {
      if (!requested_gene[gene]) ++requested_count;
      requested_gene[gene] = 1;
    }
  }
  const bool sum_by_gene = reciprocal_walk && weighted;
  const bool gather_hits = !legacy_zero_walk && !sum_by_gene && n_sets >= 64;
  std::vector<std::vector<int> > sets_by_gene(gather_hits ? n_genes : 0);
  if (gather_hits) {
    for (int set_i = 0; set_i < n_sets; ++set_i) {
      const auto& set = sets[set_i];
      if (!set.empty() && set.size() < static_cast<std::size_t>(n_genes)) {
        for (int gene : set) {
          sets_by_gene[gene].push_back(set_i);
        }
      }
    }
  }

  NumericMatrix scores(n_cells, n_sets);
  const int cell_threads = omp_thread_count(n_threads, n_cells);

#ifdef _OPENMP
#pragma omp parallel num_threads(cell_threads)
#endif
  {
    std::vector<std::pair<double, int> > rank_entries;
    rank_entries.reserve(n_genes);
    std::vector<int> links(n_genes);
    std::vector<int> hits;
    hits.reserve(requested_count);
    std::vector<int> decordstat(n_genes, n_genes + 1);
    std::vector<double> symrnkstat(n_genes, 0.0);
    std::vector<int> expressed;
    if (legacy_zero_walk) expressed.reserve(n_genes);
    std::vector<std::pair<int, double> > direct_hits;
    std::vector<std::vector<std::pair<int, double> > > set_hits(gather_hits ? n_sets : 0);
    std::vector<int> set_zero_genes;

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int cell = 0; cell < n_cells; ++cell) {
    rank_entries.clear();
    expressed.clear();
    for (int ptr = col_ptr[cell]; ptr < col_ptr[cell + 1]; ++ptr) {
      const int gene = row_idx[ptr];
      const double value = values[ptr];
      if (!std::isfinite(value) || value == 0.0) {
        continue;
      }
      const int projected = lookup ? projection[gene] : gene;
      if (projected < 0) continue;
      double cdf_value = cdf_at_position[ptr];
      if (lookup) {
        const int lo = offset[gene], hi = offset[gene + 1];
        if (grid_step && grid_step[gene] > 0) {
          const double pos = (value - grid_start[gene]) * grid_step[gene];
          if (!(pos >= 0.0 && pos < hi - lo - 1)) {
            mismatch.store(true, std::memory_order_relaxed);
            continue;
          }
          const int idx = static_cast<int>(pos);
          const double frac = pos - idx;
          cdf_value = prob[lo + idx] * (1.0 - frac) + prob[lo + idx + 1] * frac;
        } else {
          int at = lo;
          if (level[lo] != value) {
            at = std::lower_bound(level + lo + 1, level + hi, value) - level;
          }
          if (at == hi || level[at] != value) {
            mismatch.store(true, std::memory_order_relaxed);
            continue;
          }
          cdf_value = prob[at];
        }
      }
      rank_entries.emplace_back(cdf_value, projected);
      if (legacy_zero_walk) expressed.push_back(projected);
    }
    const int nnz = static_cast<int>(rank_entries.size());

    const bool selective = lookup && !gather_hits && nnz >= 512 && requested_count <= 256;
    if (selective) {
      int head[512], below[513] = {};
      std::fill_n(head, 512, -1);
      hits.clear();
      auto bucket = [](double x) {
        return x >= 1.0 ? 511 : x > 0.0 ? static_cast<int>(x * 512.0) : 0;
      };
      for (int j = 0; j < nnz; ++j) {
        const int b = bucket(rank_entries[j].first);
        ++below[b + 1];
        links[j] = head[b];
        head[b] = j;
        if (requested_gene[rank_entries[j].second]) hits.push_back(j);
      }
      std::partial_sum(below, below + 513, below);
      for (int j : hits) {
        const auto& target = rank_entries[j];
        const int b = bucket(target.first);
        int less = below[b];
        for (int k = head[b]; k >= 0; k = links[k]) {
          const auto& other = rank_entries[k];
          less += other.first < target.first ||
                  (other.first == target.first && other.second > target.second);
        }
        decordstat[target.second] = nnz - less;
      }
    } else std::sort(
      rank_entries.begin(),
      rank_entries.end(),
      [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
        if (a.first < b.first) {
          return true;
        }
        if (a.first > b.first) {
          return false;
        }
        return a.second > b.second;
      }
    );

    const int rank_shift = nnz < n_genes ? 1 : 0;
    const double rank_center = static_cast<double>(nnz + rank_shift) / 2.0;
    const double zero_rank = std::fabs(rank_center - 1.0);
    const double zero_stat = weighted ? std::pow(zero_rank, tau) : zero_rank;
    if (selective) {
      for (int j : hits) {
        const int gene = rank_entries[j].second;
        const double rank = std::fabs(rank_center - (nnz - decordstat[gene] + 1 + rank_shift));
        symrnkstat[gene] = weighted ? std::pow(rank, tau) : rank;
      }
    } else if (gather_hits) {
      for (auto& hits : set_hits) {
        hits.clear();
      }
      for (int rank_i = nnz - 1; rank_i >= 0; --rank_i) {
        const int gene = rank_entries[rank_i].second;
        const auto& memberships = sets_by_gene[gene];
        if (!memberships.empty()) {
          const double rank = std::fabs(rank_center - static_cast<double>(rank_i + 1 + rank_shift));
          const double weight = weighted ? std::pow(rank, tau) : rank;
          for (int set_i : memberships) {
            set_hits[set_i].emplace_back(nnz - rank_i, weight);
          }
        }
      }
    } else {
      for (int rank_i = 0; rank_i < nnz; ++rank_i) {
        const int gene = rank_entries[rank_i].second;
        decordstat[gene] = nnz - rank_i;
        const double rank = std::fabs(rank_center - static_cast<double>(rank_i + 1 + rank_shift));
        symrnkstat[gene] = weighted && weight_needed[gene] ? std::pow(rank, tau) : rank;
      }
    }

    for (int set_i = 0; set_i < n_sets; ++set_i) {
      const std::vector<int>& set = sets[set_i];
      const int set_size = static_cast<int>(set.size());
      if (set_size <= 0 || set_size >= n_genes) {
        scores(cell, set_i) = NA_REAL;
        continue;
      }
      auto& walk_hits = gather_hits ? set_hits[set_i] : direct_hits;
      if (!gather_hits) {
        walk_hits.clear();
        set_zero_genes.clear();
        for (int gene : set) {
          if (decordstat[gene] <= nnz) {
            walk_hits.emplace_back(decordstat[gene], symrnkstat[gene]);
          } else {
            set_zero_genes.push_back(gene);
          }
        }
      }

      double total_in = 0.0;
      if (sum_by_gene) {
        for (const auto& hit : walk_hits) total_in += hit.second;
      }
      const int set_zero_count = set_size - static_cast<int>(walk_hits.size());
      if (set_zero_count > 0) {
        if (legacy_zero_walk) {
          for (int gene : set_zero_genes) {
            const int preceding = std::lower_bound(expressed.begin(), expressed.end(), gene) -
                                  expressed.begin();
            walk_hits.emplace_back(n_genes - gene + preceding, zero_stat);
          }
        } else {
          const int nzeros = n_genes - nnz;
          const double step = set_zero_count > 1
            ? static_cast<double>(nzeros - 1) / static_cast<double>(set_zero_count - 1)
            : 0.0;
          for (int zero_i = 0; zero_i < set_zero_count; ++zero_i) {
            if (sum_by_gene) total_in += zero_stat;
            walk_hits.emplace_back(nnz + static_cast<int>(std::round(
              static_cast<double>(zero_i) * step + 1.0
            )), zero_stat);
          }
        }
      }

      double score = NA_REAL;
      if (!walk_hits.empty()) {
        if (!gather_hits) {
          std::sort(
            walk_hits.begin(), walk_hits.end(),
            [](const std::pair<int, double>& a, const std::pair<int, double>& b) {
              return a.first < b.first;
            }
          );
        }
        if (!sum_by_gene) {
          for (const auto& hit : walk_hits) total_in += hit.second;
        }
        const double total_out = static_cast<double>(n_genes - set_size);
        if (total_in > 0.0 && std::isfinite(total_in) && total_out > 0.0) {
          const double step = 1.0 / total_out;
          double walk_pos = 0.0;
          double walk_neg = 0.0;
          double prefix_in = 0.0;
          for (std::size_t i = 0; i < walk_hits.size(); ++i) {
            const double misses = walk_hits[i].first - 1 - static_cast<int>(i);
            const double penalty = reciprocal_walk ? misses * step : misses / total_out;
            walk_neg = std::min(walk_neg, prefix_in / total_in - penalty);
            prefix_in += walk_hits[i].second;
            walk_pos = std::max(walk_pos, prefix_in / total_in - penalty);
          }
          if (max_diff) {
            score = abs_ranking ? (walk_pos - walk_neg) : (walk_pos + walk_neg);
          } else {
            score = (walk_pos > std::fabs(walk_neg)) ? walk_pos : walk_neg;
          }
        }
      }
      scores(cell, set_i) = score;
    }
    if (selective) {
      for (int j : hits) decordstat[rank_entries[j].second] = n_genes + 1;
    } else if (!gather_hits) {
      for (const auto& entry : rank_entries) decordstat[entry.second] = n_genes + 1;
    }
  }
  }
  if (mismatch.load()) stop("Count value not found in GSVA distribution");
  return scores;
}

// [[Rcpp::export(rng = false)]]
Rcpp::NumericMatrix cellstate_program_sums_cpp(const Rcpp::S4& xt, const Rcpp::List& rows,
                                const Rcpp::NumericVector& weights) {
  const Rcpp::IntegerVector p = xt.slot("p"), i = xt.slot("i"), dims = xt.slot("Dim");
  const Rcpp::NumericVector x = xt.slot("x");
  Rcpp::NumericMatrix scores(dims[0], rows.size());
  for (int j = 0; j < rows.size(); ++j) {
    double* out = scores.begin() + static_cast<R_xlen_t>(j) * dims[0];
    Rcpp::IntegerVector used = rows[j];
    for (int g : used) {
      if (g < 1 || g > dims[1]) thisutils::log_message("subscript out of bounds", "error");
      const int a = g - 1;
      const double w = weights[a];
      for (int k = p[a]; k < p[a + 1]; ++k) out[i[k]] += x[k] * w;
    }
  }
  return scores;
}
