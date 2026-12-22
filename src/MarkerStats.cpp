// [[Rcpp::depends(RcppArmadillo)]]
#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "thread_utils.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

struct SparseWilcoxEntry {
  double value;
  bool group1;
};

static bool sparse_wilcox_entry_less(
  const SparseWilcoxEntry& a,
  const SparseWilcoxEntry& b
) {
  if (a.value < b.value) {
    return true;
  }
  if (a.value > b.value) {
    return false;
  }
  return a.group1 && !b.group1;
}

static double sparse_wilcox_p_from_ranks(
  double rank_sum1,
  double tie_adjust_num,
  int n1,
  int n2,
  int reference
) {
  const int n = n1 + n2;
  if (n <= 1 || n1 == 0 || n2 == 0) {
    return 1.0;
  }

  const double n1d = static_cast<double>(n1);
  const double n2d = static_cast<double>(n2);
  const double nd = static_cast<double>(n);
  if (reference == 3) {
    const double ab = n1d * n2d;
    const double variance = ab * ((nd * nd * nd - nd - tie_adjust_num) * (1.0 /
      (12.0 * (nd * nd - nd))));
    double z = rank_sum1 - n1d * (n1d + 1.0) / 2.0 - 0.5 * ab;
    z = (z - (z > 0.0 ? 0.5 : z < 0.0 ? -0.5 : 0.0)) / std::sqrt(variance);
    return R_finite(z) ? 2.0 * R::pnorm(-std::abs(z), 0.0, 1.0, true, false) : 1.0;
  }
  if (reference > 0) {
    const double sigma = std::sqrt((n1d * n2d / 12.0) *
      ((nd + 1.0) - tie_adjust_num / (nd * (nd - 1.0))));
    double z = (rank_sum1 - n1d * (n1d + 1.0) / 2.0) - n1d * n2d / 2.0;
    z = (z - (z > 0.0 ? 0.5 : z < 0.0 ? -0.5 : 0.0)) / sigma;
    if (ISNAN(z)) {
      return R_NaN;
    }
    const double lower = R::pnorm(z, 0.0, 1.0, true, false);
    const double upper = reference == 2 ? 1.0 - lower : R::pnorm(z, 0.0, 1.0, false, false);
    return 2.0 * std::min(lower, upper);
  }
  const double u = n1d * n2d + n1d * (n1d + 1.0) / 2.0 - rank_sum1;
  const double mu = n1d * n2d / 2.0;
  double sigma2 = n1d * n2d * (nd + 1.0) / 12.0;
  if (tie_adjust_num > 0.0 && n > 1) {
    const double adjustment = tie_adjust_num / (nd * (nd + 1.0) * (nd - 1.0));
    sigma2 *= (1.0 - adjustment);
  }
  if (!R_finite(sigma2) || sigma2 <= 0.0) {
    return 1.0;
  }

  const double sigma = std::sqrt(sigma2);
  const double z_lower_tail = (u + 0.5 - mu) / sigma;
  const double z_upper_tail = (u - 0.5 - mu) / sigma;
  const double less = R::pnorm(z_upper_tail, 0.0, 1.0, false, false);
  const double greater = R::pnorm(z_lower_tail, 0.0, 1.0, true, false);
  double p = 2.0 * std::min(less, greater);
  if (!R_finite(p)) {
    return NA_REAL;
  }
  if (p > 1.0) {
    p = 1.0;
  }
  if (p < 0.0) {
    p = 0.0;
  }
  return p;
}

static double sparse_wilcox_two_sided_p_all_cells(
  std::vector<SparseWilcoxEntry>& entries,
  int n1,
  int n2,
  int reference
) {
  int nonzero_n1 = 0;
  int nonzero_n2 = 0;
  for (int i = 0; i < static_cast<int>(entries.size()); ++i) {
    if (entries[i].group1) {
      ++nonzero_n1;
    } else {
      ++nonzero_n2;
    }
  }

  std::sort(entries.begin(), entries.end(), sparse_wilcox_entry_less);

  double rank_sum1 = 0.0;
  double tie_adjust_num = 0.0;
  int seen = 0;
  auto add_tie = [&](int tie_n1, int tie_n2) {
    const int tie_n = tie_n1 + tie_n2;
    if (tie_n > 0) {
      const double avg_rank =
        (static_cast<double>(seen + 1) + static_cast<double>(seen + tie_n)) / 2.0;
      rank_sum1 += avg_rank * static_cast<double>(tie_n1);
      if (tie_n > 1) {
        tie_adjust_num += static_cast<double>(tie_n) *
          static_cast<double>(tie_n + 1) * static_cast<double>(tie_n - 1);
      }
      seen += tie_n;
    }
  };

  const int zero_n1 = n1 - nonzero_n1;
  const int zero_n2 = n2 - nonzero_n2;
  bool insert_zero = zero_n1 + zero_n2 > 0;
  int i = 0;
  const int n_entries = static_cast<int>(entries.size());
  while (i < n_entries) {
    int j = i + 1;
    int tie_n1 = entries[i].group1 ? 1 : 0;
    int tie_n2 = entries[i].group1 ? 0 : 1;
    while (j < n_entries && entries[j].value == entries[i].value) {
      tie_n1 += entries[j].group1 ? 1 : 0;
      tie_n2 += entries[j].group1 ? 0 : 1;
      ++j;
    }
    if (insert_zero && entries[i].value >= 0.0) {
      if (entries[i].value == 0.0) {
        tie_n1 += zero_n1;
        tie_n2 += zero_n2;
      } else {
        add_tie(zero_n1, zero_n2);
      }
      insert_zero = false;
    }
    add_tie(tie_n1, tie_n2);
    i = j;
  }
  if (insert_zero) {
    add_tie(zero_n1, zero_n2);
  }
  if (n1 > 0 && n2 > 0 && seen != n1 + n2) {
    return NA_REAL;
  }
  return sparse_wilcox_p_from_ranks(rank_sum1, tie_adjust_num, n1, n2, reference);
}

// [[Rcpp::export]]
NumericVector wilcox_rank_sum_sparse(
  S4 mat,
  int n_group1,
  double min_expression = 0.0,
  int n_threads = 0,
  int reference = 0
) {
  IntegerVector dims = mat.slot("Dim");
  const int n_rows = dims[0];
  const int n_cols = dims[1];
  if (n_group1 < 0 || n_group1 > n_cols) {
    thisutils::log_message("n_group1 must be between 0 and ncol(mat)", "error");
  }

  IntegerVector row_idx = mat.slot("i");
  IntegerVector col_ptr = mat.slot("p");
  NumericVector values = mat.slot("x");

  std::vector<std::vector<SparseWilcoxEntry> > rows(n_rows);
  for (int col = 0; col < n_cols; ++col) {
    const bool is_group1 = col < n_group1;
    for (int ptr = col_ptr[col]; ptr < col_ptr[col + 1]; ++ptr) {
      const double value = values[ptr];
      if (!R_finite(value) || value <= min_expression) {
        continue;
      }
      rows[row_idx[ptr]].push_back(SparseWilcoxEntry{value, is_group1});
    }
  }

  NumericVector p_values(n_rows);
  const int threads = omp_thread_count(n_threads, n_rows);
  (void)threads;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic, 64)
#endif
  for (int row = 0; row < n_rows; ++row) {
    p_values[row] = sparse_wilcox_two_sided_p_all_cells(rows[row], n_group1, n_cols - n_group1, reference);
  }
  return p_values;
}

struct SparseWilcoxLabeledEntry {
  double value;
  int label;
};

// Zero-allocation single-pass check that all sparse nonzero values are finite and >= 0.
// [[Rcpp::export(rng = false)]]
bool dgc_all_finite_nonneg_cpp(NumericVector x) {
  const R_xlen_t n = x.size();
  const double* xp = REAL(x);
  for (R_xlen_t i = 0; i < n; ++i) {
    const double v = xp[i];
    if (!R_finite(v) || v < 0.0) {
      return false;
    }
  }
  return true;
}

// Exact 1-pass 11-bit MSD radix partition + L1-cache bucket sort for positive finite
// IEEE-754 doubles. Preserves strict numerical order and exact tie groupings while
// cutting scatter traffic from 8 passes down to 1 pass + all-equal tie fast-skip.
static void radix_sort_positive_entries(
  SparseWilcoxLabeledEntry* data,
  int n,
  std::vector<SparseWilcoxLabeledEntry>& scratch
) {
  if (n < 128) {
    std::sort(
      data,
      data + n,
      [](const SparseWilcoxLabeledEntry& a, const SparseWilcoxLabeledEntry& b) {
        return a.value < b.value;
      }
    );
    return;
  }

  uint64_t min_bits = 0, max_bits = 0;
  std::memcpy(&min_bits, &data[0].value, sizeof(min_bits));
  max_bits = min_bits;
  for (int i = 1; i < n; ++i) {
    uint64_t bits = 0;
    std::memcpy(&bits, &data[i].value, sizeof(bits));
    if (bits < min_bits) min_bits = bits;
    if (bits > max_bits) max_bits = bits;
  }
  if (min_bits == max_bits) {
    return;
  }

  const uint64_t diff = min_bits ^ max_bits;
  int hi = 63;
#if defined(__GNUC__) || defined(__clang__)
  hi = 63 - __builtin_clzll(diff);
#else
  while (hi > 0 && ((diff >> hi) & 1ULL) == 0ULL) --hi;
#endif
  const int shift = (hi >= 10) ? (hi - 10) : 0;
  const uint64_t base_key = min_bits >> shift;
  const int n_buckets = static_cast<int>((max_bits >> shift) - base_key) + 1;

  if (static_cast<int>(scratch.size()) < n) {
    scratch.resize(static_cast<std::size_t>(n));
  }
  uint32_t counts[2048];
  uint32_t offsets[2048];
  std::memset(counts, 0, static_cast<std::size_t>(n_buckets) * sizeof(uint32_t));
  for (int i = 0; i < n; ++i) {
    uint64_t bits = 0;
    std::memcpy(&bits, &data[i].value, sizeof(bits));
    ++counts[static_cast<int>((bits >> shift) - base_key)];
  }
  uint32_t acc = 0;
  for (int b = 0; b < n_buckets; ++b) {
    offsets[b] = acc;
    acc += counts[b];
    counts[b] = offsets[b];
  }
  SparseWilcoxLabeledEntry* dst = scratch.data();
  for (int i = 0; i < n; ++i) {
    uint64_t bits = 0;
    std::memcpy(&bits, &data[i].value, sizeof(bits));
    dst[counts[static_cast<int>((bits >> shift) - base_key)]++] = data[i];
  }

  // Sort each non-trivial bucket in L1 cache and copy directly into data
  for (int b = 0; b < n_buckets; ++b) {
    const uint32_t b0 = offsets[b];
    const uint32_t b1 = counts[b];
    const uint32_t cnt = b1 - b0;
    if (cnt == 0) continue;
    SparseWilcoxLabeledEntry* src_b = dst + b0;
    SparseWilcoxLabeledEntry* out_b = data + b0;
    if (cnt == 1) {
      out_b[0] = src_b[0];
      continue;
    }
    if (cnt <= 32) {
      // Insertion sort directly into out_b
      out_b[0] = src_b[0];
      for (uint32_t i = 1; i < cnt; ++i) {
        const SparseWilcoxLabeledEntry key = src_b[i];
        uint32_t j = i;
        while (j > 0 && out_b[j - 1].value > key.value) {
          out_b[j] = out_b[j - 1];
          --j;
        }
        out_b[j] = key;
      }
      continue;
    }
    // Check for all-equal tie bucket before calling std::sort
    const double v0 = src_b[0].value;
    bool all_eq = true;
    for (uint32_t i = 1; i < cnt; ++i) {
      if (src_b[i].value != v0) {
        all_eq = false;
        break;
      }
    }
    std::memcpy(out_b, src_b, static_cast<std::size_t>(cnt) * sizeof(SparseWilcoxLabeledEntry));
    if (!all_eq) {
      std::sort(
        out_b,
        out_b + cnt,
        [](const SparseWilcoxLabeledEntry& a, const SparseWilcoxLabeledEntry& b) {
          return a.value < b.value;
        }
      );
    }
  }
}

// [[Rcpp::export]]
NumericMatrix wilcox_rank_sum_by_group_sparse(
  S4 transposed,
  IntegerVector labels,
  int n_groups,
  int reference
) {
  IntegerVector dims = transposed.slot("Dim");
  IntegerVector col_ptr = transposed.slot("p");
  IntegerVector row_idx = transposed.slot("i");
  NumericVector values = transposed.slot("x");
  const int n_cells = dims[0];
  const int n_genes = dims[1];
  if (labels.size() != n_cells || n_groups < 1) {
    thisutils::log_message("Group labels must match the cells in the matrix.", "error");
  }
  std::vector<int> group_sizes(n_groups, 0);
  for (int label : labels) {
    if (label < 1 || label > n_groups) {
      thisutils::log_message("Group labels must be between 1 and n_groups.", "error");
    }
    ++group_sizes[label - 1];
  }

  NumericMatrix out(n_genes, n_groups);
  std::vector<int> observed(n_groups, 0), tie_counts(n_groups, 0), touched;
  std::vector<double> rank_sums(n_groups, 0.0);
  std::vector<SparseWilcoxLabeledEntry> entries;
  touched.reserve(n_groups);
  for (int gene = 0; gene < n_genes; ++gene) {
    entries.clear();
    std::fill(observed.begin(), observed.end(), 0);
    for (int ptr = col_ptr[gene]; ptr < col_ptr[gene + 1]; ++ptr) {
      const double value = values[ptr];
      if (!R_finite(value) || value <= 0.0) {
        continue;
      }
      const int label = labels[row_idx[ptr]] - 1;
      entries.push_back({value, label});
      ++observed[label];
    }

    const int n_entries = static_cast<int>(entries.size());
    const int zeros = n_cells - n_entries;
    int seen = zeros;
    double tie_adjust_num = zeros > 1 ?
      static_cast<double>(zeros) * (zeros + 1.0) * (zeros - 1.0) : 0.0;
    const double zero_rank = (zeros + 1.0) / 2.0;
    for (int g = 0; g < n_groups; ++g) {
      rank_sums[g] = zero_rank * (group_sizes[g] - observed[g]);
    }
    std::sort(entries.begin(), entries.end(),
      [](const SparseWilcoxLabeledEntry& a, const SparseWilcoxLabeledEntry& b) {
        return a.value < b.value;
      });
    for (int i = 0; i < n_entries;) {
      int j = i;
      touched.clear();
      while (j < n_entries && entries[j].value == entries[i].value) {
        const int label = entries[j].label;
        if (tie_counts[label]++ == 0) touched.push_back(label);
        ++j;
      }
      const int tie_n = j - i;
      const double avg_rank =
        (static_cast<double>(seen + 1) + static_cast<double>(seen + tie_n)) / 2.0;
      for (int label : touched) {
        rank_sums[label] += avg_rank * static_cast<double>(tie_counts[label]);
        tie_counts[label] = 0;
      }
      if (tie_n > 1) {
        tie_adjust_num += static_cast<double>(tie_n) * (tie_n + 1.0) * (tie_n - 1.0);
      }
      seen += tie_n;
      i = j;
    }
    for (int g = 0; g < n_groups; ++g) {
      out(gene, g) = sparse_wilcox_p_from_ranks(
        rank_sums[g], tie_adjust_num, group_sizes[g], n_cells - group_sizes[g], reference
      );
    }
  }
  return out;
}

// [[Rcpp::export(rng = false)]]
NumericMatrix wilcox_rank_sum_filtered_csc_cpp(
  S4 data,
  IntegerVector labels,
  int n_groups,
  IntegerVector row_indices,
  int reference
) {
  IntegerVector dims = data.slot("Dim");
  IntegerVector col_ptr = data.slot("p");
  IntegerVector row_idx = data.slot("i");
  NumericVector values = data.slot("x");
  const int n_genes = dims[0];
  const int n_cells = dims[1];
  const int n_keep = row_indices.size();
  if (labels.size() != n_cells || n_groups < 1) {
    thisutils::log_message("Group labels must match the cells in the matrix.", "error");
  }
  std::vector<int> group_sizes(n_groups, 0);
  std::vector<int> cell_labels(n_cells);
  for (int c = 0; c < n_cells; ++c) {
    const int lbl = labels[c];
    if (lbl < 1 || lbl > n_groups) {
      thisutils::log_message("Group labels must be between 1 and n_groups.", "error");
    }
    cell_labels[c] = lbl - 1;
    ++group_sizes[lbl - 1];
  }

  NumericMatrix out(n_keep, n_groups);
  if (n_keep == 0) {
    return out;
  }

  std::vector<int> keep_rows(n_keep);
  std::vector<char> seen_row(n_genes, 0);
  for (int k = 0; k < n_keep; ++k) {
    const int raw_r = row_indices[k];
    if (raw_r == NA_INTEGER || raw_r < 1 || raw_r > n_genes) {
      thisutils::log_message("Row indices out of bounds.", "error");
    }
    const int r = raw_r - 1;
    if (seen_row[r]) {
      thisutils::log_message("Row indices must be unique.", "error");
    }
    seen_row[r] = 1;
    keep_rows[k] = r;
  }
  std::vector<char>().swap(seen_row);

  const int* p_ptr = INTEGER(col_ptr);
  const int* i_ptr = INTEGER(row_idx);
  const double* x_ptr = REAL(values);

  // Single pass to count positive nonzeros for every candidate row and validate
  // finite non-negative semantics, then pack rows into ~128 MB scratch blocks.
  std::vector<int> row_to_keep(n_genes, -1);
  for (int k = 0; k < n_keep; ++k) {
    row_to_keep[keep_rows[k]] = k;
  }
  std::vector<int> all_counts(n_keep, 0);
  for (int c = 0; c < n_cells; ++c) {
    const int end = p_ptr[c + 1];
    for (int ptr = p_ptr[c]; ptr < end; ++ptr) {
      const int k = row_to_keep[i_ptr[ptr]];
      if (k >= 0) {
        const double v = x_ptr[ptr];
        if (!R_finite(v) || v < 0.0) {
          thisutils::log_message(
            "wilcox_rank_sum_filtered_csc_cpp requires finite non-negative values.",
            "error"
          );
        }
        if (v > 0.0) {
          ++all_counts[k];
        }
      }
    }
  }
  std::vector<int>().swap(row_to_keep);

  // Cap scratch buffer at ~4M entries (~64 MB) so active row streams stay inside L2 DTLB.
  constexpr int max_block_nnz = 4000000;
  std::vector<int> row_to_local(n_genes, -1);
  std::vector<int> offsets;
  std::vector<int> cursor;
  std::vector<SparseWilcoxLabeledEntry> blk_entries;
  std::vector<SparseWilcoxLabeledEntry> sort_scratch;
  std::vector<int> observed(n_groups, 0), tie_counts(n_groups, 0), touched;
  std::vector<double> rank_sums(n_groups, 0.0);
  touched.reserve(n_groups);

  for (int b_start = 0; b_start < n_keep;) {
    int b_end = b_start;
    int total_nnz = 0;
    while (b_end < n_keep) {
      const int c_row = all_counts[b_end];
      if (b_end > b_start && total_nnz > max_block_nnz - c_row) {
        break;
      }
      total_nnz += c_row;
      ++b_end;
    }
    const int b_len = b_end - b_start;
    offsets.resize(b_len + 1);
    offsets[0] = 0;
    for (int local = 0; local < b_len; ++local) {
      row_to_local[keep_rows[b_start + local]] = local;
      offsets[local + 1] = offsets[local] + all_counts[b_start + local];
    }
    blk_entries.resize(static_cast<std::size_t>(total_nnz));
    cursor.assign(offsets.begin(), offsets.begin() + b_len);

    if (total_nnz > 0) {
      for (int c = 0; c < n_cells; ++c) {
        const int lbl = cell_labels[c];
        const int end = p_ptr[c + 1];
        for (int ptr = p_ptr[c]; ptr < end; ++ptr) {
          const int local = row_to_local[i_ptr[ptr]];
          if (local >= 0) {
            const double v = x_ptr[ptr];
            if (v > 0.0) {
              blk_entries[cursor[local]++] = {v, lbl};
            }
          }
        }
      }
    }

    for (int local = 0; local < b_len; ++local) {
      const int out_row = b_start + local;
      const int start = offsets[local];
      const int end = offsets[local + 1];
      const int n_entries = end - start;
      std::fill(observed.begin(), observed.end(), 0);
      for (int p = start; p < end; ++p) {
        ++observed[blk_entries[p].label];
      }

      const int zeros = n_cells - n_entries;
      int seen = zeros;
      double tie_adjust_num = zeros > 1 ?
        static_cast<double>(zeros) * (zeros + 1.0) * (zeros - 1.0) : 0.0;
      const double zero_rank = (zeros + 1.0) / 2.0;
      for (int g = 0; g < n_groups; ++g) {
        rank_sums[g] = zero_rank * (group_sizes[g] - observed[g]);
      }

      if (n_entries > 1) {
        radix_sort_positive_entries(
          blk_entries.data() + start,
          n_entries,
          sort_scratch
        );
      }

      for (int i = start; i < end;) {
        int j = i;
        touched.clear();
        const double v0 = blk_entries[i].value;
        while (j < end && blk_entries[j].value == v0) {
          const int lbl = blk_entries[j].label;
          if (tie_counts[lbl]++ == 0) touched.push_back(lbl);
          ++j;
        }
        const int tie_n = j - i;
        const double avg_rank =
          (static_cast<double>(seen + 1) + static_cast<double>(seen + tie_n)) / 2.0;
        for (int lbl : touched) {
          rank_sums[lbl] += avg_rank * static_cast<double>(tie_counts[lbl]);
          tie_counts[lbl] = 0;
        }
        if (tie_n > 1) {
          tie_adjust_num += static_cast<double>(tie_n) * (tie_n + 1.0) * (tie_n - 1.0);
        }
        seen += tie_n;
        i = j;
      }

      for (int g = 0; g < n_groups; ++g) {
        out(out_row, g) = sparse_wilcox_p_from_ranks(
          rank_sums[g], tie_adjust_num, group_sizes[g], n_cells - group_sizes[g], reference
        );
      }
      row_to_local[keep_rows[out_row]] = -1;
    }
    b_start = b_end;
  }
  return out;
}

struct SparseWilcoxContrastRequest {
  int pair;
  int position;
};
// [[Rcpp::export(rng = false)]]
List wilcox_rank_sum_by_pair_sparse(S4 x, IntegerVector labels, int n_groups,
                        IntegerMatrix pairs, List feature_indices, int reference) {
#if defined(__FAST_MATH__) || defined(__FMA__)
  if (reference == 3) return List::create();
#endif
  IntegerVector dims = x.slot("Dim");
  IntegerVector rows = x.slot("i");
  IntegerVector ptrs = x.slot("p");
  NumericVector values = x.slot("x");
  const int n_genes = dims[1];
  const int n_pairs = pairs.ncol();
  if (labels.size() != dims[0] || n_groups < 1 || dims[0] > 100000 ||
      pairs.nrow() != 2 || feature_indices.size() != n_pairs) {
    thisutils::log_message("Invalid Wilcoxon pair dimensions.", "error");
  }
  std::vector<int> sizes(n_groups, 0);
  for (int g : labels) {
    if (g < 1 || g > n_groups) {
      thisutils::log_message("Invalid Wilcoxon group label.", "error");
    }
    ++sizes[g - 1];
  }
  std::vector<int> first(n_pairs), second(n_pairs), seen_features(n_genes, -1);
  std::vector<std::vector<SparseWilcoxContrastRequest>> requests(n_genes);
  std::vector<NumericVector> output(n_pairs);
  for (int p = 0; p < n_pairs; ++p) {
    const int a = pairs(0, p);
    const int b = pairs(1, p);
    if (a < 1 || b < 1 || a > n_groups || b > n_groups || a == b) {
      thisutils::log_message("Invalid Wilcoxon pair.", "error");
    }
    first[p] = a - 1;
    second[p] = b - 1;
    IntegerVector wanted = feature_indices[p];
    output[p] = NumericVector(wanted.size());
    for (int k = 0; k < wanted.size(); ++k) {
      const int gene = wanted[k];
      if (gene < 1 || gene > n_genes || seen_features[gene - 1] == p) {
        thisutils::log_message("Invalid or repeated Wilcoxon feature index.", "error");
      }
      seen_features[gene - 1] = p;
      requests[gene - 1].push_back({p, k});
    }
  }
  std::vector<std::vector<int>> by_first(n_groups);
  std::vector<SparseWilcoxLabeledEntry> entries;
  std::vector<int> counts(n_groups), seen(n_groups), touched;
  std::vector<double> within(n_groups);
  std::vector<double> u(n_pairs), cross(n_pairs);
  for (int gene = 0; gene < n_genes; ++gene) {
    if (gene % 128 == 0) Rcpp::checkUserInterrupt();
    const auto& selected = requests[gene];
    if (selected.empty()) continue;
    for (auto& neighbors : by_first) neighbors.clear();
    for (const auto& r : selected) {
      const int k = r.pair;
      by_first[first[k]].push_back(k);
      u[k] = cross[k] = 0.0;
    }
    std::fill(seen.begin(), seen.end(), 0);
    std::fill(within.begin(), within.end(), 0.0);
    counts = sizes;
    entries.clear();
    for (int p = ptrs[gene]; p < ptrs[gene + 1]; ++p) {
      const double v = values[p];
      if (!R_finite(v) || v <= 0.0) {
        if (reference == 3) return List::create();
        continue;
      }
      const int g = labels[rows[p]] - 1;
      --counts[g];
      entries.push_back({v, g});
    }
    auto update = [&](const std::vector<int>& changed) {
      for (int g : changed) {
        const double a = counts[g];
        if (a > 1.0) within[g] += a * (a + 1.0) * (a - 1.0);
        for (int k : by_first[g]) {
          const int h = second[k];
          const double b = counts[h];
          u[k] += a * (seen[h] + 0.5 * b);
          if (b > 0.0) cross[k] += 3.0 * a * b * (a + b);
        }
      }
      for (int g : changed) {
        seen[g] += counts[g];
        counts[g] = 0;
      }
    };
    touched.clear();
    for (int g = 0; g < n_groups; ++g) if (counts[g]) touched.push_back(g);
    update(touched);
    std::sort(entries.begin(), entries.end(), [](const auto& lhs, const auto& rhs) {
      return lhs.value < rhs.value;
    });
    for (std::size_t i = 0; i < entries.size();) {
      touched.clear();
      std::size_t j = i;
      while (j < entries.size() && entries[j].value == entries[i].value) {
        const int g = entries[j++].label;
        if (counts[g]++ == 0) touched.push_back(g);
      }
      update(touched);
      i = j;
    }
    for (const auto& r : selected) {
      const int k = r.pair;
      const int g = first[k];
      const int h = second[k];
      const double n1 = sizes[g];
      const double rsum = u[k] + n1 * (n1 + 1.0) / 2.0;
      const double ties = within[g] + within[h] + cross[k];
      output[k][r.position] = sparse_wilcox_p_from_ranks(rsum, ties, sizes[g], sizes[h], reference);
    }
  }
  List result(n_pairs);
  for (int p = 0; p < n_pairs; ++p) result[p] = output[p];
  return result;
}

// [[Rcpp::export(rng = false)]]
NumericMatrix sparse_rest_expm1_sums(S4 transposed, IntegerVector labels, int n_groups) {
  IntegerVector dim = transposed.slot("Dim");
  IntegerVector i = transposed.slot("i");
  IntegerVector p = transposed.slot("p");
  NumericVector x = transposed.slot("x");
  if (labels.size() != dim[0] || n_groups < 2) {
    thisutils::log_message("Group labels must match the cells in the matrix.", "error");
  }
  for (int label : labels) {
    if (label < 1 || label > n_groups) {
      thisutils::log_message("Group labels must be between 1 and n_groups.", "error");
    }
  }
  const int n_genes = dim[1];
  NumericMatrix out(n_genes, n_groups);
  std::vector<double> rest(n_groups);
  for (int gene = 0; gene < n_genes; ++gene) {
    std::fill(rest.begin(), rest.end(), 0.0);
    for (int index = p[gene]; index < p[gene + 1]; ++index) {
      const int own = labels[i[index]] - 1;
      const double value = std::expm1(x[index]);
      for (int group = 0; group < own; ++group) rest[group] += value;
      for (int group = own + 1; group < n_groups; ++group) rest[group] += value;
    }
    for (int group = 0; group < n_groups; ++group) out(gene, group) = rest[group];
  }
  return out;
}
