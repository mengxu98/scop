// [[Rcpp::depends(RcppArmadillo)]]
#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "thread_utils.h"
#include <algorithm>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

struct SparseWilcoxEntry {
  double value;
  bool group1;
};

struct SparseWilcoxGroup {
  double value;
  int n1;
  int n2;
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

static double sparse_wilcox_two_sided_p_from_groups(
  const std::vector<SparseWilcoxGroup>& groups,
  int n1,
  int n2,
  int reference
) {
  const int n = n1 + n2;
  if (n <= 1 || n1 == 0 || n2 == 0) {
    return 1.0;
  }

  double rank_sum1 = 0.0;
  double tie_adjust_num = 0.0;
  int seen = 0;
  int i = 0;
  const int n_groups = static_cast<int>(groups.size());
  while (i < n_groups) {
    int j = i + 1;
    int tie_n1 = groups[i].n1;
    int tie_n2 = groups[i].n2;
    while (j < n_groups && groups[j].value == groups[i].value) {
      tie_n1 += groups[j].n1;
      tie_n2 += groups[j].n2;
      ++j;
    }

    const int tie_n = tie_n1 + tie_n2;
    if (tie_n > 0) {
      const double avg_rank =
        (static_cast<double>(seen + 1) + static_cast<double>(seen + tie_n)) / 2.0;
      rank_sum1 += avg_rank * static_cast<double>(tie_n1);
      if (tie_n > 1) {
        tie_adjust_num += static_cast<double>(tie_n) *
          static_cast<double>(tie_n + 1) *
          static_cast<double>(tie_n - 1);
      }
      seen += tie_n;
    }
    i = j;
  }

  if (seen != n) {
    return NA_REAL;
  }

  return sparse_wilcox_p_from_ranks(rank_sum1, tie_adjust_num, n1, n2, reference);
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

  std::vector<SparseWilcoxGroup> groups;
  const int zero_n1 = n1 - nonzero_n1;
  const int zero_n2 = n2 - nonzero_n2;
  bool insert_zero = zero_n1 + zero_n2 > 0;
  int i = 0;
  const int n_entries = static_cast<int>(entries.size());
  while (i < n_entries) {
    if (insert_zero && entries[i].value >= 0) {
      groups.push_back(SparseWilcoxGroup{0.0, zero_n1, zero_n2});
      insert_zero = false;
    }
    int j = i + 1;
    int tie_n1 = entries[i].group1 ? 1 : 0;
    int tie_n2 = entries[i].group1 ? 0 : 1;
    while (j < n_entries && entries[j].value == entries[i].value) {
      if (entries[j].group1) {
        ++tie_n1;
      } else {
        ++tie_n2;
      }
      ++j;
    }
    groups.push_back(SparseWilcoxGroup{entries[i].value, tie_n1, tie_n2});
    i = j;
  }

  if (insert_zero) {
    groups.push_back(SparseWilcoxGroup{0.0, zero_n1, zero_n2});
  }

  return sparse_wilcox_two_sided_p_from_groups(groups, n1, n2, reference);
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
