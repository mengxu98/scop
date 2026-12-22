#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "thread_utils.h"
#include <vector>
#include <cmath>
#include <cstdint>
#include <cstring>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

static double clipped(double value, double limit) {
  return value > limit ? limit : value;
}

// [[Rcpp::export]]
NumericMatrix scale_sparse_full(S4 sparse_mat,
                                       IntegerVector gene_indices, double scale_max,
                                       int n_threads = 0) {
  IntegerVector i_vec = sparse_mat.slot("i");
  IntegerVector p_vec = sparse_mat.slot("p");
  NumericVector x_vec = sparse_mat.slot("x");
  IntegerVector dim_vec = sparse_mat.slot("Dim");
  const int* ip = i_vec.begin();
  const int* pp = p_vec.begin();
  const double* xp = x_vec.begin();
  const int n_total_genes = dim_vec[0];
  const int n_cells = dim_vec[1];
  const int n_sel = gene_indices.size();

  const int* g_idx = INTEGER(gene_indices);
  bool is_identity = (n_sel == n_total_genes);
  bool is_sorted = true;
  for (int out_row = 0; out_row < n_sel; ++out_row) {
    if (g_idx[out_row] != out_row) is_identity = false;
    if (out_row > 0 && g_idx[out_row] <= g_idx[out_row - 1]) is_sorted = false;
  }

  std::vector<int> selected_lookup;
  std::vector<uint64_t> selected_bits;
  const bool use_bitset = !is_identity &&
    (static_cast<size_t>(n_sel) * 3 <= static_cast<size_t>(n_total_genes));
  if (!is_identity) {
    selected_lookup.assign(n_total_genes, -1);
    if (use_bitset) {
      selected_bits.assign((static_cast<size_t>(n_total_genes) + 63) / 64, 0ULL);
    }
    for (int out_row = 0; out_row < n_sel; ++out_row) {
      const int gr = g_idx[out_row];
      if (gr < 0 || gr >= n_total_genes) {
        thisutils::log_message("scale_sparse_full: gene index out of bounds", "error");
      }
      selected_lookup[gr] = out_row;
      if (use_bitset) {
        selected_bits[static_cast<size_t>(gr) >> 6] |= (1ULL << (gr & 63));
      }
    }
  }

  std::vector<double> center(n_sel, 0.0);
  std::vector<double> inv_sd(n_sel, 1.0);
  std::vector<double> zero_score(n_sel, 0.0);
  std::vector<double> sum(n_sel, 0.0);
  std::vector<double> sumsq(n_sel, 0.0);
  const int threads = omp_thread_count(n_threads, n_cells);
  (void)threads;

  if (threads <= 1) {
    if (is_identity) {
      for (int col = 0; col < n_cells; ++col) {
        const int start = pp[col];
        const int end = pp[col + 1];
        for (int pos = start; pos < end; ++pos) {
          const int row = ip[pos];
          const double value = xp[pos];
          sum[row] += value;
          sumsq[row] += value * value;
        }
      }
    } else if (use_bitset) {
      const uint64_t* bits = selected_bits.data();
      const int* lk = selected_lookup.data();
      for (int col = 0; col < n_cells; ++col) {
        const int start = pp[col];
        const int end = pp[col + 1];
        for (int pos = start; pos < end; ++pos) {
          const int gr = ip[pos];
          if ((bits[gr >> 6] >> (gr & 63)) & 1ULL) {
            const int mapped = lk[gr];
            const double value = xp[pos];
            sum[mapped] += value;
            sumsq[mapped] += value * value;
          }
        }
      }
    } else {
      for (int col = 0; col < n_cells; ++col) {
        const int start = pp[col];
        const int end = pp[col + 1];
        for (int pos = start; pos < end; ++pos) {
          const int mapped = selected_lookup[ip[pos]];
          if (mapped >= 0) {
            const double value = xp[pos];
            sum[mapped] += value;
            sumsq[mapped] += value * value;
          }
        }
      }
    }
  } else {
#ifdef _OPENMP
    std::vector<std::vector<double> > thread_sums(threads, std::vector<double>(n_sel, 0.0));
    std::vector<std::vector<double> > thread_sumsqs(threads, std::vector<double>(n_sel, 0.0));

#pragma omp parallel num_threads(threads)
    {
      const int tid = omp_get_thread_num();
      std::vector<double>& local_sum = thread_sums[tid];
      std::vector<double>& local_sumsq = thread_sumsqs[tid];

#pragma omp for schedule(static)
      for (int col = 0; col < n_cells; ++col) {
        for (int pos = pp[col]; pos < pp[col + 1]; ++pos) {
          const int mapped = is_identity ? ip[pos] : selected_lookup[ip[pos]];
          if (mapped >= 0) {
            const double value = xp[pos];
            local_sum[mapped] += value;
            local_sumsq[mapped] += value * value;
          }
        }
      }
    }

    for (int t = 0; t < threads; ++t) {
      for (int row = 0; row < n_sel; ++row) {
        sum[row] += thread_sums[t][row];
        sumsq[row] += thread_sumsqs[t][row];
      }
    }
#endif
  }
  for (int row = 0; row < n_sel; ++row) {
    center[row] = sum[row] / n_cells;
    double variance = (sumsq[row] / n_cells - center[row] * center[row]) *
      n_cells / (n_cells - 1.0);
    if (variance > 0.0) {
      inv_sd[row] = 1.0 / std::sqrt(variance);
    }
    zero_score[row] = clipped(-center[row] * inv_sd[row], scale_max);
  }

  NumericMatrix result = Rcpp::no_init_matrix(n_sel, n_cells);
  double* out = REAL(result);
  const double* zs = zero_score.data();
  const double* ct = center.data();
  const double* isd = inv_sd.data();

#ifdef _OPENMP
#pragma omp parallel for if(threads > 1) num_threads(threads) schedule(static)
#endif
  for (int col = 0; col < n_cells; ++col) {
    double* dst = out + static_cast<size_t>(col) * n_sel;
    const int start = pp[col];
    const int end = pp[col + 1];
    if (is_sorted && n_sel >= 8192) {
      // Single-pass sequential fill: avoids writing 6+ GB twice when scaling all genes.
      int prev = 0;
      for (int pos = start; pos < end; ++pos) {
        const int row = is_identity ? ip[pos] : selected_lookup[ip[pos]];
        if (row >= 0) {
          if (row > prev) {
            std::memcpy(dst + prev, zs + prev, static_cast<size_t>(row - prev) * sizeof(double));
          }
          const double value = (xp[pos] - ct[row]) * isd[row];
          dst[row] = clipped(value, scale_max);
          prev = row + 1;
        }
      }
      if (prev < n_sel) {
        std::memcpy(dst + prev, zs + prev, static_cast<size_t>(n_sel - prev) * sizeof(double));
      }
    } else if (use_bitset) {
      const uint64_t* bits = selected_bits.data();
      const int* lk = selected_lookup.data();
      std::memcpy(dst, zs, static_cast<size_t>(n_sel) * sizeof(double));
      for (int pos = start; pos < end; ++pos) {
        const int gr = ip[pos];
        if ((bits[gr >> 6] >> (gr & 63)) & 1ULL) {
          const int row = lk[gr];
          const double value = (xp[pos] - ct[row]) * isd[row];
          dst[row] = clipped(value, scale_max);
        }
      }
    } else {
      std::memcpy(dst, zs, static_cast<size_t>(n_sel) * sizeof(double));
      for (int pos = start; pos < end; ++pos) {
        const int row = is_identity ? ip[pos] : selected_lookup[ip[pos]];
        if (row >= 0) {
          const double value = (xp[pos] - ct[row]) * isd[row];
          dst[row] = clipped(value, scale_max);
        }
      }
    }
  }

  return result;
}
