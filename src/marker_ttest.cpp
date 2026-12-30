#include <Rcpp.h>
#include <Rmath.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

// Single-pass sparse Welch two-sample t-test (group g vs rest) plus exact
// expm1 sums and detected counts matching Seurat::FindAllMarkers(test.use="t").
// [[Rcpp::export]]
List welch_ttest_by_group_sparse_cpp(
    const S4& data,
    const IntegerVector& labels,
    int n_groups) {
  IntegerVector dims = data.slot("Dim");
  const int n_genes = dims[0];
  const int n_cells = dims[1];
  if (labels.size() != n_cells || n_groups < 2) {
    thisutils::log_message("welch_ttest_by_group_sparse_cpp: invalid dimensions", "error");
  }

  IntegerVector p_vec = data.slot("p");
  IntegerVector i_vec = data.slot("i");
  NumericVector x_vec = data.slot("x");
  const int* pp = INTEGER(p_vec);
  const int* ip = INTEGER(i_vec);
  const double* xp = REAL(x_vec);
  const int* lp = INTEGER(labels);

  std::vector<int> group_sizes(n_groups, 0);
  for (int c = 0; c < n_cells; ++c) {
    const int g = lp[c] - 1;
    if (g < 0 || g >= n_groups) {
      thisutils::log_message("welch_ttest_by_group_sparse_cpp: label out of range", "error");
    }
    ++group_sizes[g];
  }

  const std::size_t gk = static_cast<std::size_t>(n_genes) * static_cast<std::size_t>(n_groups);
  std::vector<double> sum_gk(gk, 0.0);
  std::vector<double> mean_gk(gk, 0.0);
  std::vector<double> m2_gk(gk, 0.0);
  std::vector<int> nz_gk(gk, 0);
  NumericMatrix expm1_mat(n_genes, n_groups);
  IntegerMatrix det_mat(n_genes, n_groups);
  double* expm1_ptr = REAL(expm1_mat);
  int* det_ptr = INTEGER(det_mat);

  for (int c = 0; c < n_cells; ++c) {
    const int g = lp[c] - 1;
    const std::size_t g_off = static_cast<std::size_t>(g) * static_cast<std::size_t>(n_genes);
    double* s_col = sum_gk.data() + g_off;
    double* e_col = expm1_ptr + g_off;
    int* d_col = det_ptr + g_off;
    const int start = pp[c];
    const int end = pp[c + 1];
    for (int pos = start; pos < end; ++pos) {
      const int row = ip[pos];
      const double val = xp[pos];
      s_col[row] += val;
      e_col[row] += std::expm1(val);
      if (val > 0.0) {
        ++d_col[row];
      }
    }
  }

  for (int g = 0; g < n_groups; ++g) {
    const int ng = group_sizes[g];
    if (ng <= 0) {
      continue;
    }
    const double inv_ng = 1.0 / static_cast<double>(ng);
    const std::size_t g_off = static_cast<std::size_t>(g) * static_cast<std::size_t>(n_genes);
    const double* s_col = sum_gk.data() + g_off;
    double* m_col = mean_gk.data() + g_off;
    for (int r = 0; r < n_genes; ++r) {
      m_col[r] = s_col[r] * inv_ng;
    }
  }

  for (int c = 0; c < n_cells; ++c) {
    const int g = lp[c] - 1;
    const std::size_t g_off = static_cast<std::size_t>(g) * static_cast<std::size_t>(n_genes);
    const double* m_col = mean_gk.data() + g_off;
    double* m2_col = m2_gk.data() + g_off;
    int* nz_col = nz_gk.data() + g_off;
    const int start = pp[c];
    const int end = pp[c + 1];
    for (int pos = start; pos < end; ++pos) {
      const int row = ip[pos];
      const double d = xp[pos] - m_col[row];
      m2_col[row] += d * d;
      ++nz_col[row];
    }
  }

  std::vector<double> tot_sum(n_genes, 0.0);
  std::vector<double> tot_m2(n_genes, 0.0);
  for (int g = 0; g < n_groups; ++g) {
    const int ng = group_sizes[g];
    const std::size_t g_off = static_cast<std::size_t>(g) * static_cast<std::size_t>(n_genes);
    const double* s_col = sum_gk.data() + g_off;
    const double* m_col = mean_gk.data() + g_off;
    double* m2_col = m2_gk.data() + g_off;
    const int* nz_col = nz_gk.data() + g_off;
    for (int r = 0; r < n_genes; ++r) {
      const int zeros = ng - nz_col[r];
      if (zeros > 0) {
        const double m = m_col[r];
        m2_col[r] += static_cast<double>(zeros) * m * m;
      }
      tot_sum[r] += s_col[r];
      tot_m2[r] += m2_col[r];
    }
  }
  const double inv_total = (n_cells > 0) ? (1.0 / static_cast<double>(n_cells)) : 0.0;
  for (int g = 0; g < n_groups; ++g) {
    const double ng = static_cast<double>(group_sizes[g]);
    if (ng <= 0.0) {
      continue;
    }
    const double* m_col = mean_gk.data() + static_cast<std::size_t>(g) * n_genes;
    for (int r = 0; r < n_genes; ++r) {
      const double d = m_col[r] - tot_sum[r] * inv_total;
      tot_m2[r] += ng * d * d;
    }
  }

  NumericMatrix p_mat = Rcpp::no_init_matrix(n_genes, n_groups);
  double* p_ptr = REAL(p_mat);
  const double eps = std::numeric_limits<double>::epsilon();

  for (int g = 0; g < n_groups; ++g) {
    const double n1 = static_cast<double>(group_sizes[g]);
    const double n2 = static_cast<double>(n_cells - group_sizes[g]);
    const std::size_t g_off = static_cast<std::size_t>(g) * static_cast<std::size_t>(n_genes);
    const double* s_col = sum_gk.data() + g_off;
    const double* m_col = mean_gk.data() + g_off;
    const double* m2_col = m2_gk.data() + g_off;
    double* p_col = p_ptr + g_off;

    if (n1 < 2.0 || n2 < 2.0) {
      std::fill(p_col, p_col + n_genes, 1.0);
      continue;
    }
    const double inv_n1 = 1.0 / n1;
    const double inv_n2 = 1.0 / n2;
    const double inv_df1 = 1.0 / (n1 - 1.0);
    const double inv_df2 = 1.0 / (n2 - 1.0);
    const double merge_factor = (n1 * n2) / static_cast<double>(n_cells);

    for (int r = 0; r < n_genes; ++r) {
      const double m1 = m_col[r];
      const double m2 = (tot_sum[r] - s_col[r]) * inv_n2;
      const double rss1 = std::max(0.0, m2_col[r]);
      const double dm = m1 - m2;
      const double rss2 = std::max(0.0, tot_m2[r] - rss1 - merge_factor * dm * dm);

      const double v1 = rss1 * inv_df1;
      const double v2 = rss2 * inv_df2;
      const double se1 = v1 * inv_n1;
      const double se2 = v2 * inv_n2;
      const double se = se1 + se2;
      const double se_sqrt = std::sqrt(se);
      const double max_m = std::max(std::fabs(m1), std::fabs(m2));
      if (!std::isfinite(se_sqrt) || se_sqrt <= 10.0 * eps * max_m || se <= 0.0) {
        p_col[r] = (m1 == m2) ? 1.0 : 0.0;
        continue;
      }
      const double tstat = (m1 - m2) / se_sqrt;
      const double df_den = se1 * se1 * inv_df1 + se2 * se2 * inv_df2;
      const double df = (df_den > 0.0) ? ((se * se) / df_den) : (n1 + n2 - 2.0);
      p_col[r] = 2.0 * R::pt(-std::fabs(tstat), df, 1, 0);
    }
  }

  return List::create(
      _["p"] = p_mat,
      _["sum"] = expm1_mat,
      _["detected"] = det_mat
  );
}
