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
  std::vector<double> sumsq_gk(gk, 0.0);
  NumericMatrix expm1_mat(n_genes, n_groups);
  IntegerMatrix det_mat(n_genes, n_groups);
  double* expm1_ptr = REAL(expm1_mat);
  int* det_ptr = INTEGER(det_mat);

  // Store sum_gk / sumsq_gk column-major by group (size n_genes * n_groups) so
  // column c only writes into one contiguous n_genes slice [g * n_genes .. (g+1)*n_genes).
  for (int c = 0; c < n_cells; ++c) {
    const int g = lp[c] - 1;
    const std::size_t g_off = static_cast<std::size_t>(g) * static_cast<std::size_t>(n_genes);
    double* s_col = sum_gk.data() + g_off;
    double* ss_col = sumsq_gk.data() + g_off;
    double* e_col = expm1_ptr + g_off;
    int* d_col = det_ptr + g_off;
    const int start = pp[c];
    const int end = pp[c + 1];
    for (int pos = start; pos < end; ++pos) {
      const int row = ip[pos];
      const double val = xp[pos];
      s_col[row] += val;
      ss_col[row] += val * val;
      e_col[row] += std::expm1(val);
      if (val > 0.0) {
        ++d_col[row];
      }
    }
  }

  std::vector<double> tot_sum(n_genes, 0.0);
  std::vector<double> tot_sumsq(n_genes, 0.0);
  for (int g = 0; g < n_groups; ++g) {
    const double* s_col = sum_gk.data() + static_cast<std::size_t>(g) * n_genes;
    const double* ss_col = sumsq_gk.data() + static_cast<std::size_t>(g) * n_genes;
    for (int r = 0; r < n_genes; ++r) {
      tot_sum[r] += s_col[r];
      tot_sumsq[r] += ss_col[r];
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
    const double* ss_col = sumsq_gk.data() + g_off;
    double* p_col = p_ptr + g_off;

    if (n1 < 2.0 || n2 < 2.0) {
      std::fill(p_col, p_col + n_genes, 1.0);
      continue;
    }
    const double inv_n1 = 1.0 / n1;
    const double inv_n2 = 1.0 / n2;
    const double inv_df1 = 1.0 / (n1 - 1.0);
    const double inv_df2 = 1.0 / (n2 - 1.0);

    for (int r = 0; r < n_genes; ++r) {
      const double s1 = s_col[r];
      const double ss1 = ss_col[r];
      const double s2 = tot_sum[r] - s1;
      const double ss2 = tot_sumsq[r] - ss1;

      const double m1 = s1 * inv_n1;
      const double m2 = s2 * inv_n2;
      double rss1 = ss1 - s1 * m1;
      double rss2 = ss2 - s2 * m2;
      if (rss1 <= 1e-13 * ss1) rss1 = 0.0;
      if (rss2 <= 1e-13 * ss2) rss2 = 0.0;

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
