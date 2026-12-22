#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {

inline double cellchat_pow_hill(double x, double n_hill) {
  if (n_hill == 1.0) return x;
  if (n_hill == 2.0) return x * x;
  return std::pow(x, n_hill);
}

inline double eval_lr_subunit(
    const std::vector<int>& genes,
    const double* avg,
    int K,
    int k) {
  const int m = static_cast<int>(genes.size());
  if (m == 0) return NA_REAL;
  if (m == 1) return avg[static_cast<size_t>(genes[0]) * K + k];
  if (m == 2) {
    const double v0 = avg[static_cast<size_t>(genes[0]) * K + k];
    const double v1 = avg[static_cast<size_t>(genes[1]) * K + k];
    if (v0 <= 0.0 || v1 <= 0.0) return 0.0;
    if (v0 > 1e-150 && v0 < 1e150 && v1 > 1e-150 && v1 < 1e150) {
      return std::sqrt(v0 * v1);
    }
    return std::exp(0.5 * (std::log(v0) + std::log(v1)));
  }
  double sum_log = 0.0;
  for (int j = 0; j < m; ++j) {
    const double v = avg[static_cast<size_t>(genes[j]) * K + k];
    if (v <= 0.0) return 0.0;
    sum_log += std::log(v);
  }
  return std::exp(sum_log / static_cast<double>(m));
}

inline double eval_coreceptor(
    const std::vector<int>& genes,
    const double* avg,
    int K,
    int k) {
  const int m = static_cast<int>(genes.size());
  if (m == 0) return 1.0;
  double prod = 1.0;
  for (int j = 0; j < m; ++j) {
    prod *= (1.0 + avg[static_cast<size_t>(genes[j]) * K + k]);
  }
  return prod;
}

inline double eval_agonist(
    const std::vector<int>& genes,
    const double* avg,
    int K,
    int k,
    double Kh_n,
    double n_hill) {
  const int m = static_cast<int>(genes.size());
  if (m == 0) return 1.0;
  double prod = 1.0;
  for (int j = 0; j < m; ++j) {
    const double x = avg[static_cast<size_t>(genes[j]) * K + k];
    const double xn = cellchat_pow_hill(x, n_hill);
    prod *= (1.0 + xn / (Kh_n + xn));
  }
  return prod;
}

inline double eval_antagonist(
    const std::vector<int>& genes,
    const double* avg,
    int K,
    int k,
    double Kh_n,
    double n_hill) {
  const int m = static_cast<int>(genes.size());
  if (m == 0) return 1.0;
  double prod = 1.0;
  for (int j = 0; j < m; ++j) {
    const double x = avg[static_cast<size_t>(genes[j]) * K + k];
    const double xn = cellchat_pow_hill(x, n_hill);
    prod *= (Kh_n / (Kh_n + xn));
  }
  return prod;
}

struct GroupQuantileSpec {
  int size;
  int lo25, hi25;
  int lo50, hi50;
  int lo75, hi75;
  double f25, f50, f75;
};

inline GroupQuantileSpec make_qspec(int m) {
  GroupQuantileSpec s;
  s.size = m;
  auto init_p = [m](double p, int& lo, int& hi, double& f) {
    const double h = p * static_cast<double>(m - 1);
    lo = static_cast<int>(std::floor(h));
    hi = static_cast<int>(std::ceil(h));
    f = h - static_cast<double>(lo);
  };
  init_p(0.25, s.lo25, s.hi25, s.f25);
  init_p(0.50, s.lo50, s.hi50, s.f50);
  init_p(0.75, s.lo75, s.hi75, s.f75);
  return s;
}

// Compute exact R type-7 triMean = (q25 + 2*q50 + q75)/4 from nonzero bucket
// given n_zero implicit leading zeros (all values >= 0).
inline double trimean_from_nz(std::vector<double>& nz, const GroupQuantileSpec& qs) {
  const int n_nz = static_cast<int>(nz.size());
  const int n_zero = qs.size - n_nz;
  if (n_zero > qs.hi75) return 0.0;

  // Descending nth_element partitions so each step only touches the left prefix
  auto get_at = [&](int idx) -> double {
    if (idx < n_zero) return 0.0;
    return nz[idx - n_zero];
  };

  if (n_nz <= 64) {
    std::sort(nz.begin(), nz.end());
  } else {
    int right_bound = n_nz;
    auto select_idx = [&](int idx) {
      if (idx >= n_zero) {
        const int pos = idx - n_zero;
        if (pos < right_bound) {
          std::nth_element(nz.begin(), nz.begin() + pos, nz.begin() + right_bound);
          right_bound = pos;
        }
      }
    };
    select_idx(qs.hi75);
    if (qs.lo75 != qs.hi75) select_idx(qs.lo75);
    select_idx(qs.hi50);
    if (qs.lo50 != qs.hi50) select_idx(qs.lo50);
    select_idx(qs.hi25);
    if (qs.lo25 != qs.hi25) select_idx(qs.lo25);
  }

  const double v_lo25 = get_at(qs.lo25);
  const double v_hi25 = (qs.hi25 == qs.lo25) ? v_lo25 : get_at(qs.hi25);
  const double q25 = v_lo25 + qs.f25 * (v_hi25 - v_lo25);

  const double v_lo50 = get_at(qs.lo50);
  const double v_hi50 = (qs.hi50 == qs.lo50) ? v_lo50 : get_at(qs.hi50);
  const double q50 = v_lo50 + qs.f50 * (v_hi50 - v_lo50);

  const double v_lo75 = get_at(qs.lo75);
  const double v_hi75 = (qs.hi75 == qs.lo75) ? v_lo75 : get_at(qs.hi75);
  const double q75 = v_lo75 + qs.f75 * (v_hi75 - v_lo75);

  return (q25 + q50 + q50 + q75) * 0.25;
}

inline std::vector<std::vector<int>> extract_index_lists(const List& lst) {
  const int n = lst.size();
  std::vector<std::vector<int>> out(n);
  for (int i = 0; i < n; ++i) {
    IntegerVector v = lst[i];
    out[i].assign(v.begin(), v.end());
  }
  return out;
}

}  // namespace

// Strictly single-threaded exact C++ engine for CellChat::computeCommunProb
// (RNA datatype, type = "triMean", exact permutation p-values).
// Exploits sparse nonzero CSR per signaling gene + O(n_nz) nth_element type-7
// triMean + loop inversion over nboot (eliminating nLR * nboot R dispatch).
// [[Rcpp::export(rng = false)]]
List cellchat_compute_commun_prob_cpp(
    SEXP data_use,
    const IntegerVector& group_int,
    int n_groups,
    const IntegerMatrix& permutation,
    const List& lig_genes,
    const List& rec_genes,
    const List& coA_genes,
    const List& coI_genes,
    const List& ag_genes,
    const List& an_genes,
    double Kh,
    double n_hill,
    bool population_size,
    double scale_max = 1.0) {
  const bool is_dgc = Rf_isS4(data_use) && Rf_inherits(data_use, "dgCMatrix");
  int G = 0;
  int nC = 0;
  if (is_dgc) {
    S4 sp(data_use);
    IntegerVector dims = sp.slot("Dim");
    G = dims[0];
    nC = dims[1];
  } else {
    NumericMatrix dm(data_use);
    G = dm.nrow();
    nC = dm.ncol();
  }
  const int K = n_groups;
  const int nboot = permutation.ncol();
  const int nLR = lig_genes.size();
  const double Kh_n = cellchat_pow_hill(Kh, n_hill);

  auto lig = extract_index_lists(lig_genes);
  auto rec = extract_index_lists(rec_genes);
  auto coA = extract_index_lists(coA_genes);
  auto coI = extract_index_lists(coI_genes);
  auto ag = extract_index_lists(ag_genes);
  auto an = extract_index_lists(an_genes);

  // Identify which genes are referenced by at least one L-R pair or cofactor
  std::vector<uint8_t> used_gene(G, 0);
  auto mark_used = [&](const std::vector<std::vector<int>>& lists) {
    for (const auto& v : lists) {
      for (int idx : v) {
        if (idx >= 0 && idx < G) used_gene[idx] = 1;
      }
    }
  };
  mark_used(lig);
  mark_used(rec);
  mark_used(coA);
  mark_used(coI);
  mark_used(ag);
  mark_used(an);

  std::vector<int> active_genes;
  active_genes.reserve(G);
  for (int g = 0; g < G; ++g) {
    if (used_gene[g]) active_genes.push_back(g);
  }

  // Build compact per-gene sparse nonzero storage for referenced genes only
  const int n_active_g = static_cast<int>(active_genes.size());
  std::vector<int> gene_to_compact(G, -1);
  for (int idx = 0; idx < n_active_g; ++idx) {
    gene_to_compact[active_genes[idx]] = idx;
  }

  std::vector<std::vector<int>> nz_cells(n_active_g);
  std::vector<std::vector<double>> nz_vals(n_active_g);
  if (is_dgc) {
    S4 sp(data_use);
    IntegerVector sp_i = sp.slot("i");
    IntegerVector sp_p = sp.slot("p");
    NumericVector sp_x = sp.slot("x");
    const int* i_ptr = sp_i.begin();
    const int* p_ptr = sp_p.begin();
    const double* x_ptr = sp_x.begin();
    for (int c = 0; c < nC; ++c) {
      const int start = p_ptr[c];
      const int end = p_ptr[c + 1];
      for (int k = start; k < end; ++k) {
        const int g = i_ptr[k];
        if (g < 0 || g >= G) continue;
        const int idx = gene_to_compact[g];
        if (idx >= 0) {
          const double v = (scale_max == 1.0) ? x_ptr[k] : (x_ptr[k] / scale_max);
          if (v != 0.0) {
            nz_cells[idx].push_back(c);
            nz_vals[idx].push_back(v);
          }
        }
      }
    }
  } else {
    NumericMatrix dm(data_use);
    const double* dptr = dm.begin();
    for (int c = 0; c < nC; ++c) {
      const double* col = dptr + static_cast<size_t>(c) * G;
      for (int idx = 0; idx < n_active_g; ++idx) {
        const double raw_v = col[active_genes[idx]];
        if (raw_v != 0.0) {
          const double v = (scale_max == 1.0) ? raw_v : (raw_v / scale_max);
          nz_cells[idx].push_back(c);
          nz_vals[idx].push_back(v);
        }
      }
    }
  }

  // Group sizes & exact type-7 quantile specs (invariant under cell permutation!)
  std::vector<int> group_counts(K, 0);
  for (int c = 0; c < nC; ++c) {
    const int gc = group_int[c];
    if (gc < 0 || gc >= K) {
      stop("cellchat_compute_commun_prob_cpp: group_int out of range");
    }
    ++group_counts[gc];
  }
  std::vector<GroupQuantileSpec> qspecs(K);
  std::vector<double> pop_frac(K);
  for (int k = 0; k < K; ++k) {
    qspecs[k] = make_qspec(group_counts[k]);
    pop_frac[k] = static_cast<double>(group_counts[k]) / static_cast<double>(nC);
  }

  // Precompute P4 matrix (K x K)
  std::vector<double> P4_mat(static_cast<size_t>(K) * K, 1.0);
  if (population_size) {
    for (int t = 0; t < K; ++t) {
      for (int s = 0; s < K; ++s) {
        P4_mat[static_cast<size_t>(t) * K + s] = pop_frac[s] * pop_frac[t];
      }
    }
  }

  // Helper to compute avg[g * K + k] for all active genes under a group assignment
  std::vector<std::vector<double>> buckets(K);
  for (int k = 0; k < K; ++k) buckets[k].reserve(256);

  auto compute_group_trimeans = [&](const int* cell_grp, std::vector<double>& avg_out) {
    for (int idx = 0; idx < n_active_g; ++idx) {
      const int g = active_genes[idx];
      const auto& cells = nz_cells[idx];
      const auto& vals = nz_vals[idx];
      const size_t nnz = cells.size();
      for (int k = 0; k < K; ++k) buckets[k].clear();
      for (size_t j = 0; j < nnz; ++j) {
        buckets[cell_grp[cells[j]]].push_back(vals[j]);
      }
      double* row_out = avg_out.data() + static_cast<size_t>(g) * K;
      for (int k = 0; k < K; ++k) {
        row_out[k] = trimean_from_nz(buckets[k], qspecs[k]);
      }
    }
  };

  // Observed group averages
  std::vector<double> avg_obs(static_cast<size_t>(G) * K, 0.0);
  compute_group_trimeans(group_int.begin(), avg_obs);

  const size_t kk = static_cast<size_t>(K) * K;
  NumericVector prob_vec(kk * nLR, 0.0);
  NumericVector pval_vec(kk * nLR, 1.0);
  std::vector<int> reject_cnt(kk * nLR, 0);

  std::vector<double> L_buf(K), R_buf(K), ag_buf(K), an_buf(K);
  std::vector<int> active_lrs;
  active_lrs.reserve(nLR);

  // Compute observed Prob[, , i] and collect active L-R pairs (sum(P1) > 0)
  for (int i = 0; i < nLR; ++i) {
    for (int k = 0; k < K; ++k) {
      L_buf[k] = eval_lr_subunit(lig[i], avg_obs.data(), K, k);
      const double r_base = eval_lr_subunit(rec[i], avg_obs.data(), K, k);
      const double cA = eval_coreceptor(coA[i], avg_obs.data(), K, k);
      const double cI = eval_coreceptor(coI[i], avg_obs.data(), K, k);
      R_buf[k] = r_base * cA / cI;
    }

    double sum_p1 = 0.0;
    for (int t = 0; t < K; ++t) {
      const double rt = R_buf[t];
      for (int s = 0; s < K; ++s) {
        const double lr = L_buf[s] * rt;
        const double lr_n = cellchat_pow_hill(lr, n_hill);
        sum_p1 += lr_n / (Kh_n + lr_n);
      }
    }
    if (sum_p1 == 0.0) continue;

    active_lrs.push_back(i);
    const bool has_ag = !ag[i].empty();
    const bool has_an = !an[i].empty();
    if (has_ag) {
      for (int k = 0; k < K; ++k) {
        ag_buf[k] = eval_agonist(ag[i], avg_obs.data(), K, k, Kh_n, n_hill);
      }
    }
    if (has_an) {
      for (int k = 0; k < K; ++k) {
        an_buf[k] = eval_antagonist(an[i], avg_obs.data(), K, k, Kh_n, n_hill);
      }
    }

    double* p_slice = prob_vec.begin() + static_cast<size_t>(i) * kk;
    for (int t = 0; t < K; ++t) {
      const double rt = R_buf[t];
      const double ag_t = has_ag ? ag_buf[t] : 1.0;
      const double an_t = has_an ? an_buf[t] : 1.0;
      for (int s = 0; s < K; ++s) {
        const size_t st = static_cast<size_t>(t) * K + s;
        const double lr = L_buf[s] * rt;
        const double lr_n = cellchat_pow_hill(lr, n_hill);
        const double p1 = lr_n / (Kh_n + lr_n);
        const double p2 = has_ag ? (ag_buf[s] * ag_t) : 1.0;
        const double p3 = has_an ? (an_buf[s] * an_t) : 1.0;
        p_slice[st] = p1 * p2 * p3 * P4_mat[st];
      }
    }
  }

  // Restrict bootstrap triMean recomputation strictly to genes used by active_lrs
  // whose nonzero count can mathematically yield a non-zero upper quartile in at least one group.
  int min_q75_need = nC + 1;
  for (int k = 0; k < K; ++k) {
    const int need = qspecs[k].size - qspecs[k].hi75;
    if (need < min_q75_need) min_q75_need = need;
  }
  std::vector<unsigned char> boot_gene_flag(G, 0);
  auto mark_boot = [&](const std::vector<int>& v) {
    for (int idx : v) if (idx >= 0 && idx < G) boot_gene_flag[idx] = 1;
  };
  for (int i : active_lrs) {
    mark_boot(lig[i]);
    mark_boot(rec[i]);
    mark_boot(coA[i]);
    mark_boot(coI[i]);
    mark_boot(ag[i]);
    mark_boot(an[i]);
  }
  std::vector<int> boot_compact_ids;
  boot_compact_ids.reserve(n_active_g);
  for (int idx = 0; idx < n_active_g; ++idx) {
    const int g = active_genes[idx];
    if (boot_gene_flag[g] && static_cast<int>(nz_cells[idx].size()) >= min_q75_need) {
      boot_compact_ids.push_back(idx);
    }
  }

  auto compute_boot_trimeans = [&](const int* cell_grp, std::vector<double>& avg_out) {
    for (int idx : boot_compact_ids) {
      const int g = active_genes[idx];
      const auto& cells = nz_cells[idx];
      const auto& vals = nz_vals[idx];
      const size_t nnz = cells.size();
      for (int k = 0; k < K; ++k) buckets[k].clear();
      for (size_t j = 0; j < nnz; ++j) {
        buckets[cell_grp[cells[j]]].push_back(vals[j]);
      }
      double* row_out = avg_out.data() + static_cast<size_t>(g) * K;
      for (int k = 0; k < K; ++k) {
        row_out[k] = trimean_from_nz(buckets[k], qspecs[k]);
      }
    }
  };

  // Loop-inverted permutation loop: compute group triMeans once per boot,
  // then evaluate only active L-R pairs with non-zero observed probability!
  std::vector<int> perm_grp(nC);
  std::vector<double> avg_boot(static_cast<size_t>(G) * K, 0.0);
  const int* perm_ptr = permutation.begin();
  const int* grp_ptr = group_int.begin();

  for (int b = 0; b < nboot; ++b) {
    if ((b & 15) == 0) Rcpp::checkUserInterrupt();
    const int* pcol = perm_ptr + static_cast<size_t>(b) * nC;
    for (int c = 0; c < nC; ++c) {
      const int idx_c = pcol[c] - 1;
      if (idx_c < 0 || idx_c >= nC) {
        stop("cellchat_compute_commun_prob_cpp: permutation index out of range");
      }
      perm_grp[c] = grp_ptr[idx_c];
    }
    compute_boot_trimeans(perm_grp.data(), avg_boot);

    for (int i : active_lrs) {
      for (int k = 0; k < K; ++k) {
        L_buf[k] = eval_lr_subunit(lig[i], avg_boot.data(), K, k);
        const double r_base = eval_lr_subunit(rec[i], avg_boot.data(), K, k);
        const double cA = eval_coreceptor(coA[i], avg_boot.data(), K, k);
        const double cI = eval_coreceptor(coI[i], avg_boot.data(), K, k);
        R_buf[k] = r_base * cA / cI;
      }
      const bool has_ag = !ag[i].empty();
      const bool has_an = !an[i].empty();
      if (has_ag) {
        for (int k = 0; k < K; ++k) {
          ag_buf[k] = eval_agonist(ag[i], avg_boot.data(), K, k, Kh_n, n_hill);
        }
      }
      if (has_an) {
        for (int k = 0; k < K; ++k) {
          an_buf[k] = eval_antagonist(an[i], avg_boot.data(), K, k, Kh_n, n_hill);
        }
      }

      const double* p_null = prob_vec.begin() + static_cast<size_t>(i) * kk;
      int* rej = reject_cnt.data() + static_cast<size_t>(i) * kk;
      for (int t = 0; t < K; ++t) {
        const double rt = R_buf[t];
        if (rt == 0.0) continue;
        const double ag_t = has_ag ? ag_buf[t] : 1.0;
        const double an_t = has_an ? an_buf[t] : 1.0;
        for (int s = 0; s < K; ++s) {
          const size_t st = static_cast<size_t>(t) * K + s;
          if (p_null[st] == 0.0 || L_buf[s] == 0.0) continue;
          const double lr = L_buf[s] * rt;
          const double lr_n = cellchat_pow_hill(lr, n_hill);
          const double p1 = lr_n / (Kh_n + lr_n);
          const double p2 = has_ag ? (ag_buf[s] * ag_t) : 1.0;
          const double p3 = has_an ? (an_buf[s] * an_t) : 1.0;
          const double p_boot = p1 * p2 * p3 * P4_mat[st];
          if (p_boot - p_null[st] > 0.0) {
            ++rej[st];
          }
        }
      }
    }
  }

  const double nboot_d = static_cast<double>(nboot);
  for (int i : active_lrs) {
    const double* p_slice = prob_vec.begin() + static_cast<size_t>(i) * kk;
    double* pv_slice = pval_vec.begin() + static_cast<size_t>(i) * kk;
    const int* rej = reject_cnt.data() + static_cast<size_t>(i) * kk;
    for (size_t st = 0; st < kk; ++st) {
      pv_slice[st] = (p_slice[st] == 0.0) ? 1.0 : (static_cast<double>(rej[st]) / nboot_d);
    }
  }

  return List::create(
      Named("prob") = prob_vec,
      Named("pval") = pval_vec);
}
