// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include "coordinate_index.h"
#include "thread_utils.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

inline uint64_t snr_splitmix64(uint64_t& state) {
  uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

struct FwlFit3 {
  double b1 = NA_REAL;
  double b2 = NA_REAL;
  double b3 = NA_REAL;
  double se3 = NA_REAL;
  double t3 = NA_REAL;
  double r2_gain = NA_REAL;
  double rss_full = NA_REAL;
  int df_resid = 0;
  bool ok = false;
};

inline FwlFit3 fit_fwl3(
    const double* e,
    const double* r,
    const double* w,
    const double* y,
    int n,
    int df_conf) {
  FwlFit3 out;
  const int df_resid = n - df_conf - 3;
  if (df_resid <= 5) return out;
  out.df_resid = df_resid;

  double a00 = 0.0, a01 = 0.0, a02 = 0.0;
  double a11 = 0.0, a12 = 0.0, a22 = 0.0;
  double b0 = 0.0, b1 = 0.0, b2 = 0.0, yy = 0.0;

  for (int i = 0; i < n; ++i) {
    const double ei = e[i], ri = r[i], wi = w[i], yi = y[i];
    a00 += ei * ei;
    a01 += ei * ri;
    a02 += ei * wi;
    a11 += ri * ri;
    a12 += ri * wi;
    a22 += wi * wi;
    b0 += ei * yi;
    b1 += ri * yi;
    b2 += wi * yi;
    yy += yi * yi;
  }
  if (yy <= 1e-18 || a00 <= 1e-18 || a22 <= 1e-18) return out;

  const double rss_red = (a11 > 1e-18) ? std::max(0.0, yy - (b1 * b1) / a11) : yy;
  if (rss_red <= 1e-18) return out;

  const double c00 = a11 * a22 - a12 * a12;
  const double c01 = -(a01 * a22 - a12 * a02);
  const double c02 = a01 * a12 - a11 * a02;
  const double c11 = a00 * a22 - a02 * a02;
  const double c12 = -(a00 * a12 - a01 * a02);
  const double c22 = a00 * a11 - a01 * a01;

  const double det = a00 * c00 + a01 * c01 + a02 * c02;
  const double diag_prod = a00 * a11 * a22;
  if (!std::isfinite(det) || det <= 1e-10 * std::max(diag_prod, 1e-18)) return out;

  const double inv_det = 1.0 / det;
  const double inv00 = c00 * inv_det;
  const double inv01 = c01 * inv_det;
  const double inv02 = c02 * inv_det;
  const double inv11 = c11 * inv_det;
  const double inv12 = c12 * inv_det;
  const double inv22 = c22 * inv_det;

  const double beta1 = inv00 * b0 + inv01 * b1 + inv02 * b2;
  const double beta2 = inv01 * b0 + inv11 * b1 + inv12 * b2;
  const double beta3 = inv02 * b0 + inv12 * b1 + inv22 * b2;

  const double ss_reg = beta1 * b0 + beta2 * b1 + beta3 * b2;
  const double rss_full = std::max(0.0, yy - ss_reg);
  const double sigma2 = rss_full / static_cast<double>(df_resid);
  const double var3 = sigma2 * inv22;
  if (!std::isfinite(var3) || var3 <= 0.0) return out;

  out.b1 = beta1;
  out.b2 = beta2;
  out.b3 = beta3;
  out.se3 = std::sqrt(var3);
  out.t3 = beta3 / out.se3;
  out.rss_full = rss_full;
  out.r2_gain = std::max(0.0, (rss_red - rss_full) / rss_red);
  out.ok = true;
  return out;
}

// Numerically stabilized orthonormal confounder basis Q_C:
// Explicitly protects intercept, standardizes non-constant confounders, rejects non-finite entries,
// and uses machine-epsilon rank tolerance (errors if SVD fails instead of silently dropping C).
static arma::mat build_confounder_basis(const arma::mat& C) {
  const int n = static_cast<int>(C.n_rows);
  const int p = static_cast<int>(C.n_cols);
  for (arma::uword k = 0; k < C.n_elem; ++k) {
    if (!std::isfinite(C[k])) {
      thisutils::log_message("spatial_niche_regulon_test_cpp: confounders contain non-finite values", "error");
    }
  }

  arma::vec intercept(n, arma::fill::value(1.0 / std::sqrt(static_cast<double>(n))));
  if (p == 0) {
    arma::mat Q(n, 1);
    Q.col(0) = intercept;
    return Q;
  }

  // Center and standardize each confounder column against intercept using scale-relative tolerance
  std::vector<int> keep_cols;
  arma::mat Cs(n, p);
  const double eps = std::numeric_limits<double>::epsilon();
  for (int j = 0; j < p; ++j) {
    double mu = 0.0, max_abs = 0.0;
    for (int i = 0; i < n; ++i) {
      mu += C(i, j);
      const double a = std::fabs(C(i, j));
      if (a > max_abs) max_abs = a;
    }
    if (max_abs == 0.0) continue;
    mu /= static_cast<double>(n);
    double n2 = 0.0;
    for (int i = 0; i < n; ++i) {
      const double d = C(i, j) - mu;
      Cs(i, j) = d;
      n2 += d * d;
    }
    const double rel_thresh = (100.0 * eps * max_abs) * (100.0 * eps * max_abs) * static_cast<double>(n);
    if (n2 > rel_thresh && std::isfinite(n2)) {
      const double inv = 1.0 / std::sqrt(n2);
      for (int i = 0; i < n; ++i) Cs(i, j) *= inv;
      keep_cols.push_back(j);
    }
  }
  if (keep_cols.empty()) {
    arma::mat Q(n, 1);
    Q.col(0) = intercept;
    return Q;
  }

  arma::mat C_kept(n, static_cast<int>(keep_cols.size()));
  for (std::size_t idx = 0; idx < keep_cols.size(); ++idx) {
    C_kept.col(idx) = Cs.col(keep_cols[idx]);
  }

  arma::mat U, V;
  arma::vec s;
  if (!arma::svd_econ(U, s, V, C_kept, "left") || s.n_elem == 0) {
    thisutils::log_message("spatial_niche_regulon_test_cpp: SVD failed on confounder matrix", "error");
  }
  // Machine-epsilon-scaled rank tolerance (safe at million-cell scale)
  const double tol = std::sqrt(static_cast<double>(n)) * eps * 100.0 * s[0];
  int rank = 0;
  for (arma::uword i = 0; i < s.n_elem; ++i) {
    if (s[i] > tol) ++rank;
  }
  arma::mat Q(n, rank + 1);
  Q.col(0) = intercept;
  if (rank > 0) {
    Q.cols(1, rank) = U.cols(0, rank - 1);
    // Re-orthogonalize U columns against intercept for machine precision
    for (int j = 1; j <= rank; ++j) {
      double dot = arma::dot(Q.col(0), Q.col(j));
      Q.col(j) -= dot * Q.col(0);
      double nrm = arma::norm(Q.col(j), 2);
      if (nrm > 1e-12) Q.col(j) /= nrm;
    }
  }
  return Q;
}

inline void project_out_basis(
    const arma::mat& Q,
    const double* src,
    double* dst,
    int n,
    int q_cols,
    std::vector<double>& coef) {
  const double* qm = Q.memptr();
  for (int j = 0; j < q_cols; ++j) {
    const double* qcol = qm + static_cast<std::size_t>(j) * n;
    double dot = 0.0;
    for (int i = 0; i < n; ++i) dot += qcol[i] * src[i];
    coef[j] = dot;
  }
  for (int i = 0; i < n; ++i) dst[i] = src[i];
  for (int j = 0; j < q_cols; ++j) {
    const double cj = coef[j];
    const double* qcol = qm + static_cast<std::size_t>(j) * n;
    for (int i = 0; i < n; ++i) dst[i] -= cj * qcol[i];
  }
}

// Orthonormalize up to 2 vectors into (u0, u1), returning effective rank (0, 1, or 2)
inline int ortho2(
    const double* a,
    const double* b,
    double* u0,
    double* u1,
    int n) {
  int rk = 0;
  double n0 = 0.0;
  for (int i = 0; i < n; ++i) n0 += a[i] * a[i];
  if (n0 > 1e-18) {
    const double inv0 = 1.0 / std::sqrt(n0);
    for (int i = 0; i < n; ++i) u0[i] = a[i] * inv0;
    rk = 1;
  }
  if (b != nullptr) {
    double* dst = (rk == 1) ? u1 : u0;
    if (rk == 1) {
      double dot = 0.0;
      for (int i = 0; i < n; ++i) dot += u0[i] * b[i];
      for (int i = 0; i < n; ++i) dst[i] = b[i] - dot * u0[i];
    } else {
      for (int i = 0; i < n; ++i) dst[i] = b[i];
    }
    double n1 = 0.0;
    for (int i = 0; i < n; ++i) n1 += dst[i] * dst[i];
    if (n1 > 1e-18) {
      const double inv1 = 1.0 / std::sqrt(n1);
      for (int i = 0; i < n; ++i) dst[i] *= inv1;
      ++rk;
    }
  }
  return rk;
}

} // namespace

// Slice-aware multi-scale Gaussian physical-distance ligand exposures + annular far-field control
// [[Rcpp::export]]
List spatial_niche_exposure_cpp(
    NumericVector x,
    NumericVector y,
    NumericMatrix ligand_expr,
    NumericVector radii,
    double far_inner,
    double far_outer,
    IntegerVector cell_type,
    int n_types,
    IntegerVector slice_id,
    double cutoff_mult = 3.0,
    int n_threads = 0) {
  const int n = x.size();
  const int n_lig = ligand_expr.ncol();
  const int n_rad = radii.size();
  if (y.size() != n || ligand_expr.nrow() != n ||
      cell_type.size() != n || slice_id.size() != n) {
    thisutils::log_message("spatial_niche_exposure_cpp: dimension mismatch", "error");
  }
  if (n < 10 || n_lig < 1 || n_rad < 1 || n_types < 1) {
    thisutils::log_message("spatial_niche_exposure_cpp: invalid input sizes", "error");
  }
  for (int i = 0; i < n; ++i) {
    if (!std::isfinite(x[i]) || !std::isfinite(y[i])) {
      thisutils::log_message("spatial_niche_exposure_cpp: coordinates must be finite", "error");
    }
    if (cell_type[i] == NA_INTEGER || cell_type[i] < 1 || cell_type[i] > n_types) {
      thisutils::log_message("spatial_niche_exposure_cpp: invalid or NA cell_type", "error");
    }
    if (slice_id[i] == NA_INTEGER || slice_id[i] < 1) {
      thisutils::log_message("spatial_niche_exposure_cpp: invalid or NA slice_id", "error");
    }
  }
  const double* lig_ptr = ligand_expr.begin();
  for (std::size_t k = 0; k < static_cast<std::size_t>(n) * n_lig; ++k) {
    if (!std::isfinite(lig_ptr[k])) {
      thisutils::log_message("spatial_niche_exposure_cpp: ligand_expr contains non-finite values", "error");
    }
  }

  double max_h = 0.0;
  for (int s = 0; s < n_rad; ++s) {
    if (!std::isfinite(radii[s]) || radii[s] <= 0.0) {
      thisutils::log_message("spatial_niche_exposure_cpp: radii must be positive finite", "error");
    }
    if (radii[s] > max_h) max_h = radii[s];
  }
  const double r_search = std::max(cutoff_mult * max_h, far_outer);
  const double r_search2 = r_search * r_search;
  const double far_in2 = far_inner * far_inner;
  const double far_out2 = far_outer * far_outer;

  std::vector<double> inv_2h2(n_rad), cut2(n_rad);
  for (int s = 0; s < n_rad; ++s) {
    inv_2h2[s] = 1.0 / (2.0 * radii[s] * radii[s]);
    const double c = cutoff_mult * radii[s];
    cut2[s] = c * c;
  }

  // Group cell indices strictly by slice_id so KD-tree queries NEVER cross slices!
  int max_slice = 0;
  for (int i = 0; i < n; ++i) if (slice_id[i] > max_slice) max_slice = slice_id[i];
  std::vector<std::vector<int>> slice_cells(max_slice);
  for (int i = 0; i < n; ++i) slice_cells[slice_id[i] - 1].push_back(i);

  std::vector<std::vector<double>> E_scales(n_rad, std::vector<double>(static_cast<std::size_t>(n) * n_lig, 0.0));
  std::vector<std::vector<double>> comp_scales(n_rad, std::vector<double>(static_cast<std::size_t>(n) * n_types, 0.0));
  std::vector<double> E_far(static_cast<std::size_t>(n) * n_lig, 0.0);
  NumericMatrix n_near_nb(n, n_rad);
  NumericVector n_far_nb(n, 0.0);

  const int threads = omp_thread_count(n_threads, n);

  for (int sl = 0; sl < max_slice; ++sl) {
    const auto& sc = slice_cells[sl];
    const int ns = static_cast<int>(sc.size());
    if (ns < 2) continue;

    std::vector<double> scoords(static_cast<std::size_t>(ns) * 2);
    for (int loc = 0; loc < ns; ++loc) {
      const int gi = sc[loc];
      scoords[static_cast<std::size_t>(loc) * 2] = x[gi];
      scoords[static_cast<std::size_t>(loc) * 2 + 1] = y[gi];
    }
    scop::CoordinateIndex<double> index(scoords, 2, ns);

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
    {
      std::vector<int> nb_global;
      std::vector<double> nb_d2;
      nb_global.reserve(256);
      nb_d2.reserve(256);
      std::vector<double> w_sum_s(n_rad, 0.0);
      std::vector<int> cnt_near_s(n_rad, 0);
      std::vector<double> num_s(static_cast<std::size_t>(n_rad) * n_lig, 0.0);
      std::vector<double> comp_s(static_cast<std::size_t>(n_rad) * n_types, 0.0);
      std::vector<double> num_far(n_lig, 0.0);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
      for (int loc = 0; loc < ns; ++loc) {
        const int i = sc[loc];
        nb_global.clear();
        nb_d2.clear();
        const double qx = x[i], qy = y[i];
        const double q[2] = {qx, qy};
        const auto limit = [&]() -> double { return r_search2; };
        const auto inspect = [&](int loc_j) {
          if (loc_j == loc) return;
          const int j = sc[loc_j];
          const double dx = qx - x[j];
          const double dy = qy - y[j];
          const double d2 = dx * dx + dy * dy;
          if (d2 <= r_search2) {
            nb_global.push_back(j);
            nb_d2.push_back(d2);
          }
        };
        index.search(q, limit, inspect);

        std::fill(w_sum_s.begin(), w_sum_s.end(), 0.0);
        std::fill(cnt_near_s.begin(), cnt_near_s.end(), 0);
        std::fill(num_s.begin(), num_s.end(), 0.0);
        std::fill(comp_s.begin(), comp_s.end(), 0.0);
        std::fill(num_far.begin(), num_far.end(), 0.0);
        double w_far_sum = 0.0;
        int cnt_far = 0;

        const int m = static_cast<int>(nb_global.size());
        for (int k = 0; k < m; ++k) {
          const int j = nb_global[k];
          const double d2 = nb_d2[k];
          for (int s = 0; s < n_rad; ++s) {
            if (d2 <= cut2[s]) {
              const double w = std::exp(-d2 * inv_2h2[s]);
              w_sum_s[s] += w;
              cnt_near_s[s]++;
              comp_s[static_cast<std::size_t>(s) * n_types + (cell_type[j] - 1)] += w;
              double* num_row = num_s.data() + static_cast<std::size_t>(s) * n_lig;
              for (int l = 0; l < n_lig; ++l) {
                num_row[l] += w * lig_ptr[static_cast<std::size_t>(l) * n + j];
              }
            }
          }
          if (d2 > far_in2 && d2 <= far_out2) {
            ++cnt_far;
            w_far_sum += 1.0;
            for (int l = 0; l < n_lig; ++l) {
              num_far[l] += lig_ptr[static_cast<std::size_t>(l) * n + j];
            }
          }
        }

        n_far_nb[i] = static_cast<double>(cnt_far);
        for (int s = 0; s < n_rad; ++s) {
          n_near_nb(i, s) = static_cast<double>(cnt_near_s[s]);
          if (w_sum_s[s] > 0.0) {
            const double inv_w = 1.0 / w_sum_s[s];
            const double* num_row = num_s.data() + static_cast<std::size_t>(s) * n_lig;
            for (int l = 0; l < n_lig; ++l) {
              E_scales[s][static_cast<std::size_t>(l) * n + i] = num_row[l] * inv_w;
            }
            const double* comp_row = comp_s.data() + static_cast<std::size_t>(s) * n_types;
            for (int ct = 0; ct < n_types; ++ct) {
              comp_scales[s][static_cast<std::size_t>(ct) * n + i] = comp_row[ct] * inv_w;
            }
          }
        }
        if (w_far_sum > 0.0) {
          const double inv_wf = 1.0 / w_far_sum;
          for (int l = 0; l < n_lig; ++l) {
            E_far[static_cast<std::size_t>(l) * n + i] = num_far[l] * inv_wf;
          }
        }
      }
    }
  }

  List E_list(n_rad);
  List comp_list(n_rad);
  for (int s = 0; s < n_rad; ++s) {
    NumericMatrix M(n, n_lig);
    std::copy(E_scales[s].begin(), E_scales[s].end(), M.begin());
    E_list[s] = M;
    NumericMatrix MC(n, n_types);
    std::copy(comp_scales[s].begin(), comp_scales[s].end(), MC.begin());
    comp_list[s] = MC;
  }
  NumericMatrix M_far(n, n_lig);
  std::copy(E_far.begin(), E_far.end(), M_far.begin());

  return List::create(
      Named("E_near") = E_list,
      Named("E_far") = M_far,
      Named("local_composition") = comp_list,
      Named("n_near_neighbors") = n_near_nb,
      Named("n_far_neighbors") = n_far_nb);
}

// Exact Freedman-Lane spatial-block residual permutation niche-regulon test.
// - H0_int (beta_3 = 0): permutes reduced-model (C + E + R) residuals across equal-size
//   exchangeable spatial blocks strictly within each (slice x stratum) group.
// - H0_joint (beta_1 = beta_3 = 0): permutes reduced-model (C + R) residuals across the
//   same exchangeable spatial blocks to calibrate partial R^2 gain.
// - Analytical p-values use exact two-sided Student-t distribution with df_resid.
// [[Rcpp::export]]
DataFrame spatial_niche_regulon_test_cpp(
    NumericMatrix E_near,
    NumericMatrix E_far,
    NumericMatrix R_mat,
    NumericMatrix Y_mat,
    NumericMatrix C_mat,
    IntegerVector block_id,    // equal-size spatial block IDs strictly within (slice x stratum)
    IntegerVector group_id,    // (slice x stratum) group ID per cell
    IntegerVector pair_lr,
    IntegerVector pair_reg,
    int n_perm = 200,
    int seed = 42,
    int n_threads = 0) {
  const int n = E_near.nrow();
  const int n_lr = E_near.ncol();
  const int n_reg = Y_mat.ncol();
  const int n_tests = pair_lr.size();

  if (E_far.nrow() != n || E_far.ncol() != n_lr ||
      R_mat.nrow() != n || R_mat.ncol() != n_lr ||
      Y_mat.nrow() != n || C_mat.nrow() != n ||
      block_id.size() != n || group_id.size() != n ||
      pair_reg.size() != n_tests) {
    thisutils::log_message("spatial_niche_regulon_test_cpp: dimension mismatch", "error");
  }
  for (int i = 0; i < n; ++i) {
    if (block_id[i] == NA_INTEGER || block_id[i] < 0 ||
        group_id[i] == NA_INTEGER || group_id[i] < 1) {
      thisutils::log_message("spatial_niche_regulon_test_cpp: invalid or NA block_id/group_id", "error");
    }
  }
  auto check_finite_mat = [](const NumericMatrix& M, const char* nm) {
    const double* ptr = M.begin();
    const std::size_t len = static_cast<std::size_t>(M.nrow()) * M.ncol();
    for (std::size_t k = 0; k < len; ++k) {
      if (!std::isfinite(ptr[k])) {
        thisutils::log_message(std::string("spatial_niche_regulon_test_cpp: non-finite value in ") + nm, "error");
      }
    }
  };
  check_finite_mat(E_near, "E_near");
  check_finite_mat(E_far, "E_far");
  check_finite_mat(R_mat, "R_mat");
  check_finite_mat(Y_mat, "Y_mat");

  arma::mat C_arma(C_mat.begin(), n, C_mat.ncol(), false);
  arma::mat Q_C = build_confounder_basis(C_arma);
  const int df_conf = static_cast<int>(Q_C.n_cols);

  arma::mat Y_res(n, n_reg);
  arma::mat R_res(n, n_lr);
  arma::mat En_res(n, n_lr);
  arma::mat Ef_res(n, n_lr);
  std::vector<double> tmp_coef(df_conf);

  for (int r = 0; r < n_reg; ++r) {
    project_out_basis(Q_C, Y_mat.begin() + static_cast<std::size_t>(r) * n,
                      Y_res.colptr(r), n, df_conf, tmp_coef);
  }
  for (int l = 0; l < n_lr; ++l) {
    project_out_basis(Q_C, R_mat.begin() + static_cast<std::size_t>(l) * n,
                      R_res.colptr(l), n, df_conf, tmp_coef);
    project_out_basis(Q_C, E_near.begin() + static_cast<std::size_t>(l) * n,
                      En_res.colptr(l), n, df_conf, tmp_coef);
    project_out_basis(Q_C, E_far.begin() + static_cast<std::size_t>(l) * n,
                      Ef_res.colptr(l), n, df_conf, tmp_coef);
  }

  // Group cells strictly by (group_id, block_id, block_size) so permutations ONLY swap
  // equal-size intact spatial blocks within the exact same (slice x stratum)!
  // Cells with block_id == 0 (unmatched remainder) stay fixed (identity mapping).
  struct ExchangePool {
    int block_size;
    std::vector<std::vector<int>> blocks;
  };
  std::map<std::pair<int, int>, std::vector<int>> gb_cells;
  for (int i = 0; i < n; ++i) {
    if (block_id[i] <= 0) continue;
    gb_cells[{group_id[i], block_id[i]}].push_back(i);
  }
  // Bucket blocks by (group_id, block_size) so only exact equal-size blocks in same stratum swap
  std::map<std::pair<int, int>, std::vector<std::vector<int>>> pool_map;
  for (auto& kv : gb_cells) {
    const int grp = kv.first.first;
    const int bsz = static_cast<int>(kv.second.size());
    if (bsz >= 1) pool_map[{grp, bsz}].push_back(std::move(kv.second));
  }
  std::vector<ExchangePool> pools;
  int total_exchangeable_blocks = 0;
  for (auto& kv : pool_map) {
    if (kv.second.size() >= 2) {
      total_exchangeable_blocks += static_cast<int>(kv.second.size());
      pools.push_back(ExchangePool{kv.first.second, std::move(kv.second)});
    }
  }
  const bool can_permute = (n_perm > 0 && total_exchangeable_blocks >= 2);

  NumericVector out_b1(n_tests, NA_REAL);
  NumericVector out_b3(n_tests, NA_REAL);
  NumericVector out_se3(n_tests, NA_REAL);
  NumericVector out_t3(n_tests, NA_REAL);
  NumericVector out_r2_near(n_tests, NA_REAL);
  NumericVector out_b3_far(n_tests, NA_REAL);
  NumericVector out_r2_far(n_tests, NA_REAL);
  NumericVector out_delta_b3(n_tests, NA_REAL);
  NumericVector out_delta_r2(n_tests, NA_REAL);
  NumericVector out_z_perm(n_tests, NA_REAL);
  NumericVector out_p_emp_b3(n_tests, NA_REAL);
  NumericVector out_p_emp_r2(n_tests, NA_REAL);
  NumericVector out_p_analytic(n_tests, NA_REAL);
  IntegerVector out_df_resid(n_tests, NA_INTEGER);
  IntegerVector out_n_exch_blocks(n_tests, total_exchangeable_blocks);

  const int threads = omp_thread_count(n_threads, n_tests);

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<double> w_raw(n), w_res(n), coef(df_conf);
    std::vector<double> u_er0(n), u_er1(n), w_perp(n), u_w(n), eps_int(n);
    std::vector<double> u_r(n), u_ew0(n), u_ew1(n), eps_joint(n);
    std::vector<double> e_perm(n), e_proj(n);
    std::vector<int> perm_idx(n);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
    for (int t = 0; t < n_tests; ++t) {
      const int l = pair_lr[t] - 1;
      const int r = pair_reg[t] - 1;
      if (l < 0 || l >= n_lr || r < 0 || r >= n_reg) continue;

      const double* e_raw = E_near.begin() + static_cast<std::size_t>(l) * n;
      const double* ef_raw = E_far.begin() + static_cast<std::size_t>(l) * n;
      const double* r_raw = R_mat.begin() + static_cast<std::size_t>(l) * n;
      const double* e_res = En_res.colptr(l);
      const double* r_res = R_res.colptr(l);
      const double* y_res = Y_res.colptr(r);

      for (int i = 0; i < n; ++i) w_raw[i] = e_raw[i] * r_raw[i];
      project_out_basis(Q_C, w_raw.data(), w_res.data(), n, df_conf, coef);

      FwlFit3 fit_near = fit_fwl3(e_res, r_res, w_res.data(), y_res, n, df_conf);
      if (!fit_near.ok) continue;

      out_b1[t] = fit_near.b1;
      out_b3[t] = fit_near.b3;
      out_se3[t] = fit_near.se3;
      out_t3[t] = fit_near.t3;
      out_r2_near[t] = fit_near.r2_gain;
      out_df_resid[t] = fit_near.df_resid;

      // Matched far-field control model
      for (int i = 0; i < n; ++i) w_raw[i] = ef_raw[i] * r_raw[i];
      project_out_basis(Q_C, w_raw.data(), w_res.data(), n, df_conf, coef);
      FwlFit3 fit_far = fit_fwl3(Ef_res.colptr(l), r_res, w_res.data(), y_res, n, df_conf);
      if (fit_far.ok) {
        out_b3_far[t] = fit_far.b3;
        out_r2_far[t] = fit_far.r2_gain;
        out_delta_b3[t] = fit_near.b3 - fit_far.b3;
        out_delta_r2[t] = fit_near.r2_gain - fit_far.r2_gain;
      }

      if (!can_permute) continue;

      // Recompute near interaction residual w_res (overwritten by far check above)
      for (int i = 0; i < n; ++i) w_raw[i] = e_raw[i] * r_raw[i];
      project_out_basis(Q_C, w_raw.data(), w_res.data(), n, df_conf, coef);

      // 1) Setup exact Freedman-Lane for H0_int: Y ~ C + E + R
      const int rk_er = ortho2(e_res, r_res, u_er0.data(), u_er1.data(), n);
      // Reduced residuals eps_int = y_res - U_er (U_er^T y_res)
      for (int i = 0; i < n; ++i) eps_int[i] = y_res[i];
      if (rk_er >= 1) {
        double d0 = 0.0;
        for (int i = 0; i < n; ++i) d0 += u_er0[i] * y_res[i];
        for (int i = 0; i < n; ++i) eps_int[i] -= d0 * u_er0[i];
      }
      if (rk_er >= 2) {
        double d1 = 0.0;
        for (int i = 0; i < n; ++i) d1 += u_er1[i] * y_res[i];
        for (int i = 0; i < n; ++i) eps_int[i] -= d1 * u_er1[i];
      }
      // Partialled unit interaction vector u_w = orth(w_res wrt U_er)
      for (int i = 0; i < n; ++i) w_perp[i] = w_res[i];
      if (rk_er >= 1) {
        double d0 = 0.0;
        for (int i = 0; i < n; ++i) d0 += u_er0[i] * w_res[i];
        for (int i = 0; i < n; ++i) w_perp[i] -= d0 * u_er0[i];
      }
      if (rk_er >= 2) {
        double d1 = 0.0;
        for (int i = 0; i < n; ++i) d1 += u_er1[i] * w_res[i];
        for (int i = 0; i < n; ++i) w_perp[i] -= d1 * u_er1[i];
      }
      double wn2 = 0.0;
      for (int i = 0; i < n; ++i) wn2 += w_perp[i] * w_perp[i];
      if (wn2 <= 1e-18) continue;
      const double inv_wn = 1.0 / std::sqrt(wn2);
      for (int i = 0; i < n; ++i) u_w[i] = w_perp[i] * inv_wn;

      // 2) Setup exact Freedman-Lane for H0_joint: Y ~ C + R (testing partial R^2 gain of E, E*R)
      double rn2 = 0.0;
      for (int i = 0; i < n; ++i) rn2 += r_res[i] * r_res[i];
      const bool has_r = (rn2 > 1e-18);
      if (has_r) {
        const double inv_rn = 1.0 / std::sqrt(rn2);
        for (int i = 0; i < n; ++i) u_r[i] = r_res[i] * inv_rn;
        double dr = 0.0;
        for (int i = 0; i < n; ++i) dr += u_r[i] * y_res[i];
        for (int i = 0; i < n; ++i) eps_joint[i] = y_res[i] - dr * u_r[i];
      } else {
        for (int i = 0; i < n; ++i) eps_joint[i] = y_res[i];
      }
      // Orthonormal 2-col basis U_ew for (e_res, w_res) orthogonalized against u_r
      std::vector<double> e_orth_r(n), w_orth_r(n);
      if (has_r) {
        double de = 0.0, dw = 0.0;
        for (int i = 0; i < n; ++i) {
          de += u_r[i] * e_res[i];
          dw += u_r[i] * w_res[i];
        }
        for (int i = 0; i < n; ++i) {
          e_orth_r[i] = e_res[i] - de * u_r[i];
          w_orth_r[i] = w_res[i] - dw * u_r[i];
        }
      } else {
        for (int i = 0; i < n; ++i) {
          e_orth_r[i] = e_res[i];
          w_orth_r[i] = w_res[i];
        }
      }
      const int rk_ew = ortho2(e_orth_r.data(), w_orth_r.data(), u_ew0.data(), u_ew1.data(), n);

      // On-the-fly O(n) spatial-block permutation loop (deterministic per test)
      uint64_t rng = static_cast<uint64_t>(seed) * 0x9e3779b97f4a7c15ULL ^
                     (static_cast<uint64_t>(t + 1) * 0xbf58476d1ce4e5b9ULL);
      int ge_t = 0, ge_r2 = 0, n_ok_t = 0, n_ok_r2 = 0;
      double m_t = 0.0, m2_t = 0.0;
      const double abs_t = std::fabs(fit_near.t3);
      const double obs_r2 = fit_near.r2_gain;
      const double df_d = static_cast<double>(fit_near.df_resid);

      for (int p = 0; p < n_perm; ++p) {
        std::iota(perm_idx.begin(), perm_idx.end(), 0);
        for (const auto& pool : pools) {
          const int nb = static_cast<int>(pool.blocks.size());
          std::vector<int> order(nb);
          std::iota(order.begin(), order.end(), 0);
          for (int j = nb - 1; j > 0; --j) {
            const int k = static_cast<int>(snr_splitmix64(rng) % static_cast<uint64_t>(j + 1));
            std::swap(order[j], order[k]);
          }
          for (int j = 0; j < nb; ++j) {
            const auto& dst_blk = pool.blocks[j];
            const auto& src_blk = pool.blocks[order[j]];
            for (int m = 0; m < pool.block_size; ++m) {
              perm_idx[dst_blk[m]] = src_blk[m];
            }
          }
        }

        // Freedman-Lane interaction test under H0: beta_3 = 0
        for (int i = 0; i < n; ++i) e_perm[i] = eps_int[perm_idx[i]];
        project_out_basis(Q_C, e_perm.data(), e_proj.data(), n, df_conf, coef);
        if (rk_er >= 1) {
          double d0 = 0.0;
          for (int i = 0; i < n; ++i) d0 += u_er0[i] * e_proj[i];
          for (int i = 0; i < n; ++i) e_proj[i] -= d0 * u_er0[i];
        }
        if (rk_er >= 2) {
          double d1 = 0.0;
          for (int i = 0; i < n; ++i) d1 += u_er1[i] * e_proj[i];
          for (int i = 0; i < n; ++i) e_proj[i] -= d1 * u_er1[i];
        }
        double a_star = 0.0, ep2 = 0.0;
        for (int i = 0; i < n; ++i) {
          a_star += u_w[i] * e_proj[i];
          ep2 += e_proj[i] * e_proj[i];
        }
        const double rss_star = ep2 - a_star * a_star;
        if (rss_star > 1e-18 && std::isfinite(rss_star)) {
          const double t_star = a_star / std::sqrt(rss_star / df_d);
          ++n_ok_t;
          const double d = t_star - m_t;
          m_t += d / static_cast<double>(n_ok_t);
          m2_t += d * (t_star - m_t);
          if (std::fabs(t_star) >= abs_t) ++ge_t;
        }

        // Freedman-Lane joint spatial gain test under H0: beta_1 = beta_3 = 0
        if (rk_ew >= 1) {
          for (int i = 0; i < n; ++i) e_perm[i] = eps_joint[perm_idx[i]];
          project_out_basis(Q_C, e_perm.data(), e_proj.data(), n, df_conf, coef);
          if (has_r) {
            double dr = 0.0;
            for (int i = 0; i < n; ++i) dr += u_r[i] * e_proj[i];
            for (int i = 0; i < n; ++i) e_proj[i] -= dr * u_r[i];
          }
          double denom = 0.0, p0 = 0.0, p1 = 0.0;
          for (int i = 0; i < n; ++i) {
            const double v = e_proj[i];
            denom += v * v;
            p0 += u_ew0[i] * v;
            if (rk_ew >= 2) p1 += u_ew1[i] * v;
          }
          if (denom > 1e-18) {
            const double r2_star = (p0 * p0 + p1 * p1) / denom;
            ++n_ok_r2;
            if (r2_star >= obs_r2) ++ge_r2;
          }
        }
      }

      if (n_ok_t >= 10) {
        out_p_emp_b3[t] = static_cast<double>(ge_t + 1) / static_cast<double>(n_ok_t + 1);
        const double sd_t = std::sqrt(m2_t / static_cast<double>(n_ok_t - 1));
        if (sd_t > 1e-12) out_z_perm[t] = (fit_near.t3 - m_t) / sd_t;
      }
      if (n_ok_r2 >= 10) {
        out_p_emp_r2[t] = static_cast<double>(ge_r2 + 1) / static_cast<double>(n_ok_r2 + 1);
      }
    }
  }

  // Exact two-sided Student-t p-values outside OpenMP (R::pt is R C-API, not thread-safe)
  for (int t = 0; t < n_tests; ++t) {
    if (std::isfinite(out_t3[t]) && out_df_resid[t] != NA_INTEGER && out_df_resid[t] > 0) {
      out_p_analytic[t] = 2.0 * R::pt(-std::fabs(out_t3[t]), static_cast<double>(out_df_resid[t]), 1, 0);
    }
  }

  return DataFrame::create(
      Named("lr_idx") = pair_lr,
      Named("reg_idx") = pair_reg,
      Named("beta_exposure") = out_b1,
      Named("beta_interaction") = out_b3,
      Named("se_interaction") = out_se3,
      Named("t_interaction") = out_t3,
      Named("df_resid") = out_df_resid,
      Named("r2_gain_near") = out_r2_near,
      Named("beta_interaction_far") = out_b3_far,
      Named("r2_gain_far") = out_r2_far,
      Named("delta_beta_near_vs_far") = out_delta_b3,
      Named("delta_r2_near_vs_far") = out_delta_r2,
      Named("z_spatial_perm") = out_z_perm,
      Named("p_emp_interaction") = out_p_emp_b3,
      Named("p_emp_r2") = out_p_emp_r2,
      Named("p_analytic") = out_p_analytic,
      Named("n_exchangeable_blocks") = out_n_exch_blocks);
}
