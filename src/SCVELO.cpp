#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "velocity_utils.h"
#include "thread_utils.h"
#include <map>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// [[Rcpp::export]]
List scanpy_moments_connectivities_cpp(
    NumericMatrix spliced,
    NumericMatrix unspliced,
    IntegerMatrix knn_idx,
    bool compute_second_order = true,
    int n_threads = 0)
{
  const int n_genes = spliced.nrow();
  const int n_cells = spliced.ncol();
  const int n_neighbors = knn_idx.ncol();

  if (unspliced.nrow() != n_genes || unspliced.ncol() != n_cells)
    thisutils::log_message("spliced and unspliced must have identical dimensions", "error");
  if (knn_idx.nrow() != n_cells)
    thisutils::log_message("knn_idx rows must match number of cells", "error");

  std::vector<std::vector<int> > adj(n_cells);
  for (int cell = 0; cell < n_cells; ++cell) {
    adj[cell].push_back(cell);
  }
  for (int cell = 0; cell < n_cells; ++cell) {
    for (int col = 0; col < n_neighbors; ++col) {
      int nb = knn_idx(cell, col);
      if (nb == NA_INTEGER) continue;
      nb -= 1;
      if (nb < 0 || nb >= n_cells || nb == cell) continue;
      adj[cell].push_back(nb);
      adj[nb].push_back(cell);
    }
  }
  for (int cell = 0; cell < n_cells; ++cell) {
    std::sort(adj[cell].begin(), adj[cell].end());
    adj[cell].erase(std::unique(adj[cell].begin(), adj[cell].end()), adj[cell].end());
  }
  std::vector<int> offsets(n_cells + 1, 0);
  for (int cell = 0; cell < n_cells; ++cell)
    offsets[cell + 1] = offsets[cell] + static_cast<int>(adj[cell].size());
  std::vector<int> neighbors(offsets[n_cells]);
  for (int cell = 0; cell < n_cells; ++cell)
    std::copy(adj[cell].begin(), adj[cell].end(), neighbors.begin() + offsets[cell]);

  NumericMatrix Ms(n_genes, n_cells);
  NumericMatrix Mu(n_genes, n_cells);
  NumericMatrix Mss;
  NumericMatrix Mus;
  if (compute_second_order) {
    Mss = NumericMatrix(n_genes, n_cells);
    Mus = NumericMatrix(n_genes, n_cells);
  }
  const double* spliced_ptr = REAL(spliced);
  const double* unspliced_ptr = REAL(unspliced);
  double* Ms_ptr = REAL(Ms);
  double* Mu_ptr = REAL(Mu);
  double* Mss_ptr = compute_second_order ? REAL(Mss) : nullptr;
  double* Mus_ptr = compute_second_order ? REAL(Mus) : nullptr;
  const int threads = omp_thread_count(n_threads, n_cells);
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int cell = 0; cell < n_cells; ++cell) {
    const int start = offsets[cell];
    const int end = offsets[cell + 1];
    const double inv = start == end ? 1.0 : 1.0 / static_cast<double>(end - start);
    const int out_base = cell * n_genes;
    for (int pos = start; pos < end; ++pos) {
      const int nb = neighbors[pos];
      const int in_base = nb * n_genes;
      for (int gene = 0; gene < n_genes; ++gene) {
        const int in_idx = in_base + gene;
        const int out_idx = out_base + gene;
        const double s = spliced_ptr[in_idx];
        const double u = unspliced_ptr[in_idx];
        Ms_ptr[out_idx] += s * inv;
        Mu_ptr[out_idx] += u * inv;
        if (compute_second_order) {
          Mss_ptr[out_idx] += s * s * inv;
          Mus_ptr[out_idx] += s * u * inv;
        }
      }
    }
  }

  if (compute_second_order) {
    return List::create(
      _["Ms"] = Ms,
      _["Mu"] = Mu,
      _["Mss"] = Mss,
      _["Mus"] = Mus
    );
  }
  return List::create(
    _["Ms"] = Ms,
    _["Mu"] = Mu,
    _["Mss"] = R_NilValue,
    _["Mus"] = R_NilValue
  );
}

// [[Rcpp::export]]
List scanpy_filter_genes_sparse_cpp(
    const S4& spliced,
    const S4& unspliced,
    int min_counts = 0,
    int min_counts_u = 0,
    int min_shared_counts = 0)
{
  IntegerVector dim_s = spliced.slot("Dim");
  IntegerVector dim_u = unspliced.slot("Dim");
  const int n_genes = dim_s[0];
  const int n_cells = dim_s[1];
  if (dim_u[0] != n_genes || dim_u[1] != n_cells) {
    thisutils::log_message("spliced and unspliced must have identical dimensions", "error");
  }
  IntegerVector sp = spliced.slot("p");
  IntegerVector si = spliced.slot("i");
  NumericVector sx = spliced.slot("x");
  IntegerVector up = unspliced.slot("p");
  IntegerVector ui = unspliced.slot("i");
  NumericVector ux = unspliced.slot("x");
  const int* sp_ptr = INTEGER(sp);
  const int* si_ptr = INTEGER(si);
  const double* sx_ptr = REAL(sx);
  const int* up_ptr = INTEGER(up);
  const int* ui_ptr = INTEGER(ui);
  const double* ux_ptr = REAL(ux);

  NumericVector init_s(n_cells, 0.0);
  NumericVector init_u(n_cells, 0.0);
  double* is_ptr = REAL(init_s);
  double* iu_ptr = REAL(init_u);
  std::vector<double> gene_s(n_genes, 0.0);
  std::vector<double> gene_u(n_genes, 0.0);
  std::vector<double> gene_shared(min_shared_counts > 0 ? n_genes : 0, 0.0);

  for (int c = 0; c < n_cells; ++c) {
    const int s0 = sp_ptr[c], s1 = sp_ptr[c + 1];
    const int u0 = up_ptr[c], u1 = up_ptr[c + 1];
    double cs = 0.0;
    for (int p = s0; p < s1; ++p) {
      const double v = sx_ptr[p];
      cs += v;
      gene_s[si_ptr[p]] += v;
    }
    is_ptr[c] = cs;
    double cu = 0.0;
    for (int p = u0; p < u1; ++p) {
      const double v = ux_ptr[p];
      cu += v;
      gene_u[ui_ptr[p]] += v;
    }
    iu_ptr[c] = cu;
    if (min_shared_counts > 0) {
      int ps = s0, pu = u0;
      while (ps < s1 && pu < u1) {
        const int rs = si_ptr[ps];
        const int ru = ui_ptr[pu];
        if (rs == ru) {
          const double sv = sx_ptr[ps];
          const double uv = ux_ptr[pu];
          if (sv > 0.0 && uv > 0.0) {
            gene_shared[rs] += sv + uv;
          }
          ++ps;
          ++pu;
        } else if (rs < ru) {
          ++ps;
        } else {
          ++pu;
        }
      }
    }
  }

  LogicalVector keep(n_genes);
  int* kp = LOGICAL(keep);
  for (int g = 0; g < n_genes; ++g) {
    bool ok = (gene_s[g] >= static_cast<double>(min_counts)) &&
              (gene_u[g] >= static_cast<double>(min_counts_u));
    if (ok && min_shared_counts > 0) {
      ok = (gene_shared[g] >= static_cast<double>(min_shared_counts));
    }
    kp[g] = ok ? 1 : 0;
  }

  return List::create(
    _["initial_spliced_totals"] = init_s,
    _["initial_unspliced_totals"] = init_u,
    _["keep"] = keep
  );
}

// [[Rcpp::export]]
List scanpy_moments_sparse_cpp(
    const S4& spliced,
    const S4& unspliced,
    const IntegerVector& keep_idx,
    const NumericVector& initial_spliced_totals,
    const NumericVector& initial_unspliced_totals,
    const IntegerMatrix& knn_idx,
    bool normalize_per_cell = true,
    bool compute_second_order = true,
    int n_threads = 0)
{
  IntegerVector dim_s = spliced.slot("Dim");
  const int n_orig = dim_s[0];
  const int n_cells = dim_s[1];
  const int n_genes = keep_idx.size();
  const int n_neighbors = knn_idx.ncol();
  if (knn_idx.nrow() != n_cells) {
    thisutils::log_message("knn_idx rows must match number of cells", "error");
  }

  std::vector<int> row_map(n_orig, -1);
  const int* kptr = INTEGER(keep_idx);
  bool keep_increasing = true;
  for (int k = 0; k < n_genes; ++k) {
    row_map[kptr[k] - 1] = k;
    if (k > 0 && kptr[k] <= kptr[k - 1]) keep_increasing = false;
  }

  std::vector<double> scale_s(n_cells, 1.0);
  std::vector<double> scale_u(n_cells, 1.0);
  if (normalize_per_cell) {
    std::vector<double> sorted_s(n_cells), sorted_u(n_cells);
    const double* ist = REAL(initial_spliced_totals);
    const double* iut = REAL(initial_unspliced_totals);
    for (int c = 0; c < n_cells; ++c) {
      sorted_s[c] = ist[c];
      sorted_u[c] = iut[c];
    }
    std::sort(sorted_s.begin(), sorted_s.end());
    std::sort(sorted_u.begin(), sorted_u.end());
    const bool even = (n_cells % 2 == 0);
    const int mid = n_cells / 2;
    double med_s = even ? 0.5 * (sorted_s[mid - 1] + sorted_s[mid]) : sorted_s[mid];
    double med_u = even ? 0.5 * (sorted_u[mid - 1] + sorted_u[mid]) : sorted_u[mid];
    if (med_s <= 0.0) med_s = 1.0;
    if (med_u <= 0.0) med_u = 1.0;
    for (int c = 0; c < n_cells; ++c) {
      scale_s[c] = ist[c] > 0.0 ? (med_s / ist[c]) : 1.0;
      scale_u[c] = iut[c] > 0.0 ? (med_u / iut[c]) : 1.0;
    }
  }

  // Build compact filtered & normalized CSC for spliced & unspliced (nonzeros only)
  IntegerVector sp = spliced.slot("p");
  IntegerVector si = spliced.slot("i");
  NumericVector sx = spliced.slot("x");
  IntegerVector up = unspliced.slot("p");
  IntegerVector ui = unspliced.slot("i");
  NumericVector ux = unspliced.slot("x");
  const int* sp_ptr = INTEGER(sp);
  const int* si_ptr = INTEGER(si);
  const double* sx_ptr = REAL(sx);
  const int* up_ptr = INTEGER(up);
  const int* ui_ptr = INTEGER(ui);
  const double* ux_ptr = REAL(ux);

  std::vector<int> cs_p(n_cells + 1, 0), cu_p(n_cells + 1, 0), csu_p;
  std::vector<int> cs_i, cu_i, csu_i;
  std::vector<double> cs_x, cu_x, csu_x;
  cs_i.reserve(si.size() / 2 + 16);
  cs_x.reserve(si.size() / 2 + 16);
  cu_i.reserve(ui.size() / 2 + 16);
  cu_x.reserve(ui.size() / 2 + 16);
  if (compute_second_order) {
    csu_p.assign(n_cells + 1, 0);
    csu_i.reserve(std::min(si.size(), ui.size()) / 4 + 16);
    csu_x.reserve(std::min(si.size(), ui.size()) / 4 + 16);
  }

  for (int c = 0; c < n_cells; ++c) {
    const int s_start = static_cast<int>(cs_i.size());
    const double scs = scale_s[c];
    for (int p = sp_ptr[c]; p < sp_ptr[c + 1]; ++p) {
      const int nr = row_map[si_ptr[p]];
      if (nr >= 0) {
        const double v = sx_ptr[p] * scs;
        if (v != 0.0) {
          cs_i.push_back(nr);
          cs_x.push_back(v);
        }
      }
    }
    const int s_end = static_cast<int>(cs_i.size());
    cs_p[c + 1] = s_end;

    const int u_start = static_cast<int>(cu_i.size());
    const double scu = scale_u[c];
    for (int p = up_ptr[c]; p < up_ptr[c + 1]; ++p) {
      const int nr = row_map[ui_ptr[p]];
      if (nr >= 0) {
        const double v = ux_ptr[p] * scu;
        if (v != 0.0) {
          cu_i.push_back(nr);
          cu_x.push_back(v);
        }
      }
    }
    const int u_end = static_cast<int>(cu_i.size());
    cu_p[c + 1] = u_end;

    // Precompute sparse Hadamard product (spliced * unspliced) once per cell
    // instead of repeating the two-pointer merge for every neighbor lookup.
    if (compute_second_order) {
      if (!keep_increasing) {
        auto sort_slice = [](std::vector<int>& idx, std::vector<double>& val, int a, int b) {
          const int len = b - a;
          if (len <= 1) return;
          std::vector<std::pair<int, double>> tmp(len);
          for (int k = 0; k < len; ++k) tmp[k] = {idx[a + k], val[a + k]};
          std::sort(tmp.begin(), tmp.end(),
                    [](const std::pair<int, double>& x, const std::pair<int, double>& y) {
                      return x.first < y.first;
                    });
          for (int k = 0; k < len; ++k) {
            idx[a + k] = tmp[k].first;
            val[a + k] = tmp[k].second;
          }
        };
        sort_slice(cs_i, cs_x, s_start, s_end);
        sort_slice(cu_i, cu_x, u_start, u_end);
      }
      int ps = s_start, pu = u_start;
      while (ps < s_end && pu < u_end) {
        const int rs = cs_i[ps];
        const int ru = cu_i[pu];
        if (rs == ru) {
          csu_i.push_back(rs);
          csu_x.push_back(cs_x[ps] * cu_x[pu]);
          ++ps;
          ++pu;
        } else if (rs < ru) {
          ++ps;
        } else {
          ++pu;
        }
      }
      csu_p[c + 1] = static_cast<int>(csu_i.size());
    }
  }

  // Build symmetrized neighbor CSR
  std::vector<std::vector<int> > adj(n_cells);
  for (int cell = 0; cell < n_cells; ++cell) {
    adj[cell].reserve(n_neighbors * 2 + 1);
    adj[cell].push_back(cell);
  }
  for (int cell = 0; cell < n_cells; ++cell) {
    for (int col = 0; col < n_neighbors; ++col) {
      int nb = knn_idx(cell, col);
      if (nb == NA_INTEGER) continue;
      nb -= 1;
      if (nb < 0 || nb >= n_cells || nb == cell) continue;
      adj[cell].push_back(nb);
      adj[nb].push_back(cell);
    }
  }
  for (int cell = 0; cell < n_cells; ++cell) {
    std::sort(adj[cell].begin(), adj[cell].end());
    adj[cell].erase(std::unique(adj[cell].begin(), adj[cell].end()), adj[cell].end());
  }
  std::vector<int> offsets(n_cells + 1, 0);
  for (int cell = 0; cell < n_cells; ++cell)
    offsets[cell + 1] = offsets[cell] + static_cast<int>(adj[cell].size());
  std::vector<int> neighbors(offsets[n_cells]);
  for (int cell = 0; cell < n_cells; ++cell)
    std::copy(adj[cell].begin(), adj[cell].end(), neighbors.begin() + offsets[cell]);

  NumericMatrix Ms = Rcpp::no_init_matrix(n_genes, n_cells);
  NumericMatrix Mu = Rcpp::no_init_matrix(n_genes, n_cells);
  NumericMatrix Mss;
  NumericMatrix Mus;
  if (compute_second_order) {
    Mss = Rcpp::no_init_matrix(n_genes, n_cells);
    Mus = Rcpp::no_init_matrix(n_genes, n_cells);
  }
  double* Ms_ptr = REAL(Ms);
  double* Mu_ptr = REAL(Mu);
  double* Mss_ptr = compute_second_order ? REAL(Mss) : nullptr;
  double* Mus_ptr = compute_second_order ? REAL(Mus) : nullptr;
  const int* cs_i_ptr = cs_i.data();
  const double* cs_x_ptr = cs_x.data();
  const int* cu_i_ptr = cu_i.data();
  const double* cu_x_ptr = cu_x.data();
  const int* csu_i_ptr = compute_second_order ? csu_i.data() : nullptr;
  const double* csu_x_ptr = compute_second_order ? csu_x.data() : nullptr;
  const std::size_t col_bytes = static_cast<std::size_t>(n_genes) * sizeof(double);
  const int threads = omp_thread_count(n_threads, n_cells);
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel for if(threads > 1) num_threads(threads) schedule(static)
#endif
  for (int cell = 0; cell < n_cells; ++cell) {
    const int start = offsets[cell];
    const int end = offsets[cell + 1];
    const double inv = start == end ? 1.0 : 1.0 / static_cast<double>(end - start);
    const std::size_t out_base = static_cast<std::size_t>(cell) * n_genes;
    double* ms_c = Ms_ptr + out_base;
    double* mu_c = Mu_ptr + out_base;
    std::memset(ms_c, 0, col_bytes);
    std::memset(mu_c, 0, col_bytes);

    if (compute_second_order) {
      double* mss_c = Mss_ptr + out_base;
      double* mus_c = Mus_ptr + out_base;
      std::memset(mss_c, 0, col_bytes);
      std::memset(mus_c, 0, col_bytes);
      for (int pos = start; pos < end; ++pos) {
        const int nb = neighbors[pos];
        const int s0 = cs_p[nb], s1 = cs_p[nb + 1];
        for (int p = s0; p < s1; ++p) {
          const int g = cs_i_ptr[p];
          const double v = cs_x_ptr[p];
          ms_c[g] += v;
          mss_c[g] += v * v;
        }
        const int u0 = cu_p[nb], u1 = cu_p[nb + 1];
        for (int p = u0; p < u1; ++p) {
          mu_c[cu_i_ptr[p]] += cu_x_ptr[p];
        }
        const int su0 = csu_p[nb], su1 = csu_p[nb + 1];
        for (int p = su0; p < su1; ++p) {
          mus_c[csu_i_ptr[p]] += csu_x_ptr[p];
        }
      }
      for (int g = 0; g < n_genes; ++g) {
        ms_c[g] *= inv;
        mu_c[g] *= inv;
        mss_c[g] *= inv;
        mus_c[g] *= inv;
      }
    } else {
      for (int pos = start; pos < end; ++pos) {
        const int nb = neighbors[pos];
        const int s0 = cs_p[nb], s1 = cs_p[nb + 1];
        for (int p = s0; p < s1; ++p) {
          ms_c[cs_i_ptr[p]] += cs_x_ptr[p];
        }
        const int u0 = cu_p[nb], u1 = cu_p[nb + 1];
        for (int p = u0; p < u1; ++p) {
          mu_c[cu_i_ptr[p]] += cu_x_ptr[p];
        }
      }
      for (int g = 0; g < n_genes; ++g) {
        ms_c[g] *= inv;
        mu_c[g] *= inv;
      }
    }
  }

  if (compute_second_order) {
    return List::create(
      _["Ms"] = Ms,
      _["Mu"] = Mu,
      _["Mss"] = Mss,
      _["Mus"] = Mus
    );
  }
  return List::create(
    _["Ms"] = Ms,
    _["Mu"] = Mu,
    _["Mss"] = R_NilValue,
    _["Mus"] = R_NilValue
  );
}

static double scanpy_quantile_linear(
    const std::vector<double>& values,
    double probability)
{
  if (values.empty()) return 0.0;
  std::vector<double> scratch = values;
  probability = std::max(0.0, std::min(1.0, probability));
  const double position =
    probability * static_cast<double>(scratch.size() - 1);
  const std::size_t lower = static_cast<std::size_t>(std::floor(position));
  const std::size_t upper = static_cast<std::size_t>(std::ceil(position));
  std::nth_element(scratch.begin(), scratch.begin() + lower, scratch.end());
  const double lower_value = scratch[lower];
  if (upper == lower) return lower_value;
  std::nth_element(
    scratch.begin() + lower,
    scratch.begin() + upper,
    scratch.end()
  );
  const double fraction = position - static_cast<double>(lower);
  return lower_value + fraction * (scratch[upper] - lower_value);
}

// [[Rcpp::export]]
List scanpy_deterministic_cpp(
    NumericMatrix Ms,
    NumericMatrix Mu,
    bool fit_offset = false,
    double perc = 0.0,
    int n_threads = 0)
{
  const int n_genes = Ms.nrow();
  const int n_cells = Ms.ncol();

  if (Mu.nrow() != n_genes || Mu.ncol() != n_cells)
    thisutils::log_message("Ms and Mu must have identical dimensions", "error");

  NumericVector gamma(n_genes);
  NumericVector offset(n_genes);
  NumericVector gamma_r2(n_genes);
  IntegerVector velocity_genes(n_genes);
  const double* ms_ptr = REAL(Ms);
  const double* mu_ptr = REAL(Mu);
  const int threads = omp_thread_count(n_threads, n_genes);
  (void)threads;

  #ifdef _OPENMP
  #pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
  #endif
  for (int g = 0; g < n_genes; ++g) {
    std::vector<double> s_buf(n_cells);
    std::vector<double> u_buf(n_cells);
    std::vector<unsigned char> valid_buf(n_cells, 0);
    double s_max = 0.0, u_max = 0.0;
    double full_sy = 0.0;
    int full_used = 0;
    bool has_ms = false, has_mu = false;
    for (int c = 0; c < n_cells; ++c) {
      const std::size_t idx = static_cast<std::size_t>(c) * n_genes + g;
      const double s = ms_ptr[idx];
      const double u = mu_ptr[idx];
      s_buf[c] = s;
      u_buf[c] = u;
      if (!std::isfinite(s) || !std::isfinite(u)) continue;
      valid_buf[c] = 1;
      if (s > s_max) s_max = s;
      if (u > u_max) u_max = u;
      full_sy += u;
      has_ms = has_ms || s > 0.0;
      has_mu = has_mu || u > 0.0;
      ++full_used;
    }
    const double inv_s_scale = 1.0 / std::max(1e-3, s_max);
    const double inv_u_scale = 1.0 / std::max(1e-3, u_max);
    std::vector<double> normalized(n_cells);
    for (int c = 0; c < n_cells; ++c) {
      normalized[c] = valid_buf[c]
        ? s_buf[c] * inv_s_scale + u_buf[c] * inv_u_scale
        : -std::numeric_limits<double>::infinity();
    }
    const bool trim = perc > 0.0 && perc < 100.0;
    double cutoff = -std::numeric_limits<double>::infinity();
    if (trim) {
      cutoff = scanpy_quantile_linear(normalized, perc / 100.0);
    }

    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    int used = 0;
    for (int c = 0; c < n_cells; ++c) {
      if (!valid_buf[c] || normalized[c] < cutoff) {
        continue;
      }
      const double s = s_buf[c];
      const double u = u_buf[c];
      sx += s;
      sy += u;
      sxx += s * s;
      sxy += s * u;
      ++used;
    }
    double gamma_g = 0.0;
    double offset_g = 0.0;
    if (used > 0 && sxx > 0.0) {
      if (fit_offset) {
        const double inv_used = 1.0 / static_cast<double>(used);
        const double mx = sx * inv_used;
        const double my = sy * inv_used;
        const double var_x = sxx * inv_used - mx * mx;
        gamma_g = var_x > 0.0
          ? (sxy * inv_used - mx * my) / var_x
          : 0.0;
        offset_g = my - gamma_g * mx;
        if (offset_g < 0.0) {
          gamma_g = sxy / sxx;
          offset_g = 0.0;
        }
      } else {
        gamma_g = sxy / sxx;
        offset_g = 0.0;
      }
    }
    if (!std::isfinite(gamma_g)) gamma_g = 0.0;
    if (!std::isfinite(offset_g)) offset_g = 0.0;
    gamma[g] = gamma_g;
    offset[g] = offset_g;

    const double mean_u = full_used > 0
      ? full_sy / static_cast<double>(full_used)
      : 0.0;
    double ss_res = 0.0, ss_tot = 0.0;
    for (int c = 0; c < n_cells; ++c) {
      if (!valid_buf[c]) continue;
      const double residual = u_buf[c] - gamma_g * s_buf[c] - offset_g;
      ss_res += residual * residual;
      const double centered_u = u_buf[c] - mean_u;
      ss_tot += centered_u * centered_u;
    }
    gamma_r2[g] = ss_tot > 0.0 ? 1.0 - ss_res / ss_tot : 0.0;
    if (!std::isfinite(gamma_r2[g])) gamma_r2[g] = 0.0;
    velocity_genes[g] =
      gamma_r2[g] > 0.01 && gamma_g > 0.01 && has_ms && has_mu;
  }

  int n_velocity_genes = 0;
  for (int g = 0; g < n_genes; ++g) {
    n_velocity_genes += velocity_genes[g] > 0 ? 1 : 0;
  }
  if (n_velocity_genes < 2 && n_genes > 0) {
    std::vector<double> r2_values(n_genes);
    for (int g = 0; g < n_genes; ++g) r2_values[g] = gamma_r2[g];
    const double relaxed_r2 = scanpy_quantile_linear(r2_values, 0.80);
    for (int g = 0; g < n_genes; ++g) {
      velocity_genes[g] = gamma_r2[g] > relaxed_r2;
    }
  }

  NumericMatrix residual(n_genes, n_cells);
  double* res_ptr = REAL(residual);
  const double* gamma_ptr = REAL(gamma);
  const double* offset_ptr = REAL(offset);
  for (int c = 0; c < n_cells; ++c) {
    const std::size_t col_off = static_cast<std::size_t>(c) * n_genes;
    const double* ms_col = ms_ptr + col_off;
    const double* mu_col = mu_ptr + col_off;
    double* res_col = res_ptr + col_off;
    for (int g = 0; g < n_genes; ++g) {
      res_col[g] = mu_col[g] - gamma_ptr[g] * ms_col[g] - offset_ptr[g];
    }
  }

  return List::create(
    _["gamma"] = gamma,
    _["r2"] = gamma_r2,
    _["velocity_genes"] = velocity_genes,
    _["residual"] = residual
  );
}



static double scanpy_quantile_linear_inplace(
    std::vector<double>& scratch,
    double probability)
{
  if (scratch.empty()) return 0.0;
  probability = std::max(0.0, std::min(1.0, probability));
  const double position =
    probability * static_cast<double>(scratch.size() - 1);
  const std::size_t lower = static_cast<std::size_t>(std::floor(position));
  const std::size_t upper = static_cast<std::size_t>(std::ceil(position));
  std::nth_element(scratch.begin(), scratch.begin() + lower, scratch.end());
  const double lower_value = scratch[lower];
  if (upper == lower) return lower_value;
  std::nth_element(
    scratch.begin() + lower,
    scratch.begin() + upper,
    scratch.end()
  );
  const double fraction = position - static_cast<double>(lower);
  return lower_value + fraction * (scratch[upper] - lower_value);
}

// [[Rcpp::export]]
List scanpy_stochastic_cpp(
    NumericMatrix Ms,
    NumericMatrix Mu,
    NumericMatrix Mss,
    NumericMatrix Mus,
    double perc = 95.0,
    int n_threads = 0)
{
  const int n_genes = Ms.nrow();
  const int n_cells = Ms.ncol();

  if (Mu.nrow() != n_genes || Mu.ncol() != n_cells)
    thisutils::log_message("Ms and Mu must have identical dimensions", "error");
  if (Mss.nrow() != n_genes || Mss.ncol() != n_cells)
    thisutils::log_message("Mss dimensions must match Ms", "error");
  if (Mus.nrow() != n_genes || Mus.ncol() != n_cells)
    thisutils::log_message("Mus dimensions must match Ms", "error");

  const double* Ms_ptr = REAL(Ms);
  const double* Mu_ptr = REAL(Mu);
  const double* Mss_ptr = REAL(Mss);
  const double* Mus_ptr = REAL(Mus);

  NumericVector gamma(n_genes);
  NumericVector gamma_r2(n_genes);
  IntegerVector velocity_genes(n_genes, 1);
  double* gamma_ptr = REAL(gamma);
  double* r2_ptr = REAL(gamma_r2);
  int* vg_ptr = INTEGER(velocity_genes);
  std::vector<double> deterministic_res_std(n_genes, 1.0);
  std::vector<char> stochastic_update_gene(n_genes, 1);
  std::vector<char> stochastic_done(n_genes, 0);
  const double prob = perc / 100.0;
  const int threads = omp_thread_count(n_threads, n_genes);
  (void)threads;

  auto run_second_order = [&](int g, const double* ms_g, const double* mu_g,
                              const double* mss_g, const double* mus_g,
                              const double* norm_g, double cutoff, double ms_cutoff,
                              double res_std) {
    double num_g2 = 0.0, den_g2 = 0.0;
    for (int c = 0; c < n_cells; ++c) {
      const double x = 2.0 * mss_g[c] - ms_g[c];
      const double y = 2.0 * mus_g[c] + mu_g[c];
      if (!std::isfinite(x) || !std::isfinite(y)) continue;
      num_g2 += x * y;
      den_g2 += x * x;
    }
    const double gamma2 = den_g2 > 1e-12 ? num_g2 / den_g2 : 0.0;

    double res2_mean = 0.0;
    int n_res2 = 0;
    for (int c = 0; c < n_cells; ++c) {
      const double r2 = (2.0 * mus_g[c] + mu_g[c]) - gamma2 * (2.0 * mss_g[c] - ms_g[c]);
      if (!std::isfinite(r2)) continue;
      res2_mean += r2;
      ++n_res2;
    }
    res2_mean = n_res2 > 0 ? res2_mean / static_cast<double>(n_res2) : 0.0;
    double res2_var = 0.0;
    for (int c = 0; c < n_cells; ++c) {
      const double r2 = (2.0 * mus_g[c] + mu_g[c]) - gamma2 * (2.0 * mss_g[c] - ms_g[c]);
      if (!std::isfinite(r2)) continue;
      const double d = r2 - res2_mean;
      res2_var += d * d;
    }
    double res2_std = n_res2 > 0 ? std::sqrt(res2_var / static_cast<double>(n_res2)) : 1.0;
    if (!std::isfinite(res2_std) || res2_std < 1e-8) res2_std = 1.0;

    const double inv_r1 = 1.0 / res_std;
    const double inv_r2 = 1.0 / res2_std;
    double num = 0.0, den = 0.0;
    for (int c = 0; c < n_cells; ++c) {
      const double s = ms_g[c];
      const double u = mu_g[c];
      const double var_ss = 2.0 * mss_g[c] - s;
      const double cov_us = 2.0 * mus_g[c] + u;
      if (norm_g[c] >= cutoff || s >= ms_cutoff) {
        const double x1 = s * inv_r1;
        const double y1 = u * inv_r1;
        if (std::isfinite(x1) && std::isfinite(y1)) {
          num += x1 * y1;
          den += x1 * x1;
        }
      }
      const double x2 = var_ss * inv_r2;
      const double y2 = cov_us * inv_r2;
      if (std::isfinite(x2) && std::isfinite(y2)) {
        num += x2 * y2;
        den += x2 * x2;
      }
    }
    gamma_ptr[g] = den > 1e-12 ? num / den : gamma_ptr[g];
    if (!std::isfinite(gamma_ptr[g]) || gamma_ptr[g] < 0.0) gamma_ptr[g] = 0.0;
    stochastic_done[g] = 1;
  };

  // Cache-blocked 64-gene gather: eliminates 14 strided 30.5 KB passes across DRAM
  const int block_g = 64;
  std::vector<double> ms_b(static_cast<std::size_t>(block_g) * n_cells);
  std::vector<double> mu_b(static_cast<std::size_t>(block_g) * n_cells);
  std::vector<double> mss_b(static_cast<std::size_t>(block_g) * n_cells);
  std::vector<double> mus_b(static_cast<std::size_t>(block_g) * n_cells);
  std::vector<double> normalized(n_cells);
  std::vector<double> scratch(n_cells);

  for (int g0 = 0; g0 < n_genes; g0 += block_g) {
    const int nb = std::min(block_g, n_genes - g0);
    // Unit-stride gather from column-major Ms/Mu/Mss/Mus into contiguous L2 block
    for (int c = 0; c < n_cells; ++c) {
      const std::size_t col_off = static_cast<std::size_t>(c) * n_genes + g0;
      const double* sc = Ms_ptr + col_off;
      const double* uc = Mu_ptr + col_off;
      const double* ssc = Mss_ptr + col_off;
      const double* usc = Mus_ptr + col_off;
      for (int b = 0; b < nb; ++b) {
        const std::size_t dst = static_cast<std::size_t>(b) * n_cells + c;
        ms_b[dst] = sc[b];
        mu_b[dst] = uc[b];
        mss_b[dst] = ssc[b];
        mus_b[dst] = usc[b];
      }
    }

    for (int b = 0; b < nb; ++b) {
      const int g = g0 + b;
      const double* ms_g = ms_b.data() + static_cast<std::size_t>(b) * n_cells;
      const double* mu_g = mu_b.data() + static_cast<std::size_t>(b) * n_cells;
      const double* mss_g = mss_b.data() + static_cast<std::size_t>(b) * n_cells;
      const double* mus_g = mus_b.data() + static_cast<std::size_t>(b) * n_cells;

      double s_max = 0.0, u_max = 0.0, full_sy = 0.0;
      int full_used = 0;
      bool has_ms = false, has_mu = false;
      for (int c = 0; c < n_cells; ++c) {
        const double s = ms_g[c];
        const double u = mu_g[c];
        if (!std::isfinite(s) || !std::isfinite(u)) continue;
        if (s > s_max) s_max = s;
        if (u > u_max) u_max = u;
        full_sy += u;
        has_ms = has_ms || s > 0.0;
        has_mu = has_mu || u > 0.0;
        ++full_used;
      }
      const double inv_s_scale = 1.0 / std::max(1e-3, s_max);
      const double inv_u_scale = 1.0 / std::max(1e-3, u_max);
      for (int c = 0; c < n_cells; ++c) {
        const double s = ms_g[c];
        const double u = mu_g[c];
        const double nv = (std::isfinite(s) && std::isfinite(u))
          ? (s * inv_s_scale + u * inv_u_scale)
          : -std::numeric_limits<double>::infinity();
        normalized[c] = nv;
        scratch[c] = nv;
      }
      const double cutoff = scanpy_quantile_linear_inplace(scratch, prob);

      for (int c = 0; c < n_cells; ++c) {
        const double v = ms_g[c];
        scratch[c] = std::isfinite(v) ? v : -std::numeric_limits<double>::infinity();
      }
      const double ms_cutoff = scanpy_quantile_linear_inplace(scratch, prob);

      double num_det = 0.0, den_det = 0.0;
      for (int c = 0; c < n_cells; ++c) {
        if (normalized[c] < cutoff) continue;
        const double s = ms_g[c];
        const double u = mu_g[c];
        if (!std::isfinite(s) || !std::isfinite(u)) continue;
        num_det += s * u;
        den_det += s * s;
      }
      const double gamma_det = den_det > 1e-12 ? num_det / den_det : 0.0;
      const double gg = (std::isfinite(gamma_det) && gamma_det > 0.0) ? gamma_det : 0.0;
      gamma_ptr[g] = gg;

      const double mean_u = full_used > 0 ? full_sy / static_cast<double>(full_used) : 0.0;
      double ss_res = 0.0, ss_tot = 0.0, res_mean = 0.0;
      int n_res = 0;
      for (int c = 0; c < n_cells; ++c) {
        const double s = ms_g[c];
        const double u = mu_g[c];
        if (!std::isfinite(s) || !std::isfinite(u)) continue;
        const double r = u - gg * s;
        ss_res += r * r;
        const double cu = u - mean_u;
        ss_tot += cu * cu;
        res_mean += r;
        ++n_res;
      }
      r2_ptr[g] = ss_tot > 1e-12 ? (1.0 - ss_res / ss_tot) : 0.0;
      if (!std::isfinite(r2_ptr[g])) r2_ptr[g] = 0.0;
      vg_ptr[g] = (r2_ptr[g] > 0.01 && gg > 0.01 && has_ms && has_mu) ? 1 : 0;

      res_mean = n_res > 0 ? res_mean / static_cast<double>(n_res) : 0.0;
      double res_var = 0.0;
      for (int c = 0; c < n_cells; ++c) {
        const double r = mu_g[c] - gg * ms_g[c];
        if (!std::isfinite(r)) continue;
        const double d = r - res_mean;
        res_var += d * d;
      }
      const double res_std = n_res > 0 ? std::sqrt(res_var / static_cast<double>(n_res)) : 1.0;
      if (std::isfinite(res_std) && res_std < 1e-8) {
        stochastic_update_gene[g] = 0;
        r2_ptr[g] = 1.0;
        vg_ptr[g] = 1;
        deterministic_res_std[g] = 1.0;
        continue;
      }
      const double rstd = (std::isfinite(res_std) && res_std >= 1e-8) ? res_std : 1.0;
      deterministic_res_std[g] = rstd;

      // Immediately run 2nd-order stochastic update while all 4 vectors are hot in L1D!
      if (vg_ptr[g] > 0) {
        run_second_order(g, ms_g, mu_g, mss_g, mus_g, normalized.data(), cutoff, ms_cutoff, rstd);
      }
    }
  }

  int n_velocity_genes = 0;
  for (int g = 0; g < n_genes; ++g) n_velocity_genes += vg_ptr[g] > 0 ? 1 : 0;
  if (n_velocity_genes < 2 && n_genes > 0) {
    std::vector<double> r2_values(r2_ptr, r2_ptr + n_genes);
    const double min_r2 = scanpy_quantile_linear_inplace(r2_values, 0.80);
    std::vector<double> ms_g(n_cells), mu_g(n_cells), mss_g(n_cells), mus_g(n_cells);
    for (int g = 0; g < n_genes; ++g) {
      vg_ptr[g] = r2_ptr[g] > min_r2 ? 1 : 0;
      if (vg_ptr[g] > 0 && stochastic_update_gene[g] && !stochastic_done[g]) {
        double s_max = 0.0, u_max = 0.0;
        for (int c = 0; c < n_cells; ++c) {
          const std::size_t idx = static_cast<std::size_t>(c) * n_genes + g;
          ms_g[c] = Ms_ptr[idx]; mu_g[c] = Mu_ptr[idx];
          mss_g[c] = Mss_ptr[idx]; mus_g[c] = Mus_ptr[idx];
          if (std::isfinite(ms_g[c]) && std::isfinite(mu_g[c])) {
            if (ms_g[c] > s_max) s_max = ms_g[c];
            if (mu_g[c] > u_max) u_max = mu_g[c];
          }
        }
        const double inv_s = 1.0 / std::max(1e-3, s_max);
        const double inv_u = 1.0 / std::max(1e-3, u_max);
        for (int c = 0; c < n_cells; ++c) {
          const double nv = (std::isfinite(ms_g[c]) && std::isfinite(mu_g[c]))
            ? (ms_g[c] * inv_s + mu_g[c] * inv_u) : -std::numeric_limits<double>::infinity();
          normalized[c] = nv; scratch[c] = nv;
        }
        const double cutoff = scanpy_quantile_linear_inplace(scratch, prob);
        for (int c = 0; c < n_cells; ++c) {
          scratch[c] = std::isfinite(ms_g[c]) ? ms_g[c] : -std::numeric_limits<double>::infinity();
        }
        const double ms_cutoff = scanpy_quantile_linear_inplace(scratch, prob);
        run_second_order(g, ms_g.data(), mu_g.data(), mss_g.data(), mus_g.data(),
                         normalized.data(), cutoff, ms_cutoff, deterministic_res_std[g]);
      }
    }
  }

  // Unit-stride column-major residual write
  NumericMatrix residual = Rcpp::no_init_matrix(n_genes, n_cells);
  double* residual_ptr = REAL(residual);
  #ifdef _OPENMP
  #pragma omp parallel for if(threads > 1) num_threads(threads) schedule(static)
  #endif
  for (int c = 0; c < n_cells; ++c) {
    const std::size_t off = static_cast<std::size_t>(c) * n_genes;
    const double* sc = Ms_ptr + off;
    const double* uc = Mu_ptr + off;
    double* rc = residual_ptr + off;
    for (int g = 0; g < n_genes; ++g) {
      rc[g] = uc[g] - gamma_ptr[g] * sc[g];
    }
  }

  return List::create(
    _["gamma"] = gamma,
    _["r2"] = gamma_r2,
    _["velocity_genes"] = velocity_genes,
    _["residual"] = residual
  );
}



// [[Rcpp::export]]
List scanpy_velocity_graph_cpp(
    NumericMatrix Ms,
    NumericMatrix Mu,
    NumericMatrix residual,
    IntegerMatrix knn_idx,
    int n_neighbors_velo = -1,
    double softmax_scale = 4.0,
    bool sqrt_transform = false,
    int n_recurse_neighbors = 1,
    int n_threads = 0)
{
  (void)softmax_scale;
  (void)Mu;
  const int n_genes = Ms.nrow();
  const int n_cells = Ms.ncol();
  const int n_neighbors = knn_idx.ncol();
  if (n_neighbors_velo <= 0) n_neighbors_velo = n_neighbors;
  if (n_recurse_neighbors < 1) n_recurse_neighbors = 1;
  const int threads = omp_thread_count(n_threads, n_cells);
  (void)threads;

  const double* Ms_ptr = REAL(Ms);
  const double* res_ptr = REAL(residual);
  const int* knn_ptr = INTEGER(knn_idx);
  const double inv_n_genes = 1.0 / static_cast<double>(std::max(1, n_genes));

  std::vector<double> velocity(static_cast<std::size_t>(n_genes) * n_cells);
  std::vector<double> velocity_norm(n_cells, 0.0);

#ifdef _OPENMP
#pragma omp parallel for if(threads > 1) num_threads(threads) schedule(static)
#endif
  for (int cell = 0; cell < n_cells; ++cell) {
    const std::size_t off = static_cast<std::size_t>(cell) * n_genes;
    const double* rc = res_ptr + off;
    double* vc = velocity.data() + off;
    double mean_v = 0.0;
    if (sqrt_transform) {
      for (int g = 0; g < n_genes; ++g) {
        const double v = rc[g];
        const double sv = std::copysign(std::sqrt(std::fabs(v)), v);
        vc[g] = sv;
        mean_v += sv;
      }
    } else {
      for (int g = 0; g < n_genes; ++g) {
        const double v = rc[g];
        vc[g] = v;
        mean_v += v;
      }
    }
    mean_v *= inv_n_genes;
    double norm = 0.0;
    for (int g = 0; g < n_genes; ++g) {
      const double dv = vc[g] - mean_v;
      vc[g] = dv;
      norm += dv * dv;
    }
    velocity_norm[cell] = std::sqrt(norm);
  }

  std::vector<std::vector<int> > cell_rows(n_cells);
  std::vector<std::vector<int> > cell_cols(n_cells);
  std::vector<std::vector<double> > cell_vals(n_cells);
  std::vector<std::vector<int> > cell_rows_neg(n_cells);
  std::vector<std::vector<int> > cell_cols_neg(n_cells);
  std::vector<std::vector<double> > cell_vals_neg(n_cells);

#ifdef _OPENMP
#pragma omp parallel if(threads > 1) num_threads(threads)
#endif
  {
    std::vector<int> seen(n_cells, -1);
    std::vector<int> reachable;
    const int k = std::min(n_neighbors, n_neighbors_velo);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
    for (int cell = 0; cell < n_cells; ++cell) {
      const double vn = velocity_norm[cell];
      if (vn < 1e-10) continue;

      reachable.clear();
      reachable.push_back(cell);
      seen[cell] = cell;
      int begin = 0;
      for (int depth = 0; depth < n_recurse_neighbors && begin < static_cast<int>(reachable.size()); ++depth) {
        const int end = reachable.size();
        for (; begin < end; ++begin) {
          const int parent = reachable[begin];
          for (int col = 0; col < k; ++col) {
            int nb = knn_ptr[parent + static_cast<std::size_t>(col) * n_cells];
            if (nb == NA_INTEGER) continue;
            --nb;
            if (nb < 0 || nb >= n_cells || seen[nb] == cell) continue;
            seen[nb] = cell;
            reachable.push_back(nb);
          }
        }
      }

      std::vector<int>& rows = cell_rows[cell];
      std::vector<int>& cols = cell_cols[cell];
      std::vector<double>& vals = cell_vals[cell];
      std::vector<int>& rows_neg = cell_rows_neg[cell];
      std::vector<int>& cols_neg = cell_cols_neg[cell];
      std::vector<double>& vals_neg = cell_vals_neg[cell];

      const double* ms_c = Ms_ptr + static_cast<std::size_t>(cell) * n_genes;
      const double* vel_c = velocity.data() + static_cast<std::size_t>(cell) * n_genes;

      for (std::size_t j = 1; j < reachable.size(); ++j) {
        const int nb = reachable[j];
        const double* ms_nb = Ms_ptr + static_cast<std::size_t>(nb) * n_genes;
        double dot = 0.0, sum_d = 0.0, sum_d2 = 0.0;
        if (sqrt_transform) {
          for (int g = 0; g < n_genes; ++g) {
            const double diff = ms_nb[g] - ms_c[g];
            const double ad = std::fabs(diff);
            const double d = std::copysign(std::sqrt(ad), diff);
            dot += vel_c[g] * d;
            sum_d += d;
            sum_d2 += ad;
          }
        } else {
          for (int g = 0; g < n_genes; ++g) {
            const double d = ms_nb[g] - ms_c[g];
            dot += vel_c[g] * d;
            sum_d += d;
            sum_d2 += d * d;
          }
        }
        double dn2 = sum_d2 - sum_d * sum_d * inv_n_genes;
        if (dn2 < 1e-6 * sum_d2) {
          // Rare cancellation fallback: exact 2-pass variance
          const double mean_d = sum_d * inv_n_genes;
          dn2 = 0.0;
          if (sqrt_transform) {
            for (int g = 0; g < n_genes; ++g) {
              const double diff = ms_nb[g] - ms_c[g];
              const double d = std::copysign(std::sqrt(std::fabs(diff)), diff) - mean_d;
              dn2 += d * d;
            }
          } else {
            for (int g = 0; g < n_genes; ++g) {
              const double d = (ms_nb[g] - ms_c[g]) - mean_d;
              dn2 += d * d;
            }
          }
        }
        if (dn2 <= 0.0) continue;
        const double dn = std::sqrt(dn2);
        if (dn < 1e-10) continue;

        const double cosine = dot / (vn * dn);
        if (cosine > 0.0 && std::isfinite(cosine)) {
          rows.push_back(cell);
          cols.push_back(nb);
          vals.push_back(std::min(1.0, cosine));
        } else if (cosine < 0.0 && std::isfinite(cosine)) {
          rows_neg.push_back(cell);
          cols_neg.push_back(nb);
          vals_neg.push_back(std::max(-1.0, cosine));
        }
      }
    }
  }

  std::vector<int> rows, cols, rows_neg, cols_neg;
  std::vector<double> vals, vals_neg;
  for (int cell = 0; cell < n_cells; ++cell) {
    rows.insert(rows.end(), cell_rows[cell].begin(), cell_rows[cell].end());
    cols.insert(cols.end(), cell_cols[cell].begin(), cell_cols[cell].end());
    vals.insert(vals.end(), cell_vals[cell].begin(), cell_vals[cell].end());
    rows_neg.insert(rows_neg.end(), cell_rows_neg[cell].begin(), cell_rows_neg[cell].end());
    cols_neg.insert(cols_neg.end(), cell_cols_neg[cell].begin(), cell_cols_neg[cell].end());
    vals_neg.insert(vals_neg.end(), cell_vals_neg[cell].begin(), cell_vals_neg[cell].end());
  }

  return List::create(
    _["velocity_graph_rows"] = IntegerVector(rows.begin(), rows.end()),
    _["velocity_graph_cols"] = IntegerVector(cols.begin(), cols.end()),
    _["velocity_graph_vals"] = NumericVector(vals.begin(), vals.end()),
    _["velocity_graph_neg_rows"] = IntegerVector(rows_neg.begin(), rows_neg.end()),
    _["velocity_graph_neg_cols"] = IntegerVector(cols_neg.begin(), cols_neg.end()),
    _["velocity_graph_neg_vals"] = NumericVector(vals_neg.begin(), vals_neg.end())
  );
}

// [[Rcpp::export]]
NumericMatrix scanpy_project_velocity_embedding_cpp(
    IntegerVector graph_rows,
    IntegerVector graph_cols,
    NumericVector graph_vals,
    IntegerVector graph_neg_rows,
    IntegerVector graph_neg_cols,
    NumericVector graph_neg_vals,
    NumericMatrix embedding,
    double scale = 10.0,
    bool self_transitions = true,
    bool use_negative_cosines = true)
{
  const int n_cells = embedding.nrow();
  const int n_dims = embedding.ncol();
  std::vector<std::vector<std::pair<int, double> > > rows(n_cells);
  std::vector<double> max_conf(n_cells, 0.0);

  for (int k = 0; k < graph_rows.size(); ++k) {
    int i = graph_rows[k];
    int j = graph_cols[k];
    if (i < 0 || i >= n_cells || j < 0 || j >= n_cells) continue;
    double v = graph_vals[k];
    if (!std::isfinite(v)) continue;
    max_conf[i] = std::max(max_conf[i], v);
    rows[i].push_back(std::make_pair(j, std::expm1(v * scale)));
  }
  for (int k = 0; k < graph_neg_rows.size(); ++k) {
    int i = graph_neg_rows[k];
    int j = graph_neg_cols[k];
    if (i < 0 || i >= n_cells || j < 0 || j >= n_cells) continue;
    double v = graph_neg_vals[k];
    if (!std::isfinite(v)) continue;
    double tv = use_negative_cosines ? -std::expm1(-v * scale) : std::expm1(v * scale) + 1.0;
    rows[i].push_back(std::make_pair(j, tv));
  }

  if (self_transitions && n_cells > 0) {
    std::vector<double> conf_sorted = max_conf;
    std::sort(conf_sorted.begin(), conf_sorted.end());
    double pos = 0.98 * static_cast<double>(n_cells - 1);
    int lo = static_cast<int>(std::floor(pos));
    int hi = static_cast<int>(std::ceil(pos));
    double frac = pos - static_cast<double>(lo);
    double ub = conf_sorted[lo] * (1.0 - frac) + conf_sorted[hi] * frac;
    for (int i = 0; i < n_cells; ++i) {
      double self_prob = std::min(1.0, std::max(0.0, ub - max_conf[i]));
      if (self_prob != 0.0) {
        rows[i].push_back(std::make_pair(i, std::expm1(self_prob * scale)));
      }
    }
  }

  for (int i = 0; i < n_cells; ++i) {
    double row_sum = 0.0;
    for (const auto& entry : rows[i]) row_sum += std::abs(entry.second);
    if (std::abs(row_sum) > 1e-15) {
      for (auto& entry : rows[i]) entry.second /= row_sum;
    }
  }

  NumericMatrix velocity_embedding(n_cells, n_dims);
  for (int i = 0; i < n_cells; ++i) {
    double prob_sum = 0.0;
    int used = 0;
    std::vector<double> dx_sum(n_dims, 0.0);
    for (const auto& entry : rows[i]) {
      int j = entry.first;
      double p = entry.second;
      if (j == i || !std::isfinite(p) || p == 0.0) continue;
      double norm = 0.0;
      for (int d = 0; d < n_dims; ++d) {
        double delta = embedding(j, d) - embedding(i, d);
        norm += delta * delta;
      }
      norm = std::sqrt(norm);
      if (norm <= 1e-15 || !std::isfinite(norm)) continue;
      for (int d = 0; d < n_dims; ++d) {
        double ndx = (embedding(j, d) - embedding(i, d)) / norm;
        velocity_embedding(i, d) += p * ndx;
        dx_sum[d] += ndx;
      }
      prob_sum += p;
      ++used;
    }
    if (used > 0) {
      double mean_prob = prob_sum / static_cast<double>(used);
      for (int d = 0; d < n_dims; ++d) {
        velocity_embedding(i, d) -= mean_prob * dx_sum[d];
      }
    }
  }

  return velocity_embedding;
}


// [[Rcpp::export]]
List scanpy_velocity_confidence_cpp(
    NumericMatrix Ms,
    NumericMatrix residual,
    IntegerMatrix knn_idx)
{
  const int n_cells = Ms.ncol();

  NumericVector confidence(n_cells);
  NumericVector confidence_diff(n_cells);
  NumericVector velocity_length(n_cells);

  scop_util::velocity_confidence_py(residual, knn_idx, confidence, velocity_length);
  for (int cell = 0; cell < n_cells; ++cell) confidence_diff[cell] = confidence[cell];

  return List::create(
    _["confidence"] = confidence,
    _["confidence_diff"] = confidence_diff,
    _["velocity_length"] = velocity_length
  );
}



static NumericVector scanpy_smooth_connectivities(
    NumericVector score,
    IntegerMatrix knn_idx)
{
  const int n_cells = knn_idx.nrow();
  std::vector<std::vector<int> > adj(n_cells);
  for (int i = 0; i < n_cells; ++i) adj[i].push_back(i);
  for (int i = 0; i < n_cells; ++i) {
    for (int col = 0; col < knn_idx.ncol(); ++col) {
      int nb = knn_idx(i, col);
      if (nb == NA_INTEGER) continue;
      nb -= 1;
      if (nb < 0 || nb >= n_cells || nb == i) continue;
      adj[i].push_back(nb);
    }
  }
  NumericVector smoothed(n_cells);
  for (int i = 0; i < n_cells; ++i) {
    std::sort(adj[i].begin(), adj[i].end());
    adj[i].erase(std::unique(adj[i].begin(), adj[i].end()), adj[i].end());
    for (int nb : adj[i]) smoothed[i] += score[nb];
    if (!adj[i].empty()) smoothed[i] /= static_cast<double>(adj[i].size());
  }
  return smoothed;
}

static NumericVector scanpy_clip_scale(NumericVector x) {
  const int n_cells = x.size();
  std::vector<double> sorted;
  sorted.reserve(n_cells);
  for (int i = 0; i < n_cells; ++i)
    if (std::isfinite(x[i])) sorted.push_back(x[i]);
  if (sorted.empty()) return NumericVector(n_cells);
  std::sort(sorted.begin(), sorted.end());
  int idx = std::min(static_cast<int>(sorted.size()) - 1,
                     static_cast<int>(std::floor(0.98 * (sorted.size() - 1))));
  double upper = sorted[idx];
  NumericVector out(n_cells);
  double xmin = std::numeric_limits<double>::infinity();
  double xmax = -std::numeric_limits<double>::infinity();
  for (int i = 0; i < n_cells; ++i) {
    double value = std::isfinite(x[i]) ? std::max(0.0, std::min(x[i], upper)) : 0.0;
    out[i] = value;
    if (value < xmin) xmin = value;
    if (value > xmax) xmax = value;
  }
  double range = xmax - xmin;
  if (range > 1e-12) {
    for (int i = 0; i < n_cells; ++i) out[i] = (out[i] - xmin) / range;
  }
  return out;
}


// [[Rcpp::export]]
List scanpy_terminal_states_cpp(
    NumericMatrix velocity_embedding,
    NumericMatrix embedding,
    IntegerMatrix knn_idx,
    int n_neighbors_velo = 10,
    int seed = 0)
{
  const int n_cells = embedding.nrow();
  const int n_dims = embedding.ncol();

  if (velocity_embedding.nrow() != n_cells || velocity_embedding.ncol() != n_dims)
    thisutils::log_message("velocity_embedding must have same dimensions as embedding", "error");

  scop_util::TransitionTriplets T;
  scop_util::build_velocity_transition_sparse(
    velocity_embedding, embedding, knn_idx, n_neighbors_velo, T);

  std::vector<int> by_row;
  scop_util::transition_sort_by_row(T, by_row);
  std::vector<double> row_sum(n_cells, 0.0);
  for (std::size_t k = 0; k < by_row.size(); ++k) {
    row_sum[T.rows[by_row[k]] - 1] += T.vals[by_row[k]];
  }

  scop_util::TransitionTriplets forward(T);
  for (int i = 0; i < n_cells; ++i) {
    if (row_sum[i] <= 1e-12) {
      forward.rows.push_back(i + 1);
      forward.cols.push_back(i + 1);
      forward.vals.push_back(1.0);
    }
  }

  std::vector<int> by_col;
  scop_util::transition_sort_by_col(T, by_col);
  std::vector<double> col_sum(n_cells, 0.0);
  for (std::size_t k = 0; k < by_col.size(); ++k) {
    col_sum[T.cols[by_col[k]] - 1] += T.vals[by_col[k]];
  }

  scop_util::TransitionTriplets backward;
  backward.n = n_cells;
  for (std::size_t k = 0; k < by_col.size(); ++k) {
    const int entry = by_col[k];
    const int col = T.cols[entry] - 1;
    if (col_sum[col] > 1e-12) {
      backward.rows.push_back(T.cols[entry]);
      backward.cols.push_back(T.rows[entry]);
      backward.vals.push_back(T.vals[entry] / col_sum[col]);
    } else if (T.rows[entry] != T.cols[entry]) {
      backward.rows.push_back(T.cols[entry]);
      backward.cols.push_back(T.rows[entry]);
      backward.vals.push_back(T.vals[entry]);
    }
  }
  for (int j = 0; j < n_cells; ++j) {
    if (!(col_sum[j] > 1e-12)) {
      backward.rows.push_back(j + 1);
      backward.cols.push_back(j + 1);
      backward.vals.push_back(1.0);
    }
  }

  NumericVector roots_raw = scop_util::stationary_distribution_sparse(backward, 1000, 1e-10);
  NumericVector ends_raw = scop_util::stationary_distribution_sparse(forward, 1000, 1e-10);

  NumericVector root_cells = scanpy_clip_scale(scanpy_smooth_connectivities(roots_raw, knn_idx));
  NumericVector end_points = scanpy_clip_scale(scanpy_smooth_connectivities(ends_raw, knn_idx));

  int n_root = 0, n_end = 0;
  for (int i = 0; i < n_cells; ++i) {
    if (root_cells[i] >= 0.95) ++n_root;
    if (end_points[i] >= 0.95) ++n_end;
  }

  return List::create(
    _["root_cells"] = root_cells,
    _["end_points"] = end_points,
    _["n_root_regions"] = n_root,
    _["n_end_regions"] = n_end
  );
}

static scop_util::TransitionTriplets scanpy_eigen_oriented_transition(
    IntegerVector graph_rows,
    IntegerVector graph_cols,
    NumericVector graph_vals,
    IntegerVector graph_neg_rows,
    IntegerVector graph_neg_cols,
    NumericVector graph_neg_vals,
    int n_cells,
    bool backward,
    double scale = 10.0)
{
  std::map<std::pair<int, int>, double> accumulated;
  std::vector<double> row_sum(n_cells, 0.0);
  std::vector<double> col_sum(n_cells, 0.0);

  for (int k = 0; k < graph_rows.size(); ++k) {
    int i = graph_rows[k], j = graph_cols[k];
    if (i >= 0 && i < n_cells && j >= 0 && j < n_cells) {
      accumulated[std::make_pair(i, j)] += std::expm1(graph_vals[k] * scale);
    }
  }
  for (int k = 0; k < graph_neg_rows.size(); ++k) {
    int i = graph_neg_rows[k], j = graph_neg_cols[k];
    if (i >= 0 && i < n_cells && j >= 0 && j < n_cells) {
      accumulated[std::make_pair(i, j)] += std::exp(graph_neg_vals[k] * scale);
    }
  }

  for (std::map<std::pair<int, int>, double>::const_iterator it = accumulated.begin();
       it != accumulated.end(); ++it) {
    row_sum[it->first.first] += it->second;
    col_sum[it->first.second] += it->second;
  }

  scop_util::TransitionTriplets out;
  out.n = n_cells;
  for (std::map<std::pair<int, int>, double>::const_iterator it = accumulated.begin();
       it != accumulated.end(); ++it) {
    const int a = it->first.first;
    const int b = it->first.second;
    const int row = backward ? a : b;
    const int col = backward ? b : a;
    const double divisor = backward ? col_sum[col] : row_sum[col];
    const bool usable = divisor > 1e-12 && std::isfinite(divisor);
    out.rows.push_back(row + 1);
    out.cols.push_back(col + 1);
    out.vals.push_back(usable ? it->second / divisor : it->second);
  }
  return out;
}

static S4 scanpy_sparse_from_triplets(const scop_util::TransitionTriplets& t) {
  const int n = t.n;
  std::vector<int> order;
  scop_util::transition_sort_by_col(t, order);
  const int nnz = static_cast<int>(order.size());
  IntegerVector rows(nnz);
  IntegerVector col_ptr(n + 1, 0);
  NumericVector values(nnz);
  for (int k = 0; k < nnz; ++k) {
    col_ptr[t.cols[order[k]]] += 1;
  }
  for (int j = 1; j <= n; ++j) col_ptr[j] += col_ptr[j - 1];
  std::vector<int> cursor(col_ptr.size(), 0);
  for (int j = 1; j <= n; ++j) cursor[j] = col_ptr[j - 1];
  for (int k = 0; k < nnz; ++k) {
    const int entry = order[k];
    const int col = t.cols[entry];
    const int slot = cursor[col]++;
    rows[slot] = t.rows[entry] - 1;
    values[slot] = t.vals[entry];
  }
  S4 out("dgCMatrix");
  out.slot("i") = rows;
  out.slot("p") = col_ptr;
  out.slot("x") = values;
  out.slot("Dim") = IntegerVector::create(n, n);
  out.slot("Dimnames") = List::create(R_NilValue, R_NilValue);
  return out;
}

static List scanpy_leading_eigenpairs_sym(
    const scop_util::TransitionTriplets& input, int n_requested) {
  const int n = input.n;
  const int n_components = std::min(std::max(1, n_requested), std::max(1, n - 1));
  if (n > n_components + 1) {
    Environment rspectra = Environment::namespace_env("RSpectra");
    Function eigs_sym = rspectra["eigs_sym"];
    return eigs_sym(
      scanpy_sparse_from_triplets(input),
      Named("k", n_components),
      Named("which", "LA")
    );
  }
  NumericMatrix dense(n, n);
  for (std::size_t k = 0; k < input.vals.size(); ++k) {
    dense(input.rows[k] - 1, input.cols[k] - 1) += input.vals[k];
  }
  Environment base("package:base");
  Function eigen_fun = base["eigen"];
  return eigen_fun(dense, Named("symmetric", true));
}

static double scanpy_percentile(std::vector<double> x, double pct) {
  if (x.empty()) return 0.0;
  std::sort(x.begin(), x.end());
  double pos = (pct / 100.0) * static_cast<double>(x.size() - 1);
  int lo = static_cast<int>(std::floor(pos));
  int hi = static_cast<int>(std::ceil(pos));
  if (lo == hi) return x[lo];
  double w = pos - lo;
  return x[lo] * (1.0 - w) + x[hi] * w;
}

static NumericMatrix scanpy_terminal_eigvecs(
    const scop_util::TransitionTriplets& eigen_input, double eps) {
  const int n_cells = eigen_input.n;
  const int n_components = std::min(10, std::max(1, n_cells - 1));

  List eig;
  if (n_cells > n_components + 1) {
    Environment rspectra = Environment::namespace_env("RSpectra");
    Function eigs_fun = rspectra["eigs"];
    eig = eigs_fun(
      scanpy_sparse_from_triplets(eigen_input),
      Named("k", n_components),
      Named("which", "LR")
    );
  } else {
    NumericMatrix dense(n_cells, n_cells);
    for (std::size_t k = 0; k < eigen_input.vals.size(); ++k) {
      dense(eigen_input.rows[k] - 1, eigen_input.cols[k] - 1) += eigen_input.vals[k];
    }
    Environment base("package:base");
    Function eigen_fun = base["eigen"];
    eig = eigen_fun(dense, Named("symmetric", false));
  }
  ComplexVector evals = eig["values"];
  ComplexMatrix evecs = eig["vectors"];

  std::vector<std::pair<double, int>> selected;
  for (int i = 0; i < evals.size(); ++i) {
    double real_eval = evals[i].r;
    if (std::isfinite(real_eval) && real_eval >= 1.0 - eps)
      selected.push_back({real_eval, i});
  }
  std::sort(selected.begin(), selected.end(), std::greater<std::pair<double,int>>());

  NumericMatrix out(n_cells, selected.size());
  for (int comp = 0; comp < static_cast<int>(selected.size()); ++comp) {
    int idx = selected[comp].second;
    std::vector<double> values;
    values.reserve(n_cells);
    for (int i = 0; i < n_cells; ++i)
      values.push_back(std::abs(evecs(i, idx).r));

    double lower = scanpy_percentile(values, 2.0);
    double upper = scanpy_percentile(values, 98.0);
    double vmax = 0.0;
    for (int i = 0; i < n_cells; ++i) {
      double value = values[i] < lower ? 0.0 : std::min(values[i], upper);
      out(i, comp) = value;
      if (value > vmax) vmax = value;
    }
    if (vmax > 0.0) {
      for (int i = 0; i < n_cells; ++i) out(i, comp) /= vmax;
    }
  }
  return out;
}

// [[Rcpp::export]]
List scanpy_terminal_states_graph_cpp(
    IntegerVector graph_rows,
    IntegerVector graph_cols,
    NumericVector graph_vals,
    IntegerVector graph_neg_rows,
    IntegerVector graph_neg_cols,
    NumericVector graph_neg_vals,
    IntegerMatrix knn_idx,
    double eps = 1e-3)
{
  const int n_cells = knn_idx.nrow();

  scop_util::TransitionTriplets T_backward = scanpy_eigen_oriented_transition(
    graph_rows, graph_cols, graph_vals,
    graph_neg_rows, graph_neg_cols, graph_neg_vals,
    n_cells, true);
  NumericMatrix root_eig = scanpy_terminal_eigvecs(T_backward, eps);
  NumericVector roots_raw(n_cells);
  for (int comp = 0; comp < root_eig.ncol(); ++comp)
    for (int i = 0; i < n_cells; ++i)
      roots_raw[i] += root_eig(i, comp);
  NumericVector root_cells = scanpy_clip_scale(scanpy_smooth_connectivities(roots_raw, knn_idx));

  scop_util::TransitionTriplets T_forward = scanpy_eigen_oriented_transition(
    graph_rows, graph_cols, graph_vals,
    graph_neg_rows, graph_neg_cols, graph_neg_vals,
    n_cells, false);
  NumericMatrix end_eig = scanpy_terminal_eigvecs(T_forward, eps);
  NumericVector ends_raw(n_cells);
  for (int comp = 0; comp < end_eig.ncol(); ++comp)
    for (int i = 0; i < n_cells; ++i)
      ends_raw[i] += end_eig(i, comp);
  NumericVector end_points = scanpy_clip_scale(scanpy_smooth_connectivities(ends_raw, knn_idx));

  return List::create(
    _["root_cells"] = root_cells,
    _["end_points"] = end_points,
    _["n_root_regions"] = root_eig.ncol(),
    _["n_end_regions"] = end_eig.ncol()
  );
}


// [[Rcpp::export]]
List scanpy_pseudotime_cpp(
    NumericMatrix velocity_embedding,
    NumericMatrix embedding,
    IntegerMatrix knn_idx,
    NumericVector root_cells,
    NumericVector end_points,
    int n_neighbors_velo = 10)
{
  const int n_cells = embedding.nrow();
  const int n_dims = embedding.ncol();

  if (velocity_embedding.nrow() != n_cells || velocity_embedding.ncol() != n_dims)
    thisutils::log_message("velocity_embedding dimensions mismatch", "error");
  if (root_cells.size() != n_cells)
    thisutils::log_message("root_cells length must match n_cells", "error");
  if (end_points.size() != n_cells)
    thisutils::log_message("end_points length must match n_cells", "error");

  scop_util::TransitionTriplets T;
  scop_util::build_velocity_transition_sparse(
    velocity_embedding, embedding, knn_idx, n_neighbors_velo, T);

  int root = 0;
  double rv = root_cells[0];
  for (int i = 1; i < n_cells; ++i)
    if (root_cells[i] > rv) { rv = root_cells[i]; root = i; }
  int end = 0;
  double ev = end_points[0];
  for (int i = 1; i < n_cells; ++i)
    if (end_points[i] > ev) { ev = end_points[i]; end = i; }

  std::map<std::pair<int, int>, double> symmetric;
  for (std::size_t k = 0; k < T.vals.size(); ++k) {
    const int i = T.rows[k] - 1;
    const int j = T.cols[k] - 1;
    const double half = T.vals[k] / 2.0;
    symmetric[std::make_pair(i, j)] += half;
    symmetric[std::make_pair(j, i)] += half;
  }
  scop_util::TransitionTriplets D;
  D.n = n_cells;
  for (std::map<std::pair<int, int>, double>::const_iterator it = symmetric.begin();
       it != symmetric.end(); ++it) {
    D.rows.push_back(it->first.first + 1);
    D.cols.push_back(it->first.second + 1);
    D.vals.push_back(it->second);
  }

  List eig = scanpy_leading_eigenpairs_sym(D, 10);
  NumericVector evals_c = eig["values"];
  NumericMatrix evecs_c = eig["vectors"];

  std::vector<std::pair<double, int>> pairs;
  for (int i = 0; i < evals_c.size(); ++i)
    pairs.push_back({evals_c[i], i});
  std::sort(pairs.begin(), pairs.end(), std::greater<std::pair<double,int>>());

  const int k = std::min(std::min(10, n_cells), static_cast<int>(pairs.size()));
  NumericMatrix dc(n_cells, k);
  for (int comp = 0; comp < k; ++comp) {
    int idx = pairs[comp].second;
    for (int i = 0; i < n_cells; ++i)
      dc(i, comp) = evecs_c(i, idx);
  }

  auto dpt_from = [&](int source) {
    NumericVector pt(n_cells);
    for (int i = 0; i < n_cells; ++i) {
      double dist = 0.0;
      for (int d = 0; d < k; ++d)
        dist += (dc(i, d) - dc(source, d)) * (dc(i, d) - dc(source, d));
      pt[i] = std::sqrt(dist);
    }
    double pmin = pt[0], pmax = pt[0];
    for (int i = 1; i < n_cells; ++i) {
      if (pt[i] < pmin) pmin = pt[i];
      if (pt[i] > pmax) pmax = pt[i];
    }
    double range = pmax - pmin;
    if (range > 0)
      for (int i = 0; i < n_cells; ++i) pt[i] = (pt[i] - pmin) / range;
    return pt;
  };

  NumericVector pseudotime_root = dpt_from(root);
  NumericVector pseudotime_end_inverse = dpt_from(end);
  for (int i = 0; i < n_cells; ++i) pseudotime_end_inverse[i] = 1.0 - pseudotime_end_inverse[i];

  NumericVector pseudotime(n_cells);
  for (int i = 0; i < n_cells; ++i)
    pseudotime[i] = 0.5 * (pseudotime_root[i] + pseudotime_end_inverse[i]);

  double pmin = pseudotime[0], pmax = pseudotime[0];
  for (int i = 1; i < n_cells; ++i) {
    if (pseudotime[i] < pmin) pmin = pseudotime[i];
    if (pseudotime[i] > pmax) pmax = pseudotime[i];
  }
  double prange = pmax - pmin;
  if (prange > 0)
    for (int i = 0; i < n_cells; ++i) pseudotime[i] = (pseudotime[i] - pmin) / prange;

  return List::create(
    _["pseudotime"] = pseudotime,
    _["pseudotime_root"] = pseudotime_root,
    _["pseudotime_end_inverse"] = pseudotime_end_inverse,
    _["root_cell"] = root + 1,
    _["end_cell"] = end + 1,
    _["diffusion_components"] = dc
  );
}

// [[Rcpp::export]]
List scanpy_pseudotime_graph_cpp(
    IntegerVector graph_rows,
    IntegerVector graph_cols,
    NumericVector graph_vals,
    IntegerVector graph_neg_rows,
    IntegerVector graph_neg_cols,
    NumericVector graph_neg_vals,
    IntegerMatrix knn_idx,
    NumericVector root_cells,
    NumericVector end_points,
    int n_dcs = 10)
{
  const int n_cells = knn_idx.nrow();
  if (root_cells.size() != n_cells)
    thisutils::log_message("root_cells length must match number of cells", "error");
  if (end_points.size() != n_cells)
    thisutils::log_message("end_points length must match number of cells", "error");

  std::map<std::pair<int, int>, double> accumulated;
  for (int k = 0; k < graph_rows.size(); ++k) {
    int i = graph_rows[k], j = graph_cols[k];
    if (i >= 0 && i < n_cells && j >= 0 && j < n_cells) {
      accumulated[std::make_pair(i, j)] += graph_vals[k];
      accumulated[std::make_pair(j, i)] += graph_vals[k];
    }
  }
  for (int k = 0; k < graph_neg_rows.size(); ++k) {
    int i = graph_neg_rows[k], j = graph_neg_cols[k];
    if (i >= 0 && i < n_cells && j >= 0 && j < n_cells) {
      double value = std::abs(graph_neg_vals[k]);
      accumulated[std::make_pair(i, j)] += value;
      accumulated[std::make_pair(j, i)] += value;
    }
  }

  NumericVector q(n_cells);
  for (std::map<std::pair<int, int>, double>::const_iterator it = accumulated.begin();
       it != accumulated.end(); ++it) {
    q[it->first.second] += it->second;
  }
  for (int j = 0; j < n_cells; ++j) {
    if (q[j] <= 0.0 || !std::isfinite(q[j])) q[j] = 1.0;
  }

  NumericVector z(n_cells);
  std::vector<double> scaled_values(accumulated.size(), 0.0);
  std::vector<int> scaled_rows(accumulated.size(), 0);
  std::vector<int> scaled_cols(accumulated.size(), 0);
  int scaled_n = 0;
  for (std::map<std::pair<int, int>, double>::const_iterator it = accumulated.begin();
       it != accumulated.end(); ++it) {
    const int i = it->first.first;
    const int j = it->first.second;
    const double scaled = it->second / (q[i] * q[j]);
    z[j] += scaled;
    scaled_rows[scaled_n] = i;
    scaled_cols[scaled_n] = j;
    scaled_values[scaled_n] = scaled;
    ++scaled_n;
  }
  for (int j = 0; j < n_cells; ++j) {
    z[j] = (z[j] > 0.0 && std::isfinite(z[j])) ? std::sqrt(z[j]) : 1.0;
  }
  scop_util::TransitionTriplets D;
  D.n = n_cells;
  for (int k = 0; k < scaled_n; ++k) {
    const int i = scaled_rows[k];
    const int j = scaled_cols[k];
    if (scaled_values[k] == 0.0) continue;
    D.rows.push_back(i + 1);
    D.cols.push_back(j + 1);
    D.vals.push_back(scaled_values[k] / (z[i] * z[j]));
  }

  List eig = scanpy_leading_eigenpairs_sym(D, std::max(1, n_dcs));
  NumericVector evals_c = eig["values"];
  NumericMatrix evecs_c = eig["vectors"];

  std::vector<std::pair<double, int>> pairs;
  for (int i = 0; i < evals_c.size(); ++i)
    pairs.push_back({evals_c[i], i});
  std::sort(pairs.begin(), pairs.end(), std::greater<std::pair<double,int>>());

  const int k_use = std::min(
    std::min(std::max(1, n_dcs), n_cells),
    static_cast<int>(pairs.size())
  );
  NumericVector evals(k_use);
  NumericMatrix dc(n_cells, k_use);
  for (int comp = 0; comp < k_use; ++comp) {
    int idx = pairs[comp].second;
    evals[comp] = evals_c[idx];
    for (int i = 0; i < n_cells; ++i)
      dc(i, comp) = evecs_c(i, idx);
  }

  auto smoothed_argmax = [&](NumericVector score) {
    NumericVector smoothed = scanpy_smooth_connectivities(score, knn_idx);
    int best = 0;
    double best_val = smoothed[0];
    for (int i = 1; i < n_cells; ++i) {
      if (smoothed[i] > best_val) {
        best_val = smoothed[i];
        best = i;
      }
    }
    return best;
  };

  int root = smoothed_argmax(root_cells);
  int end = smoothed_argmax(end_points);
  auto has_informative_score = [&](NumericVector score) {
    double xmin = std::numeric_limits<double>::infinity();
    double xmax = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < n_cells; ++i) {
      if (!std::isfinite(score[i])) continue;
      if (score[i] < xmin) xmin = score[i];
      if (score[i] > xmax) xmax = score[i];
    }
    return std::isfinite(xmin) && std::isfinite(xmax) && xmax > 0.0 && (xmax - xmin) > 1e-12;
  };
  bool use_root = has_informative_score(root_cells);
  bool use_end = has_informative_score(end_points);

  auto dpt_from = [&](int source) {
    NumericVector pt(n_cells);
    for (int i = 0; i < n_cells; ++i) {
      double dist = 0.0;
      for (int d = 0; d < k_use; ++d) {
        double lambda = evals[d];
        double delta = dc(source, d) - dc(i, d);
        if (lambda < 0.9994) {
          double weight = lambda / (1.0 - lambda);
          dist += std::pow(weight * delta, 2.0);
        } else {
          dist += delta * delta;
        }
      }
      pt[i] = std::sqrt(std::max(0.0, dist));
    }
    double pmax = 0.0;
    for (int i = 0; i < n_cells; ++i)
      if (std::isfinite(pt[i]) && pt[i] > pmax) pmax = pt[i];
    if (pmax > 0.0)
      for (int i = 0; i < n_cells; ++i) pt[i] /= pmax;
    return pt;
  };

  NumericVector pseudotime_root = dpt_from(root);
  NumericVector pseudotime_end_inverse = dpt_from(end);
  for (int i = 0; i < n_cells; ++i)
    pseudotime_end_inverse[i] = 1.0 - pseudotime_end_inverse[i];

  NumericVector pseudotime(n_cells);
  for (int i = 0; i < n_cells; ++i) {
    if (use_root && use_end) {
      pseudotime[i] = 0.5 * (pseudotime_root[i] + pseudotime_end_inverse[i]);
    } else if (use_end) {
      pseudotime[i] = pseudotime_end_inverse[i];
    } else {
      pseudotime[i] = pseudotime_root[i];
    }
  }

  double pmin = std::numeric_limits<double>::infinity();
  double pmax = -std::numeric_limits<double>::infinity();
  for (int i = 0; i < n_cells; ++i) {
    if (!std::isfinite(pseudotime[i])) continue;
    if (pseudotime[i] < pmin) pmin = pseudotime[i];
    if (pseudotime[i] > pmax) pmax = pseudotime[i];
  }
  double prange = pmax - pmin;
  if (std::isfinite(prange) && prange > 0.0)
    for (int i = 0; i < n_cells; ++i) pseudotime[i] = (pseudotime[i] - pmin) / prange;

  return List::create(
    _["pseudotime"] = pseudotime,
    _["pseudotime_root"] = pseudotime_root,
    _["pseudotime_end_inverse"] = pseudotime_end_inverse,
    _["root_cell"] = root + 1,
    _["end_cell"] = end + 1,
    _["diffusion_components"] = dc,
    _["diffusion_eigenvalues"] = evals
  );
}
