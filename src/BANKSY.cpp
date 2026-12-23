#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include "coordinate_index.h"
#include "pca_internal.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace {

struct BanksySpatialNeighbors {
  int n_spots = 0;
  int k_geom = 0;
  int M_max = 0;
  // Flat row-major [i * k_geom + l]
  std::vector<int> nb_idx;
  std::vector<double> nb_w;
  // For m = 1..M_max: w_cos[(m-1) * n * k + i * k + l], w_sin[...]
  std::vector<double> w_cos;
  std::vector<double> w_sin;
  // Per-spot sum of w * cos(m * phi) and w * sin(m * phi) for m = 1..M_max: [(m-1)*n + i]
  std::vector<double> sum_w_cos;
  std::vector<double> sum_w_sin;

  void build(const double* xp, const double* yp, int n, int k, int m_max) {
    n_spots = n;
    k_geom = k;
    M_max = m_max;

    std::vector<double> coords(static_cast<std::size_t>(n) * 2);
    for (int i = 0; i < n; ++i) {
      if (!std::isfinite(xp[i]) || !std::isfinite(yp[i])) {
        thisutils::log_message("banksy_pca_cpp: spatial coordinates must be finite", "error");
      }
      coords[static_cast<std::size_t>(i) * 2] = xp[i];
      coords[static_cast<std::size_t>(i) * 2 + 1] = yp[i];
    }
    scop::CoordinateIndex<double> index(coords, 2, n);

    const std::size_t nk = static_cast<std::size_t>(n) * static_cast<std::size_t>(k);
    nb_idx.resize(nk);
    nb_w.resize(nk);
    if (m_max >= 1) {
      w_cos.resize(static_cast<std::size_t>(m_max) * nk);
      w_sin.resize(static_cast<std::size_t>(m_max) * nk);
      sum_w_cos.assign(static_cast<std::size_t>(m_max) * static_cast<std::size_t>(n), 0.0);
      sum_w_sin.assign(static_cast<std::size_t>(m_max) * static_cast<std::size_t>(n), 0.0);
    }

    struct Cand {
      double d2;
      int id;
    };
    auto worse = [](const Cand& a, const Cand& b) {
      if (a.d2 != b.d2) return a.d2 < b.d2;
      return a.id < b.id;
    };
    auto better = [](const Cand& a, const Cand& b) {
      if (a.d2 != b.d2) return a.d2 < b.d2;
      return a.id < b.id;
    };

    std::vector<Cand> heap;
    heap.reserve(static_cast<std::size_t>(k) + 1);
    std::vector<double> dists(static_cast<std::size_t>(k));
    const double two_pi = 2.0 * M_PI;

    for (int i = 0; i < n; ++i) {
      heap.clear();
      const double qx = xp[i];
      const double qy = yp[i];
      const double q[2] = {qx, qy};
      double lim = R_PosInf;
      const auto limit = [&]() -> double {
        return std::isfinite(lim) ? (lim * (1.0 + 1e-12) + 1e-30) : lim;
      };
      const auto inspect = [&](int j) {
        if (j == i) return;
        const double dx = qx - xp[j];
        const double dy = qy - yp[j];
        const double d2 = dx * dx + dy * dy;
        if (static_cast<int>(heap.size()) < k) {
          heap.push_back(Cand{d2, j});
          std::push_heap(heap.begin(), heap.end(), worse);
          if (static_cast<int>(heap.size()) == k) {
            lim = heap.front().d2;
          }
        } else if (d2 < heap.front().d2 ||
                   (d2 == heap.front().d2 && j < heap.front().id)) {
          std::pop_heap(heap.begin(), heap.end(), worse);
          heap.back() = Cand{d2, j};
          std::push_heap(heap.begin(), heap.end(), worse);
          lim = heap.front().d2;
        }
      };
      index.search(q, limit, inspect);
      if (static_cast<int>(heap.size()) < k) {
        thisutils::log_message("banksy_pca_cpp: insufficient spatial neighbors", "error");
      }
      std::sort(heap.begin(), heap.end(), better);

      for (int l = 0; l < k; ++l) {
        dists[l] = std::sqrt(std::max(0.0, heap[l].d2));
      }
      double med = (k % 2 == 1)
        ? dists[k / 2]
        : 0.5 * (dists[k / 2 - 1] + dists[k / 2]);
      const double med2 = med * med;
      const std::size_t base = static_cast<std::size_t>(i) * static_cast<std::size_t>(k);

      if (med2 > 0.0 && std::isfinite(med2)) {
        const double inv_med2 = 1.0 / med2;
        double wsum = 0.0;
        for (int l = 0; l < k; ++l) {
          const double w = std::exp(-heap[l].d2 * inv_med2);
          nb_idx[base + l] = heap[l].id;
          nb_w[base + l] = w;
          wsum += w;
        }
        if (wsum > 0.0 && std::isfinite(wsum)) {
          const double inv_wsum = 1.0 / wsum;
          for (int l = 0; l < k; ++l) {
            nb_w[base + l] *= inv_wsum;
          }
        } else {
          const double unif = 1.0 / static_cast<double>(k);
          for (int l = 0; l < k; ++l) nb_w[base + l] = unif;
        }
      } else {
        // Degenerate zero-median neighborhood: assign weight only to zero-distance neighbors
        // (matching lim_{med->0} exp(-d^2/med^2) = 1_{d==0}).
        int n_zero_d = 0;
        for (int l = 0; l < k; ++l) {
          nb_idx[base + l] = heap[l].id;
          if (heap[l].d2 == 0.0) ++n_zero_d;
        }
        const double w_zero = (n_zero_d > 0) ? (1.0 / static_cast<double>(n_zero_d))
                                             : (1.0 / static_cast<double>(k));
        for (int l = 0; l < k; ++l) {
          nb_w[base + l] = (n_zero_d > 0) ? ((heap[l].d2 == 0.0) ? w_zero : 0.0) : w_zero;
        }
      }

      if (m_max >= 1) {
        for (int l = 0; l < k; ++l) {
          const int nb = nb_idx[base + l];
          double phi = std::atan2(yp[nb] - qy, xp[nb] - qx);
          if (phi < 0.0) phi += two_pi;
          const double w = nb_w[base + l];
          for (int m = 1; m <= m_max; ++m) {
            const double ang = static_cast<double>(m) * phi;
            const double wc = w * std::cos(ang);
            const double ws = w * std::sin(ang);
            const std::size_t m_off = static_cast<std::size_t>(m - 1) * nk + base + l;
            w_cos[m_off] = wc;
            w_sin[m_off] = ws;
            sum_w_cos[static_cast<std::size_t>(m - 1) * n + i] += wc;
            sum_w_sin[static_cast<std::size_t>(m - 1) * n + i] += ws;
          }
        }
      }
    }
  }
};

// Reusable per-spot scratch buffers for sparse O(nnz) harmonic evaluation.
struct HarmonicScratch {
  int n_genes = 0;
  int M_max = 0;
  int stamp = 0;
  std::vector<int> mark;
  std::vector<int> touched;
  std::vector<double> h0;
  std::vector<double> sum_x;
  std::vector<double> re;
  std::vector<double> im;

  void init(int g, int m_max) {
    n_genes = g;
    M_max = m_max;
    stamp = 0;
    mark.assign(g, 0);
    touched.reserve(std::min(g, 4096));
    h0.assign(g, 0.0);
    if (m_max >= 1) {
      sum_x.assign(g, 0.0);
      re.assign(static_cast<std::size_t>(m_max) * g, 0.0);
      im.assign(static_cast<std::size_t>(m_max) * g, 0.0);
    }
  }

  inline void evaluate_spot(
      int spot,
      const int* p,
      const int* row_i,
      const double* val_x,
      const BanksySpatialNeighbors& sn) {
    if (stamp == std::numeric_limits<int>::max() - 1) {
      std::fill(mark.begin(), mark.end(), 0);
      stamp = 0;
    }
    ++stamp;
    touched.clear();

    const int k = sn.k_geom;
    const std::size_t nk = static_cast<std::size_t>(sn.n_spots) * static_cast<std::size_t>(k);
    const std::size_t base = static_cast<std::size_t>(spot) * static_cast<std::size_t>(k);

    for (int l = 0; l < k; ++l) {
      const int nb = sn.nb_idx[base + l];
      const double w = sn.nb_w[base + l];
      const int c0 = p[nb];
      const int c1 = p[nb + 1];
      if (M_max == 0) {
        for (int idx = c0; idx < c1; ++idx) {
          const int g = row_i[idx];
          const double v = val_x[idx];
          if (mark[g] != stamp) {
            mark[g] = stamp;
            touched.push_back(g);
            h0[g] = w * v;
          } else {
            h0[g] += w * v;
          }
        }
      } else {
        for (int idx = c0; idx < c1; ++idx) {
          const int g = row_i[idx];
          const double v = val_x[idx];
          if (mark[g] != stamp) {
            mark[g] = stamp;
            touched.push_back(g);
            h0[g] = w * v;
            sum_x[g] = v;
            for (int m = 1; m <= M_max; ++m) {
              const std::size_t w_off = static_cast<std::size_t>(m - 1) * nk + base + l;
              const std::size_t g_off = static_cast<std::size_t>(m - 1) * n_genes + g;
              re[g_off] = sn.w_cos[w_off] * v;
              im[g_off] = sn.w_sin[w_off] * v;
            }
          } else {
            h0[g] += w * v;
            sum_x[g] += v;
            for (int m = 1; m <= M_max; ++m) {
              const std::size_t w_off = static_cast<std::size_t>(m - 1) * nk + base + l;
              const std::size_t g_off = static_cast<std::size_t>(m - 1) * n_genes + g;
              re[g_off] += sn.w_cos[w_off] * v;
              im[g_off] += sn.w_sin[w_off] * v;
            }
          }
        }
      }
    }
  }
};

// Cancellation-free online Welford update for a sparse nonzero entry.
inline void welford_push(std::size_t pos, double v,
                         std::vector<int>& cnt,
                         std::vector<double>& mean,
                         std::vector<double>& m2) {
  const int q = ++cnt[pos];
  const double delta = v - mean[pos];
  mean[pos] += delta / static_cast<double>(q);
  const double delta2 = v - mean[pos];
  m2[pos] += delta * delta2;
}

}  // namespace

// Sparse chunked BANKSY PCA matching Banksy::computeBanksy(kNN_median) +
// Banksy::runBanksyPCA(scale = TRUE) using cancellation-free Welford variance
// and RAII BLAS/OpenMP thread restoration.
// [[Rcpp::export]]
Rcpp::List banksy_pca_cpp(
    const Rcpp::S4& expr_s4,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& y,
    int k_geom,
    int M_max,
    double lambda,
    int npcs,
    Rcpp::Nullable<Rcpp::IntegerVector> group_opt = R_NilValue,
    int n_threads = 1) {
  if (!expr_s4.is("dgCMatrix")) {
    thisutils::log_message("banksy_pca_cpp: expr must be a dgCMatrix", "error");
  }
  const Rcpp::IntegerVector dim = expr_s4.slot("Dim");
  const int n_genes = dim[0];
  const int n_spots = dim[1];
  if (n_genes < 1 || n_spots < 3 || x.size() != n_spots || y.size() != n_spots) {
    thisutils::log_message("banksy_pca_cpp: invalid dimensions", "error");
  }
  if (k_geom < 1 || k_geom >= n_spots) {
    thisutils::log_message("banksy_pca_cpp: k_geom must be in [1, n_spots - 1]", "error");
  }
  if (M_max < 0 || M_max > 4) {
    thisutils::log_message("banksy_pca_cpp: M_max must be in [0, 4]", "error");
  }
  if (!std::isfinite(lambda) || lambda < 0.0 || lambda > 1.0) {
    thisutils::log_message("banksy_pca_cpp: lambda must be in [0, 1]", "error");
  }
  if (npcs < 1 || npcs >= n_spots) {
    thisutils::log_message("banksy_pca_cpp: invalid npcs", "error");
  }

  const Rcpp::IntegerVector p_vec = expr_s4.slot("p");
  const Rcpp::IntegerVector i_vec = expr_s4.slot("i");
  const Rcpp::NumericVector x_vec = expr_s4.slot("x");
  if (p_vec.size() != n_spots + 1 || i_vec.size() != x_vec.size() ||
      p_vec[0] != 0 || p_vec[n_spots] != i_vec.size()) {
    thisutils::log_message("banksy_pca_cpp: malformed dgCMatrix slots", "error");
  }
  const int* p = INTEGER(p_vec);
  for (int col = 0; col < n_spots; ++col) {
    if (p[col] > p[col + 1]) {
      thisutils::log_message("banksy_pca_cpp: non-monotonic CSC column pointers", "error");
    }
  }
  const int* row_i = INTEGER(i_vec);
  const double* val_x = REAL(x_vec);
  const R_xlen_t nnz_total = x_vec.size();
  for (R_xlen_t idx = 0; idx < nnz_total; ++idx) {
    if (row_i[idx] < 0 || row_i[idx] >= n_genes || !std::isfinite(val_x[idx])) {
      thisutils::log_message("banksy_pca_cpp: invalid or non-finite expression entry", "error");
    }
  }

  // Groups (1-based contiguous 0..n_groups-1)
  int n_groups = 1;
  std::vector<int> group_id(static_cast<std::size_t>(n_spots), 0);
  std::vector<int> group_counts(1, n_spots);
  if (group_opt.isNotNull()) {
    Rcpp::IntegerVector gv(group_opt);
    if (gv.size() != n_spots) {
      thisutils::log_message("banksy_pca_cpp: group length mismatch", "error");
    }
    int max_g = 0;
    for (int s = 0; s < n_spots; ++s) {
      const int g = gv[s];
      if (g == NA_INTEGER || g < 1) {
        thisutils::log_message("banksy_pca_cpp: invalid group code", "error");
      }
      group_id[s] = g - 1;
      if (g > max_g) max_g = g;
    }
    n_groups = max_g;
    group_counts.assign(static_cast<std::size_t>(n_groups), 0);
    for (int s = 0; s < n_spots; ++s) {
      ++group_counts[group_id[s]];
    }
    for (int g = 0; g < n_groups; ++g) {
      if (group_counts[g] < 2) {
        thisutils::log_message("banksy_pca_cpp: each group must contain at least 2 spots", "error");
      }
    }
  }

  // Step 1: 2D KD-tree spatial kNN + median Gaussian weights + azimuthal angles
  BanksySpatialNeighbors sn;
  sn.build(REAL(x), REAL(y), n_spots, k_geom, M_max);

  const int n_blocks = M_max + 2;  // 0 = raw X, 1 = H0, 2.. = H1..HM
  const std::size_t total_rows = static_cast<std::size_t>(n_blocks) * static_cast<std::size_t>(n_genes);
  if (total_rows > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    thisutils::log_message("banksy_pca_cpp: feature count exceeds 32-bit BLAS limit", "error");
  }
  const std::size_t stat_size = static_cast<std::size_t>(n_groups) * total_rows;

  // Compute exact lambdas: Banksy:::getLambdas(lambda, n_harmonics = M_max + 1)
  const int n_harm = M_max + 1;
  std::vector<double> block_scale(n_blocks, 0.0);
  {
    double denom = 0.0;
    std::vector<double> w(n_harm);
    for (int h = 0; h < n_harm; ++h) {
      w[h] = std::pow(2.0, -static_cast<double>(h));
      denom += w[h];
    }
    double sum_w = 0.0;
    for (int h = 0; h < n_harm; ++h) {
      w[h] = lambda * (w[h] / denom);
      sum_w += w[h];
      block_scale[h + 1] = std::sqrt(std::max(0.0, w[h]));
    }
    block_scale[0] = std::sqrt(std::max(0.0, 1.0 - sum_w));
  }

  // Step 2: Pass 1 - cancellation-free sparse Welford online moments
  std::vector<int> nz_cnt(stat_size, 0);
  std::vector<double> nz_mean(stat_size, 0.0);
  std::vector<double> nz_m2(stat_size, 0.0);

  // Block 0: raw expression X
  for (int s = 0; s < n_spots; ++s) {
    const std::size_t g_base = static_cast<std::size_t>(group_id[s]) * total_rows;
    const int c0 = p[s];
    const int c1 = p[s + 1];
    for (int idx = c0; idx < c1; ++idx) {
      welford_push(g_base + static_cast<std::size_t>(row_i[idx]), val_x[idx], nz_cnt, nz_mean, nz_m2);
    }
  }

  // Blocks 1..M_max+1: harmonics H0..HM
  HarmonicScratch scratch;
  scratch.init(n_genes, M_max);
  const double inv_k = 1.0 / static_cast<double>(k_geom);

  for (int s = 0; s < n_spots; ++s) {
    scratch.evaluate_spot(s, p, row_i, val_x, sn);
    const std::size_t g_base = static_cast<std::size_t>(group_id[s]) * total_rows;
    for (int gene : scratch.touched) {
      const double v0 = std::fabs(scratch.h0[gene]);
      welford_push(g_base + static_cast<std::size_t>(n_genes) + gene, v0, nz_cnt, nz_mean, nz_m2);

      if (M_max >= 1) {
        const double mu_nb = scratch.sum_x[gene] * inv_k;
        for (int m = 1; m <= M_max; ++m) {
          const std::size_t g_off = static_cast<std::size_t>(m - 1) * n_genes + gene;
          const std::size_t s_off = static_cast<std::size_t>(m - 1) * n_spots + s;
          const double r = scratch.re[g_off] - mu_nb * sn.sum_w_cos[s_off];
          const double im = scratch.im[g_off] - mu_nb * sn.sum_w_sin[s_off];
          const double vm = std::hypot(r, im);
          welford_push(g_base + static_cast<std::size_t>(m + 1) * n_genes + gene, vm, nz_cnt, nz_mean, nz_m2);
        }
      }
    }
  }

  // Merge implicit zeros with exact Chan/Welford parallel variance formula:
  //   mu = nz_mean * (q / n_g)
  //   rss = nz_m2 + nz_mean^2 * q * ((n_g - q) / n_g)
  std::vector<double> mean_val(stat_size, 0.0);
  std::vector<double> inv_sd_val(stat_size, 0.0);
  std::vector<unsigned char> row_active(total_rows, 0);

  for (int grp = 0; grp < n_groups; ++grp) {
    const int ng = group_counts[grp];
    const double ng_d = static_cast<double>(ng);
    const double denom = static_cast<double>(ng - 1);
    const std::size_t g_base = static_cast<std::size_t>(grp) * total_rows;
    for (std::size_t r = 0; r < total_rows; ++r) {
      const std::size_t pos = g_base + r;
      const int q = nz_cnt[pos];
      if (q <= 0) continue;
      const double q_d = static_cast<double>(q);
      const double z_d = static_cast<double>(ng - q);
      const double m_nz = nz_mean[pos];
      const double mu = m_nz * (q_d / ng_d);
      mean_val[pos] = mu;
      const double rss = nz_m2[pos] + m_nz * m_nz * q_d * (z_d / ng_d);
      const double scale_ref = std::max(1.0, m_nz * m_nz * q_d);
      if (rss > 1e-24 * scale_ref && std::isfinite(rss)) {
        const double sd = std::sqrt(rss / denom);
        if (sd > 0.0 && std::isfinite(sd)) {
          inv_sd_val[pos] = 1.0 / sd;
          row_active[r] = 1;
        }
      }
    }
  }
  // Free Pass-1 scratch immediately before Gram allocation
  std::vector<int>().swap(nz_cnt);
  std::vector<double>().swap(nz_mean);
  std::vector<double>().swap(nz_m2);

  // Map active rows -> compact 0..P-1 (dropping zero-sd rows just like runBanksyPCA)
  std::vector<int> row_to_active(total_rows, -1);
  std::size_t n_active_sz = 0;
  for (int b = 0; b < n_blocks; ++b) {
    if (block_scale[b] == 0.0) continue;
    for (int g = 0; g < n_genes; ++g) {
      const std::size_t r = static_cast<std::size_t>(b) * n_genes + g;
      if (row_active[r]) {
        row_to_active[r] = static_cast<int>(n_active_sz++);
      }
    }
  }
  if (n_active_sz < 1 || n_active_sz > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    thisutils::log_message("banksy_pca_cpp: invalid number of active features", "error");
  }
  const int n_active = static_cast<int>(n_active_sz);
  const int keep = std::min(npcs, std::min(n_active, n_spots - 1));
  if (keep < 1) {
    thisutils::log_message("banksy_pca_cpp: insufficient rank for requested npcs", "error");
  }

  std::vector<int> active_block(n_active);
  std::vector<int> active_gene(n_active);
  for (int b = 0; b < n_blocks; ++b) {
    for (int g = 0; g < n_genes; ++g) {
      const int a = row_to_active[static_cast<std::size_t>(b) * n_genes + g];
      if (a >= 0) {
        active_block[a] = b;
        active_gene[a] = g;
      }
    }
  }
  std::vector<double> zero_contrib(static_cast<std::size_t>(n_groups) * n_active, 0.0);
  std::vector<double> slope_val(static_cast<std::size_t>(n_groups) * n_active, 0.0);
  for (int grp = 0; grp < n_groups; ++grp) {
    const std::size_t g_base = static_cast<std::size_t>(grp) * total_rows;
    const std::size_t a_base = static_cast<std::size_t>(grp) * n_active;
    for (int a = 0; a < n_active; ++a) {
      const std::size_t r = static_cast<std::size_t>(active_block[a]) * n_genes + active_gene[a];
      const double sc = inv_sd_val[g_base + r] * block_scale[active_block[a]];
      slope_val[a_base + a] = sc;
      zero_contrib[a_base + a] = -mean_val[g_base + r] * sc;
    }
  }
  std::vector<double>().swap(mean_val);
  std::vector<double>().swap(inv_sd_val);

  auto fill_block = [&](int s0, int s1, arma::mat& J_block) {
    const int B = s1 - s0;
    J_block.set_size(n_active, B);
    for (int col = 0; col < B; ++col) {
      const int s = s0 + col;
      const int grp = group_id[s];
      const double* zc = zero_contrib.data() + static_cast<std::size_t>(grp) * n_active;
      const double* sl = slope_val.data() + static_cast<std::size_t>(grp) * n_active;
      double* dst = J_block.colptr(col);
      std::copy(zc, zc + n_active, dst);

      if (block_scale[0] > 0.0) {
        const int c0 = p[s];
        const int c1 = p[s + 1];
        for (int idx = c0; idx < c1; ++idx) {
          const int a = row_to_active[static_cast<std::size_t>(row_i[idx])];
          if (a >= 0) {
            dst[a] += val_x[idx] * sl[a];
          }
        }
      }

      scratch.evaluate_spot(s, p, row_i, val_x, sn);
      for (int gene : scratch.touched) {
        const int a0 = row_to_active[static_cast<std::size_t>(n_genes) + gene];
        if (a0 >= 0) {
          dst[a0] += std::fabs(scratch.h0[gene]) * sl[a0];
        }
        if (M_max >= 1) {
          const double mu_nb = scratch.sum_x[gene] * inv_k;
          for (int m = 1; m <= M_max; ++m) {
            const int am = row_to_active[static_cast<std::size_t>(m + 1) * n_genes + gene];
            if (am >= 0) {
              const std::size_t g_off = static_cast<std::size_t>(m - 1) * n_genes + gene;
              const std::size_t s_off = static_cast<std::size_t>(m - 1) * n_spots + s;
              const double r = scratch.re[g_off] - mu_nb * sn.sum_w_cos[s_off];
              const double im = scratch.im[g_off] - mu_nb * sn.sum_w_sin[s_off];
              dst[am] += std::hypot(r, im) * sl[am];
            }
          }
        }
      }
    }
  };

  // Exception-safe RAII BLAS/OpenMP thread guard
  scop::PcaBlasThreadGuard blas_guard(n_threads);

  arma::vec eigvals;
  arma::mat loadings;
  arma::mat embeddings;

  // When P is large (> 1500) and J fits in <= 800 MB, matrix-free Spectra + cblas_dgemv
  // avoids O(P^2 N) Gram formation (~20-25x fewer FLOPs on Visium 2000 HVGs x 9.2k spots!).
  const std::size_t total_entries =
    static_cast<std::size_t>(n_active) * static_cast<std::size_t>(n_spots);
  bool solved_matfree = false;
  if (n_active > 1500 && total_entries <= 100000000ULL) {
    arma::mat J_full;
    fill_block(0, n_spots, J_full);
    arma::vec global_mu(n_active, arma::fill::zeros);
    for (int col = 0; col < n_spots; ++col) {
      const double* cp = J_full.colptr(col);
      for (int a = 0; a < n_active; ++a) {
        global_mu[a] += cp[a];
      }
    }
    global_mu /= static_cast<double>(n_spots);
    for (int col = 0; col < n_spots; ++col) {
      double* cp = J_full.colptr(col);
      for (int a = 0; a < n_active; ++a) {
        cp[a] -= global_mu[a];
      }
    }
    if (scop::pca_solve_matfree_top(J_full, keep, eigvals, loadings)) {
      if (!scop::pca_cblas_project(J_full, loadings, embeddings)) {
        embeddings = J_full.t() * loadings;
      }
      solved_matfree = true;
    }
  }

  if (!solved_matfree) {
    const int block_size = std::min(n_spots, std::max(512, 8000000 / std::max(1, n_active)));
    arma::mat gram(n_active, n_active, arma::fill::zeros);
    arma::mat J_block;
    std::vector<double> global_row_sum(n_active, 0.0);

    // Step 3: Pass 2 - accumulate Gram matrix G = J * J^T in chunks
    for (int s0 = 0; s0 < n_spots; ) {
      const int s1 = s0 + std::min(block_size, n_spots - s0);
      fill_block(s0, s1, J_block);
      const int B = s1 - s0;
      for (int col = 0; col < B; ++col) {
        const double* cp = J_block.colptr(col);
        for (int a = 0; a < n_active; ++a) {
          global_row_sum[a] += cp[a];
        }
      }
      if (!scop::pca_cblas_dsyrk_accumulate(J_block, gram, true)) {
        gram += J_block * J_block.t();
      }
      s0 = s1;
    }
    const double inv_n = 1.0 / static_cast<double>(n_spots);
    arma::vec global_mu(n_active);
    for (int a = 0; a < n_active; ++a) {
      global_mu[a] = global_row_sum[a] * inv_n;
    }
    for (int c = 0; c < n_active; ++c) {
      const double mc = global_mu[c] * static_cast<double>(n_spots);
      for (int r = c; r < n_active; ++r) {
        const double v = gram(r, c) - global_mu[r] * mc;
        gram(r, c) = v;
        gram(c, r) = v;
      }
    }

    // Step 4: Top-k eigenpairs of symmetric Gram matrix
    scop::pca_solve_symmetric_top(gram, keep, eigvals, loadings);

    // Step 5: Pass 3 - project embeddings = (J - global_mu)^T * loadings in chunks
    embeddings.set_size(n_spots, keep);
    arma::vec mu_proj = loadings.t() * global_mu;
    arma::mat emb_block;
    for (int s0 = 0; s0 < n_spots; ) {
      const int s1 = s0 + std::min(block_size, n_spots - s0);
      fill_block(s0, s1, J_block);
      if (!scop::pca_cblas_project(J_block, loadings, emb_block)) {
        emb_block = J_block.t() * loadings;
      }
      const int B = s1 - s0;
      for (int j = 0; j < keep; ++j) {
        const double shift = mu_proj[j];
        double* dst = embeddings.colptr(j) + s0;
        const double* src = emb_block.colptr(j);
        for (int b = 0; b < B; ++b) {
          dst[b] = src[b] - shift;
        }
      }
      s0 = s1;
    }
  }

  arma::vec singular = arma::sqrt(arma::clamp(eigvals, 0.0, arma::datum::inf));
  arma::vec sdev = singular / std::sqrt(static_cast<double>(std::max(1, n_spots - 1)));

  return Rcpp::List::create(
    Rcpp::_["embeddings"] = embeddings,
    Rcpp::_["sdev"] = sdev,
    Rcpp::_["eigvals"] = eigvals,
    Rcpp::_["n_active_features"] = n_active
  );
}

// Fast BANKSY sNN graph builder matching Banksy:::getGraph(x, k):
// shared = |(i U knn(i)) cap (j U knn(j))|; keep rank <= min_rank || shared >= min_shared;
// weight = 1 / (1 + dist).
// [[Rcpp::export]]
Rcpp::List banksy_snn_edges_cpp(
    const Rcpp::IntegerMatrix& knn_idx,
    const Rcpp::NumericMatrix& knn_dist,
    int min_rank = 3,
    int min_shared = 5) {
  const int n = knn_idx.nrow();
  const int k = knn_idx.ncol();
  if (n < 2 || k < 1 || knn_dist.nrow() != n || knn_dist.ncol() != k) {
    thisutils::log_message("banksy_snn_edges_cpp: invalid dimensions", "error");
  }
  const int* idx_p = INTEGER(knn_idx);
  const double* dist_p = REAL(knn_dist);

  // Copy row-major 0-based neighbor table with strict bounds/NA/finite validation
  std::vector<int> nb(static_cast<std::size_t>(n) * k, -1);
  std::vector<double> nd(static_cast<std::size_t>(n) * k, 0.0);
  for (int r = 0; r < k; ++r) {
    for (int i = 0; i < n; ++i) {
      const int raw = idx_p[i + static_cast<std::size_t>(r) * n];
      const double d = dist_p[i + static_cast<std::size_t>(r) * n];
      if (raw != NA_INTEGER && raw >= 1 && raw <= n && raw - 1 != i &&
          std::isfinite(d) && d >= 0.0) {
        nb[static_cast<std::size_t>(i) * k + r] = raw - 1;
        nd[static_cast<std::size_t>(i) * k + r] = d;
      }
    }
  }

  std::vector<int> seen(n, -1);
  std::vector<int> dup_mark(n, -1);
  std::vector<int> j_seen(n, 0);
  int j_stamp = 0;
  struct NbScore {
    int to;
    int shared;
    int orig_pos;
    double dist;
  };
  std::vector<NbScore> row_scores(k);

  std::vector<int> out_from;
  std::vector<int> out_to;
  std::vector<double> out_w;
  out_from.reserve(static_cast<std::size_t>(n) * std::min(k, 16));
  out_to.reserve(static_cast<std::size_t>(n) * std::min(k, 16));
  out_w.reserve(static_cast<std::size_t>(n) * std::min(k, 16));

  for (int i = 0; i < n; ++i) {
    const int* row_i = nb.data() + static_cast<std::size_t>(i) * k;
    const double* dist_i = nd.data() + static_cast<std::size_t>(i) * k;
    seen[i] = i;
    for (int r = 0; r < k; ++r) {
      const int u = row_i[r];
      if (u >= 0 && u != i) {
        seen[u] = i;
      }
    }
    int valid_cnt = 0;
    for (int r = 0; r < k; ++r) {
      const int j = row_i[r];
      if (j < 0 || j == i || dup_mark[j] == i) continue;
      dup_mark[j] = i;
      if (j_stamp == std::numeric_limits<int>::max() - 1) {
        std::fill(j_seen.begin(), j_seen.end(), 0);
        j_stamp = 0;
      }
      ++j_stamp;
      j_seen[j] = j_stamp;
      // Count |(i U knn(i)) cap (j U knn(j))|, deduplicating j's neighbor list
      int sh = (seen[j] == i) ? 1 : 0;
      const int* row_j = nb.data() + static_cast<std::size_t>(j) * k;
      for (int t = 0; t < k; ++t) {
        const int w = row_j[t];
        if (w >= 0 && j_seen[w] != j_stamp) {
          j_seen[w] = j_stamp;
          if (seen[w] == i) {
            ++sh;
          }
        }
      }
      row_scores[valid_cnt++] = NbScore{j, sh, r, dist_i[r]};
    }
    std::sort(row_scores.begin(), row_scores.begin() + valid_cnt,
              [](const NbScore& a, const NbScore& b) {
                if (a.shared != b.shared) return a.shared > b.shared;
                return a.orig_pos < b.orig_pos;
              });
    for (int rk = 0; rk < valid_cnt; ++rk) {
      if (rk < min_rank || row_scores[rk].shared >= min_shared) {
        out_from.push_back(i + 1);
        out_to.push_back(row_scores[rk].to + 1);
        out_w.push_back(1.0 / (1.0 + row_scores[rk].dist));
      }
    }
  }

  return Rcpp::List::create(
    Rcpp::_["from"] = Rcpp::wrap(out_from),
    Rcpp::_["to"] = Rcpp::wrap(out_to),
    Rcpp::_["weight"] = Rcpp::wrap(out_w)
  );
}
