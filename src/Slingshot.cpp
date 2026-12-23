#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif
#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>
#include "dynload.h"
#include "thread_utils.h"

#if !defined(__FAST_MATH__)
#define SCOP_SLING_EXACT_PROJECT
#endif

using namespace Rcpp;

#ifdef SCOP_SLING_EXACT_PROJECT
typedef void (*matrix_multiply_f64)(int, int, int, int, int, int, double,
                                    const double*, int, const double*, int,
                                    double, double*, int);

static matrix_multiply_f64 slingshot_runtime_dgemm() {
  static matrix_multiply_f64 fn = NULL;
  static bool loaded = false;
  if (!loaded) {
    loaded = true;
    void* self = open_dynamic_library(NULL);
    if (self != NULL) {
      fn = reinterpret_cast<matrix_multiply_f64>(find_dynamic_symbol(self, "cblas_dgemm"));
    }
    const char* candidates[] = {
      "/System/Library/Frameworks/Accelerate.framework/Accelerate",
      "libopenblas.so.0", "libopenblas.so", "libmkl_rt.so",
      "libblis.so.4", "libblis.so.3", "libblis.so",
      "libblas.so.3", "libblas.so",
      "Rblas.dll", "libopenblas.dll", "openblas.dll", "mkl_rt.dll", NULL
    };
    for (int i = 0; fn == NULL && candidates[i] != NULL; ++i) {
      void* handle = open_dynamic_library(candidates[i]);
      if (handle != NULL) {
        fn = reinterpret_cast<matrix_multiply_f64>(find_dynamic_symbol(handle, "cblas_dgemm"));
      }
    }
  }
  return fn;
}

struct CurveSegment {
  double x, y, dx, dy, length;
  int index;
};
struct CurveBox {
  double lx, ly, hx, hy;
  int from, to, next;
};
struct CurveBoxND {
  int from, to, next;
};

static inline bool curve_point_finite(double x) {
  return std::isfinite(x) && std::abs(x) <= 1e100;
}

static inline double box_distance(double x, double lo, double hi) {
  return x < lo ? lo - x : (x > hi ? x - hi : 0.0);
}

static SEXP slingshot_project_nd_impl(
  const NumericMatrix& x,
  const NumericMatrix& curve,
  double stretch
) {
  const int n = x.nrow();
  const int npoints = curve.nrow();
  const int d = x.ncol();
  const int nseg = npoints - 1;
  const int stride = 8;

  std::vector<double> coords(static_cast<std::size_t>(npoints) * d);
  for (int k = 0; k < d; ++k) {
    const double* col = curve.begin() + static_cast<std::size_t>(k) * npoints;
    for (int i = 0; i < npoints; ++i) {
      coords[static_cast<std::size_t>(i) * d + k] = col[i];
    }
  }
  if (stretch > 0.0) {
    double* c0 = coords.data();
    const double* c1 = coords.data() + d;
    double* cn = coords.data() + static_cast<std::size_t>(nseg) * d;
    const double* cnm1 = coords.data() + static_cast<std::size_t>(nseg - 1) * d;
    for (int k = 0; k < d; ++k) {
      c0[k] += stretch * (c0[k] - c1[k]);
      cn[k] += stretch * (cn[k] - cnm1[k]);
    }
  }

  std::vector<double> seg_a;
  std::vector<double> seg_d;
  std::vector<double> seg_len;
  std::vector<double> seg_inv_len;
  std::vector<int> seg_idx;
  seg_a.reserve(static_cast<std::size_t>(nseg) * d);
  seg_d.reserve(static_cast<std::size_t>(nseg) * d);
  seg_len.reserve(nseg);
  seg_inv_len.reserve(nseg);
  seg_idx.reserve(nseg);

  std::vector<double> tmp_d(d);
  for (int j = 0; j < nseg; ++j) {
    const double* a = coords.data() + static_cast<std::size_t>(j) * d;
    const double* b = a + d;
    double len = 0.0;
    bool all_zero = true;
    for (int k = 0; k < d; ++k) {
      const double dk = b[k] - a[k];
      tmp_d[k] = dk;
      len += dk * dk;
      if (dk != 0.0) all_zero = false;
    }
    if (len > 0.0) {
      seg_a.insert(seg_a.end(), a, a + d);
      seg_d.insert(seg_d.end(), tmp_d.begin(), tmp_d.end());
      seg_len.push_back(len);
      seg_inv_len.push_back(1.0 / len);
      seg_idx.push_back(j);
    } else if (!all_zero) {
      return R_NilValue;
    }
  }
  if (seg_idx.empty()) return R_NilValue;

  const int nvalid = static_cast<int>(seg_idx.size());
  NumericMatrix projected(no_init_matrix(n, d));
  NumericVector residual(no_init(n)), parameter(no_init(n));
  std::vector<std::pair<int, double>> sort_keys(n);
  const double* x_ptr = x.begin();
  double* out_ptr = projected.begin();
  const double* seg_a_ptr = seg_a.data();
  const double* seg_d_ptr = seg_d.data();
  const double* seg_len_ptr = seg_len.data();
  const double* seg_inv_len_ptr = seg_inv_len.data();
  const int* seg_idx_ptr = seg_idx.data();

  // Pack x in L1-friendly row-major blocks of 256 cells
  const int block_n = 256;
  std::vector<double> x_block(static_cast<std::size_t>(block_n) * d);

  // Fast path: L2-tiled single-threaded BLAS dgemm Gram projection when npoints <= 1024.
  // Scores every segment in O(1) without a d-loop, then verifies near-best candidates
  // with the exact princurve residual for 0-ULP parity.
  matrix_multiply_f64 dgemm = (npoints <= 1024) ? slingshot_runtime_dgemm() : NULL;
  if (dgemm != NULL) {
    std::vector<double> seg_a_norm2(nvalid);
    std::vector<double> seg_a_dot_d(nvalid);
    for (int j = 0; j < nvalid; ++j) {
      const double* a = seg_a_ptr + static_cast<std::size_t>(j) * d;
      const double* dv = seg_d_ptr + static_cast<std::size_t>(j) * d;
      double an2 = 0.0;
      double ad = 0.0;
      for (int k = 0; k < d; ++k) {
        an2 += a[k] * a[k];
        ad += a[k] * dv[k];
      }
      seg_a_norm2[j] = an2;
      seg_a_dot_d[j] = ad;
    }

    std::vector<double> gram(static_cast<std::size_t>(block_n) * npoints);
    enum { row_major = 101, no_trans = 111, trans = 112 };
    const int previous_blas = blas_get_num_threads();
    blas_set_num_threads(1);

    for (int i0 = 0; i0 < n;) {
      const int blk_sz = std::min(block_n, n - i0);
      for (int k = 0; k < d; ++k) {
        const double* col = x_ptr + static_cast<std::size_t>(k) * n + i0;
        for (int b = 0; b < blk_sz; ++b) {
          x_block[static_cast<std::size_t>(b) * d + k] = col[b];
        }
      }
      dgemm(
        row_major, no_trans, trans,
        blk_sz, npoints, d,
        1.0,
        x_block.data(), d,
        coords.data(), d,
        0.0,
        gram.data(), npoints
      );

      for (int b = 0; b < blk_sz; ++b) {
        const int i = i0 + b;
        const double* p = x_block.data() + static_cast<std::size_t>(b) * d;
        const double* g_row = gram.data() + static_cast<std::size_t>(b) * npoints;
        double p_norm2 = 0.0;
        for (int k = 0; k < d; ++k) p_norm2 += p[k] * p[k];

        double best = R_PosInf;
        double best_t = 0.0;
        double pos = 0.0;
        int winner = nseg;
        int best_seg = -1;

        for (int j = 0; j < nvalid; ++j) {
          const int sidx = seg_idx_ptr[j];
          const double ga = g_row[sidx];
          const double gb = g_row[sidx + 1];
          const double an2 = seg_a_norm2[j];
          const double da2 = p_norm2 + an2 - 2.0 * ga;
          const double dot = (gb - ga) - seg_a_dot_d[j];
          double t = dot * seg_inv_len_ptr[j];
          if (t < 0.0) t = 0.0;
          if (t > 1.0) t = 1.0;
          const double w_est = (t == 0.0)
            ? da2
            : ((t == 1.0) ? (da2 - 2.0 * dot + seg_len_ptr[j]) : (da2 - t * dot));
          if (std::isfinite(best) &&
              w_est > best * (1.0 + 1e-9) + 1e-10 * (p_norm2 + an2 + 1.0)) {
            continue;
          }
          // Exact princurve residual formula for candidates near best (0-ULP parity)
          const double* a = seg_a_ptr + static_cast<std::size_t>(j) * d;
          const double* dv = seg_d_ptr + static_cast<std::size_t>(j) * d;
          double dot_exact = 0.0;
          for (int k = 0; k < d; ++k) {
            dot_exact += dv[k] * (p[k] - a[k]);
          }
          double t_exact = dot_exact / seg_len_ptr[j];
          if (t_exact < 0.0) t_exact = 0.0;
          if (t_exact > 1.0) t_exact = 1.0;
          double w = 0.0;
          for (int k = 0; k < d; ++k) {
            const double e = (a[k] + t_exact * dv[k]) - p[k];
            w += e * e;
          }
          if (w < best || (w == best && sidx < winner)) {
            best = w;
            winner = sidx;
            best_seg = j;
            best_t = t_exact;
            pos = sidx + 0.1 + 0.9 * t_exact;
          }
        }

        if (best_seg < 0) {
          if (previous_blas > 0) blas_set_num_threads(previous_blas);
          return R_NilValue;
        }
        const double* win_a = seg_a_ptr + static_cast<std::size_t>(best_seg) * d;
        const double* win_d = seg_d_ptr + static_cast<std::size_t>(best_seg) * d;
        for (int k = 0; k < d; ++k) {
          out_ptr[static_cast<std::size_t>(k) * n + i] = win_a[k] + best_t * win_d[k];
        }
        sort_keys[i] = std::make_pair(i, pos);
        residual[i] = best;
      }
      i0 += blk_sz;
    }
    if (previous_blas > 0) {
      blas_set_num_threads(previous_blas);
    }
  } else {
    std::vector<double>().swap(coords);
    const bool tree = nvalid >= 32;
    const std::size_t est_boxes = static_cast<std::size_t>(2 * (nvalid / stride + 2));
    std::vector<CurveBoxND> boxes;
    std::vector<double> box_lo;
    std::vector<double> box_hi;
    std::vector<double> cap_a;
    std::vector<double> cap_d;
    std::vector<double> cap_len2;
    std::vector<double> cap_inv_len2;
    std::vector<double> cap_eps;
    std::vector<double> cap_eps2;
    boxes.reserve(est_boxes);
    box_lo.reserve(est_boxes * d);
    box_hi.reserve(est_boxes * d);
    cap_a.reserve(est_boxes * d);
    cap_d.reserve(est_boxes * d);
    cap_len2.reserve(est_boxes);
    cap_inv_len2.reserve(est_boxes);
    cap_eps.reserve(est_boxes);
    cap_eps2.reserve(est_boxes);

    auto point_to_chord_sq = [&](const double* pt, const double* ca,
                                 const double* cd, double inv_l2) -> double {
      double dist_a2 = 0.0;
      double dot = 0.0;
      for (int k = 0; k < d; ++k) {
        const double diff = pt[k] - ca[k];
        dist_a2 += diff * diff;
        dot += diff * cd[k];
      }
      if (inv_l2 <= 0.0) return dist_a2;
      double t = dot * inv_l2;
      if (t <= 0.0) return dist_a2;
      if (t >= 1.0) {
        double d2 = 0.0;
        for (int k = 0; k < d; ++k) {
          const double e = (ca[k] + cd[k]) - pt[k];
          d2 += e * e;
        }
        return d2;
      }
      double d2 = 0.0;
      for (int k = 0; k < d; ++k) {
        const double e = (ca[k] + t * cd[k]) - pt[k];
        d2 += e * e;
      }
      return d2;
    };

    auto build = [&](auto&& self, int from, int to) -> int {
      const int id = static_cast<int>(boxes.size());
      boxes.push_back({from, to, 0});
      box_lo.resize(static_cast<std::size_t>(id + 1) * d, R_PosInf);
      box_hi.resize(static_cast<std::size_t>(id + 1) * d, R_NegInf);
      cap_a.resize(static_cast<std::size_t>(id + 1) * d, 0.0);
      cap_d.resize(static_cast<std::size_t>(id + 1) * d, 0.0);
      cap_len2.push_back(0.0);
      cap_inv_len2.push_back(0.0);
      cap_eps.push_back(0.0);
      cap_eps2.push_back(0.0);

      double* ca = cap_a.data() + static_cast<std::size_t>(id) * d;
      double* cd = cap_d.data() + static_cast<std::size_t>(id) * d;
      const double* start_pt = seg_a.data() + static_cast<std::size_t>(from) * d;
      const double* last_a = seg_a.data() + static_cast<std::size_t>(to - 1) * d;
      const double* last_d = seg_d.data() + static_cast<std::size_t>(to - 1) * d;
      double clen2 = 0.0;
      for (int k = 0; k < d; ++k) {
        ca[k] = start_pt[k];
        cd[k] = (last_a[k] + last_d[k]) - start_pt[k];
        clen2 += cd[k] * cd[k];
      }
      const double inv_l2 = (clen2 > 0.0) ? (1.0 / clen2) : 0.0;
      cap_len2[id] = clen2;
      cap_inv_len2[id] = inv_l2;
      double max_dev2 = 0.0;
      std::array<double, 32> end_pt{};
      for (int j = from; j < to; ++j) {
        const double* aj = seg_a.data() + static_cast<std::size_t>(j) * d;
        const double* dj = seg_d.data() + static_cast<std::size_t>(j) * d;
        if (j > from) {
          const double dv2 = point_to_chord_sq(aj, ca, cd, inv_l2);
          if (dv2 > max_dev2) max_dev2 = dv2;
        }
        if (j < to - 1) {
          for (int k = 0; k < d; ++k) end_pt[k] = aj[k] + dj[k];
          const double dv2 = point_to_chord_sq(end_pt.data(), ca, cd, inv_l2);
          if (dv2 > max_dev2) max_dev2 = dv2;
        }
      }
      const double raw_eps = std::sqrt(max_dev2);
      const double eps_val = raw_eps * (1.0 + 1e-11) + 1e-12 * (std::sqrt(clen2) + 1.0);
      cap_eps[id] = eps_val;
      cap_eps2[id] = eps_val * eps_val;

      if (to - from <= stride) {
        double* lo = box_lo.data() + static_cast<std::size_t>(id) * d;
        double* hi = box_hi.data() + static_cast<std::size_t>(id) * d;
        for (int j = from; j < to; ++j) {
          const double* a = seg_a.data() + static_cast<std::size_t>(j) * d;
          const double* dv = seg_d.data() + static_cast<std::size_t>(j) * d;
          for (int k = 0; k < d; ++k) {
            const double ak = a[k];
            const double ek = ak + dv[k];
            const double mn = ak < ek ? ak : ek;
            const double mx = ak > ek ? ak : ek;
            if (mn < lo[k]) lo[k] = mn;
            if (mx > hi[k]) hi[k] = mx;
          }
        }
      } else {
        const int middle = from + (to - from) / 2;
        const int left = self(self, from, middle);
        const int right = self(self, middle, to);
        double* lo = box_lo.data() + static_cast<std::size_t>(id) * d;
        double* hi = box_hi.data() + static_cast<std::size_t>(id) * d;
        const double* llo = box_lo.data() + static_cast<std::size_t>(left) * d;
        const double* lhi = box_hi.data() + static_cast<std::size_t>(left) * d;
        const double* rlo = box_lo.data() + static_cast<std::size_t>(right) * d;
        const double* rhi = box_hi.data() + static_cast<std::size_t>(right) * d;
        for (int k = 0; k < d; ++k) {
          lo[k] = llo[k] < rlo[k] ? llo[k] : rlo[k];
          hi[k] = lhi[k] > rhi[k] ? lhi[k] : rhi[k];
        }
      }
      boxes[id].next = static_cast<int>(boxes.size());
      return id;
    };
    if (tree) {
      build(build, 0, nvalid);
    } else {
      for (int j = 0; j < nvalid; j += stride) {
        build(build, j, std::min(nvalid, j + stride));
      }
    }

    const double* box_lo_ptr = box_lo.data();
    const double* box_hi_ptr = box_hi.data();
    const double* cap_a_ptr = cap_a.data();
    const double* cap_d_ptr = cap_d.data();
    const double* cap_l2_ptr = cap_len2.data();
    const double* cap_inv_l2_ptr = cap_inv_len2.data();
    const double* cap_eps_ptr = cap_eps.data();
    const double* cap_eps2_ptr = cap_eps2.data();

    int prev_best_seg = -1;
    for (int i0 = 0; i0 < n;) {
      const int blk_sz = std::min(block_n, n - i0);
      for (int k = 0; k < d; ++k) {
        const double* col = x_ptr + static_cast<std::size_t>(k) * n + i0;
        for (int b = 0; b < blk_sz; ++b) {
          x_block[static_cast<std::size_t>(b) * d + k] = col[b];
        }
      }

      for (int b = 0; b < blk_sz; ++b) {
        const int i = i0 + b;
        const double* p = x_block.data() + static_cast<std::size_t>(b) * d;
        double best = R_PosInf;
        double best_r = R_PosInf;
        double best_t = 0.0;
        double pos = 0.0;
        int winner = nseg;
        int best_seg = -1;

        auto eval_seg = [&](int j) {
          const double* a = seg_a_ptr + static_cast<std::size_t>(j) * d;
          const double* dv = seg_d_ptr + static_cast<std::size_t>(j) * d;
          double da2 = 0.0;
          double dot = 0.0;
          for (int k = 0; k < d; ++k) {
            const double diff = p[k] - a[k];
            da2 += diff * diff;
            dot += dv[k] * diff;
          }
          double t = dot * seg_inv_len_ptr[j];
          if (t < 0.0) t = 0.0;
          if (t > 1.0) t = 1.0;
          const double w_est = (t == 0.0)
            ? da2
            : ((t == 1.0) ? (da2 - 2.0 * dot + seg_len_ptr[j]) : (da2 - t * dot));
          if (std::isfinite(best) &&
              w_est > best * (1.0 + 1e-11) + 1e-11 * (da2 + seg_len_ptr[j] + 1.0)) return;
          double t_exact = dot / seg_len_ptr[j];
          if (t_exact < 0.0) t_exact = 0.0;
          if (t_exact > 1.0) t_exact = 1.0;
          double w = 0.0;
          for (int k = 0; k < d; ++k) {
            const double e = (a[k] + t_exact * dv[k]) - p[k];
            w += e * e;
          }
          const int sidx = seg_idx_ptr[j];
          if (w < best || (w == best && sidx < winner)) {
            best = w;
            best_r = std::sqrt(best * (1.0 + 1e-12));
            winner = sidx;
            best_seg = j;
            best_t = t_exact;
            pos = sidx + 0.1 + 0.9 * t_exact;
          }
        };

        if (prev_best_seg >= 0) {
          eval_seg(prev_best_seg);
        }

        auto box_bound = [&](int box_id, double cutoff) -> double {
          const double* ca = cap_a_ptr + static_cast<std::size_t>(box_id) * d;
          const double* cd = cap_d_ptr + static_cast<std::size_t>(box_id) * d;
          const double cd2 = cap_l2_ptr[box_id];
          const double inv_l2 = cap_inv_l2_ptr[box_id];
          const double eps = cap_eps_ptr[box_id];
          double da2 = 0.0;
          double dot = 0.0;
          for (int k = 0; k < d; ++k) {
            const double diff = p[k] - ca[k];
            da2 += diff * diff;
            dot += diff * cd[k];
          }
          double d_chord2;
          if (inv_l2 <= 0.0 || dot <= 0.0) {
            d_chord2 = da2;
          } else if (dot >= cd2) {
            d_chord2 = da2 - 2.0 * dot + cd2;
          } else {
            d_chord2 = da2 - (dot * dot) * inv_l2;
          }
          // Guard lower bound against catastrophic cancellation when da2 >> d_chord2
          const double cancel_slack = 1e-11 * (da2 + cd2 + 1.0);
          d_chord2 = (d_chord2 > cancel_slack) ? (d_chord2 - cancel_slack) : 0.0;
          if (std::isfinite(best_r)) {
            const double thresh = best_r + eps;
            if (d_chord2 > thresh * thresh) {
              return cutoff + 1.0;
            }
          }
          double w_cap = 0.0;
          if (d_chord2 > cap_eps2_ptr[box_id]) {
            const double dr = std::sqrt(d_chord2) - eps;
            w_cap = dr * dr;
            if (w_cap > cutoff) return w_cap;
          }
          const double* lo = box_lo_ptr + static_cast<std::size_t>(box_id) * d;
          const double* hi = box_hi_ptr + static_cast<std::size_t>(box_id) * d;
          double w_aabb = 0.0;
          for (int k = 0; k < d; ++k) {
            const double v = box_distance(p[k], lo[k], hi[k]);
            w_aabb += v * v;
          }
          return w_cap > w_aabb ? w_cap : w_aabb;
        };

        auto search = [&](const CurveBoxND& box) {
          for (int j = box.from; j < box.to; ++j) {
            eval_seg(j);
          }
        };

        if (tree) {
          struct QueueNode { int index; double bound; };
          std::array<QueueNode, 64> pending;
          int occupied = 1;
          pending[0] = {0, box_bound(0, R_PosInf)};
          while (occupied > 0) {
            const auto current = pending[--occupied];
            const auto& box = boxes[current.index];
            const double cutoff = best * (1.0 + 1e-13);
            if (current.bound > cutoff) continue;
            if (box.to - box.from <= stride) {
              search(box);
              continue;
            }
            const int left = current.index + 1;
            const int right = boxes[left].next;
            const double left_d = box_bound(left, cutoff);
            const double right_d = box_bound(right, cutoff);
            if (left_d <= right_d) {
              if (right_d <= cutoff) pending[occupied++] = {right, right_d};
              if (left_d <= cutoff) pending[occupied++] = {left, left_d};
            } else {
              if (left_d <= cutoff) pending[occupied++] = {left, left_d};
              if (right_d <= cutoff) pending[occupied++] = {right, right_d};
            }
          }
        } else {
          const int nboxes = static_cast<int>(boxes.size());
          for (int bi = 0; bi < nboxes; ++bi) {
            const double cutoff = best * (1.0 + 1e-13);
            if (box_bound(bi, cutoff) <= cutoff) search(boxes[bi]);
          }
        }

        if (best_seg < 0) return R_NilValue;
        prev_best_seg = best_seg;
        const double* win_a = seg_a_ptr + static_cast<std::size_t>(best_seg) * d;
        const double* win_d = seg_d_ptr + static_cast<std::size_t>(best_seg) * d;
        for (int k = 0; k < d; ++k) {
          out_ptr[static_cast<std::size_t>(k) * n + i] = win_a[k] + best_t * win_d[k];
        }
        sort_keys[i] = std::make_pair(i, pos);
        residual[i] = best;
      }
      i0 += blk_sz;
    }
  }

  std::sort(sort_keys.begin(), sort_keys.end(),
            [](const auto& a, const auto& b) { return a.second < b.second; });
  IntegerVector ordering(no_init(n));
  int previous = sort_keys.front().first;
  parameter[previous] = 0.0;
  ordering[0] = previous + 1;
  for (int i = 1; i < n; ++i) {
    const int current = sort_keys[i].first;
    double w = 0.0;
    for (int k = 0; k < d; ++k) {
      const double dv = out_ptr[static_cast<std::size_t>(k) * n + current] -
        out_ptr[static_cast<std::size_t>(k) * n + previous];
      w += dv * dv;
    }
    parameter[current] = parameter[previous] + std::sqrt(w);
    ordering[i] = current + 1;
    previous = current;
  }

  projected.attr("dimnames") = List::create(rownames(x), colnames(x));
  parameter.attr("names") = rownames(x);
  residual.attr("names") = rownames(x);
  const double total = sum(residual);
  List out = List::create(
    _["s"] = projected,
    _["ord"] = ordering,
    _["lambda"] = parameter,
    _["dist_ind"] = residual,
    _["dist"] = total
  );
  out.attr("class") = "principal_curve";
  return out;
}

#endif

// [[Rcpp::export(rng = false)]]
SEXP slingshot_project_cpp(const NumericMatrix& x, const NumericMatrix& curve, double stretch) {
#ifdef SCOP_SLING_EXACT_PROJECT
  const int n = x.nrow(), npoints = curve.nrow(), d = x.ncol();
  const int nseg = npoints - 1, stride = 8;
  if (n < 1 || nseg < stride || d < 2 || d > 32 || curve.ncol() != d ||
      !std::isfinite(stretch) || stretch < 0.0 || stretch > 2.0) return R_NilValue;
  if (!std::all_of(x.begin(), x.end(), curve_point_finite) ||
      !std::all_of(curve.begin(), curve.end(), curve_point_finite)) return R_NilValue;
  if (d > 2) {
    return slingshot_project_nd_impl(x, curve, stretch);
  }

  std::vector<std::array<double, 2>> coords(npoints);
  for (int i = 0; i < npoints; ++i) coords[i] = {curve(i, 0), curve(i, 1)};
  if (stretch > 0.0) {
    for (int k = 0; k < 2; ++k) {
      coords[0][k] += stretch * (coords[0][k] - coords[1][k]);
      coords[nseg][k] += stretch * (coords[nseg][k] - coords[nseg-1][k]);
    }
  }

  std::vector<CurveSegment> segments;
  segments.reserve(nseg);
  for (int j = 0; j < nseg; ++j) {
    const auto a = coords[j], b = coords[j+1];
    const double dx = b[0] - a[0], dy = b[1] - a[1];
    const double length = dx*dx + dy*dy;
    if (length > 0.0) segments.push_back({a[0], a[1], dx, dy, length, j});
    else if (dx != 0.0 || dy != 0.0) return R_NilValue;
  }
  if (segments.empty()) return R_NilValue;
  const int nvalid = segments.size();
  const bool tree = nvalid >= 32;
  std::vector<CurveBox> boxes;
  auto build = [&](auto&& self, int from, int to) -> CurveBox {
    const int id = boxes.size();
    boxes.push_back({R_PosInf,R_PosInf,R_NegInf,R_NegInf,from,to,0});
    CurveBox b = boxes[id];
    if (to - from <= stride) {
      for (int j = from; j < to; ++j) {
        const auto& s = segments[j];
        const double endx = s.x + s.dx, endy = s.y + s.dy;
        b.lx = std::min(b.lx,std::min(s.x,endx));
        b.hx = std::max(b.hx,std::max(s.x,endx));
        b.ly = std::min(b.ly,std::min(s.y,endy));
        b.hy = std::max(b.hy,std::max(s.y,endy));
      }
    } else {
      const int middle = from + (to-from)/2;
      const auto left = self(self,from,middle);
      const auto right = self(self,middle,to);
      b.lx = std::min(left.lx,right.lx); b.hx = std::max(left.hx,right.hx);
      b.ly = std::min(left.ly,right.ly); b.hy = std::max(left.hy,right.hy);
    }
    b.next = boxes.size();
    boxes[id] = b;
    return b;
  };
  if (tree) build(build,0,nvalid);
  else for (int j = 0; j < nvalid; j+=stride) build(build,j,std::min(nvalid,j+stride));
  NumericMatrix projected(no_init_matrix(n,2));
  NumericVector residual(no_init(n)), parameter(no_init(n));
  std::vector<std::pair<int,double>> sort_keys(n);
  const double* points_x = x.begin();
  const double* points_y = points_x + n;
  double* fitted_x = projected.begin();
  double* fitted_y = fitted_x + n;

  for (int i = 0; i < n; ++i) {
    const double px = points_x[i], py = points_y[i];
    double best = R_PosInf, out_x = 0, out_y = 0, pos = 0;
    int winner = nseg;
    auto distance = [&](const CurveBox& box) {
      const double dx = box_distance(px, box.lx, box.hx), dy = box_distance(py, box.ly, box.hy);
      return dx*dx + dy*dy;
    };
    auto search = [&](const CurveBox& box) {
      for (int j = box.from; j < box.to; ++j) {
        const auto& s = segments[j];
        double t = ((0.0 + s.dx*(px - s.x)) + s.dy*(py - s.y))/s.length;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        const double fx = s.x+t*s.dx, fy = s.y+t*s.dy;
        const double rx = fx-px, ry = fy-py;
        const double dist = rx*rx+ry*ry;
        if (dist < best || (dist == best && s.index < winner)) {
          best = dist;
          winner = s.index;
          pos = s.index + 0.1 + 0.9 * t;
          out_x = fx;
          out_y = fy;
        }
      }
    };
    if (tree) {
      struct QueueNode { int index; double bound; };
      std::array<QueueNode,64> pending;
      int occupied = 1;
      pending[0] = {0,distance(boxes.front())};
      while (occupied > 0) {
        const auto current = pending[--occupied];
        const auto& box = boxes[current.index];
        if (current.bound > best ||
            (current.bound == best && segments[box.from].index >= winner)) continue;
        if (box.to - box.from <= stride) { search(box); continue; }
        const int left = current.index + 1, right = boxes[left].next;
        const double left_distance = distance(boxes[left]), right_distance = distance(boxes[right]);
        if (left_distance <= right_distance) {
          if (right_distance <= best) pending[occupied++] = {right, right_distance};
          if (left_distance <= best) pending[occupied++] = {left, left_distance};
        } else {
          if (left_distance <= best) pending[occupied++] = {left, left_distance};
          if (right_distance <= best) pending[occupied++] = {right, right_distance};
        }
      }
    } else {
      for (const auto& box : boxes) {
        if (distance(box) < best) search(box);
      }
    }
    fitted_x[i] = out_x;
    fitted_y[i] = out_y;
    sort_keys[i] = std::make_pair(i,pos);
    residual[i] = best;
  }
  std::sort(sort_keys.begin(),sort_keys.end(),
            [](const auto& a,const auto& b){return a.second < b.second;});
  IntegerVector ordering(no_init(n));
  int previous = sort_keys.front().first;
  parameter[previous] = 0.0;
  ordering[0] = previous + 1;
  for (int k = 1; k < n; ++k) {
    const int current = sort_keys[k].first;
    const double dx = fitted_x[current] - fitted_x[previous];
    const double dy = fitted_y[current] - fitted_y[previous];
    parameter[current] = parameter[previous] + std::sqrt(dx*dx + dy*dy);
    ordering[k] = current + 1;
    previous = current;
  }
  projected.attr("dimnames") = List::create(rownames(x), colnames(x));
  parameter.attr("names") = rownames(x);
  residual.attr("names") = rownames(x);
  const double total = sum(residual);
  List out = List::create(_["s"] = projected, _["ord"] = ordering,
    _["lambda"] = parameter, _["dist_ind"] = residual, _["dist"] = total);
  out.attr("class") = "principal_curve";
  return out;
#else
  return R_NilValue;
#endif
}

// [[Rcpp::export]]
SEXP slingshot_spline_bins_cpp(Rcpp::NumericVector y, Rcpp::NumericVector w,
                               Rcpp::IntegerVector bin, int bins) {
#ifdef SCOP_SLING_EXACT_PROJECT
  if (std::numeric_limits<long double>::digits < 53) return R_NilValue;
  const R_xlen_t n = y.size();
  const bool unit = w.size() == 1;
  if (bin.size() != n || (!unit && w.size() != n) || bins < 1) return R_NilValue;
  std::vector<long double> sw(bins), swy(bins), swyy(bins);
  for (R_xlen_t i=0; i<n; ++i) {
    int b = bin[i];
    if (b < 1 || b > bins) return R_NilValue;
    --b;
    const double yi = y[i], wi = unit ? 1.0 : w[i];
    const double s2 = yi * yi;
    const double a = wi * yi, c = wi * s2;
    if (!std::isfinite(wi) || !std::isfinite(a) || !std::isfinite(c)) return R_NilValue;
    sw[b] += wi;
    swy[b] += a;
    swyy[b] += c;
  }
  Rcpp::NumericMatrix out(bins, 3);
  for (int b=0;b<bins;++b) {
    out(b,0)=static_cast<double>(sw[b]);
    out(b,1)=static_cast<double>(swy[b]);
    out(b,2)=static_cast<double>(swyy[b]);
  }
  return out;
#else
  return R_NilValue;
#endif
}
