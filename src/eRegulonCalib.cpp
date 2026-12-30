// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include "coordinate_index.h"
#include "thread_utils.h"

#include <algorithm>
#include <atomic>
#include <cerrno>
#ifndef _WIN32
#include <unistd.h>
#ifdef __linux__
#include <sys/uio.h>
#endif
#endif
#include <cstdio>
#include <memory>
#include <mutex>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

inline uint64_t splitmix64_next(uint64_t& state) {
  uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

inline void validate_csc_matrix(
    const IntegerVector& p,
    const IntegerVector& i,
    const NumericVector& x,
    int nr,
    int nc,
    const char* name) {
  if (nr < 1 || nc < 2) {
    thisutils::log_message(std::string(name) + ": invalid dimensions", "error");
  }
  if (p.size() != static_cast<R_xlen_t>(nc) + 1 || i.size() != x.size() || i.size() > INT_MAX) {
    thisutils::log_message(std::string(name) + ": invalid CSC slot sizes", "error");
  }
  const int nnz = i.size();
  if (p[0] != 0 || p[nc] != nnz) {
    thisutils::log_message(std::string(name) + ": invalid CSC pointer endpoints", "error");
  }
  for (int c = 0; c < nc; ++c) {
    if (p[c] < 0 || p[c] > p[c + 1] || p[c + 1] > nnz) {
      thisutils::log_message(std::string(name) + ": non-monotonic CSC pointers", "error");
    }
    for (int k = p[c]; k < p[c + 1]; ++k) {
      if (i[k] < 0 || i[k] >= nr) {
        thisutils::log_message(std::string(name) + ": CSC row index out of bounds", "error");
      }
    }
  }
}

struct CisRow {
  std::vector<int> cols;
  std::vector<double> values;
  const int* index = nullptr;
  const double* data = nullptr;
  std::size_t size = 0;
};

struct SparseCSR {
  std::unique_ptr<std::FILE, decltype(&std::fclose)> file{nullptr, &std::fclose};
#ifdef _WIN32
  mutable std::mutex lock;
#else
  int fd = -1;

  bool read_at(void* dst, std::size_t bytes, uint64_t offset) const noexcept {
    const auto limit = static_cast<uint64_t>(std::numeric_limits<off_t>::max());
    if (offset > limit || bytes > limit - offset) return false;
    auto* buf = static_cast<unsigned char*>(dst);
    while (bytes) {
      const auto n = ::pread(fd, buf, std::min<std::size_t>(bytes, 1u << 30),
                             static_cast<off_t>(offset));
      if (n < 0 && errno == EINTR) continue;
      if (n <= 0) return false;
      buf += n;
      offset += n;
      bytes -= n;
    }
    return true;
  }
#endif
  mutable std::atomic<bool> failed{false};
  int resident = 0;

  int nrow = 0;
  int ncol = 0;
  std::vector<std::size_t> row_ptr;
  std::vector<int> col_idx;
  std::vector<double> val;
  std::vector<double> sum_x;
  std::vector<double> sum_x2;
  std::vector<double> mean;
  std::vector<double> inv_norm;
  std::vector<uint8_t> valid;

  void build(SEXP source, const IntegerVector& i, const NumericVector& x,
             int nr, int nc, const char* name) {
    if (!Rf_isFunction(source)) {
      build_from_csc(as<IntegerVector>(source), i, x, nr, nc, name);
      resident = nr;
      return;
    }
    if (nr < 1 || nc < 2) stop("Invalid disk cis matrix dimensions");
    Function read(source);
    nrow = nr;
    ncol = nc;
    row_ptr.push_back(0);
    for (int first = 0; first < nr;) {
      checkUserInterrupt();
      S4 mat = read(first + 1);
      IntegerVector dim = mat.slot("Dim");
      if (dim.size() != 2 || dim[0] < 1 || dim[0] > nr - first || dim[1] != nc)
        stop("Unexpected cis matrix block dimensions");
      const int count = dim[0];
      SparseCSR block;
      block.build_from_csc(mat.slot("p"), mat.slot("i"), mat.slot("x"), count, nc, name);
      if (!first && block.val.size() <= (1u << 20)) {
        col_idx.swap(block.col_idx);
        val.swap(block.val);
        row_ptr.swap(block.row_ptr);
        sum_x.swap(block.sum_x);
        sum_x2.swap(block.sum_x2);
        mean.swap(block.mean);
        inv_norm.swap(block.inv_norm);
        valid.swap(block.valid);
        resident = first = count;
        continue;
      }
      sum_x.insert(sum_x.end(), block.sum_x.begin(), block.sum_x.end());
      sum_x2.insert(sum_x2.end(), block.sum_x2.begin(), block.sum_x2.end());
      mean.insert(mean.end(), block.mean.begin(), block.mean.end());
      inv_norm.insert(inv_norm.end(), block.inv_norm.begin(), block.inv_norm.end());
      valid.insert(valid.end(), block.valid.begin(), block.valid.end());
      for (int r = 0; r < count; ++r) {
        const std::size_t a = block.row_ptr[r], b = block.row_ptr[r + 1], n = b - a;
        row_ptr.push_back(row_ptr.back() + n);
        if (!file && row_ptr.back() <= (1u << 20)) {
          ++resident;
          col_idx.insert(col_idx.end(), block.col_idx.begin() + a, block.col_idx.begin() + b);
          val.insert(val.end(), block.val.begin() + a, block.val.begin() + b);
          continue;
        }
        if (!file) {
          file.reset(std::tmpfile());
          if (!file) stop("Cannot create temporary cis row store");
        }
        if (n && (std::fwrite(block.col_idx.data() + a, sizeof(int), n, file.get()) != n ||
                  std::fwrite(block.val.data() + a, sizeof(double), n, file.get()) != n))
          stop("Cannot write temporary cis rows");
      }
      first += count;
    }
    if (file && std::fflush(file.get())) stop("Cannot flush temporary cis rows");
#ifndef _WIN32
    if (file && (fd = ::fileno(file.get())) < 0) stop("Cannot open temporary cis rows");
#endif
  }

  bool load(int r, CisRow& row) const noexcept {
    const std::size_t start = row_ptr[r];
    row.size = row_ptr[r + 1] - start;
    if (r < resident) {
      row.index = col_idx.data() + start;
      row.data = val.data() + start;
      return true;
    }
    try {
      row.cols.resize(row.size);
      row.values.resize(row.size);
      const uint64_t at = start - row_ptr[resident];
      const uint64_t stride = sizeof(int) + sizeof(double);
      if (at > static_cast<uint64_t>(INT64_MAX) / stride) {
        failed = true;
        return false;
      }
      const uint64_t offset = at * stride;
#ifdef _WIN32
      std::lock_guard<std::mutex> guard(lock);
      const bool ok = !_fseeki64(file.get(), static_cast<int64_t>(offset), SEEK_SET) &&
          std::fread(row.cols.data(), sizeof(int), row.size, file.get()) == row.size &&
          std::fread(row.values.data(), sizeof(double), row.size, file.get()) == row.size;
#else
      const std::size_t bytes = row.size * sizeof(int);
      const std::size_t value_bytes = row.size * sizeof(double);
      bool ok = false;
#ifdef __linux__
      const auto limit = static_cast<uint64_t>(std::numeric_limits<off_t>::max());
      if (offset <= limit && bytes + value_bytes <= limit - offset &&
          bytes + value_bytes <= (1u << 30)) {
        iovec parts[2] = {{row.cols.data(), bytes}, {row.values.data(), value_bytes}};
        ok = ::preadv(fd, parts, 2, static_cast<off_t>(offset)) ==
            static_cast<ssize_t>(bytes + value_bytes);
      }
#endif
      if (!ok) {
        ok = read_at(row.cols.data(), bytes, offset) &&
            read_at(row.values.data(), value_bytes, offset + bytes);
      }
#endif
      if (ok) {
        row.index = row.cols.data();
        row.data = row.values.data();
        return true;
      }
    } catch (...) {
      failed = true;
      return false;
    }
    failed = true;
    return false;
  }

  void build_from_csc(
      const IntegerVector& p_vec,
      const IntegerVector& i_vec,
      const NumericVector& x_vec,
      int nr,
      int nc,
      const char* name) {
    validate_csc_matrix(p_vec, i_vec, x_vec, nr, nc, name);
    nrow = nr;
    ncol = nc;
    const int* p = p_vec.begin();
    const int* i = i_vec.begin();
    const double* x = x_vec.begin();
    const std::size_t nnz = static_cast<std::size_t>(p[nc]);

    row_ptr.assign(static_cast<std::size_t>(nr) + 1, 0);
    for (std::size_t k = 0; k < nnz; ++k) {
      row_ptr[static_cast<std::size_t>(i[k]) + 1]++;
    }
    for (int r = 0; r < nr; ++r) {
      row_ptr[static_cast<std::size_t>(r) + 1] += row_ptr[static_cast<std::size_t>(r)];
    }
    col_idx.resize(nnz);
    val.resize(nnz);
    std::vector<std::size_t> cursor(row_ptr.begin(), row_ptr.begin() + nr);
    for (int c = 0; c < nc; ++c) {
      for (int k = p[c]; k < p[c + 1]; ++k) {
        const int r = i[k];
        const std::size_t pos = cursor[static_cast<std::size_t>(r)]++;
        col_idx[pos] = c;
        val[pos] = x[k];
      }
    }

    sum_x.assign(static_cast<std::size_t>(nr), 0.0);
    sum_x2.assign(static_cast<std::size_t>(nr), 0.0);
    mean.assign(static_cast<std::size_t>(nr), 0.0);
    inv_norm.assign(static_cast<std::size_t>(nr), 0.0);
    valid.assign(static_cast<std::size_t>(nr), 0);

    const double inv_n = 1.0 / static_cast<double>(nc);
    for (int r = 0; r < nr; ++r) {
      const std::size_t beg = row_ptr[static_cast<std::size_t>(r)];
      const std::size_t end = row_ptr[static_cast<std::size_t>(r) + 1];
      if (beg == end) continue;
      double m_nz = 0.0, m2_nz = 0.0, sx = 0.0, sx2 = 0.0;
      int n_nz = 0;
      bool ok = true;
      for (std::size_t k = beg; k < end; ++k) {
        const double v = val[k];
        if (!std::isfinite(v)) {
          ok = false;
          break;
        }
        ++n_nz;
        sx += v;
        sx2 += v * v;
        const double d = v - m_nz;
        m_nz += d / static_cast<double>(n_nz);
        m2_nz += d * (v - m_nz);
      }
      if (!ok || n_nz == 0) continue;
      const double n_zero = static_cast<double>(nc - n_nz);
      const double mu = m_nz * (static_cast<double>(n_nz) * inv_n);
      const double m2 = m2_nz + (static_cast<double>(n_nz) * n_zero * inv_n) * (m_nz * m_nz);
      sum_x[r] = sx;
      sum_x2[r] = sx2;
      if (m2 > 0.0 && std::isfinite(m2)) {
        mean[r] = mu;
        inv_norm[r] = 1.0 / std::sqrt(m2);
        valid[r] = 1;
      }
    }
  }
};

inline double sparse_unit_dot(
    const SparseCSR& peaks,
    int p_idx,
    const double* g_unit, CisRow& row) {
  if (!peaks.valid[static_cast<std::size_t>(p_idx)]) return NA_REAL;
  if (!peaks.load(p_idx, row)) return NA_REAL;
  double dot = 0.0;
  for (std::size_t k = 0; k < row.size; ++k) {
    dot += g_unit[row.index[k]] * row.data[k];
  }
  double r = dot * peaks.inv_norm[static_cast<std::size_t>(p_idx)];
  if (!std::isfinite(r)) return NA_REAL;
  return std::max(-1.0, std::min(1.0, r));
}

inline double corr_from_suff_stats(
    int n,
    double sg,
    double sg2,
    double sp,
    double sp2,
    double sgp) {
  if (n < 3) return NA_REAL;
  const double inv_n = 1.0 / static_cast<double>(n);
  const double vg = sg2 - (sg * sg) * inv_n;
  const double vp = sp2 - (sp * sp) * inv_n;
  if (vg <= 1e-18 || vp <= 1e-18 || !std::isfinite(vg) || !std::isfinite(vp)) return NA_REAL;
  const double cov = sgp - (sg * sp) * inv_n;
  double r = cov / std::sqrt(vg * vp);
  if (!std::isfinite(r)) return NA_REAL;
  return std::max(-1.0, std::min(1.0, r));
}

} // namespace

// [[Rcpp::export]]
DataFrame cis_link_calibrated_cpp(
    SEXP atac_p,
    IntegerVector atac_i,
    NumericVector atac_x,
    int n_peaks,
    int n_cells,
    SEXP rna_p,
    IntegerVector rna_i,
    NumericVector rna_x,
    int n_genes,
    IntegerVector cand_gene,
    IntegerVector cand_peak,
    NumericVector cand_dist,
    IntegerVector peak_chr,
    NumericVector peak_acc,
    NumericVector peak_gc,
    NumericVector peak_width,
    IntegerVector donor_id,
    IntegerVector fold_id,
    int n_bg = 200,
    int min_donor_cells = 15,
    int seed = 11,
    int n_threads = 0) {
  const int n_cand = cand_gene.size();
  if (cand_peak.size() != n_cand || cand_dist.size() != n_cand) {
    thisutils::log_message("cis_link_calibrated_cpp: candidate vectors must have equal length", "error");
  }
  if (peak_chr.size() != n_peaks || peak_acc.size() != n_peaks ||
      peak_gc.size() != n_peaks || peak_width.size() != n_peaks) {
    thisutils::log_message("cis_link_calibrated_cpp: peak covariate lengths must equal n_peaks", "error");
  }
  if (n_bg < 10) {
    thisutils::log_message("cis_link_calibrated_cpp: n_bg must be >= 10", "error");
  }

  SparseCSR peaks, genes;
  peaks.build(atac_p, atac_i, atac_x, n_peaks, n_cells, "cis_link_calibrated_cpp(atac)");
  genes.build(rna_p, rna_i, rna_x, n_genes, n_cells, "cis_link_calibrated_cpp(rna)");

  // Collect strictly valid peaks (non-NA chromosome and finite covariates)
  std::vector<uint8_t> peak_meta_ok(n_peaks, 0);
  std::vector<int> valid_peaks;
  valid_peaks.reserve(n_peaks);
  for (int p = 0; p < n_peaks; ++p) {
    if (peaks.valid[p] &&
        peak_chr[p] != NA_INTEGER && peak_chr[p] >= 1 &&
        std::isfinite(peak_acc[p]) && std::isfinite(peak_gc[p]) && std::isfinite(peak_width[p])) {
      peak_meta_ok[p] = 1;
      valid_peaks.push_back(p);
    }
  }
  if (static_cast<int>(valid_peaks.size()) - 5 < n_bg) {
    thisutils::log_message("cis_link_calibrated_cpp: insufficient valid peaks with complete metadata", "error");
  }

  // Standardize 3D covariates strictly over valid peaks
  std::vector<double> z_acc(n_peaks, NA_REAL), z_gc(n_peaks, NA_REAL), z_wid(n_peaks, NA_REAL);
  auto standardize_cov = [&](const NumericVector& src, std::vector<double>& dst) {
    double s = 0.0, s2 = 0.0;
    const int cnt = static_cast<int>(valid_peaks.size());
    for (int p : valid_peaks) {
      s += src[p];
      s2 += src[p] * src[p];
    }
    const double mu = s / static_cast<double>(cnt);
    const double var = (cnt > 1) ? std::max(0.0, (s2 - s * mu) / static_cast<double>(cnt - 1)) : 1.0;
    const double inv_sd = (var > 1e-12) ? (1.0 / std::sqrt(var)) : 1.0;
    for (int p : valid_peaks) {
      dst[p] = (src[p] - mu) * inv_sd;
    }
  };
  standardize_cov(peak_acc, z_acc);
  standardize_cov(peak_gc, z_gc);
  standardize_cov(peak_width, z_wid);

  // Build exact 3D KD-tree over valid peaks in (z_acc, z_gc, z_wid) space!
  const int n_vp = static_cast<int>(valid_peaks.size());
  std::vector<double> cov3(static_cast<std::size_t>(n_vp) * 3);
  for (int idx = 0; idx < n_vp; ++idx) {
    const int p = valid_peaks[idx];
    cov3[static_cast<std::size_t>(idx) * 3 + 0] = z_acc[p];
    cov3[static_cast<std::size_t>(idx) * 3 + 1] = z_gc[p];
    cov3[static_cast<std::size_t>(idx) * 3 + 2] = z_wid[p];
  }
  scop::CoordinateIndex<double> kd3(cov3, 3, n_vp);

  // Group candidates by gene
  std::vector<int> unique_genes;
  std::vector<std::vector<int>> gene_to_cands(n_genes);
  std::vector<int> unique_cand_peaks;
  std::vector<int> peak_to_slot(n_peaks, -1);
  for (int c = 0; c < n_cand; ++c) {
    const int g = cand_gene[c] - 1;
    const int p = cand_peak[c] - 1;
    if (g < 0 || g >= n_genes || p < 0 || p >= n_peaks) {
      thisutils::log_message("cis_link_calibrated_cpp: candidate index out of bounds", "error");
    }
    if (gene_to_cands[g].empty()) unique_genes.push_back(g);
    gene_to_cands[g].push_back(c);
    if (peak_to_slot[p] < 0) {
      peak_to_slot[p] = static_cast<int>(unique_cand_peaks.size());
      unique_cand_peaks.push_back(p);
    }
  }

  // Exact 3D KD-tree nearest trans-chromosome background pool for each unique candidate peak
  const int n_upeaks = static_cast<int>(unique_cand_peaks.size());
  std::vector<std::vector<int>> bg_pools(n_upeaks);
  std::vector<double> bg_acc_err(n_upeaks, NA_REAL);
  std::vector<double> bg_gc_err(n_upeaks, NA_REAL);
  std::vector<double> bg_wid_err(n_upeaks, NA_REAL);

  const int threads = omp_thread_count(n_threads, std::max(n_upeaks, static_cast<int>(unique_genes.size())));
  // Tight 3D matched pool: sample n_bg from the closest 2*n_bg trans-chromosome peaks
  const int pool_target = static_cast<int>(std::min<long long>(n_vp, std::max(n_bg * 2LL, n_bg + 50LL)));

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(dynamic, 32)
#endif
  for (int u = 0; u < n_upeaks; ++u) {
    const int p = unique_cand_peaks[u];
    if (!peak_meta_ok[p]) continue;
    const int pchr = peak_chr[p];
    const double qpt[3] = {z_acc[p], z_gc[p], z_wid[p]};

    struct Cand { double d2; int peak; };
    auto worse = [](const Cand& a, const Cand& b) {
      if (a.d2 != b.d2) return a.d2 < b.d2;
      return a.peak < b.peak;
    };
    std::vector<Cand> heap;
    heap.reserve(static_cast<std::size_t>(pool_target) + 1);
    double lim = R_PosInf;
    const auto limit = [&]() -> double {
      return std::isfinite(lim) ? (lim * (1.0 + 1e-12) + 1e-30) : lim;
    };
    const auto inspect = [&](int vp_idx) {
      const int q = valid_peaks[vp_idx];
      if (q == p || peak_chr[q] == pchr) return;
      const double da = z_acc[q] - qpt[0];
      const double dg = z_gc[q] - qpt[1];
      const double dw = z_wid[q] - qpt[2];
      const double d2 = da * da + dg * dg + dw * dw;
      if (static_cast<int>(heap.size()) < pool_target) {
        heap.push_back(Cand{d2, q});
        if (static_cast<int>(heap.size()) == pool_target) {
          std::make_heap(heap.begin(), heap.end(), worse);
          lim = heap.front().d2;
        }
      } else if (d2 < heap.front().d2 || (d2 == heap.front().d2 && q < heap.front().peak)) {
        const Cand next{d2, q};
        std::size_t pos = 0;
        while (pos < heap.size() / 2) {
          std::size_t child = 2 * pos + 1;
          if (child + 1 < heap.size() && worse(heap[child], heap[child + 1])) ++child;
          if (!worse(next, heap[child])) break;
          heap[pos] = heap[child];
          pos = child;
        }
        heap[pos] = next;
        lim = heap.front().d2;
      }
    };
    kd3.search(qpt, limit, inspect);
    if (static_cast<int>(heap.size()) < n_bg) continue;

    // Sort deterministically by (d2, peak) before deterministic SplitMix64 draw
    std::sort(heap.begin(), heap.end(), [](const Cand& a, const Cand& b) {
      if (a.d2 != b.d2) return a.d2 < b.d2;
      return a.peak < b.peak;
    });
    const int k_keep = static_cast<int>(heap.size());
    std::vector<int> pool(k_keep);
    for (int j = 0; j < k_keep; ++j) pool[j] = heap[j].peak;
    uint64_t rng = static_cast<uint64_t>(seed) ^ (static_cast<uint64_t>(p + 1) * 0x9e3779b97f4a7c15ULL);
    for (int j = 0; j < n_bg; ++j) {
      const int swap_idx = j + static_cast<int>(splitmix64_next(rng) % static_cast<uint64_t>(k_keep - j));
      std::swap(pool[j], pool[swap_idx]);
    }
    pool.resize(n_bg);

    double m_a = 0.0, m_g = 0.0, m_w = 0.0;
    for (int q : pool) {
      m_a += peak_acc[q];
      m_g += peak_gc[q];
      m_w += peak_width[q];
    }
    const double inv_b = 1.0 / static_cast<double>(n_bg);
    bg_acc_err[u] = (m_a * inv_b) - peak_acc[p];
    bg_gc_err[u] = (m_g * inv_b) - peak_gc[p];
    bg_wid_err[u] = (m_w * inv_b) - peak_width[p];
    bg_pools[u] = std::move(pool);
  }

  // Validate and index donors & folds (0-based lookup arrays for O(nnz) single-pass accumulation!)
  const bool has_donors = (donor_id.size() == n_cells);
  int n_donors = 0;
  std::vector<int> cell_donor(n_cells, -1);
  std::vector<int> donor_counts;
  if (has_donors) {
    for (int i = 0; i < n_cells; ++i) {
      if (donor_id[i] == NA_INTEGER || donor_id[i] < 1) {
        thisutils::log_message("cis_link_calibrated_cpp: donor_id must be positive integers with no NA", "error");
      }
      if (donor_id[i] > n_donors) n_donors = donor_id[i];
    }
    donor_counts.assign(n_donors, 0);
    for (int i = 0; i < n_cells; ++i) {
      cell_donor[i] = donor_id[i] - 1;
      donor_counts[cell_donor[i]]++;
    }
  }

  const bool has_folds = (fold_id.size() == n_cells);
  int n_folds = 0;
  std::vector<int> cell_fold(n_cells, -1);
  std::vector<int> fold_counts;
  if (has_folds) {
    for (int i = 0; i < n_cells; ++i) {
      if (fold_id[i] == NA_INTEGER || fold_id[i] < 1) {
        thisutils::log_message("cis_link_calibrated_cpp: fold_id must be positive integers with no NA", "error");
      }
      if (fold_id[i] > n_folds) n_folds = fold_id[i];
    }
    if (n_folds >= 2) {
      fold_counts.assign(n_folds, 0);
      for (int i = 0; i < n_cells; ++i) {
        cell_fold[i] = fold_id[i] - 1;
        fold_counts[cell_fold[i]]++;
      }
    }
  }

  // Output arrays
  NumericVector out_r(n_cand, NA_REAL);
  NumericVector out_bg_mean(n_cand, NA_REAL);
  NumericVector out_bg_sd(n_cand, NA_REAL);
  NumericVector out_z(n_cand, NA_REAL);
  NumericVector out_p_emp(n_cand, NA_REAL);
  NumericVector out_p_emp_pos(n_cand, NA_REAL);
  NumericVector out_p_norm(n_cand, NA_REAL);
  NumericVector out_oof_signed_r(n_cand, NA_REAL);
  NumericVector out_oof_sign_agree(n_cand, NA_REAL);
  NumericVector out_donor_med(n_cand, NA_REAL);
  NumericVector out_donor_lodo_conc(n_cand, NA_REAL);
  IntegerVector out_n_donors(n_cand, 0);
  NumericVector out_bg_dacc(n_cand, NA_REAL);
  NumericVector out_bg_dgc(n_cand, NA_REAL);
  NumericVector out_bg_dwid(n_cand, NA_REAL);

  const int n_ugenes = static_cast<int>(unique_genes.size());

#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    CisRow gene, peak, background;
    std::vector<double> g_raw(n_cells, 0.0);
    std::vector<double> g_unit(n_cells, 0.0);
    std::vector<double> d_sg(std::max(1, n_donors)), d_sg2(std::max(1, n_donors));
    std::vector<double> d_sp(std::max(1, n_donors)), d_sp2(std::max(1, n_donors)), d_sgp(std::max(1, n_donors));
    std::vector<double> f_sg(std::max(1, n_folds)), f_sg2(std::max(1, n_folds));
    std::vector<double> f_sp(std::max(1, n_folds)), f_sp2(std::max(1, n_folds)), f_sgp(std::max(1, n_folds));
    std::vector<double> donor_rs;
    donor_rs.reserve(std::max(1, n_donors));

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
    for (int ug = 0; ug < n_ugenes; ++ug) {
      const int g = unique_genes[ug];
      if (!genes.valid[g]) continue;

      std::fill(g_raw.begin(), g_raw.end(), 0.0);
      if (!genes.load(g, gene)) continue;
      for (std::size_t k = 0; k < gene.size; ++k) {
        g_raw[gene.index[k]] = gene.data[k];
      }
      const double g_mu = genes.mean[g];
      const double g_inv = genes.inv_norm[g];
      for (int c = 0; c < n_cells; ++c) {
        g_unit[c] = (g_raw[c] - g_mu) * g_inv;
      }

      // Single-pass per-donor and per-fold gene sufficient statistics (O(nnz_g))
      const double tot_sg = genes.sum_x[g];
      const double tot_sg2 = genes.sum_x2[g];
      if (has_donors && n_donors > 0) {
        std::fill(d_sg.begin(), d_sg.end(), 0.0);
        std::fill(d_sg2.begin(), d_sg2.end(), 0.0);
        for (std::size_t k = 0; k < gene.size; ++k) {
          const int d = cell_donor[gene.index[k]];
          const double v = gene.data[k];
          d_sg[d] += v;
          d_sg2[d] += v * v;
        }
      }
      if (has_folds && n_folds >= 2) {
        std::fill(f_sg.begin(), f_sg.end(), 0.0);
        std::fill(f_sg2.begin(), f_sg2.end(), 0.0);
        for (std::size_t k = 0; k < gene.size; ++k) {
          const int f = cell_fold[gene.index[k]];
          const double v = gene.data[k];
          f_sg[f] += v;
          f_sg2[f] += v * v;
        }
      }

      const auto& cands = gene_to_cands[g];
      for (int c_idx : cands) {
        const int p = cand_peak[c_idx] - 1;
        const int slot = peak_to_slot[p];
        if (!peak_meta_ok[p] || slot < 0 || bg_pools[slot].empty()) continue;

        const double r_obs = sparse_unit_dot(peaks, p, g_unit.data(), peak);
        if (!std::isfinite(r_obs)) continue;

        const auto& pool = bg_pools[slot];
        double bg_m = 0.0, bg_m2 = 0.0;
        int n_valid_bg = 0, n_ge_abs = 0, n_ge_pos = 0;
        const double abs_obs = std::fabs(r_obs);

        for (int q : pool) {
          const double rb = sparse_unit_dot(peaks, q, g_unit.data(), background);
          if (!std::isfinite(rb)) continue;
          ++n_valid_bg;
          const double d = rb - bg_m;
          bg_m += d / static_cast<double>(n_valid_bg);
          bg_m2 += d * (rb - bg_m);
          if (std::fabs(rb) >= abs_obs) ++n_ge_abs;
          if (rb >= r_obs) ++n_ge_pos;
        }
        if (n_valid_bg < 10) continue;
        const double bg_sd = std::sqrt(bg_m2 / static_cast<double>(n_valid_bg - 1));
        const double z = (bg_sd > 1e-12) ? ((r_obs - bg_m) / bg_sd) : NA_REAL;
        const double p_emp = static_cast<double>(n_ge_abs + 1) / static_cast<double>(n_valid_bg + 1);
        const double p_emp_pos = static_cast<double>(n_ge_pos + 1) / static_cast<double>(n_valid_bg + 1);
        const double p_norm = std::isfinite(z) ? std::erfc(std::fabs(z) / std::sqrt(2.0)) : NA_REAL;

        out_r[c_idx] = r_obs;
        out_bg_mean[c_idx] = bg_m;
        out_bg_sd[c_idx] = bg_sd;
        out_z[c_idx] = z;
        out_p_emp[c_idx] = p_emp;
        out_p_emp_pos[c_idx] = p_emp_pos;
        out_p_norm[c_idx] = p_norm;
        out_bg_dacc[c_idx] = bg_acc_err[slot];
        out_bg_dgc[c_idx] = bg_gc_err[slot];
        out_bg_dwid[c_idx] = bg_wid_err[slot];

        // Single-pass sparse peak sufficient stats for TRUE donor cross-fitting & LODO concordance
        double tot_sgp = 0.0;
        const double tot_sp = peaks.sum_x[p];
        const double tot_sp2 = peaks.sum_x2[p];

        if ((has_folds && n_folds >= 2) || (has_donors && n_donors > 0)) {
          if (has_folds && n_folds >= 2) {
            std::fill(f_sp.begin(), f_sp.end(), 0.0);
            std::fill(f_sp2.begin(), f_sp2.end(), 0.0);
            std::fill(f_sgp.begin(), f_sgp.end(), 0.0);
          }
          if (has_donors && n_donors > 0) {
            std::fill(d_sp.begin(), d_sp.end(), 0.0);
            std::fill(d_sp2.begin(), d_sp2.end(), 0.0);
            std::fill(d_sgp.begin(), d_sgp.end(), 0.0);
          }
          for (std::size_t k = 0; k < peak.size; ++k) {
            const int cell = peak.index[k];
            const double pv = peak.data[k];
            const double gv = g_raw[cell];
            const double gp = gv * pv;
            tot_sgp += gp;
            if (has_folds && n_folds >= 2) {
              const int f = cell_fold[cell];
              f_sp[f] += pv;
              f_sp2[f] += pv * pv;
              f_sgp[f] += gp;
            }
            if (has_donors && n_donors > 0) {
              const int d = cell_donor[cell];
              d_sp[d] += pv;
              d_sp2[d] += pv * pv;
              d_sgp[d] += gp;
            }
          }
        }

        // True K-fold donor cross-fitting: train on (-f), evaluate signed replication on held-out fold f
        if (has_folds && n_folds >= 2) {
          double sum_signed = 0.0;
          int n_agree = 0, n_oof = 0;
          for (int f = 0; f < n_folds; ++f) {
            const int n_val = fold_counts[f];
            const int n_trn = n_cells - n_val;
            if (n_val < 10 || n_trn < 10) continue;
            const double r_trn = corr_from_suff_stats(
                n_trn, tot_sg - f_sg[f], tot_sg2 - f_sg2[f],
                tot_sp - f_sp[f], tot_sp2 - f_sp2[f], tot_sgp - f_sgp[f]);
            const double r_val = corr_from_suff_stats(
                n_val, f_sg[f], f_sg2[f], f_sp[f], f_sp2[f], f_sgp[f]);
            if (std::isfinite(r_trn) && std::isfinite(r_val) && r_trn != 0.0) {
              const double sgn = (r_trn > 0.0) ? 1.0 : -1.0;
              sum_signed += sgn * r_val;
              if ((r_trn > 0.0 && r_val > 0.0) || (r_trn < 0.0 && r_val < 0.0)) ++n_agree;
              ++n_oof;
            }
          }
          if (n_oof > 0) {
            out_oof_signed_r[c_idx] = sum_signed / static_cast<double>(n_oof);
            out_oof_sign_agree[c_idx] = static_cast<double>(n_agree) / static_cast<double>(n_oof);
          }
        }

        // True Leave-One-Donor-Out (LODO) replication: sign of r_{-d} vs r_d (zero circularity!)
        if (has_donors && n_donors > 0) {
          donor_rs.clear();
          int n_lodo_conc = 0, n_lodo_tot = 0;
          for (int d = 0; d < n_donors; ++d) {
            const int nd = donor_counts[d];
            if (nd < min_donor_cells) continue;
            const double rd = corr_from_suff_stats(
                nd, d_sg[d], d_sg2[d], d_sp[d], d_sp2[d], d_sgp[d]);
            if (!std::isfinite(rd)) continue;
            donor_rs.push_back(rd);
            const int n_other = n_cells - nd;
            if (n_other >= min_donor_cells) {
              const double r_other = corr_from_suff_stats(
                  n_other, tot_sg - d_sg[d], tot_sg2 - d_sg2[d],
                  tot_sp - d_sp[d], tot_sp2 - d_sp2[d], tot_sgp - d_sgp[d]);
              if (std::isfinite(r_other) && r_other != 0.0) {
                ++n_lodo_tot;
                if ((r_other > 0.0 && rd > 0.0) || (r_other < 0.0 && rd < 0.0)) {
                  ++n_lodo_conc;
                }
              }
            }
          }
          const int nd_ok = static_cast<int>(donor_rs.size());
          out_n_donors[c_idx] = nd_ok;
          if (nd_ok > 0) {
            std::sort(donor_rs.begin(), donor_rs.end());
            out_donor_med[c_idx] = (nd_ok % 2 == 1)
                ? donor_rs[nd_ok / 2]
                : 0.5 * (donor_rs[nd_ok / 2 - 1] + donor_rs[nd_ok / 2]);
          }
          if (n_lodo_tot > 0) {
            out_donor_lodo_conc[c_idx] = static_cast<double>(n_lodo_conc) / static_cast<double>(n_lodo_tot);
          }
        }
      }
    }
  }

  if (peaks.failed || genes.failed) stop("Cannot read temporary cis rows");
  return DataFrame::create(
      Named("gene_idx") = cand_gene,
      Named("peak_idx") = cand_peak,
      Named("distance") = cand_dist,
      Named("r_obs") = out_r,
      Named("bg_mean") = out_bg_mean,
      Named("bg_sd") = out_bg_sd,
      Named("z_matched") = out_z,
      Named("p_emp") = out_p_emp,
      Named("p_emp_pos") = out_p_emp_pos,
      Named("p_norm") = out_p_norm,
      Named("oof_signed_r") = out_oof_signed_r,
      Named("oof_sign_agree") = out_oof_sign_agree,
      Named("donor_median_r") = out_donor_med,
      Named("donor_lodo_concordance") = out_donor_lodo_conc,
      Named("n_donors_tested") = out_n_donors,
      Named("bg_delta_acc") = out_bg_dacc,
      Named("bg_delta_gc") = out_bg_dgc,
      Named("bg_delta_width") = out_bg_dwid);
}
