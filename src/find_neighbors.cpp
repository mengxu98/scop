#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "numeric_utils.h"
#define __ERROR_PRINTER_OVERRIDE__ REprintf
#include <annoylib.h>
#undef __ERROR_PRINTER_OVERRIDE__
#include <kissrandom.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include "coordinate_index.h"
#include <optional>
#include <limits>
#include <thread>
#include <vector>
#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#elif defined(__aarch64__)
#include <arm_neon.h>
#endif
#include "dynload.h"
#include "thread_utils.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static int core_count(int requested, int jobs) {
  int n = requested > 0 ? requested :
    static_cast<int>(std::thread::hardware_concurrency());
  if (n < 1) n = 1;
  if (jobs > 0 && n > jobs) n = jobs;
  return n;
}

static float squared_distance(const float* a, const float* b, int width) {
  float total = 0.0f;
  for (int pos = 0; pos < width; ++pos) {
    const float delta = a[pos] - b[pos];
    total += delta * delta;
  }
  return total;
}

struct Candidate {
  float distance;
  int index;
};

static bool worse_candidate(const Candidate& a, const Candidate& b) {
  if (a.distance == b.distance) return a.index < b.index;
  return a.distance < b.distance;
}

typedef void (*matrix_multiply_f32)(int, int, int, int, int, int, float,
                                    const float*, int, const float*, int,
                                    float, float*, int);

static matrix_multiply_f32 runtime_sgemm() {
  static matrix_multiply_f32 fn = NULL;
  static bool loaded = false;
  if (!loaded) {
    loaded = true;
    void* self = open_dynamic_library(NULL);
    if (self != NULL) {
      fn = reinterpret_cast<matrix_multiply_f32>(find_dynamic_symbol(self, "cblas_sgemm"));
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
        fn = reinterpret_cast<matrix_multiply_f32>(find_dynamic_symbol(handle, "cblas_sgemm"));
      }
    }
  }
  return fn;
}

static void sorted_from_heap(std::vector<Candidate>& heap,
                             int* idx_out,
                             int query,
                             const std::vector<float>& norms,
                             float* dist_out,
                             int rows) {
  std::sort_heap(heap.begin(), heap.end(), worse_candidate);
  for (int rank = 0; rank < static_cast<int>(heap.size()); ++rank) {
    const int ref = heap[rank].index;
    float value = norms[query] + heap[rank].distance;
    if (value < 0.0f) value = 0.0f;
    idx_out[query + rank * rows] = ref + 1;
    dist_out[query + rank * rows] = value;
  }
}

static inline void replace_heap_root(std::vector<Candidate>& heap, Candidate c) {
  const std::size_t n = heap.size();
  std::size_t hole = 0;
  while (true) {
    std::size_t child = (hole << 1) + 1;
    if (child >= n) break;
    if (child + 1 < n && worse_candidate(heap[child], heap[child + 1])) {
      ++child;
    }
    if (!worse_candidate(c, heap[child])) break;
    heap[hole] = heap[child];
    hole = child;
  }
  heap[hole] = c;
}

static bool exact_blas(const std::vector<float>& data,
                       int rows,
                       int cols,
                       int neighbors,
                       int cores,
                       int* idx_out,
                       float* dist_out) {
  matrix_multiply_f32 sgemm = runtime_sgemm();
  if (sgemm == NULL) return false;

  const int workers = core_count(cores, rows);
  std::vector<float> norms(static_cast<size_t>(rows));
  for (int row = 0; row < rows; ++row) {
    const float* current = data.data() + static_cast<size_t>(row) * cols;
    float total = 0.0f;
    for (int col = 0; col < cols; ++col) {
      total += current[col] * current[col];
    }
    norms[row] = total;
  }

  const long tile_mb = 4L;
  long tile = (tile_mb << 20) /
    (static_cast<long>(rows) * static_cast<long>(sizeof(float)));
  int tile_rows = tile < 64L ? 64 : static_cast<int>(tile);
  if (tile_rows > rows) tile_rows = rows;

  std::vector<float> scores(static_cast<size_t>(tile_rows) * rows);
  enum { row_major = 101, no_trans = 111, trans = 112 };

  const int gemm_threads = std::max(1, std::min(workers, std::max(1, (cols + 7) / 8)));
  const int previous_blas = blas_get_num_threads();
  blas_set_num_threads(gemm_threads);
  const float* norms_ptr = norms.data();

  for (int first = 0; first < rows; first += tile_rows) {
    const int count = std::min(tile_rows, rows - first);
    sgemm(
      row_major,
      no_trans,
      trans,
      count,
      rows,
      cols,
      -2.0f,
      data.data() + static_cast<size_t>(first) * cols,
      cols,
      data.data(),
      cols,
      0.0f,
      scores.data(),
      rows
    );

#ifdef _OPENMP
#pragma omp parallel num_threads(workers)
    {
      std::vector<Candidate> heap(static_cast<size_t>(neighbors));
#pragma omp for schedule(static)
      for (int local = 0; local < count; ++local) {
        const int query = first + local;
        const float* score_row = scores.data() + static_cast<size_t>(local) * rows;
        for (int ref = 0; ref < neighbors; ++ref) {
          heap[ref] = Candidate{norms_ptr[ref] + score_row[ref], ref};
        }
        std::make_heap(heap.begin(), heap.end(), worse_candidate);
        float worst_dist = heap.front().distance;
        for (int ref = neighbors; ref < rows; ++ref) {
          const float value = norms_ptr[ref] + score_row[ref];
          if (value < worst_dist) {
            replace_heap_root(heap, Candidate{value, ref});
            worst_dist = heap.front().distance;
          }
        }
        sorted_from_heap(heap, idx_out, query, norms, dist_out, rows);
      }
    }
#else
    std::vector<std::thread> workers_pool;
    workers_pool.reserve(static_cast<size_t>(workers));
    for (int worker = 0; worker < workers; ++worker) {
      workers_pool.emplace_back([&, worker]() {
        std::vector<Candidate> heap(static_cast<size_t>(neighbors));
        for (int local = worker; local < count; local += workers) {
          const int query = first + local;
          const float* score_row = scores.data() + static_cast<size_t>(local) * rows;
          for (int ref = 0; ref < neighbors; ++ref) {
            heap[ref] = Candidate{norms_ptr[ref] + score_row[ref], ref};
          }
          std::make_heap(heap.begin(), heap.end(), worse_candidate);
          float worst_dist = heap.front().distance;
          for (int ref = neighbors; ref < rows; ++ref) {
            const float value = norms_ptr[ref] + score_row[ref];
            if (value < worst_dist) {
              replace_heap_root(heap, Candidate{value, ref});
              worst_dist = heap.front().distance;
            }
          }
          sorted_from_heap(heap, idx_out, query, norms, dist_out, rows);
        }
      });
    }
    for (std::thread& worker : workers_pool) worker.join();
#endif
  }
  if (previous_blas > 0) {
    blas_set_num_threads(previous_blas);
  }
  return true;
}

static void insert_candidate(std::vector<Candidate>& heap, Candidate candidate) {
  if (candidate.distance < heap.front().distance ||
      (candidate.distance == heap.front().distance &&
       candidate.index < heap.front().index)) {
    std::pop_heap(heap.begin(), heap.end(), worse_candidate);
    heap.back() = candidate;
    std::push_heap(heap.begin(), heap.end(), worse_candidate);
  }
}

static void exact_worker(const std::vector<float>& data,
                         int rows,
                         int cols,
                         int neighbors,
                         int begin,
                         int end,
                         int* output) {
  std::vector<Candidate> heap(static_cast<size_t>(neighbors));
  for (int query = begin; query < end; ++query) {
    const float* query_row = data.data() + static_cast<size_t>(query) * cols;
    for (int ref = 0; ref < neighbors; ++ref) {
      heap[ref] = Candidate{
        squared_distance(query_row, data.data() + static_cast<size_t>(ref) * cols, cols),
        ref
      };
    }
    std::make_heap(heap.begin(), heap.end(), worse_candidate);
    for (int ref = neighbors; ref < rows; ++ref) {
      insert_candidate(heap, Candidate{
        squared_distance(query_row, data.data() + static_cast<size_t>(ref) * cols, cols),
        ref
      });
    }
    std::sort_heap(heap.begin(), heap.end(), worse_candidate);
    for (int rank = 0; rank < neighbors; ++rank) {
      output[query + rank * rows] = heap[rank].index + 1;
    }
  }
}

static void cross_knn_worker(const std::vector<float>& reference,
                             const std::vector<float>& query,
                             const std::vector<float>& reference_norms,
                             const std::vector<float>& query_norms,
                             int reference_rows,
                             int query_rows,
                             int cols,
                             int neighbors,
                             bool cosine,
                             const scop::CoordinateIndex<float>* index,
                             int begin,
                             int end,
                             int* idx_output,
                             double* distance_output) {
  std::vector<Candidate> heap(static_cast<size_t>(neighbors));
  for (int query_row = begin; query_row < end; ++query_row) {
    const float* current = query.data() +
      static_cast<size_t>(query_row) * cols;
    if (index != nullptr) {
      heap.clear();
      index->search(current, [&]() {
        return heap.size() < static_cast<size_t>(neighbors) ?
          std::numeric_limits<float>::infinity() : heap.front().distance;
      }, [&](int id) {
        const Candidate c{squared_distance(current, index->point(id), cols), id};
        if (heap.size() < static_cast<size_t>(neighbors)) {
          heap.push_back(c);
          std::push_heap(heap.begin(), heap.end(), worse_candidate);
        } else {
          insert_candidate(heap, c);
        }
      });
    } else {
      for (int reference_row = 0; reference_row < neighbors; ++reference_row) {
        const float* candidate = reference.data() +
          static_cast<size_t>(reference_row) * cols;
        float distance = 0.0f;
        if (cosine) {
          for (int col = 0; col < cols; ++col) {
            distance += current[col] * candidate[col];
          }
          distance = 1.0f - distance /
            (query_norms[query_row] * reference_norms[reference_row]);
        } else {
          distance = squared_distance(current, candidate, cols);
        }
        heap[reference_row] = Candidate{distance, reference_row};
      }
      std::make_heap(heap.begin(), heap.end(), worse_candidate);
      for (int reference_row = neighbors; reference_row < reference_rows;
           ++reference_row) {
        const float* candidate = reference.data() +
          static_cast<size_t>(reference_row) * cols;
        float distance = 0.0f;
        if (cosine) {
          for (int col = 0; col < cols; ++col) {
            distance += current[col] * candidate[col];
          }
          distance = 1.0f - distance /
            (query_norms[query_row] * reference_norms[reference_row]);
        } else {
          distance = squared_distance(current, candidate, cols);
        }
        insert_candidate(heap, Candidate{distance, reference_row});
      }
    }
    std::sort_heap(heap.begin(), heap.end(), worse_candidate);
    for (int rank = 0; rank < neighbors; ++rank) {
      float distance = heap[rank].distance;
      if (!cosine) distance = std::sqrt(std::max(0.0f, distance));
      idx_output[query_row + rank * query_rows] = heap[rank].index + 1;
      distance_output[query_row + rank * query_rows] = distance;
    }
  }
}

// [[Rcpp::export]]
Rcpp::IntegerMatrix exact_knn_f32(Rcpp::NumericMatrix data,
                                 int k,
                                 int cores) {
  const int rows = data.nrow();
  const int dims = data.ncol();
  if (rows <= 0 || dims <= 0 || k <= 0 || k > rows) {
    thisutils::log_message("invalid exact kNN dimensions", "error");
  }
  std::vector<float> packed = matrix_as_row_float(data);
  Rcpp::IntegerMatrix neighbors(rows, k);
  int* out = INTEGER(neighbors);
  std::vector<float> distances(static_cast<size_t>(rows) * k);
  if (exact_blas(packed, rows, dims, k, cores, out, distances.data())) {
    return neighbors;
  }
  const int workers = core_count(cores, rows);
  std::vector<std::thread> pool;
  pool.reserve(static_cast<size_t>(workers));
  for (int worker = 0; worker < workers; ++worker) {
    const int begin = static_cast<int>(
      static_cast<int64_t>(worker) * rows / workers);
    const int end = static_cast<int>(
      static_cast<int64_t>(worker + 1) * rows / workers);
    pool.emplace_back(exact_worker, std::cref(packed), rows, dims, k,
                      begin, end, out);
  }
  for (std::thread& worker : pool) worker.join();
  return neighbors;
}

// Single-thread exact Euclidean kNN in double precision:
// Uses exact double-precision KD-tree (CoordinateIndex<double>) for low dimensions (<= 8),
// otherwise BLAS-tiled cblas_sgemm shortlist with exact double-precision refinement.
// [[Rcpp::export]]
SEXP exact_knn_d64_cpp(Rcpp::NumericMatrix data,
                       int k,
                       bool exclude_self = true,
                       int cores = 1) {
  const int rows = data.nrow();
  const int dims = data.ncol();
  if (rows < 256 || dims <= 0 || k <= 0 || k >= rows) {
    return R_NilValue;
  }

  // Pack original double coordinates row-major
  std::vector<double> packed_f64(static_cast<std::size_t>(rows) * dims);
  const double* dp = REAL(data);
  bool all_finite = true;
  for (int col = 0; col < dims; ++col) {
    const double* src = dp + static_cast<std::size_t>(col) * rows;
    for (int r = 0; r < rows; ++r) {
      const double v = src[r];
      if (!std::isfinite(v)) all_finite = false;
      packed_f64[static_cast<std::size_t>(r) * dims + col] = v;
    }
  }
  if (!all_finite) {
    return R_NilValue;
  }

  Rcpp::IntegerMatrix idx_out = Rcpp::no_init_matrix(rows, k);
  Rcpp::NumericMatrix dist_out = Rcpp::no_init_matrix(rows, k);
  int* idx_p = INTEGER(idx_out);
  double* dist_p = REAL(dist_out);

  if (dims <= 8 && k <= 64) {
    scop::CoordinateIndex<double> kd(packed_f64, dims, rows);
    struct CandD {
      double d2;
      int idx;
    };
    auto worse_d = [](const CandD& a, const CandD& b) {
      if (a.d2 == b.d2) return a.idx < b.idx;
      return a.d2 < b.d2;
    };
    std::vector<CandD> heap;
    heap.reserve(static_cast<std::size_t>(k));
    const double inf_d = std::numeric_limits<double>::infinity();
    for (int i = 0; i < rows; ++i) {
      const double* qi = packed_f64.data() + static_cast<std::size_t>(i) * dims;
      heap.clear();
      kd.search(
        qi,
        [&]() -> double {
          return static_cast<int>(heap.size()) < k ? inf_d : heap.front().d2;
        },
        [&](int id) {
          if (exclude_self && id == i) return;
          const double* rj = kd.point(id);
          double d2 = 0.0;
          for (int m = 0; m < dims; ++m) {
            const double diff = qi[m] - rj[m];
            d2 += diff * diff;
          }
          if (static_cast<int>(heap.size()) < k) {
            heap.push_back(CandD{d2, id});
            std::push_heap(heap.begin(), heap.end(), worse_d);
          } else if (d2 < heap.front().d2 ||
                     (d2 == heap.front().d2 && id < heap.front().idx)) {
            std::pop_heap(heap.begin(), heap.end(), worse_d);
            heap.back() = CandD{d2, id};
            std::push_heap(heap.begin(), heap.end(), worse_d);
          }
        }
      );
      if (static_cast<int>(heap.size()) < k) {
        return R_NilValue;
      }
      std::sort_heap(heap.begin(), heap.end(), worse_d);
      for (int rank = 0; rank < k; ++rank) {
        idx_p[static_cast<std::size_t>(rank) * rows + i] = heap[rank].idx + 1;
        dist_p[static_cast<std::size_t>(rank) * rows + i] = std::sqrt(heap[rank].d2);
      }
    }
    return Rcpp::List::create(
      Rcpp::Named("idx") = idx_out,
      Rcpp::Named("dist") = dist_out
    );
  }

  if (runtime_sgemm() == NULL) {
    return R_NilValue;
  }
  const int margin = 16;
  const int k_cand = std::min(rows, k + margin + (exclude_self ? 1 : 0));
  std::vector<float> packed_f32(packed_f64.size());
  for (std::size_t idx = 0; idx < packed_f64.size(); ++idx) {
    packed_f32[idx] = static_cast<float>(packed_f64[idx]);
  }
  std::vector<int> cand_idx(static_cast<std::size_t>(rows) * k_cand);
  std::vector<float> cand_dist(static_cast<std::size_t>(rows) * k_cand);
  if (!exact_blas(packed_f32, rows, dims, k_cand, cores, cand_idx.data(), cand_dist.data())) {
    return R_NilValue;
  }
  std::vector<float>().swap(packed_f32);
  std::vector<float>().swap(cand_dist);

  std::vector<std::pair<double, int>> refined;
  refined.reserve(static_cast<std::size_t>(k_cand));
  for (int i = 0; i < rows; ++i) {
    const double* qi = packed_f64.data() + static_cast<std::size_t>(i) * dims;
    refined.clear();
    for (int c = 0; c < k_cand; ++c) {
      const int j = cand_idx[static_cast<std::size_t>(c) * rows + i] - 1;
      if (j < 0 || j >= rows) continue;
      if (exclude_self && j == i) continue;
      const double* rj = packed_f64.data() + static_cast<std::size_t>(j) * dims;
      double d2 = 0.0;
      for (int m = 0; m < dims; ++m) {
        const double diff = qi[m] - rj[m];
        d2 += diff * diff;
      }
      refined.emplace_back(d2, j);
    }
    if (static_cast<int>(refined.size()) < k) {
      return R_NilValue;
    }
    std::partial_sort(refined.begin(), refined.begin() + k, refined.end(),
                      [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
                        if (a.first != b.first) return a.first < b.first;
                        return a.second < b.second;
                      });
    for (int rank = 0; rank < k; ++rank) {
      idx_p[static_cast<std::size_t>(rank) * rows + i] = refined[rank].second + 1;
      dist_p[static_cast<std::size_t>(rank) * rows + i] = std::sqrt(refined[rank].first);
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("idx") = idx_out,
    Rcpp::Named("dist") = dist_out
  );
}

// [[Rcpp::export]]
Rcpp::List cross_knn_f32(Rcpp::NumericMatrix reference,
                         Rcpp::NumericMatrix query,
                         int k,
                         std::string metric,
                         int cores) {
  const int reference_rows = reference.nrow();
  const int query_rows = query.nrow();
  const int dims = reference.ncol();
  const bool cosine = metric == "cosine";
  if (reference_rows <= 0 || query_rows <= 0 || dims <= 0 ||
      query.ncol() != dims || k <= 0 || k > reference_rows ||
      (!cosine && metric != "euclidean")) {
    thisutils::log_message("invalid cross kNN dimensions or metric", "error");
  }

  std::vector<float> reference_packed = matrix_as_row_float(reference);
  std::vector<float> query_packed = matrix_as_row_float(query);
  for (size_t i = 0; i < reference_packed.size(); ++i) {
    if (!std::isfinite(reference_packed[i])) {
      thisutils::log_message("cross kNN requires finite reference values", "error");
    }
  }
  for (size_t i = 0; i < query_packed.size(); ++i) {
    if (!std::isfinite(query_packed[i])) {
      thisutils::log_message("cross kNN requires finite query values", "error");
    }
  }

  std::vector<float> reference_norms(static_cast<size_t>(reference_rows), 1.0f);
  std::vector<float> query_norms(static_cast<size_t>(query_rows), 1.0f);
  if (cosine) {
    for (int row = 0; row < reference_rows; ++row) {
      const float* current = reference_packed.data() +
        static_cast<size_t>(row) * dims;
      float norm_sq = 0.0f;
      for (int col = 0; col < dims; ++col) norm_sq += current[col] * current[col];
      if (!(norm_sq > 0.0f) || !std::isfinite(norm_sq)) {
        thisutils::log_message("cross cosine kNN requires non-zero finite reference rows", "error");
      }
      reference_norms[row] = std::sqrt(norm_sq);
    }
    for (int row = 0; row < query_rows; ++row) {
      const float* current = query_packed.data() +
        static_cast<size_t>(row) * dims;
      float norm_sq = 0.0f;
      for (int col = 0; col < dims; ++col) norm_sq += current[col] * current[col];
      if (!(norm_sq > 0.0f) || !std::isfinite(norm_sq)) {
        thisutils::log_message("cross cosine kNN requires non-zero finite query rows", "error");
      }
      query_norms[row] = std::sqrt(norm_sq);
    }
  }

  Rcpp::IntegerMatrix idx(query_rows, k);
  Rcpp::NumericMatrix distance(query_rows, k);
  std::optional<scop::CoordinateIndex<float>> index;
  if (!cosine && dims <= 6 && reference_rows >= 1024 && query_rows >= 512 &&
      k <= 64) {
    index.emplace(reference_packed, dims, reference_rows);
  }
  const int workers = core_count(cores, query_rows);
  std::vector<std::thread> pool;
  pool.reserve(static_cast<size_t>(workers));
  for (int worker = 0; worker < workers; ++worker) {
    const int begin = static_cast<int>(
      static_cast<int64_t>(worker) * query_rows / workers);
    const int end = static_cast<int>(
      static_cast<int64_t>(worker + 1) * query_rows / workers);
    pool.emplace_back(
      cross_knn_worker,
      std::cref(reference_packed),
      std::cref(query_packed),
      std::cref(reference_norms),
      std::cref(query_norms),
      reference_rows,
      query_rows,
      dims,
      k,
      cosine,
      index ? &*index : nullptr,
      begin,
      end,
      INTEGER(idx),
      REAL(distance)
    );
  }
  for (std::thread& worker : pool) worker.join();
  return Rcpp::List::create(
    Rcpp::Named("idx") = idx,
    Rcpp::Named("distance") = distance
  );
}

template <typename Distance>
class FastAnnoyIndex : public Annoy::AnnoyIndex<
  int32_t, float, Distance, Kiss64Random,
  Annoy::AnnoyIndexSingleThreadedBuildPolicy
> {
  using Base = Annoy::AnnoyIndex<
    int32_t, float, Distance, Kiss64Random,
    Annoy::AnnoyIndexSingleThreadedBuildPolicy
  >;
  using Node = typename Distance::template Node<int32_t, float>;
  using PqEntry = std::pair<float, int32_t>;

 public:
  explicit FastAnnoyIndex(int f) : Base(f) {}

  void query_batch(
      const float* queries,
      bool self_query,
      int n_q,
      int k,
      int search_k_arg,
      bool need_distance,
      bool cosine_post,
      int* ip,
      double* dp) const {
    const int n_ref = static_cast<int>(this->_n_items);
    const std::size_t search_k = (search_k_arg == -1)
      ? static_cast<std::size_t>(k) * this->_roots.size()
      : static_cast<std::size_t>(std::max(0, search_k_arg));

    std::vector<uint8_t> v_node_buf(this->_s);
    std::vector<PqEntry> pq;
    pq.reserve(this->_roots.size() * 8 + 64);
    std::vector<uint32_t> visited(static_cast<std::size_t>(n_ref), 0u);
    uint32_t stamp = 0u;
    std::vector<std::pair<float, int32_t>> nns_dist;
    const std::size_t cap_hint = std::min<std::size_t>(
      static_cast<std::size_t>(n_ref),
      search_k < static_cast<std::size_t>(n_ref) ? search_k + 64 : static_cast<std::size_t>(n_ref)
    );
    nns_dist.reserve(cap_hint);

    auto pq_less = [](const PqEntry& a, const PqEntry& b) {
      if (a.first != b.first) return a.first < b.first;
      return a.second < b.second;
    };
    auto pq_push = [&](float d, int32_t idx) {
      pq.emplace_back(d, idx);
      std::size_t pos = pq.size() - 1;
      while (pos > 0) {
        const std::size_t parent = (pos - 1) >> 2;
        if (!pq_less(pq[parent], pq[pos])) break;
        std::swap(pq[parent], pq[pos]);
        pos = parent;
      }
    };
    auto pq_pop = [&]() -> PqEntry {
      const PqEntry top = pq.front();
      const PqEntry last = pq.back();
      pq.pop_back();
      if (!pq.empty()) {
        std::size_t hole = 0;
        const std::size_t sz = pq.size();
        for (std::size_t child = 1; child < sz; child = (hole << 2) + 1) {
          std::size_t best = child;
          const std::size_t end = std::min(child + 4, sz);
          for (++child; child < end; ++child) {
            if (pq_less(pq[best], pq[child])) best = child;
          }
          if (!pq_less(last, pq[best])) break;
          pq[hole] = pq[best];
          hole = best;
        }
        pq[hole] = last;
      }
      return top;
    };

    const float init_val = Distance::template pq_initial_value<float>();
    const int dims = this->_f;
    const std::size_t n_roots = this->_roots.size();
    const int32_t* roots_ptr = this->_roots.data();
    const int32_t leaf_k = this->_K;

    for (int qi = 0; qi < n_q; ++qi) {
      const Node* v_node_ptr = nullptr;
      const float* v_vec = nullptr;
      if (self_query) {
        v_node_ptr = this->_get(qi);
        v_vec = v_node_ptr->v;
      } else {
        Node* vn = reinterpret_cast<Node*>(v_node_buf.data());
        Distance::template zero_value<Node>(vn);
        v_vec = queries + static_cast<std::size_t>(qi) * dims;
        std::memcpy(vn->v, v_vec, static_cast<std::size_t>(dims) * sizeof(float));
        Distance::init_node(vn, dims);
        v_node_ptr = vn;
      }

      if (++stamp == 0u) {
        std::fill(visited.begin(), visited.end(), 0u);
        stamp = 1u;
      }
      pq.clear();
      for (std::size_t r = 0; r < n_roots; ++r) {
        pq_push(init_val, roots_ptr[r]);
      }

      nns_dist.clear();
      std::size_t raw_count = 0;
      while (raw_count < search_k && !pq.empty()) {
        const PqEntry top = pq_pop();
        const float d = top.first;
        const int32_t node_id = top.second;
        const Node* nd = this->_get(node_id);
        if (nd->n_descendants == 1 && node_id < n_ref) {
          ++raw_count;
          if (visited[node_id] != stamp) {
            visited[node_id] = stamp;
            nns_dist.emplace_back(Distance::distance(v_node_ptr, nd, dims), node_id);
          }
        } else if (nd->n_descendants <= leaf_k) {
          const int32_t* dst = nd->children;
          const int32_t cnt = nd->n_descendants;
          raw_count += static_cast<std::size_t>(cnt);
          for (int32_t c = 0; c < cnt; ++c) {
            const int32_t j = dst[c];
            if (j >= 0 && j < n_ref && visited[j] != stamp) {
              visited[j] = stamp;
              const Node* nj = this->_get(j);
              if (nj->n_descendants == 1) {
                nns_dist.emplace_back(Distance::distance(v_node_ptr, nj, dims), j);
              }
            }
          }
        } else {
          const float margin = Distance::margin(nd, v_vec, dims);
          pq_push(Distance::pq_distance(d, margin, 1), static_cast<int32_t>(nd->children[1]));
          pq_push(Distance::pq_distance(d, margin, 0), static_cast<int32_t>(nd->children[0]));
        }
      }

      const std::size_t m = nns_dist.size();
      const int found = static_cast<int>(std::min<std::size_t>(static_cast<std::size_t>(k), m));
      if (found > 0) {
        std::partial_sort(nns_dist.begin(), nns_dist.begin() + found, nns_dist.end());
      }
      for (int r = 0; r < found; ++r) {
        ip[qi + static_cast<std::size_t>(r) * n_q] = static_cast<int>(nns_dist[r].second) + 1;
        if (need_distance) {
          double dv = static_cast<double>(Distance::normalized_distance(nns_dist[r].first));
          if (cosine_post) dv = 0.5 * dv * dv;
          dp[qi + static_cast<std::size_t>(r) * n_q] = dv;
        }
      }
      for (int r = found; r < k; ++r) {
        ip[qi + static_cast<std::size_t>(r) * n_q] = NA_INTEGER;
        if (need_distance) dp[qi + static_cast<std::size_t>(r) * n_q] = NA_REAL;
      }
    }
  }
};

template <typename Distance>
static Rcpp::List annoy_knn_impl(const std::vector<float>& ref_packed,
                                 const std::vector<float>& query_packed,
                                 bool self_query,
                                 int n_ref,
                                 int n_q,
                                 int dims,
                                 int k,
                                 int n_trees,
                                 int search_k,
                                 bool need_distance,
                                 bool cosine_post) {
  FastAnnoyIndex<Distance> index(dims);
  for (int i = 0; i < n_ref; ++i) {
    if (!index.add_item(i, ref_packed.data() + static_cast<std::size_t>(i) * dims)) {
      Rcpp::stop("Failed to add a reference vector to the Annoy index");
    }
  }
  if (!index.build(n_trees)) Rcpp::stop("Failed to build the Annoy index");

  Rcpp::IntegerMatrix idx_out = Rcpp::no_init_matrix(n_q, k);
  int* ip = INTEGER(idx_out);
  Rcpp::NumericMatrix dist_out;
  double* dp = nullptr;
  if (need_distance) {
    dist_out = Rcpp::no_init_matrix(n_q, k);
    dp = REAL(dist_out);
  }

  index.query_batch(
    self_query ? nullptr : query_packed.data(),
    self_query, n_q, k, search_k, need_distance, cosine_post, ip, dp
  );

  if (need_distance) {
    return Rcpp::List::create(
      Rcpp::Named("idx") = idx_out,
      Rcpp::Named("distance") = dist_out
    );
  }
  return Rcpp::List::create(
    Rcpp::Named("idx") = idx_out,
    Rcpp::Named("distance") = R_NilValue
  );
}

#if defined(__x86_64__) && defined(__GNUC__)
__attribute__((target("avx2,no-fma")))
static inline float avx2_sq_euclid_f32(const float* x, const float* y, int f) {
  __m256 acc0 = _mm256_setzero_ps();
  __m256 acc1 = _mm256_setzero_ps();
  int i = 0;
  for (; i + 16 <= f; i += 16) {
    __m256 d0 = _mm256_sub_ps(_mm256_loadu_ps(x + i), _mm256_loadu_ps(y + i));
    __m256 d1 = _mm256_sub_ps(_mm256_loadu_ps(x + i + 8), _mm256_loadu_ps(y + i + 8));
    acc0 = _mm256_add_ps(acc0, _mm256_mul_ps(d0, d0));
    acc1 = _mm256_add_ps(acc1, _mm256_mul_ps(d1, d1));
  }
  __m256 acc = _mm256_add_ps(acc0, acc1);
  for (; i + 8 <= f; i += 8) {
    __m256 d = _mm256_sub_ps(_mm256_loadu_ps(x + i), _mm256_loadu_ps(y + i));
    acc = _mm256_add_ps(acc, _mm256_mul_ps(d, d));
  }
  __m128 lo = _mm256_castps256_ps128(acc);
  __m128 hi = _mm256_extractf128_ps(acc, 1);
  __m128 s = _mm_add_ps(lo, hi);
  s = _mm_add_ps(s, _mm_movehl_ps(s, s));
  s = _mm_add_ss(s, _mm_shuffle_ps(s, s, 1));
  float res = _mm_cvtss_f32(s);
  for (; i < f; ++i) {
    const float d = x[i] - y[i];
    res += d * d;
  }
  return res;
}

__attribute__((target("avx2,no-fma")))
static inline float avx2_dot_f32(const float* x, const float* y, int f) {
  __m256 acc0 = _mm256_setzero_ps();
  __m256 acc1 = _mm256_setzero_ps();
  int i = 0;
  for (; i + 16 <= f; i += 16) {
    acc0 = _mm256_add_ps(acc0, _mm256_mul_ps(_mm256_loadu_ps(x + i), _mm256_loadu_ps(y + i)));
    acc1 = _mm256_add_ps(acc1, _mm256_mul_ps(_mm256_loadu_ps(x + i + 8), _mm256_loadu_ps(y + i + 8)));
  }
  __m256 acc = _mm256_add_ps(acc0, acc1);
  for (; i + 8 <= f; i += 8) {
    acc = _mm256_add_ps(acc, _mm256_mul_ps(_mm256_loadu_ps(x + i), _mm256_loadu_ps(y + i)));
  }
  __m128 lo = _mm256_castps256_ps128(acc);
  __m128 hi = _mm256_extractf128_ps(acc, 1);
  __m128 s = _mm_add_ps(lo, hi);
  s = _mm_add_ps(s, _mm_movehl_ps(s, s));
  s = _mm_add_ss(s, _mm_shuffle_ps(s, s, 1));
  float res = _mm_cvtss_f32(s);
  for (; i < f; ++i) {
    res += x[i] * y[i];
  }
  return res;
}

struct Avx2Euclidean : Annoy::Euclidean {
  template<typename S, typename T>
  static inline T distance(const Node<S, T>* x, const Node<S, T>* y, int f) {
    return avx2_sq_euclid_f32(x->v, y->v, f);
  }
  template<typename S, typename T>
  static inline T margin(const Node<S, T>* n, const T* y, int f) {
    return n->a + avx2_dot_f32(n->v, y, f);
  }
  template<typename S, typename T, typename Random>
  static inline bool side(const Node<S, T>* n, const T* y, int f, Random& random) {
    T dot = margin(n, y, f);
    if (dot != 0)
      return (dot > 0);
    else
      return (bool)random.flip();
  }
};

struct Avx2Angular : Annoy::Angular {
  template<typename S, typename T>
  static inline T distance(const Node<S, T>* x, const Node<S, T>* y, int f) {
    T pp = x->norm ? x->norm : avx2_dot_f32(x->v, x->v, f);
    T qq = y->norm ? y->norm : avx2_dot_f32(y->v, y->v, f);
    T pq = avx2_dot_f32(x->v, y->v, f);
    T ppqq = pp * qq;
    if (ppqq > 0) return 2.0f - 2.0f * pq / std::sqrt(ppqq);
    else return 2.0f;
  }
  template<typename S, typename T>
  static inline T margin(const Node<S, T>* n, const T* y, int f) {
    return avx2_dot_f32(n->v, y, f);
  }
  template<typename S, typename T, typename Random>
  static inline bool side(const Node<S, T>* n, const T* y, int f, Random& random) {
    T dot = margin(n, y, f);
    if (dot != 0)
      return (dot > 0);
    else
      return (bool)random.flip();
  }
};
#elif defined(__aarch64__)
static inline float neon_sq_euclid_f32(const float* x, const float* y, int f) {
  float32x4_t acc0 = vdupq_n_f32(0.0f);
  float32x4_t acc1 = vdupq_n_f32(0.0f);
  int i = 0;
  for (; i + 8 <= f; i += 8) {
    float32x4_t d0 = vsubq_f32(vld1q_f32(x + i), vld1q_f32(y + i));
    float32x4_t d1 = vsubq_f32(vld1q_f32(x + i + 4), vld1q_f32(y + i + 4));
    acc0 = vaddq_f32(acc0, vmulq_f32(d0, d0));
    acc1 = vaddq_f32(acc1, vmulq_f32(d1, d1));
  }
  float32x4_t acc = vaddq_f32(acc0, acc1);
  for (; i + 4 <= f; i += 4) {
    float32x4_t d = vsubq_f32(vld1q_f32(x + i), vld1q_f32(y + i));
    acc = vaddq_f32(acc, vmulq_f32(d, d));
  }
  float res = vaddvq_f32(acc);
  for (; i < f; ++i) {
    const float d = x[i] - y[i];
    res += d * d;
  }
  return res;
}

static inline float neon_dot_f32(const float* x, const float* y, int f) {
  float32x4_t acc0 = vdupq_n_f32(0.0f);
  float32x4_t acc1 = vdupq_n_f32(0.0f);
  int i = 0;
  for (; i + 8 <= f; i += 8) {
    acc0 = vaddq_f32(acc0, vmulq_f32(vld1q_f32(x + i), vld1q_f32(y + i)));
    acc1 = vaddq_f32(acc1, vmulq_f32(vld1q_f32(x + i + 4), vld1q_f32(y + i + 4)));
  }
  float32x4_t acc = vaddq_f32(acc0, acc1);
  for (; i + 4 <= f; i += 4) {
    acc = vaddq_f32(acc, vmulq_f32(vld1q_f32(x + i), vld1q_f32(y + i)));
  }
  float res = vaddvq_f32(acc);
  for (; i < f; ++i) {
    res += x[i] * y[i];
  }
  return res;
}

struct NeonEuclidean : Annoy::Euclidean {
  template<typename S, typename T>
  static inline T distance(const Node<S, T>* x, const Node<S, T>* y, int f) {
    return neon_sq_euclid_f32(x->v, y->v, f);
  }
  template<typename S, typename T>
  static inline T margin(const Node<S, T>* n, const T* y, int f) {
    return n->a + neon_dot_f32(n->v, y, f);
  }
  template<typename S, typename T, typename Random>
  static inline bool side(const Node<S, T>* n, const T* y, int f, Random& random) {
    T dot = margin(n, y, f);
    if (dot != 0)
      return (dot > 0);
    else
      return (bool)random.flip();
  }
};

struct NeonAngular : Annoy::Angular {
  template<typename S, typename T>
  static inline T distance(const Node<S, T>* x, const Node<S, T>* y, int f) {
    T pp = x->norm ? x->norm : neon_dot_f32(x->v, x->v, f);
    T qq = y->norm ? y->norm : neon_dot_f32(y->v, y->v, f);
    T pq = neon_dot_f32(x->v, y->v, f);
    T ppqq = pp * qq;
    if (ppqq > 0) return 2.0f - 2.0f * pq / std::sqrt(ppqq);
    else return 2.0f;
  }
  template<typename S, typename T>
  static inline T margin(const Node<S, T>* n, const T* y, int f) {
    return neon_dot_f32(n->v, y, f);
  }
  template<typename S, typename T, typename Random>
  static inline bool side(const Node<S, T>* n, const T* y, int f, Random& random) {
    T dot = margin(n, y, f);
    if (dot != 0)
      return (dot > 0);
    else
      return (bool)random.flip();
  }
};
#endif

// [[Rcpp::export]]
Rcpp::List annoy_knn_cpp(Rcpp::NumericMatrix ref,
                         Rcpp::Nullable<Rcpp::NumericMatrix> query_opt,
                         int k,
                         int n_trees = 50,
                         int search_k = -1,
                         std::string metric = "euclidean",
                         bool need_distance = false) {
  const int n_ref = ref.nrow();
  const int dims = ref.ncol();
  if (n_ref < 1 || dims < 1 || k < 1 || k > n_ref || n_trees < 1) {
    thisutils::log_message("annoy_knn_cpp: invalid dimensions", "error");
  }
  const std::vector<float> ref_packed = matrix_as_row_float(ref);
  const bool self_query = query_opt.isNull();
  std::vector<float> query_packed;
  int n_q = n_ref;
  if (!self_query) {
    Rcpp::NumericMatrix qm(query_opt);
    if (qm.ncol() != dims) {
      thisutils::log_message("annoy_knn_cpp: query ncol mismatch", "error");
    }
    n_q = qm.nrow();
    query_packed = matrix_as_row_float(qm);
  }

#if defined(__x86_64__) && defined(__GNUC__)
  static const bool use_avx2 = __builtin_cpu_supports("avx2");
  if (use_avx2 && dims >= 8) {
    if (metric == "euclidean") {
      return annoy_knn_impl<Avx2Euclidean>(
        ref_packed, query_packed, self_query, n_ref, n_q, dims, k, n_trees, search_k, need_distance, false
      );
    } else if (metric == "cosine") {
      return annoy_knn_impl<Avx2Angular>(
        ref_packed, query_packed, self_query, n_ref, n_q, dims, k, n_trees, search_k, need_distance, true
      );
    }
  }
#elif defined(__aarch64__)
  if (dims >= 8) {
    if (metric == "euclidean") {
      return annoy_knn_impl<NeonEuclidean>(
        ref_packed, query_packed, self_query, n_ref, n_q, dims, k, n_trees, search_k, need_distance, false
      );
    } else if (metric == "cosine") {
      return annoy_knn_impl<NeonAngular>(
        ref_packed, query_packed, self_query, n_ref, n_q, dims, k, n_trees, search_k, need_distance, true
      );
    }
  }
#endif

  if (metric == "euclidean") {
    return annoy_knn_impl<Annoy::Euclidean>(
      ref_packed, query_packed, self_query, n_ref, n_q, dims, k, n_trees, search_k, need_distance, false
    );
  } else if (metric == "cosine") {
    return annoy_knn_impl<Annoy::Angular>(
      ref_packed, query_packed, self_query, n_ref, n_q, dims, k, n_trees, search_k, need_distance, true
    );
  } else if (metric == "manhattan") {
    return annoy_knn_impl<Annoy::Manhattan>(
      ref_packed, query_packed, self_query, n_ref, n_q, dims, k, n_trees, search_k, need_distance, false
    );
  }
  thisutils::log_message("annoy_knn_cpp: unsupported metric", "error");
  return Rcpp::List();
}

// Fused C++ NN + pruned-SNN CSC builder (bit-exact to Matrix::tcrossprod + prune + drop0).
// [[Rcpp::export]]
Rcpp::List build_nn_snn_cpp(const Rcpp::IntegerMatrix& indices,
                            double prune_snn = 1.0 / 15.0,
                            bool compute_snn = true) {
  const int n = indices.nrow();
  const int k = indices.ncol();
  if (n < 1 || k < 1) {
    thisutils::log_message("build_nn_snn_cpp: invalid dimensions", "error");
  }
  const int* idx_ptr = INTEGER(indices);

  // Validate neighbor indices (guard against NA_INTEGER overflow and per-row duplicates)
  std::vector<int> row_seen(n, -1);
  std::vector<int> clean_idx(static_cast<std::size_t>(n) * k, -1);
  std::vector<int> row_deg(n, 0);
  Rcpp::IntegerVector nn_p(n + 1, 0);
  int* nnp = INTEGER(nn_p);
  for (int i = 0; i < n; ++i) {
    int deg = 0;
    for (int r = 0; r < k; ++r) {
      const int raw = idx_ptr[i + static_cast<std::size_t>(r) * n];
      if (raw == NA_INTEGER || raw < 1 || raw > n) continue;
      const int u = raw - 1;
      if (row_seen[u] == i) continue;
      row_seen[u] = i;
      clean_idx[static_cast<std::size_t>(i) * k + deg] = u;
      ++deg;
      ++nnp[u + 1];
    }
    row_deg[i] = deg;
  }
  for (int u = 0; u < n; ++u) nnp[u + 1] += nnp[u];
  const int nn_nnz = nnp[n];
  Rcpp::IntegerVector nn_i = Rcpp::no_init(nn_nnz);
  Rcpp::NumericVector nn_x(nn_nnz, 1.0);
  int* nni = INTEGER(nn_i);
  std::vector<int> write_pos(nnp, nnp + n);
  for (int i = 0; i < n; ++i) {
    const int* row_u = clean_idx.data() + static_cast<std::size_t>(i) * k;
    const int deg = row_deg[i];
    for (int r = 0; r < deg; ++r) {
      nni[write_pos[row_u[r]]++] = i;
    }
  }

  Rcpp::S4 nn_mat("dgCMatrix");
  nn_mat.slot("i") = nn_i;
  nn_mat.slot("p") = nn_p;
  nn_mat.slot("x") = nn_x;
  nn_mat.slot("Dim") = Rcpp::IntegerVector::create(n, n);
  nn_mat.slot("Dimnames") = Rcpp::List::create(R_NilValue, R_NilValue);
  nn_mat.slot("factors") = Rcpp::List::create();

  if (!compute_snn) {
    return Rcpp::List::create(Rcpp::Named("nn") = nn_mat);
  }

  // Half-triangle symmetric SNN = nn_mat %*% t(nn_mat):
  // Accumulate only i >= j, then emit strictly sorted symmetric CSC via 2-pass scatter
  // (zero per-column std::sort and 2x fewer intersection increments, bit-exact).
  Rcpp::IntegerVector snn_p(n + 1, 0);
  int* snnp = INTEGER(snn_p);
  std::vector<uint64_t> col_counts(static_cast<std::size_t>(n), 0u);

  std::vector<int> counts(n, 0);
  std::vector<int> touched;
  touched.reserve(static_cast<std::size_t>(k) * k);
  struct SnnEdge {
    int i;
    int j;
    int c;
  };
  std::vector<SnnEdge> tri_edges;
  tri_edges.reserve(static_cast<std::size_t>(n) * std::min(n, k * 2));

  const double two_k = 2.0 * static_cast<double>(k);
  std::vector<double> jaccard_lut(static_cast<std::size_t>(k) + 1, 0.0);
  int min_c = k + 1;
  for (int c = 1; c <= k; ++c) {
    const double jv = static_cast<double>(c) / (two_k - static_cast<double>(c));
    jaccard_lut[c] = jv;
    if (jv >= prune_snn && jv > 0.0 && c < min_c) {
      min_c = c;
    }
  }

  for (int j = 0; j < n; ++j) {
    touched.clear();
    const int* row_u = clean_idx.data() + static_cast<std::size_t>(j) * k;
    const int deg = row_deg[j];
    for (int r = 0; r < deg; ++r) {
      const int u = row_u[r];
      const int c0 = nnp[u];
      const int c1 = nnp[u + 1];
      // nni[c0..c1) is strictly ascending because cells were inserted in order i = 0..n-1.
      const int* it = std::lower_bound(nni + c0, nni + c1, j);
      for (const int* ptr = it; ptr < nni + c1; ++ptr) {
        const int i = *ptr;
        if (counts[i] == 0) touched.push_back(i);
        ++counts[i];
      }
    }
    for (int i : touched) {
      const int c = counts[i];
      counts[i] = 0;
      if (c >= min_c && c <= k) {
        tri_edges.push_back(SnnEdge{i, j, c});
        ++col_counts[j];
        if (i != j) {
          ++col_counts[i];
        }
      }
    }
  }
  uint64_t total_snn_nnz = 0;
  for (int col = 0; col < n; ++col) {
    total_snn_nnz += col_counts[col];
    if (total_snn_nnz > static_cast<uint64_t>(std::numeric_limits<int>::max())) {
      thisutils::log_message("build_nn_snn_cpp: SNN nonzero count exceeds 32-bit dgCMatrix capacity", "error");
    }
    snnp[col + 1] = static_cast<int>(total_snn_nnz);
  }
  const int snn_nnz = snnp[n];
  Rcpp::IntegerVector snn_i = Rcpp::no_init(snn_nnz);
  Rcpp::NumericVector snn_x = Rcpp::no_init(snn_nnz);
  int* snni = INTEGER(snn_i);
  double* snnx = REAL(snn_x);
  std::vector<int> col_wpos(snnp, snnp + n);

  // Pass A: emit strictly ascending upper-triangle entries (row j into column i, i > j).
  // Since tri_edges is grouped by increasing j, every column i receives rows j in strictly
  // ascending order with j < i.
  for (const SnnEdge& e : tri_edges) {
    if (e.i != e.j) {
      const int dst = col_wpos[e.i]++;
      snni[dst] = e.j;
      snnx[dst] = jaccard_lut[e.c];
    }
  }
  // Pass B: emit diagonal + lower-triangle entries (row i >= j into column j).
  // Sort each column's lower slice (small, ~15-40 entries) or group by j to guarantee
  // strictly ascending row indices per column in CSC.
  std::vector<int> lower_start(col_wpos);
  for (const SnnEdge& e : tri_edges) {
    const int dst = col_wpos[e.j]++;
    snni[dst] = e.i;
    snnx[dst] = jaccard_lut[e.c];
  }
  for (int col = 0; col < n; ++col) {
    const int lo = lower_start[col];
    const int hi = col_wpos[col];
    if (hi - lo > 1) {
      // Insertion sort on tiny lower-triangle slice (~10-40 entries)
      for (int p = lo + 1; p < hi; ++p) {
        const int ki = snni[p];
        const double kx = snnx[p];
        int q = p;
        while (q > lo && snni[q - 1] > ki) {
          snni[q] = snni[q - 1];
          snnx[q] = snnx[q - 1];
          --q;
        }
        snni[q] = ki;
        snnx[q] = kx;
      }
    }
  }

  Rcpp::S4 snn_mat("dgCMatrix");
  snn_mat.slot("i") = snn_i;
  snn_mat.slot("p") = snn_p;
  snn_mat.slot("x") = snn_x;
  snn_mat.slot("Dim") = Rcpp::IntegerVector::create(n, n);
  snn_mat.slot("Dimnames") = Rcpp::List::create(R_NilValue, R_NilValue);
  snn_mat.slot("factors") = Rcpp::List::create();

  return Rcpp::List::create(
    Rcpp::Named("nn") = nn_mat,
    Rcpp::Named("snn") = snn_mat
  );
}
