#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "numeric_utils.h"
#include <annoylib.h>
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

  const long tile_mb = 32L;
  long tile = (tile_mb << 20) /
    (static_cast<long>(rows) * static_cast<long>(sizeof(float)));
  int tile_rows = tile < 64L ? 64 : static_cast<int>(tile);
  if (tile_rows > rows) tile_rows = rows;

  std::vector<float> scores(static_cast<size_t>(tile_rows) * rows);
  enum { row_major = 101, no_trans = 111, trans = 112 };

  const int gemm_threads = std::max(1, std::min(workers, std::max(1, (cols + 7) / 8)));
  const int previous_blas = blas_get_num_threads();
  blas_set_num_threads(gemm_threads);

  for (int first = 0; first < rows; first += tile_rows) {
    const int count = std::min(tile_rows, rows - first);
    sgemm(
      row_major,
      no_trans,
      trans,
      count,
      rows,
      cols,
      1.0f,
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
          heap[ref] = Candidate{
            norms[ref] - 2.0f * score_row[ref],
            ref
          };
        }
        std::make_heap(heap.begin(), heap.end(), worse_candidate);
        for (int ref = neighbors; ref < rows; ++ref) {
          float value = norms[ref] - 2.0f * score_row[ref];
          if (value < heap.front().distance) {
            std::pop_heap(heap.begin(), heap.end(), worse_candidate);
            heap.back() = Candidate{value, ref};
            std::push_heap(heap.begin(), heap.end(), worse_candidate);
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
            heap[ref] = Candidate{
              norms[ref] - 2.0f * score_row[ref],
              ref
            };
          }
          std::make_heap(heap.begin(), heap.end(), worse_candidate);
          for (int ref = neighbors; ref < rows; ++ref) {
            float value = norms[ref] - 2.0f * score_row[ref];
            if (value < heap.front().distance) {
              std::pop_heap(heap.begin(), heap.end(), worse_candidate);
              heap.back() = Candidate{value, ref};
              std::push_heap(heap.begin(), heap.end(), worse_candidate);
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

// Single-thread BLAS-tiled exact Euclidean kNN with double-precision refinement.
// Uses cblas_sgemm to shortlist top (k + margin) candidates, then recomputes
// exact double Euclidean distances from original coordinates.
// [[Rcpp::export]]
SEXP exact_knn_d64_cpp(Rcpp::NumericMatrix data,
                       int k,
                       bool exclude_self = true,
                       int cores = 1) {
  const int rows = data.nrow();
  const int dims = data.ncol();
  if (rows < 256 || dims <= 0 || k <= 0 || k >= rows || runtime_sgemm() == NULL) {
    return R_NilValue;
  }
  const int margin = 16;
  const int k_cand = std::min(rows, k + margin + (exclude_self ? 1 : 0));
  std::vector<float> packed_f32 = matrix_as_row_float(data);
  std::vector<int> cand_idx(static_cast<std::size_t>(rows) * k_cand);
  std::vector<float> cand_dist(static_cast<std::size_t>(rows) * k_cand);
  if (!exact_blas(packed_f32, rows, dims, k_cand, cores, cand_idx.data(), cand_dist.data())) {
    return R_NilValue;
  }
  std::vector<float>().swap(packed_f32);
  std::vector<float>().swap(cand_dist);

  // Pack original double coordinates row-major for cache-friendly exact refinement
  std::vector<double> packed_f64(static_cast<std::size_t>(rows) * dims);
  const double* dp = REAL(data);
  for (int col = 0; col < dims; ++col) {
    const double* src = dp + static_cast<std::size_t>(col) * rows;
    for (int r = 0; r < rows; ++r) {
      packed_f64[static_cast<std::size_t>(r) * dims + col] = src[r];
    }
  }

  Rcpp::IntegerMatrix idx_out = Rcpp::no_init_matrix(rows, k);
  Rcpp::NumericMatrix dist_out = Rcpp::no_init_matrix(rows, k);
  int* idx_p = INTEGER(idx_out);
  double* dist_p = REAL(dist_out);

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
  using IndexType = Annoy::AnnoyIndex<
    int32_t, float, Distance, Kiss64Random,
    Annoy::AnnoyIndexSingleThreadedBuildPolicy
  >;
  IndexType index(dims);
  for (int i = 0; i < n_ref; ++i) {
    index.add_item(i, ref_packed.data() + static_cast<std::size_t>(i) * dims);
  }
  index.build(n_trees);

  Rcpp::IntegerMatrix idx_out = Rcpp::no_init_matrix(n_q, k);
  int* ip = INTEGER(idx_out);
  Rcpp::NumericMatrix dist_out;
  double* dp = nullptr;
  if (need_distance) {
    dist_out = Rcpp::no_init_matrix(n_q, k);
    dp = REAL(dist_out);
  }

  std::vector<int32_t> res_idx;
  std::vector<float> res_dist;
  res_idx.reserve(static_cast<std::size_t>(k));
  if (need_distance) res_dist.reserve(static_cast<std::size_t>(k));

  for (int i = 0; i < n_q; ++i) {
    res_idx.clear();
    res_dist.clear();
    if (self_query) {
      index.get_nns_by_item(i, static_cast<std::size_t>(k), search_k,
                            &res_idx, need_distance ? &res_dist : nullptr);
    } else {
      index.get_nns_by_vector(
        query_packed.data() + static_cast<std::size_t>(i) * dims,
        static_cast<std::size_t>(k), search_k,
        &res_idx, need_distance ? &res_dist : nullptr
      );
    }
    const int found = static_cast<int>(res_idx.size());
    for (int r = 0; r < found && r < k; ++r) {
      ip[i + static_cast<std::size_t>(r) * n_q] = static_cast<int>(res_idx[r]) + 1;
      if (need_distance) {
        double dv = static_cast<double>(res_dist[r]);
        if (cosine_post) dv = 0.5 * dv * dv;
        dp[i + static_cast<std::size_t>(r) * n_q] = dv;
      }
    }
    for (int r = found; r < k; ++r) {
      ip[i + static_cast<std::size_t>(r) * n_q] = NA_INTEGER;
      if (need_distance) dp[i + static_cast<std::size_t>(r) * n_q] = NA_REAL;
    }
  }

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
  __m256 acc = _mm256_setzero_ps();
  int i = 0;
  for (; i + 8 <= f; i += 8) {
    __m256 vx = _mm256_loadu_ps(x + i);
    __m256 vy = _mm256_loadu_ps(y + i);
    __m256 d = _mm256_sub_ps(vx, vy);
    acc = _mm256_add_ps(acc, _mm256_mul_ps(d, d));
  }
  __m128 lo = _mm256_castps256_ps128(acc);
  __m128 hi = _mm256_extractf128_ps(acc, 1);
  __m128 sum = _mm_add_ps(lo, hi);
  sum = _mm_hadd_ps(sum, sum);
  sum = _mm_hadd_ps(sum, sum);
  float res = _mm_cvtss_f32(sum);
  for (; i < f; ++i) {
    const float d = x[i] - y[i];
    res += d * d;
  }
  return res;
}

__attribute__((target("avx2,no-fma")))
static inline float avx2_dot_f32(const float* x, const float* y, int f) {
  __m256 acc = _mm256_setzero_ps();
  int i = 0;
  for (; i + 8 <= f; i += 8) {
    acc = _mm256_add_ps(acc, _mm256_mul_ps(_mm256_loadu_ps(x + i), _mm256_loadu_ps(y + i)));
  }
  __m128 lo = _mm256_castps256_ps128(acc);
  __m128 hi = _mm256_extractf128_ps(acc, 1);
  __m128 sum = _mm_add_ps(lo, hi);
  sum = _mm_hadd_ps(sum, sum);
  sum = _mm_hadd_ps(sum, sum);
  float res = _mm_cvtss_f32(sum);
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

  // SNN = nn_mat %*% t(nn_mat); column j has counts[i] = |N(i) \cap N(j)|
  // Jaccard = c / (2*k - c) >= prune_snn
  Rcpp::IntegerVector snn_p = Rcpp::no_init(n + 1);
  int* snnp = INTEGER(snn_p);
  snnp[0] = 0;
  std::vector<int> snn_i_vec;
  std::vector<double> snn_x_vec;
  snn_i_vec.reserve(static_cast<std::size_t>(n) * std::min(n, k * 3));
  snn_x_vec.reserve(static_cast<std::size_t>(n) * std::min(n, k * 3));

  std::vector<int> counts(n, 0);
  std::vector<int> touched;
  std::vector<uint64_t> kept;
  touched.reserve(static_cast<std::size_t>(k) * k);
  kept.reserve(static_cast<std::size_t>(k) * 4);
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
      for (int pos = c0; pos < c1; ++pos) {
        const int i = nni[pos];
        if (counts[i] == 0) touched.push_back(i);
        ++counts[i];
      }
    }
    kept.clear();
    for (int i : touched) {
      const int c = counts[i];
      counts[i] = 0;
      if (c >= min_c && c <= k) {
        kept.push_back((static_cast<uint64_t>(static_cast<uint32_t>(i)) << 32) |
                       static_cast<uint32_t>(c));
      }
    }
    std::sort(kept.begin(), kept.end());
    for (uint64_t kv : kept) {
      snn_i_vec.push_back(static_cast<int>(kv >> 32));
      snn_x_vec.push_back(jaccard_lut[static_cast<uint32_t>(kv)]);
    }
    snnp[j + 1] = static_cast<int>(snn_i_vec.size());
  }

  Rcpp::IntegerVector snn_i(snn_i_vec.begin(), snn_i_vec.end());
  Rcpp::NumericVector snn_x(snn_x_vec.begin(), snn_x_vec.end());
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
