// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp14)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include "thread_utils.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <memory>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// Keep split and impurity arithmetic as separate IEEE operations.
// Fused multiply-add can change equal-gain feature attribution across compilers.
#ifdef __clang__
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize ("fp-contract=off")
#endif

using namespace Rcpp;

// [[Rcpp::export]]
NumericVector scenic_edge_correlation_cpp(
    NumericMatrix expr,
    IntegerVector tf_index,
    IntegerVector target_index,
    int n_threads = 0) {
  const int n_cells = expr.nrow();
  const int n_genes = expr.ncol();
  const int n_edges = tf_index.size();
  if (n_edges != target_index.size()) {
    thisutils::log_message("SCENIC edge index vectors must have the same length", "error");
  }
  NumericVector rho(n_edges, NA_REAL);
  if (n_cells < 2) return rho;

  for (int edge = 0; edge < n_edges; ++edge) {
    const int tf = tf_index[edge] - 1;
    const int target = target_index[edge] - 1;
    if (tf < 0 || tf >= n_genes || target < 0 || target >= n_genes) {
      thisutils::log_message("SCENIC edge index is out of bounds", "error");
    }
  }

  std::vector<double> means(n_genes, 0.0);
  std::vector<double> sumsq(n_genes, 0.0);
  std::vector<unsigned char> valid(n_genes, 1);
  const int threads = omp_thread_count(n_threads, std::max(n_genes, n_edges));
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int gene = 0; gene < n_genes; ++gene) {
    double sum = 0.0;
    for (int cell = 0; cell < n_cells; ++cell) {
      const double value = expr(cell, gene);
      if (!std::isfinite(value)) {
        valid[gene] = false;
        break;
      }
      sum += value;
    }
    if (valid[gene]) {
      means[gene] = sum / static_cast<double>(n_cells);
    }
  }

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int gene = 0; gene < n_genes; ++gene) {
    if (!valid[gene]) continue;
    double sumsq_gene = 0.0;
    for (int cell = 0; cell < n_cells; ++cell) {
      const double centered = expr(cell, gene) - means[gene];
      sumsq_gene += centered * centered;
    }
    sumsq[gene] = sumsq_gene;
  }

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int edge = 0; edge < n_edges; ++edge) {
    const int tf = tf_index[edge] - 1;
    const int target = target_index[edge] - 1;
    if (!valid[tf] || !valid[target]) continue;
    double cross = 0.0;
    for (int cell = 0; cell < n_cells; ++cell) {
      const double left = expr(cell, tf) - means[tf];
      const double right = expr(cell, target) - means[target];
      cross += left * right;
    }
    const double scale = std::sqrt(sumsq[tf] * sumsq[target]);
    if (std::isfinite(scale) && scale > 0.0) {
      rho[edge] = cross / scale;
    }
  }
  return rho;
}

static const double SCENIC_FEATURE_THRESHOLD = 1e-7;
static const int SCENIC_RAND_R_MAX = 2147483647;

struct ScenicEdge {
  int regulator;
  int target;
  double importance;
};

struct ScenicSplit {
  int feature;
  double threshold;
  double proxy_gain;
  double importance_gain;
};

struct ScenicTreeNode {
  int feature;
  double threshold;
  double value;
  int left;
  int right;
  int n_rows;
  int train_start;
  double sse;
  double importance_gain;
};

struct ScenicGrnProfile {
  double prepare_seconds = 0.0;
  double feature_order_seconds = 0.0;
  double target_setup_seconds = 0.0;
  double sample_seconds = 0.0;
  double build_tree_seconds = 0.0;
  double best_split_seconds = 0.0;
  double oob_predict_seconds = 0.0;
  double update_predict_seconds = 0.0;
  double edge_seconds = 0.0;
  int targets = 0;
  int rounds = 0;
  int trees = 0;
  int nodes = 0;
  int best_split_calls = 0;
  int split_feature_visits = 0;
  int split_threshold_visits = 0;
};

struct ScenicSparseDgcMatrix {
  IntegerVector p;
  IntegerVector i;
  NumericVector x;
  IntegerVector dim;
  int n_rows;
  int n_cols;

  explicit ScenicSparseDgcMatrix(S4 mat) :
      p(mat.slot("p")),
      i(mat.slot("i")),
      x(mat.slot("x")),
      dim(mat.slot("Dim")) {
    if (!mat.is("dgCMatrix")) {
      thisutils::log_message("expr must be a dgCMatrix.", "error");
    }
    if (dim.size() != 2) {
      thisutils::log_message("expr must have two dimensions.", "error");
    }
    n_rows = dim[0];
    n_cols = dim[1];
    if (p.size() != n_cols + 1) {
      thisutils::log_message("Invalid dgCMatrix column pointer.", "error");
    }
    if (i.size() != x.size()) {
      thisutils::log_message("Invalid dgCMatrix index/value slots.", "error");
    }
  }

  inline int nrow() const { return n_rows; }
  inline int ncol() const { return n_cols; }
};

struct ScenicScopeTimer {
  double* seconds;
  std::chrono::steady_clock::time_point start;

  explicit ScenicScopeTimer(double* seconds_) : seconds(seconds_) {
    if (seconds != nullptr) start = std::chrono::steady_clock::now();
  }

  ~ScenicScopeTimer() {
    if (seconds == nullptr) return;
    const std::chrono::duration<double> elapsed =
      std::chrono::steady_clock::now() - start;
    *seconds += elapsed.count();
  }
};

static bool scenic_proxy_improves(double candidate, double current) {
  return R_finite(candidate) && candidate > current;
}

static bool scenic_edge_before(const ScenicEdge& a, const ScenicEdge& b) {
  if (a.target != b.target) return a.target < b.target;
  if (a.importance != b.importance) return a.importance > b.importance;
  return a.regulator < b.regulator;
}

static double scenic_sse_from_sums(double sum, double sum_sq, int n) {
  if (n <= 0) return 0.0;
  const double sse = sum_sq - sum * sum / static_cast<double>(n);
  return sse > 0.0 ? sse : 0.0;
}

static double scenic_target_value(const NumericMatrix& expr, int row, int feature) {
  double x = expr.begin()[row + feature * expr.nrow()];
  if (!R_finite(x)) x = 0.0;
  return x;
}

static double scenic_tree_feature_value(const NumericMatrix& expr, int row, int feature) {
  return static_cast<double>(static_cast<float>(scenic_target_value(expr, row, feature)));
}

struct ScenicRegionStore {
  struct Entry { int row; float value; };
  std::unique_ptr<std::FILE, decltype(&std::fclose)> file{nullptr, &std::fclose};
  std::vector<std::vector<Entry>> resident;
  std::size_t remaining = (16u << 20) / sizeof(Entry);
  std::vector<std::fpos_t> offsets;
  std::vector<Entry> entries;
  std::vector<float> column;
  int current = -1;

  explicit ScenicRegionStore(int rows) : column(rows) {}

  void append(const double* values) {
    entries.clear();
    for (int i = 0; i < static_cast<int>(column.size()); ++i) {
      if (values[i] != 0 && std::isfinite(values[i]))
        entries.push_back({i, static_cast<float>(values[i])});
    }
    if (!file && entries.size() <= remaining) {
      resident.emplace_back(entries);
      remaining -= entries.size();
      return;
    }
    if (!file) {
      file.reset(std::tmpfile());
      if (!file) stop("Cannot create temporary GBM feature store");
    }
    offsets.emplace_back();
    const int count = entries.size();
    if (std::fgetpos(file.get(), &offsets.back()) ||
        std::fwrite(&count, sizeof(int), 1, file.get()) != 1 ||
        (count && std::fwrite(entries.data(), sizeof(Entry), count, file.get()) != entries.size()))
      stop("Cannot write temporary GBM features");
  }

  float get(int feature, int row) {
    if (current != feature) {
      std::fill(column.begin(), column.end(), 0.0f);
      if (static_cast<std::size_t>(feature) < resident.size()) {
        for (const auto& e : resident[feature]) column[e.row] = e.value;
        current = feature;
        return column[row];
      }
      int count;
      if (std::fsetpos(file.get(), &offsets[feature - resident.size()]) ||
          std::fread(&count, sizeof(int), 1, file.get()) != 1 ||
          count < 0 || count > static_cast<int>(column.size()))
        stop("Cannot seek temporary GBM features");
      entries.resize(count);
      if (count && std::fread(entries.data(), sizeof(Entry), count, file.get()) != entries.size())
        stop("Cannot read temporary GBM features");
      for (const auto& e : entries) {
        if (e.row < 0 || e.row >= static_cast<int>(column.size()))
          stop("Invalid temporary GBM feature row");
        column[e.row] = e.value;
      }
      current = feature;
    }
    return column[row];
  }
};

struct ScenicColumnView {
  int rows;
  std::vector<const double*> columns;
  ScenicRegionStore* store = nullptr;
  int nrow() const { return rows; }
  int ncol() const { return static_cast<int>(columns.size()); }
};

static double scenic_target_value(const ScenicColumnView& expr, int row, int feature) {
  if (expr.store && feature < expr.ncol() - 1) return expr.store->get(feature, row);
  const double value = expr.columns[feature][row];
  return R_finite(value) ? value : 0.0;
}

static double scenic_tree_feature_value(const ScenicColumnView& expr, int row, int feature) {
  return static_cast<double>(static_cast<float>(scenic_target_value(expr, row, feature)));
}

static double scenic_target_value(const ScenicSparseDgcMatrix& expr, int row, int feature) {
  if (row < 0 || row >= expr.nrow() || feature < 0 || feature >= expr.ncol()) {
    return 0.0;
  }
  const int* p = INTEGER(expr.p);
  const int* i = INTEGER(expr.i);
  const double* x = REAL(expr.x);
  const int begin = p[feature];
  const int end = p[feature + 1];
  const int* found = std::lower_bound(i + begin, i + end, row);
  if (found == i + end || *found != row) return 0.0;
  double value = x[found - i];
  if (!R_finite(value)) value = 0.0;
  return value;
}

static double scenic_tree_feature_value(const ScenicSparseDgcMatrix& expr, int row, int feature) {
  return static_cast<double>(static_cast<float>(scenic_target_value(expr, row, feature)));
}

struct ScenicSparseTreeView {
  const ScenicSparseDgcMatrix& matrix;
  const std::vector<std::vector<float> >& values;
  int nrow() const { return matrix.nrow(); }
};

template <typename Expr>
static const Expr& scenic_tree_view(
    const Expr& expr,
    const std::vector<std::vector<float> >&) {
  return expr;
}

static ScenicSparseTreeView scenic_tree_view(
    const ScenicSparseDgcMatrix& expr,
    const std::vector<std::vector<float> >& values) {
  return ScenicSparseTreeView{expr, values};
}

static double scenic_tree_feature_value(const ScenicSparseTreeView& view, int row, int feature) {
  if (feature >= 0 && feature < static_cast<int>(view.values.size()) &&
      static_cast<int>(view.values[feature].size()) == view.nrow()) {
    return view.values[feature][row];
  }
  return scenic_tree_feature_value(view.matrix, row, feature);
}

static double scenic_node_sse(
    const std::vector<int>& samples,
    int start,
    int end,
    const std::vector<double>& residual,
    double* sum_out = nullptr,
    double* sum_sq_out = nullptr) {
  double sum = 0.0;
  double sum_sq = 0.0;
  for (int i = start; i < end; ++i) {
    const double y = residual[samples[i]];
    sum += y;
    sum_sq += y * y;
  }
  if (sum_out != nullptr) *sum_out = sum;
  if (sum_sq_out != nullptr) *sum_sq_out = sum_sq;
  return scenic_sse_from_sums(sum, sum_sq, end - start);
}

// Three-way introsort preserves the reference dense splitter's tie partition order.
static void scenic_sample_swap(std::vector<double>& values, std::vector<int>& samples, int a, int b) {
  std::swap(values[a], values[b]);
  std::swap(samples[a], samples[b]);
}

static void scenic_sample_sift(std::vector<double>& values, std::vector<int>& samples, int offset, int root, int end) {
  while (true) {
    const int child = root * 2 + 1;
    int largest = root;
    if (child < end && values[offset + largest] < values[offset + child]) largest = child;
    if (child + 1 < end && values[offset + largest] < values[offset + child + 1]) largest = child + 1;
    if (largest == root) return;
    scenic_sample_swap(values, samples, offset + root, offset + largest);
    root = largest;
  }
}

static void scenic_sample_sort(std::vector<double>& values, std::vector<int>& samples, int start, int count, int depth) {
  while (count > 1) {
    if (depth <= 0) {
      for (int root = (count - 2) / 2; root >= 0; --root) scenic_sample_sift(values, samples, start, root, count);
      for (int end = count - 1; end > 0; --end) {
        scenic_sample_swap(values, samples, start, start + end);
        scenic_sample_sift(values, samples, start, 0, end);
      }
      return;
    }
    --depth;
    const double a = values[start], b = values[start + count / 2], c = values[start + count - 1];
    const double pivot = a < b ? (b < c ? b : (a < c ? c : a)) : (b < c ? (a < c ? a : c) : b);
    int i = 0, left = 0, right = count;
    while (i < right) {
      if (values[start + i] < pivot) {
        scenic_sample_swap(values, samples, start + i, start + left);
        ++i; ++left;
      } else if (values[start + i] > pivot) {
        double value = values[start + i];
        int sample = samples[start + i];
        while (--right > i) {
          const double incoming = values[start + right];
          const int next_sample = samples[start + right];
          values[start + right] = value;
          samples[start + right] = sample;
          value = incoming;
          sample = next_sample;
          if (!(value > pivot)) break;
        }
        values[start + i] = value;
        samples[start + i] = sample;
        if (i < right) {
          if (value < pivot) {
            scenic_sample_swap(values, samples, start + i, start + left);
            ++left;
          }
          ++i;
        }
      } else ++i;
    }
    scenic_sample_sort(values, samples, start, left, depth);
    start += right;
    count -= right;
  }
}

template <typename Expr>
static void scenic_sort_samples_by_feature(
    const Expr& expr, std::vector<int>& samples, std::vector<double>& feature_values,
    int start, int end, int feature) {
  for (int i = start; i < end; ++i) feature_values[i] = scenic_tree_feature_value(expr, samples[i], feature);
  const int count = end - start;
  if (count > 1) scenic_sample_sort(feature_values, samples, start, count, 2 * static_cast<int>(std::log2(count)));
}

template <typename Expr>
static int scenic_partition_samples_final(
    const Expr& expr,
    std::vector<int>& samples,
    int start,
    int end,
    int feature,
    double threshold) {
  int p = start;
  int partition_end = end - 1;
  while (p < partition_end) {
    if (scenic_tree_feature_value(expr, samples[p], feature) <= threshold) {
      ++p;
    } else {
      std::swap(samples[p], samples[partition_end]);
      --partition_end;
    }
  }
  // Everything before p is on the left; only the meeting sample remains.
  return p + (p < end && scenic_tree_feature_value(expr, samples[p], feature) <= threshold ? 1 : 0);
}

static int scenic_rand_int(std::uint32_t& split_seed) {
  if (split_seed == 0U) split_seed = 1U;
  split_seed ^= static_cast<std::uint32_t>(split_seed << 13);
  split_seed ^= static_cast<std::uint32_t>(split_seed >> 17);
  split_seed ^= static_cast<std::uint32_t>(split_seed << 5);
  return static_cast<int>(
    split_seed % (static_cast<std::uint32_t>(SCENIC_RAND_R_MAX) + 1U)
  );
}

static double scenic_numpy_random_sample(std::mt19937& rng) {
  const std::uint32_t a = static_cast<std::uint32_t>(rng()) >> 5;
  const std::uint32_t b = static_cast<std::uint32_t>(rng()) >> 6;
  return (static_cast<double>(a) * 67108864.0 + static_cast<double>(b)) /
    9007199254740992.0;
}

static int scenic_numpy_randint(std::mt19937& rng, int low, int high) {
  const std::uint32_t max_value = static_cast<std::uint32_t>(high - low - 1);
  std::uint32_t mask = max_value;
  mask |= mask >> 1;
  mask |= mask >> 2;
  mask |= mask >> 4;
  mask |= mask >> 8;
  mask |= mask >> 16;
  std::uint32_t value = 0U;
  do {
    value = static_cast<std::uint32_t>(rng()) & mask;
  } while (value > max_value);
  return low + static_cast<int>(value);
}

static void scenic_sample_mask_fill(
    int n_samples,
    int n_inbag,
    std::mt19937& rng,
    std::vector<unsigned char>& mask,
    std::vector<int>& train_rows) {
  mask.assign(n_samples, 0);
  train_rows.clear();
  train_rows.reserve(n_inbag);
  if (n_inbag >= n_samples) {
    std::fill(mask.begin(), mask.end(), 1);
    train_rows.resize(n_samples);
    std::iota(train_rows.begin(), train_rows.end(), 0);
    return;
  }
  int n_bagged = 0;
  for (int i = 0; i < n_samples; ++i) {
    if (scenic_numpy_random_sample(rng) * static_cast<double>(n_samples - i) <
        static_cast<double>(n_inbag - n_bagged)) {
      mask[i] = 1;
      train_rows.push_back(i);
      ++n_bagged;
    }
  }
}

template <typename Expr>
static void scenic_feature_cache(
    const Expr& expr,
    const std::vector<int>& features,
    std::vector<std::vector<float> >& values) {
  values.resize(expr.ncol());
  for (int g : features) {
    if (g < 0 || g >= expr.ncol() || !values[g].empty()) continue;
    values[g].assign(expr.nrow(), 0.0f);
    for (int row = 0; row < expr.nrow(); ++row) {
      const double value = scenic_tree_feature_value(expr, row, g);
      if (!R_finite(value) || static_cast<float>(value) == 0.0f) continue;
      values[g][row] = static_cast<float>(value);
    }
  }
}

static void scenic_feature_cache(
    const ScenicSparseDgcMatrix& expr,
    const std::vector<int>& features,
    std::vector<std::vector<float> >& values) {
  values.resize(expr.ncol());
  const int* p = INTEGER(expr.p);
  const int* row_idx = INTEGER(expr.i);
  const double* x = REAL(expr.x);
  for (int g : features) {
    if (g < 0 || g >= expr.ncol() || !values[g].empty()) continue;
    values[g].assign(expr.nrow(), 0.0f);
    for (int ptr = p[g]; ptr < p[g + 1]; ++ptr) {
      const double value = x[ptr];
      if (!R_finite(value) || static_cast<float>(value) == 0.0f) continue;
      values[g][row_idx[ptr]] = static_cast<float>(value);
    }
  }
}

static constexpr std::size_t SCENIC_SHARED_ORDER_BYTES = 64u * 1024u * 1024u;

template <typename Expr>
static ScenicSplit scenic_best_split(
    const Expr& expr,
    const std::vector<double>& residual,
    std::vector<int>& samples,
    std::vector<double>& feature_values,
    int start,
    int end,
    std::vector<int>& feature_pool,
    std::vector<int>& constant_features,
    int n_known_constants,
    int& n_total_constants,
    int mtry,
    std::uint32_t& split_seed,
    const std::vector<std::vector<float> >& feature_order_values,
    double parent_sse,
    double parent_sum,
    ScenicGrnProfile* profile,
    std::vector<std::vector<int> >* root_orders,
    std::size_t* root_order_bytes) {
  if (profile != nullptr) ++profile->best_split_calls;
  ScenicSplit best{-1, 0.0, -std::numeric_limits<double>::infinity(), 0.0};
  if (end - start < 2 || feature_pool.empty()) return best;

  if (parent_sse <= 0.0) return best;
  const int n_features = static_cast<int>(feature_pool.size());
  const int sort_depth = 2 * static_cast<int>(std::log2(end - start));
  int f_i = n_features;
  int n_visited = 0;
  int n_found_constants = 0;
  int n_drawn_constants = 0;
  n_known_constants = std::max(0, std::min(n_known_constants, n_features));
  n_total_constants = n_known_constants;
  while (
      f_i > n_total_constants &&
      (n_visited < mtry ||
       n_visited <= n_found_constants + n_drawn_constants)) {
    int f_j = n_drawn_constants +
      scenic_rand_int(split_seed) % (f_i - n_found_constants - n_drawn_constants);
    if (f_j < n_known_constants) {
      std::swap(feature_pool[n_drawn_constants], feature_pool[f_j]);
      ++n_drawn_constants;
      ++n_visited;
      continue;
    }
    f_j += n_found_constants;
    const int feature = feature_pool[f_j];
    ++n_visited;
    if (profile != nullptr) ++profile->split_feature_visits;

    double left_sum = 0.0;
    int n_left = 0;
    const bool cached = feature >= 0 && feature < static_cast<int>(feature_order_values.size()) &&
      static_cast<int>(feature_order_values[feature].size()) == expr.nrow();
    auto* order = root_orders == nullptr ? nullptr : &(*root_orders)[n_visited - 1];
    const int count = end - start;
    if (order != nullptr && static_cast<int>(order->size()) == count) {
      std::copy(order->begin(), order->end(), samples.begin() + start);
      for (int i = start; i < end; ++i) {
        feature_values[i] = cached ? feature_order_values[feature][samples[i]] :
          scenic_tree_feature_value(expr, samples[i], feature);
      }
    } else {
      if (cached) {
        const std::vector<float>& values = feature_order_values[feature];
        for (int i = start; i < end; ++i) feature_values[i] = values[samples[i]];
        scenic_sample_sort(feature_values, samples, start, count, sort_depth);
      } else {
        scenic_sort_samples_by_feature(expr, samples, feature_values, start, end, feature);
      }
      const std::size_t bytes = static_cast<std::size_t>(count) * sizeof(int);
      if (order != nullptr && *root_order_bytes + bytes <= SCENIC_SHARED_ORDER_BYTES) {
        order->assign(samples.begin() + start, samples.begin() + end);
        *root_order_bytes += bytes;
      }
    }
    const int selected_n = end - start;
    const double min_x = feature_values[start], max_x = feature_values[end - 1];
    // Match sequential prefix updates and reverse suffix updates, including
    // floating-point tie decisions. A relative gain tolerance changes TF attribution.
    int previous_pos = start;
    int pos = start;
    while (pos < end) {
      while (pos + 1 < end && static_cast<float>(feature_values[pos + 1]) <=
             static_cast<float>(static_cast<float>(feature_values[pos]) + static_cast<float>(SCENIC_FEATURE_THRESHOLD))) ++pos;
      const int boundary = pos;
      ++pos;
      if (pos == end) continue;
      n_left = pos - start;
      const int n_right = end - pos;
      if (profile != nullptr) ++profile->split_threshold_visits;
      if (pos - previous_pos <= end - pos) {
        for (int row = previous_pos; row < pos; ++row) left_sum += residual[samples[row]];
      } else {
        left_sum = parent_sum;
        for (int row = end - 1; row >= pos; --row) left_sum -= residual[samples[row]];
      }
      previous_pos = pos;
      const double right_sum = parent_sum - left_sum;
      const double diff = static_cast<double>(n_right) * left_sum - static_cast<double>(n_left) * right_sum;
      const double proxy_gain = diff * diff / (static_cast<double>(n_left) * static_cast<double>(n_right));
      if (scenic_proxy_improves(proxy_gain, best.proxy_gain)) {
        const double importance_gain = proxy_gain / static_cast<double>(n_left + n_right);
        double split_threshold = feature_values[boundary] / 2.0 + feature_values[pos] / 2.0;
        if (split_threshold == feature_values[pos] || !R_finite(split_threshold)) split_threshold = feature_values[boundary];
        best.feature = feature;
        best.threshold = split_threshold;
        best.proxy_gain = proxy_gain;
        best.importance_gain = importance_gain;
      }
    }
    if (selected_n < 2 || static_cast<float>(max_x) <= static_cast<float>(static_cast<float>(min_x) + static_cast<float>(SCENIC_FEATURE_THRESHOLD))) {
      std::swap(feature_pool[f_j], feature_pool[n_total_constants]);
      ++n_found_constants;
      ++n_total_constants;
      continue;
    }
    --f_i;
    std::swap(feature_pool[f_i], feature_pool[f_j]);
  }
  for (int i = 0; i < n_known_constants; ++i) {
    feature_pool[i] = constant_features[i];
  }
  for (int i = n_known_constants; i < n_total_constants; ++i) {
    constant_features[i] = feature_pool[i];
  }
  return best;
}

template <typename Expr>
static int scenic_build_tree(
    const Expr& expr,
    const std::vector<double>& residual,
    std::vector<int>& samples,
    std::vector<double>& feature_values,
    int start,
    int end,
    std::vector<int>& feature_pool,
    std::vector<int>& constant_features,
    int n_known_constants,
    int depth,
    int max_depth,
    int mtry,
    std::uint32_t& split_seed,
    const std::vector<std::vector<float> >& feature_order_values,
    std::vector<ScenicTreeNode>& nodes,
    std::vector<double>& importance,
    ScenicGrnProfile* profile,
    double inherited_impurity = std::numeric_limits<double>::quiet_NaN(),
    std::vector<std::vector<int> >* root_orders = nullptr,
    std::size_t* root_order_bytes = nullptr,
    double inherited_sum = std::numeric_limits<double>::quiet_NaN(),
    double inherited_sum_sq = std::numeric_limits<double>::quiet_NaN()) {
  ScenicTreeNode node;
  node.feature = -1;
  node.threshold = 0.0;
  node.left = -1;
  node.right = -1;
  node.n_rows = end - start;
  node.train_start = start;
  double node_sum = 0.0;
  double node_sum_sq = 0.0;
  if (std::isnan(inherited_sum) || std::isnan(inherited_sum_sq)) {
    scenic_node_sse(samples, start, end, residual, &node_sum, &node_sum_sq);
  } else {
    node_sum = inherited_sum;
    node_sum_sq = inherited_sum_sq;
  }
  const double count = static_cast<double>(end - start);
  node.value = end > start ? node_sum / count : 0.0;
  const double impurity = std::isnan(inherited_impurity) ?
    node_sum_sq / count - (node_sum / count) * (node_sum / count) : inherited_impurity;
  node.sse = count * impurity;
  node.importance_gain = 0.0;
  const int node_index = static_cast<int>(nodes.size());
  nodes.push_back(node);
  if (profile != nullptr) ++profile->nodes;

  if (depth >= max_depth || end - start < 2 || feature_pool.empty()) return node_index;
  const bool near_zero_leaf =
    node.sse / static_cast<double>(end - start) <= std::numeric_limits<double>::epsilon();
  if (near_zero_leaf) {
    return node_index;
  }
  int n_total_constants = n_known_constants;
  const ScenicSplit split = scenic_best_split(
    expr, residual, samples, feature_values, start, end, feature_pool, constant_features,
    n_known_constants, n_total_constants, mtry, split_seed,
    feature_order_values,
    node.sse, node_sum, profile, root_orders, root_order_bytes);
  if (split.feature < 0) return node_index;

  const auto& partition_view = scenic_tree_view(expr, feature_order_values);
  const int split_pos = scenic_partition_samples_final(
    partition_view, samples, start, end, split.feature, split.threshold);
  if (split_pos <= start || split_pos >= end) return node_index;

  double left_sum = 0.0, left_sum_exact = 0.0, left_sq = 0.0;
  if (split_pos - start <= end - split_pos) {
    for (int i = start; i < split_pos; ++i) {
      const double value = residual[samples[i]];
      left_sum += value;
      left_sq += value * value;
    }
    left_sum_exact = left_sum;
  } else {
    left_sum = node_sum;
    for (int i = end - 1; i >= split_pos; --i) left_sum -= residual[samples[i]];
    for (int i = start; i < split_pos; ++i) {
      const double value = residual[samples[i]];
      left_sum_exact += value;
      left_sq += value * value;
    }
  }
  double right_sum_exact = 0.0, right_sq_exact = 0.0;
  for (int i = split_pos; i < end; ++i) {
    const double value = residual[samples[i]];
    right_sum_exact += value;
    right_sq_exact += value * value;
  }
  const double nl = split_pos - start, nr = end - split_pos;
  const double right_sum = node_sum - left_sum;
  const double left_impurity = left_sq / nl - (left_sum / nl) * (left_sum / nl);
  const double right_impurity = (node_sum_sq - left_sq) / nr - (right_sum / nr) * (right_sum / nr);
  const double importance_gain = count * impurity - nl * left_impurity - nr * right_impurity;
  importance[split.feature] += importance_gain;
  const int left = scenic_build_tree(
    expr, residual, samples, feature_values, start, split_pos, feature_pool, constant_features,
    n_total_constants, depth + 1, max_depth, mtry, split_seed,
    feature_order_values, nodes, importance, profile, left_impurity,
    nullptr, nullptr, left_sum_exact, left_sq);
  const int right = scenic_build_tree(
    expr, residual, samples, feature_values, split_pos, end, feature_pool, constant_features,
    n_total_constants, depth + 1, max_depth, mtry, split_seed,
    feature_order_values, nodes, importance, profile, right_impurity,
    nullptr, nullptr, right_sum_exact, right_sq_exact);
  nodes[node_index].feature = split.feature;
  nodes[node_index].threshold = split.threshold;
  nodes[node_index].left = left;
  nodes[node_index].right = right;
  nodes[node_index].importance_gain = importance_gain;
  return node_index;
}

template <typename Expr>
static double scenic_predict_tree(
    const Expr& expr,
    const std::vector<ScenicTreeNode>& nodes,
    int row) {
  int node_index = 0;
  while (node_index >= 0) {
    const ScenicTreeNode& node = nodes[node_index];
    if (node.feature < 0 || node.left < 0 || node.right < 0) return node.value;
    double x = scenic_tree_feature_value(expr, row, node.feature);
    node_index = (x <= node.threshold) ? node.left : node.right;
  }
  return 0.0;
}

template <typename Expr>
static void scenic_boost_update(
    const Expr& expr, const std::vector<ScenicTreeNode>& nodes,
    const std::vector<int>& train_rows,
    const std::vector<double>& response, std::vector<double>& prediction,
    std::vector<double>& residual, const std::vector<unsigned char>& is_train,
    int sample_size, double learning_rate, double& initial_loss, double& new_loss,
    int& n_oob) {
  for (const auto& node : nodes) {
    if (node.feature >= 0 && node.left >= 0 && node.right >= 0) continue;
    const int end = node.train_start + node.n_rows;
    for (int j = node.train_start; j < end; ++j) {
      const int i = train_rows[j];
      prediction[i] += learning_rate * node.value;
      residual[i] = response[i] - prediction[i];
    }
  }
  if (sample_size >= expr.nrow()) return;
  for (int i = 0; i < expr.nrow(); ++i) {
    if (is_train[i]) continue;
    const double old_residual = residual[i];
    prediction[i] += learning_rate * scenic_predict_tree(expr, nodes, i);
    residual[i] = response[i] - prediction[i];
    initial_loss += old_residual * old_residual;
    new_loss += residual[i] * residual[i];
    ++n_oob;
  }
}

template <typename Expr>
static void scenic_fill_response(
    const Expr& expr, int target, std::vector<double>& response) {
  for (int i = 0; i < expr.nrow(); ++i) {
    response[i] = scenic_target_value(expr, i, target);
  }
}

static void scenic_fill_response(
    const ScenicSparseDgcMatrix& expr, int target, std::vector<double>& response) {
  std::fill(response.begin(), response.end(), 0.0);
  const int* p = INTEGER(expr.p);
  const int* row = INTEGER(expr.i);
  const double* x = REAL(expr.x);
  for (int k = p[target]; k < p[target + 1]; ++k) {
    const double value = x[k];
    if (R_finite(value)) response[row[k]] = value;
  }
}

static void scenic_profile_add_elapsed(
    ScenicGrnProfile* profile,
    double ScenicGrnProfile::*slot,
    const std::chrono::steady_clock::time_point& start) {
  if (profile == nullptr) return;
  const std::chrono::duration<double> elapsed =
    std::chrono::steady_clock::now() - start;
  profile->*slot += elapsed.count();
}

static double scenic_pairwise_sum(const double* values, std::size_t n) {
  if (n < 8) {
    double total = -0.0;
    for (std::size_t i = 0; i < n; ++i) total += values[i];
    return total;
  }
  if (n <= 128) {
    double sums[8];
    std::copy(values, values + 8, sums);
    std::size_t i = 8;
    for (; i + 7 < n; i += 8) {
      for (int j = 0; j < 8; ++j) sums[j] += values[i + j];
    }
    double total = ((sums[0] + sums[1]) + (sums[2] + sums[3])) +
      ((sums[4] + sums[5]) + (sums[6] + sums[7]));
    for (; i < n; ++i) total += values[i];
    return total;
  }
  const std::size_t half = (n / 2) & ~std::size_t(7);
  return scenic_pairwise_sum(values, half) +
    scenic_pairwise_sum(values + half, n - half);
}

template <typename Expr>
static void scenic_grnboost_run_targets(
    const Expr& expr,
    const std::vector<int>& regs,
    const std::vector<int>& targets,
    std::size_t target_begin,
    std::size_t target_end,
    const std::vector<std::vector<float> >& feature_order_values,
    int n_rounds,
    double learning_rate,
    int max_edges_per_target,
    int max_depth,
    double max_features,
    double subsample,
    int early_stop_window_length,
    int random_seed,
    bool exclude_self,
    ScenicGrnProfile* profile,
    bool check_interrupt,
    std::vector<ScenicEdge>& edges) {
  const auto& prediction_view = scenic_tree_view(expr, feature_order_values);
  const int n_samples = expr.nrow();
  const int n_genes = expr.ncol();
  const int sample_size = std::max(1, static_cast<int>(std::floor(subsample * n_samples)));
  std::vector<double> residual(n_samples);
  std::vector<double> response(n_samples), prediction(n_samples);
  std::vector<double> importance(n_genes);
  std::vector<double> tree_importance(n_genes);
  std::vector<double> feature_values(n_samples);

  const int shared_rounds = check_interrupt && profile == nullptr &&
    subsample < 1.0 && n_samples >= 512 && target_end - target_begin >= 8 ?
    n_rounds : 0;
  std::size_t shared_order_bytes = 0;
  std::vector<std::vector<std::vector<int> > > shared_orders(shared_rounds);
  std::vector<unsigned char> is_regulator(n_genes);
  if (exclude_self && shared_rounds > 0) {
    for (int reg : regs) is_regulator[reg] = 1;
  }

  // Every target starts from identical mt19937(random_seed), so per-round subsampling masks
  // and split_seeds are identical across all targets; compute lazily once per round (0-ULP),
  // bounding total cache memory at 32 MiB and reusing a single full mask when sample_size >= n_samples.
  struct ScenicRoundSample {
    std::vector<int> train_rows;
    std::vector<unsigned char> is_train;
    std::uint32_t split_seed = 0U;
  };
  constexpr std::size_t SCENIC_ROUND_CACHE_BYTES = 32u * 1024u * 1024u;
  const bool full_sample = (sample_size >= n_samples);
  const std::size_t per_round_bytes = full_sample
    ? sizeof(std::uint32_t)
    : (static_cast<std::size_t>(sample_size) * sizeof(int) +
       static_cast<std::size_t>(n_samples) * sizeof(unsigned char) +
       sizeof(ScenicRoundSample));
  const int max_cached_rounds = (target_end - target_begin >= 2 && per_round_bytes > 0)
    ? static_cast<int>(std::min<std::size_t>(
        static_cast<std::size_t>(n_rounds),
        SCENIC_ROUND_CACHE_BYTES / per_round_bytes
      ))
    : 0;
  std::mt19937 shared_rng(static_cast<unsigned int>(random_seed));
  std::vector<ScenicRoundSample> cached_rounds;
  std::vector<std::uint32_t> cached_full_seeds;
  std::vector<int> full_train_rows;
  std::vector<unsigned char> full_is_train;
  if (max_cached_rounds > 0) {
    if (full_sample) {
      cached_full_seeds.reserve(static_cast<std::size_t>(std::min(max_cached_rounds, 512)));
      full_train_rows.resize(n_samples);
      std::iota(full_train_rows.begin(), full_train_rows.end(), 0);
      full_is_train.assign(n_samples, 1);
    } else {
      cached_rounds.reserve(static_cast<std::size_t>(std::min(max_cached_rounds, 512)));
    }
  }

  // Hoist per-target scratch containers outside target loop to avoid repeated heap churn.
  std::vector<int> features;
  features.reserve(regs.size());
  std::vector<double> oob_improvements;
  oob_improvements.reserve(n_rounds);
  std::vector<int> train_rows;
  train_rows.reserve(sample_size);
  std::vector<unsigned char> is_train(n_samples);
  std::vector<ScenicTreeNode> nodes;
  nodes.reserve((1 << (max_depth + 1)) - 1);
  std::vector<int> feature_pool;
  feature_pool.reserve(regs.size());
  std::vector<int> constant_features(regs.size());
  std::vector<ScenicEdge> target_edges;
  target_edges.reserve(regs.size());

  for (std::size_t ti = target_begin; ti < target_end; ++ti) {
    std::mt19937 local_rng(static_cast<unsigned int>(random_seed));
    const int target = targets[ti];
    if (profile != nullptr) ++profile->targets;
    std::chrono::steady_clock::time_point target_setup_start;
    if (profile != nullptr) target_setup_start = std::chrono::steady_clock::now();

    scenic_fill_response(expr, target, response);
    const double first_target = response[0];
    constexpr std::size_t numpy_buffer_size = 8192;
    double response_sum = 0.0;
    for (std::size_t offset = 0; offset < response.size(); offset += numpy_buffer_size) {
      response_sum += scenic_pairwise_sum(
        response.data() + offset, std::min(numpy_buffer_size, response.size() - offset)
      );
    }
    const double mean = response_sum / static_cast<double>(n_samples);
    bool constant_target = true;
    for (int i = 0; i < n_samples; ++i) {
      const double y = response[i];
      if (y != first_target) constant_target = false;
      prediction[i] = mean;
      residual[i] = y - mean;
    }
    if (constant_target) {
      scenic_profile_add_elapsed(
        profile, &ScenicGrnProfile::target_setup_seconds, target_setup_start);
      continue;
    }
    features.clear();
    for (std::size_t ri = 0; ri < regs.size(); ++ri) {
      if (!exclude_self || regs[ri] != target) features.push_back(regs[ri]);
    }
    if (features.empty()) {
      scenic_profile_add_elapsed(
        profile, &ScenicGrnProfile::target_setup_seconds, target_setup_start);
      continue;
    }
    scenic_profile_add_elapsed(
      profile, &ScenicGrnProfile::target_setup_seconds, target_setup_start);
    for (int reg : features) importance[reg] = 0.0;
    const int mtry = std::min<int>(
      features.size(),
      std::max(1, static_cast<int>(std::floor(max_features * features.size())))
    );
    oob_improvements.clear();
    int actual_rounds = 0, nontrivial = 0;
    double previous_oob_loss = NA_REAL;
    constant_features.resize(features.size());

    int local_rng_round = 0;
    for (int round = 0; round < n_rounds; ++round) {
      std::uint32_t split_seed = 0U;
      const std::vector<unsigned char>* is_train_ptr = &is_train;
      {
        ScenicScopeTimer sample_timer(
          profile == nullptr ? nullptr : &profile->sample_seconds
        );
        if (round < max_cached_rounds) {
          if (full_sample) {
            while (static_cast<int>(cached_full_seeds.size()) <= round) {
              cached_full_seeds.push_back(static_cast<std::uint32_t>(
                scenic_numpy_randint(shared_rng, 0, SCENIC_RAND_R_MAX)
              ));
            }
            train_rows = full_train_rows;
            is_train_ptr = &full_is_train;
            split_seed = cached_full_seeds[round];
          } else {
            while (static_cast<int>(cached_rounds.size()) <= round) {
              ScenicRoundSample rs;
              scenic_sample_mask_fill(n_samples, sample_size, shared_rng, rs.is_train, rs.train_rows);
              rs.split_seed = static_cast<std::uint32_t>(
                scenic_numpy_randint(shared_rng, 0, SCENIC_RAND_R_MAX)
              );
              cached_rounds.push_back(std::move(rs));
            }
            train_rows = cached_rounds[round].train_rows;
            is_train_ptr = &cached_rounds[round].is_train;
            split_seed = cached_rounds[round].split_seed;
          }
        } else {
          // Fast-forward local_rng to `round` if earlier rounds were served from cache.
          while (local_rng_round < round) {
            scenic_sample_mask_fill(n_samples, sample_size, local_rng, is_train, train_rows);
            (void)scenic_numpy_randint(local_rng, 0, SCENIC_RAND_R_MAX);
            ++local_rng_round;
          }
          scenic_sample_mask_fill(n_samples, sample_size, local_rng, is_train, train_rows);
          split_seed = static_cast<std::uint32_t>(
            scenic_numpy_randint(local_rng, 0, SCENIC_RAND_R_MAX)
          );
          ++local_rng_round;
        }
      }

      nodes.clear();
      for (int reg : features) tree_importance[reg] = 0.0;
      feature_pool.assign(features.begin(), features.end());
      std::fill(constant_features.begin(), constant_features.end(), 0);
      {
        ScenicScopeTimer build_timer(
          profile == nullptr ? nullptr : &profile->build_tree_seconds
        );
        std::vector<std::vector<int> >* order = nullptr;
        if (round < shared_rounds && !is_regulator[target]) {
          auto& current = shared_orders[round];
          const std::size_t overhead = regs.size() * sizeof(std::vector<int>);
          if (current.empty() && shared_order_bytes + overhead <= SCENIC_SHARED_ORDER_BYTES) {
            current.resize(regs.size());
            shared_order_bytes += overhead;
          }
          if (!current.empty()) order = &current;
        }
        scenic_build_tree(
          expr, residual, train_rows, feature_values, 0, static_cast<int>(train_rows.size()),
          feature_pool, constant_features, 0, 0, max_depth, mtry, split_seed,
          feature_order_values, nodes, tree_importance, profile,
          std::numeric_limits<double>::quiet_NaN(), order, &shared_order_bytes);
      }
      if (nodes.empty()) break;
      if (nodes.size() > 1) ++nontrivial;
      for (std::size_t ri = 0; ri < features.size(); ++ri) {
        const int reg = features[ri];
        importance[reg] += tree_importance[reg] / static_cast<double>(train_rows.size());
      }
      if (profile != nullptr) {
        ++profile->rounds;
        ++profile->trees;
      }

      double initial_oob_loss = 0.0;
      double new_oob_loss = 0.0;
      int n_oob = 0;
      {
        ScenicScopeTimer update_timer(
          profile == nullptr ? nullptr : &profile->update_predict_seconds
        );
        scenic_boost_update(prediction_view, nodes, train_rows, response, prediction, residual, *is_train_ptr,
                            sample_size, learning_rate, initial_oob_loss, new_oob_loss, n_oob);
      }
      ++actual_rounds;

      if (n_oob > 0 && early_stop_window_length > 0) {
        initial_oob_loss /= static_cast<double>(n_oob);
        new_oob_loss /= static_cast<double>(n_oob);
        const double baseline_oob_loss = R_finite(previous_oob_loss) ?
          previous_oob_loss : initial_oob_loss;
        oob_improvements.push_back(baseline_oob_loss - new_oob_loss);
        previous_oob_loss = new_oob_loss;
        if (static_cast<int>(oob_improvements.size()) >= early_stop_window_length) {
          double window_sum = 0.0;
          for (
            int wi = static_cast<int>(oob_improvements.size()) - early_stop_window_length;
            wi < static_cast<int>(oob_improvements.size());
            ++wi
          ) {
            window_sum += oob_improvements[wi];
          }
          if (window_sum / static_cast<double>(early_stop_window_length) < 0.0) break;
        }
      }
    }

    if (nontrivial == 0) continue;
    for (std::size_t ri = 0; ri < features.size(); ++ri) {
      tree_importance[ri] = importance[features[ri]] / nontrivial;
    }
    const double total_importance = scenic_pairwise_sum(tree_importance.data(), features.size());
    if (total_importance <= 0.0) continue;

    {
      ScenicScopeTimer edge_timer(
        profile == nullptr ? nullptr : &profile->edge_seconds
      );
      target_edges.clear();
      const double arboreto_importance_scale = subsample < 1.0 ?
        static_cast<double>(actual_rounds) : 1.0;
      for (std::size_t ri = 0; ri < features.size(); ++ri) {
        const int reg = features[ri];
        if (importance[reg] > 0.0) {
          target_edges.push_back(ScenicEdge{
            reg + 1,
            target + 1,
            tree_importance[ri] / total_importance * arboreto_importance_scale
          });
        }
      }
      std::sort(target_edges.begin(), target_edges.end(), scenic_edge_before);
      const int take = max_edges_per_target > 0 ?
        std::min<int>(max_edges_per_target, target_edges.size()) :
        static_cast<int>(target_edges.size());
      for (int i = 0; i < take; ++i) edges.push_back(target_edges[i]);
    }
    if (check_interrupt) Rcpp::checkUserInterrupt();
  }
}

// Index introsort keeps the deterministic partition order for equal group keys.
template <typename Value>
static std::vector<int> scenic_argsort(const std::vector<Value>& values, int limit = std::numeric_limits<int>::max()) {
  std::vector<int> order(values.size());
  std::iota(order.begin(), order.end(), 0);
  if (order.empty()) return order;
  struct Partition { int first, last, depth; };
  int depth = 0;
  for (std::size_t size = values.size(); size > 1; size >>= 1) depth += 2;
  std::vector<Partition> stack{{0, static_cast<int>(order.size()) - 1, depth}};
  auto less = [&](int left, int right) { return values[left] < values[right]; };
  while (!stack.empty()) {
    auto part = stack.back();
    stack.pop_back();
    int first = part.first, last = part.last;
    depth = part.depth;
    if (first >= limit) continue;
    if (depth < 0) {
      std::make_heap(order.begin() + first, order.begin() + last + 1, less);
      std::sort_heap(order.begin() + first, order.begin() + last + 1, less);
      continue;
    }
    while (first < limit && last - first > 15) {
      const int middle = first + (last - first) / 2;
      if (less(order[middle], order[first])) std::swap(order[middle], order[first]);
      if (less(order[last], order[middle])) std::swap(order[last], order[middle]);
      if (less(order[middle], order[first])) std::swap(order[middle], order[first]);
      const Value pivot = values[order[middle]];
      std::swap(order[middle], order[last - 1]);
      int left = first, right = last - 1;
      while (true) {
        do { ++left; } while (values[order[left]] < pivot);
        do { --right; } while (pivot < values[order[right]]);
        if (left >= right) break;
        std::swap(order[left], order[right]);
      }
      std::swap(order[left], order[last - 1]);
      --depth;
      if (left - first < last - left) {
        stack.push_back({left + 1, last, depth});
        last = left - 1;
      } else {
        stack.push_back({first, left - 1, depth});
        first = left + 1;
      }
    }
    if (first >= limit) continue;
    for (int i = first + 1; i <= last; ++i) {
      const int value = order[i];
      int j = i;
      while (j > first && less(value, order[j - 1])) {
        order[j] = order[j - 1];
        --j;
      }
      order[j] = value;
    }
  }
  return order;
}

// [[Rcpp::export]]
IntegerVector scenicplus_order_cpp(SEXP values, bool decreasing = false) {
  std::vector<int> order;
  if (TYPEOF(values) == STRSXP) {
    CharacterVector groups(values);
    std::vector<std::string> keys;
    keys.reserve(groups.size());
    for (String group : groups) {
      if (group == NA_STRING) stop("Order keys must not contain missing names");
      keys.push_back(group.get_cstring());
    }
    if (decreasing) std::reverse(keys.begin(), keys.end());
    order = scenic_argsort(keys);
  } else if (TYPEOF(values) == REALSXP || TYPEOF(values) == INTSXP) {
    NumericVector input = as<NumericVector>(values);
    std::vector<double> keys(input.begin(), input.end());
    for (double key : keys) if (!std::isfinite(key)) stop("Order keys must be finite");
    if (decreasing) std::reverse(keys.begin(), keys.end());
    order = scenic_argsort(keys);
  } else {
    stop("Order keys must be numeric or character");
  }
  // Reverse both the input and output for descending order, preserving the
  // reference tie permutation rather than treating equal scores as stable.
  if (decreasing) {
    std::reverse(order.begin(), order.end());
    for (int& index : order) index = order.size() - 1 - index;
  }
  for (int& index : order) ++index;
  return wrap(order);
}

template <typename Function>
static void scenic_parallel_tasks(int n_tasks, int cores, Function run) {
  const int workers = worker_count(cores, n_tasks);
  // Bounded batches allow interrupts without calling R from worker threads.
  for (int first = 0; first < n_tasks; first += workers * 4) {
    const int last = std::min(n_tasks, first + workers * 4);
    std::atomic<int> next(first);
    std::vector<std::exception_ptr> errors(workers);
    std::vector<std::thread> pool;
    if (workers == 1) {
      for (int task = first; task < last; ++task) run(task);
    } else {
      for (int worker = 0; worker < workers; ++worker) pool.emplace_back([&, worker]() {
        try {
          while (true) {
            const int task = next.fetch_add(1);
            if (task >= last) break;
            run(task);
          }
        } catch (...) { errors[worker] = std::current_exception(); }
      });
      for (auto& worker : pool) worker.join();
      for (const auto& error : errors) if (error) std::rethrow_exception(error);
    }
    Rcpp::checkUserInterrupt();
  }
}

// PCG XSL-RR with a four-word seed mixer. Two limbs avoid compiler-specific
// 128-bit types; this stream is used only for SCENIC+ ranking ties.
class ScenicRankRng {
  uint64_t high = 0, low = 0, inc_high, inc_low;
  uint32_t spare = 0;
  bool has_spare = false;
  static uint64_t product_high(uint64_t a, uint64_t b) {
    const uint64_t a0 = static_cast<uint32_t>(a), a1 = a >> 32;
    const uint64_t b0 = static_cast<uint32_t>(b), b1 = b >> 32;
    const uint64_t carry = ((a0 * b0) >> 32) + static_cast<uint32_t>(a1 * b0) +
      static_cast<uint32_t>(a0 * b1);
    return a1 * b1 + (a1 * b0 >> 32) + (a0 * b1 >> 32) + (carry >> 32);
  }
  void step() {
    constexpr uint64_t m0 = 0x4385df649fccf645ULL, m1 = 0x2360ed051fc65da4ULL;
    const uint64_t next_low = low * m0;
    high = high * m0 + low * m1 + product_high(low, m0) + inc_high;
    low = next_low + inc_low;
    high += low < next_low;
  }
  uint32_t next32() {
    if (has_spare) { has_spare = false; return spare; }
    step();
    const uint64_t value = high ^ low;
    const unsigned int rotation = high >> 58;
    const uint64_t rotated = (value >> rotation) | (value << ((64 - rotation) & 63));
    spare = rotated >> 32;
    has_spare = true;
    return static_cast<uint32_t>(rotated);
  }
public:
  void restore(const NumericVector& state) {
    if (state.size() != 7) stop("Invalid rank stream length");
    for (double word : state) {
      if (!(word >= 0 && word <= 4294967295.0 && word == std::floor(word))) stop("Invalid rank stream");
    }
    if (state[6] == 0) return;
    high = (uint64_t(state[0]) << 32) | uint64_t(state[1]);
    low = (uint64_t(state[2]) << 32) | uint64_t(state[3]);
    spare = static_cast<uint32_t>(state[4]);
    has_spare = state[5] != 0;
  }
  void save(NumericVector state) const {
    state[0] = high >> 32;
    state[1] = static_cast<uint32_t>(high);
    state[2] = low >> 32;
    state[3] = static_cast<uint32_t>(low);
    state[4] = spare;
    state[5] = has_spare;
    state[6] = 1;
  }
  explicit ScenicRankRng(uint32_t seed) {
    uint32_t constant = 0x43b0d7e5U;
    auto hash = [&](uint32_t value) {
      value ^= constant;
      constant *= 0x931e8875U;
      value *= constant;
      return value ^ (value >> 16);
    };
    uint32_t pool[4];
    for (int i = 0; i < 4; ++i) pool[i] = hash(i == 0 ? seed : 0U);
    for (int source = 0; source < 4; ++source) {
      for (int target = 0; target < 4; ++target) if (source != target) {
        const uint32_t mixed = 0xca01f9ddU * pool[target] - 0x4973f715U * hash(pool[source]);
        pool[target] = mixed ^ (mixed >> 16);
      }
    }
    uint32_t words[8];
    constant = 0x8b51f9ddU;
    for (int i = 0; i < 8; ++i) {
      uint32_t value = pool[i % 4] ^ constant;
      constant *= 0x58f38dedU;
      value *= constant;
      words[i] = value ^ (value >> 16);
    }
    uint64_t seed_words[4];
    for (int i = 0; i < 4; ++i) seed_words[i] = words[2 * i] | (uint64_t(words[2 * i + 1]) << 32);
    inc_high = (seed_words[2] << 1) | (seed_words[3] >> 63);
    inc_low = (seed_words[3] << 1) | 1U;
    step();
    const uint64_t previous = low;
    low += seed_words[1];
    high += seed_words[0] + (low < previous);
    step();
  }
  uint32_t interval(uint32_t maximum) {
    uint32_t mask = maximum;
    mask |= mask >> 1; mask |= mask >> 2; mask |= mask >> 4;
    mask |= mask >> 8; mask |= mask >> 16;
    uint32_t value;
    do { value = next32() & mask; } while (value > maximum);
    return value;
  }
};

// [[Rcpp::export]]
IntegerMatrix scenicplus_rank_cpp(NumericMatrix expression, int random_seed = 123, int cores = 1, int rank_limit = -1, Nullable<NumericVector> stream = R_NilValue) {
  const int features = expression.nrow(), cells = expression.ncol();
  if (features < 1 || cells < 1 || random_seed < 0) stop("Rankings require nonempty expression and a nonnegative seed");
  const double* expr = expression.begin();
  for (R_xlen_t i = 0; i < expression.size(); ++i) if (!std::isfinite(expr[i])) stop("Rankings require finite expression");
  const int keep = rank_limit < 0 ? features : std::min(rank_limit, features);
  IntegerMatrix result = no_init_matrix(cells, features);
  int* ranks = result.begin();
  if (keep < features) std::fill(result.begin(), result.end(), features - 1);
  if (keep == 0) return result;
  ScenicRankRng rng(static_cast<uint32_t>(random_seed));
  if (stream.isNotNull()) rng.restore(NumericVector(stream.get()));
  const int batch_size = worker_count(cores, cells) * 4;
  for (int first = 0; first < cells; first += batch_size) {
    const int count = std::min(batch_size, cells - first);
    std::vector<std::vector<int> > permutations(count, std::vector<int>(features));
    // Generate in cell order so scheduling and core count cannot change ties.
    for (auto& permutation : permutations) {
      std::iota(permutation.begin(), permutation.end(), 0);
      for (int i = features - 1; i > 0; --i) std::swap(permutation[i], permutation[rng.interval(i)]);
    }
    scenic_parallel_tasks(count, cores, [&](int task) {
      const int cell = first + task;
      const auto& permutation = permutations[task];
      std::vector<double> values(features);
      for (int feature = 0; feature < features; ++feature) values[feature] = -expr[static_cast<std::size_t>(cell) * features + permutation[feature]];
      const auto order = scenic_argsort(values, keep);
      for (int rank = 0; rank < keep; ++rank) ranks[cell + static_cast<std::size_t>(cells) * permutation[order[rank]]] = rank;
    });
  }
  if (stream.isNotNull()) rng.save(NumericVector(stream.get()));
  return result;
}

// [[Rcpp::export]]
List scenicplus_region_gbm_cpp(
    SEXP accessibility,
    NumericMatrix expression,
    List candidates,
    int n_rounds = 500,
    double max_features = 0.1,
    int random_seed = 666,
    int cores = 1) {
  const bool streamed = Rf_isFunction(accessibility);
  NumericMatrix dense = streamed ? NumericMatrix(0, 0) : as<NumericMatrix>(accessibility);
  const int n_cells = streamed ? expression.nrow() : dense.nrow();
  const int n_tasks = expression.ncol();
  if (n_cells < 2 || expression.nrow() != n_cells || candidates.size() != n_tasks) {
    stop("Region GBM requires matching cells and one candidate list per gene");
  }
  if (streamed && n_tasks != 1) stop("Streamed GBM requires one target");
  const int n_features = streamed ? Rf_length(candidates[0]) : dense.ncol();
  std::vector<std::vector<int> > indices(n_tasks);
  for (int task = 0; task < n_tasks; ++task) {
    IntegerVector values = as<IntegerVector>(candidates[task]);
    for (int index : values) {
      if (index == NA_INTEGER || index < 1 || index > n_features) {
        stop("Region GBM candidate index is out of bounds");
      }
      indices[task].push_back(index - 1);
    }
    if (indices[task].empty()) stop("Region GBM candidate lists must not be empty");
  }
  n_rounds = std::max(1, n_rounds);
  if (!R_finite(max_features) || max_features <= 0.0) max_features = 0.1;
  std::unique_ptr<ScenicRegionStore> store;
  if (streamed) {
    store.reset(new ScenicRegionStore(n_cells));
    Function load(accessibility);
    int start = 0;
    while (start < n_features) {
      Rcpp::checkUserInterrupt();
      NumericMatrix block = load(start + 1);
      if (block.nrow() != n_cells || block.ncol() < 1 || block.ncol() > n_features - start)
        stop("Invalid streamed GBM feature block");
      for (int j = 0; j < block.ncol(); ++j)
        store->append(block.begin() + static_cast<R_xlen_t>(j) * n_cells);
      start += block.ncol();
    }
    if (store->file && std::fflush(store->file.get())) stop("Cannot flush temporary GBM features");
  }
  const double* acc = dense.begin();
  const double* rna = expression.begin();
  std::vector<std::vector<double> > weights(n_tasks);
  auto run = [&](int task) {
    const int n_regions = indices[task].size();
    ScenicColumnView view{n_cells, {}};
    view.columns.reserve(n_regions + 1);
    view.store = store.get();
    for (int region : indices[task]) {
      if (streamed && region != static_cast<int>(view.columns.size()))
        stop("Streamed GBM requires ordered feature indices");
      view.columns.push_back(streamed ? nullptr : acc + static_cast<R_xlen_t>(region) * n_cells);
    }
    view.columns.push_back(rna + static_cast<R_xlen_t>(task) * n_cells);
    std::vector<int> regs(n_regions);
    std::iota(regs.begin(), regs.end(), 0);
    const double first_response = scenic_target_value(view, 0, n_regions);
    bool constant_response = true;
    for (int cell = 1; cell < n_cells; ++cell) {
      if (scenic_target_value(view, cell, n_regions) != first_response) {
        constant_response = false;
        break;
      }
    }
    weights[task].assign(n_regions, 0.0);
    if (constant_response) return;
    std::vector<std::vector<float> > values;
    if (!streamed) scenic_feature_cache(view, regs, values);
    std::vector<int> targets{n_regions};
    std::vector<ScenicEdge> edges;
    scenic_grnboost_run_targets(view, regs, targets, 0, 1, values, n_rounds, 0.01, 0, 3, max_features, 1.0, 25,
      random_seed, true, nullptr, false, edges);
    for (const ScenicEdge& edge : edges) weights[task][edge.regulator - 1] = edge.importance;
    const double total = std::accumulate(weights[task].begin(), weights[task].end(), 0.0);
    if (total > 0.0) for (double& value : weights[task]) value /= total;
  };
  if (streamed) run(0); else scenic_parallel_tasks(n_tasks, cores, run);
  List out(n_tasks);
  for (int task = 0; task < n_tasks; ++task) out[task] = wrap(weights[task]);
  return out;
}

// [[Rcpp::export]]
List scenicplus_gsea_cpp(
    List rankings,
    List hits,
    int n_perm = 1000,
    int random_seed = 666,
    int cores = 1) {
  const int n_tasks = rankings.size();
  if (hits.size() != n_tasks || n_perm < 1) stop("GSEA requires matching modules and positive permutations");
  std::vector<std::vector<double> > weights(n_tasks);
  std::vector<std::vector<unsigned char> > tags(n_tasks);
  for (int task = 0; task < n_tasks; ++task) {
    NumericVector ranking = as<NumericVector>(rankings[task]);
    weights[task].assign(ranking.begin(), ranking.end());
    for (double& value : weights[task]) {
      if (!std::isfinite(value)) stop("GSEA rankings must be finite");
      value = std::fabs(value);
    }
    tags[task].assign(ranking.size(), 0);
    IntegerVector hit = as<IntegerVector>(hits[task]);
    for (int index : hit) {
      if (index == NA_INTEGER || index < 1 || index > ranking.size()) stop("GSEA hit index is out of bounds");
      tags[task][index - 1] = 1;
    }
  }
  std::vector<double> es(n_tasks, NA_REAL), nes(n_tasks, NA_REAL), pval(n_tasks, NA_REAL);
  std::vector<std::vector<int> > leading(n_tasks);
  std::vector<int> hit_count(n_tasks), peaks(n_tasks);
  std::map<int, std::vector<int>> groups;
  auto score = [&](int task, const std::vector<unsigned char>& mask, int* peak) {
    const auto& weight = weights[task];
    const int n = mask.size(), n_hits = hit_count[task];
    thread_local std::vector<double> weighted;
    weighted.resize(n);
    for (int i = 0; i < n; ++i) weighted[i] = mask[i] ? weight[i] : 0.0;
    const double total = scenic_pairwise_sum(weighted.data(), weighted.size());
    if (total <= 0.0) return NA_REAL;
    const double miss = 1.0 / static_cast<double>(n - n_hits);
    const double norm = 1.0 / total;
    double running = 0.0, maximum = -std::numeric_limits<double>::infinity();
    double minimum = std::numeric_limits<double>::infinity();
    int max_index = 0, min_index = 0;
    for (int i = 0; i < n; ++i) {
      running += mask[i] ? weight[i] * norm : -miss;
      if (running > maximum) { maximum = running; max_index = i; }
      if (running < minimum) { minimum = running; min_index = i; }
    }
    const bool positive = std::fabs(maximum) > std::fabs(minimum);
    if (peak) *peak = positive ? max_index : min_index;
    return positive ? maximum : minimum;
  };

  for (int t = 0; t < n_tasks; ++t) {
    const int n = tags[t].size();
    hit_count[t] = std::accumulate(tags[t].begin(), tags[t].end(), 0);
    if (hit_count[t] == 0 || hit_count[t] == n) continue;
    es[t] = score(t, tags[t], &peaks[t]);
    if (std::isfinite(es[t])) groups[n].push_back(t);
  }
  std::vector<std::vector<int>> bins;
  const std::size_t workers = worker_count(cores, n_tasks);
  for (const auto& group : groups) {
    const auto& tasks = group.second;
    const std::size_t width = groups.size() >= workers ? tasks.size() :
      (tasks.size() + workers - 1) / workers;
    for (std::size_t i = 0; i < tasks.size(); i += width)
      bins.emplace_back(tasks.begin() + i, tasks.begin() + std::min(i + width, tasks.size()));
  }
  scenic_parallel_tasks(bins.size(), cores, [&](int bin) {
    const auto& tasks = bins[bin];
    const int n = tags[tasks.front()].size();
    const bool shared = tasks.size() > 1;
    std::mt19937 seed_rng(static_cast<unsigned int>(random_seed));
    std::mt19937 rng(static_cast<unsigned int>(scenic_numpy_randint(seed_rng, 0, 2147483647)));
    std::vector<int> same(tasks.size()), ext(tasks.size());
    std::vector<double> sums(tasks.size());
    std::vector<int> index(shared ? n : 0);
    std::vector<unsigned char> mask(n);
    for (int permutation = 0; permutation < n_perm; ++permutation) {
      if (shared) {
        std::iota(index.begin(), index.end(), 0);
        for (int i = n - 1; i > 0; --i)
          std::swap(index[i], index[scenic_numpy_randint(rng, 0, i + 1)]);
      } else {
        mask = tags[tasks.front()];
        for (int i = n - 1; i > 0; --i)
          std::swap(mask[i], mask[scenic_numpy_randint(rng, 0, i + 1)]);
      }
      for (std::size_t k = 0; k < tasks.size(); ++k) {
        const int task = tasks[k];
        if (shared) for (int i = 0; i < n; ++i) mask[i] = tags[task][index[i]];
        const double value = score(task, mask, nullptr);
        if ((es[task] >= 0.0 && value >= 0.0) || (es[task] < 0.0 && value < 0.0)) {
          ++same[k];
          sums[k] += value;
          if ((es[task] >= 0.0 && value >= es[task]) || (es[task] < 0.0 && value < es[task])) ++ext[k];
        }
      }
    }
    for (std::size_t k = 0; k < tasks.size(); ++k) {
      const int task = tasks[k], same_sign = same[k], extreme = ext[k];
      const double null_sum = sums[k];
      if (same_sign > 0 && null_sum != 0.0) {
        nes[task] = es[task] / (std::fabs(null_sum) / same_sign);
        pval[task] = static_cast<double>(extreme) / same_sign;
        for (int i = 0; i < static_cast<int>(tags[task].size()); ++i) {
          if (tags[task][i] && ((es[task] > 0.0 && i <= peaks[task]) || (es[task] < 0.0 && i >= peaks[task]) || es[task] == 0.0)) {
            leading[task].push_back(i + 1);
          }
        }
      }
    }
  });
  List edge(n_tasks);
  for (int task = 0; task < n_tasks; ++task) edge[task] = wrap(leading[task]);
  return List::create(_["ES"] = wrap(es), _["NES"] = wrap(nes),
                      _["pval"] = wrap(pval), _["leading_edge"] = edge);
}

template <typename Expr>
static DataFrame scenic_grnboost_tree_impl(
    const Expr& expr,
    IntegerVector regulator_idx,
    IntegerVector target_idx,
    int n_rounds = 5000,
    double learning_rate = 0.01,
    int max_edges_per_target = 0,
    int max_depth = 3,
    double max_features = 0.1,
    double subsample = 0.9,
    int early_stop_window_length = 25,
    int random_seed = 1234,
    bool exclude_self = true,
    ScenicGrnProfile* profile = nullptr,
    int cores = 1) {
  std::chrono::steady_clock::time_point prepare_start;
  if (profile != nullptr) prepare_start = std::chrono::steady_clock::now();
  const int n_samples = expr.nrow();
  const int n_genes = expr.ncol();
  if (n_samples < 2 || n_genes < 1) {
    thisutils::log_message("Expression matrix must contain at least two samples and one gene.", "error");
  }
  if (regulator_idx.size() == 0 || target_idx.size() == 0) {
    thisutils::log_message("At least one regulator and one target are required.", "error");
  }
  n_rounds = std::max(1, n_rounds);
  max_depth = std::max(1, max_depth);
  early_stop_window_length = std::max(0, early_stop_window_length);
  if (!R_finite(learning_rate) || learning_rate <= 0.0) learning_rate = 0.01;
  if (!R_finite(max_features) || max_features <= 0.0) max_features = 0.1;
  if (!R_finite(subsample) || subsample <= 0.0 || subsample > 1.0) subsample = 0.9;

  std::vector<int> regs;
  regs.reserve(regulator_idx.size());
  for (int i = 0; i < regulator_idx.size(); ++i) {
    const int idx = regulator_idx[i] - 1;
    if (idx >= 0 && idx < n_genes) regs.push_back(idx);
  }
  std::vector<int> targets;
  targets.reserve(target_idx.size());
  for (int i = 0; i < target_idx.size(); ++i) {
    const int idx = target_idx[i] - 1;
    if (idx >= 0 && idx < n_genes) targets.push_back(idx);
  }
  if (regs.empty() || targets.empty()) {
    thisutils::log_message("Regulator and target indices must refer to expression matrix columns.", "error");
  }

  scenic_profile_add_elapsed(profile, &ScenicGrnProfile::prepare_seconds, prepare_start);

  std::vector<ScenicEdge> edges;
  std::vector<std::vector<float> > feature_order_values;
  {
    ScenicScopeTimer order_timer(
      profile == nullptr ? nullptr : &profile->feature_order_seconds
    );
    scenic_feature_cache(expr, regs, feature_order_values);
  }

  const int workers = profile == nullptr ?
    worker_count(cores, static_cast<int>(targets.size())) : 1;
  if (workers <= 1) {
    scenic_grnboost_run_targets(
      expr, regs, targets, 0, targets.size(),
      feature_order_values, n_rounds, learning_rate, max_edges_per_target,
      max_depth, max_features, subsample, early_stop_window_length, random_seed,
      exclude_self, profile, true, edges);
  } else {
    std::vector<std::vector<ScenicEdge> > worker_edges(workers);
    std::vector<std::exception_ptr> errors(workers);
    std::vector<std::thread> pool;
    pool.reserve(workers);
    std::atomic<std::size_t> next_target(0);
    const std::size_t block = std::max<std::size_t>(
      1,
      targets.size() / static_cast<std::size_t>(workers * 8)
    );
    for (int worker = 0; worker < workers; ++worker) {
      pool.emplace_back([&, worker]() {
        try {
          while (true) {
            const std::size_t begin = next_target.fetch_add(block);
            if (begin >= targets.size()) break;
            const std::size_t end = std::min(targets.size(), begin + block);
            scenic_grnboost_run_targets(
              expr, regs, targets, begin, end,
              feature_order_values, n_rounds, learning_rate, max_edges_per_target,
              max_depth, max_features, subsample, early_stop_window_length,
              random_seed, exclude_self, nullptr, false, worker_edges[worker]);
          }
        } catch (...) {
          errors[worker] = std::current_exception();
        }
      });
    }
    for (std::thread& worker : pool) {
      worker.join();
    }
    for (std::size_t i = 0; i < errors.size(); ++i) {
      if (errors[i]) std::rethrow_exception(errors[i]);
    }
    std::size_t total_edges = 0;
    for (std::size_t i = 0; i < worker_edges.size(); ++i) {
      total_edges += worker_edges[i].size();
    }
    edges.reserve(total_edges);
    for (std::size_t i = 0; i < worker_edges.size(); ++i) {
      edges.insert(edges.end(), worker_edges[i].begin(), worker_edges[i].end());
    }
  }

  {
    ScenicScopeTimer edge_timer(
      profile == nullptr ? nullptr : &profile->edge_seconds
    );
    std::sort(edges.begin(), edges.end(), scenic_edge_before);
  }
  IntegerVector regulator(edges.size());
  IntegerVector target(edges.size());
  NumericVector importance_out(edges.size());
  {
    ScenicScopeTimer edge_timer(
      profile == nullptr ? nullptr : &profile->edge_seconds
    );
    for (std::size_t i = 0; i < edges.size(); ++i) {
      regulator[i] = edges[i].regulator;
      target[i] = edges[i].target;
      importance_out[i] = edges[i].importance;
    }
  }

  return DataFrame::create(
    _["regulator"] = regulator,
    _["target"] = target,
    _["importance"] = importance_out,
    _["stringsAsFactors"] = false
  );
}

// [[Rcpp::export]]
DataFrame grnboost_tree(
    NumericMatrix expr,
    IntegerVector regulator_idx,
    IntegerVector target_idx,
    int n_rounds = 5000,
    double learning_rate = 0.01,
    int max_edges_per_target = 0,
    int max_depth = 3,
    double max_features = 0.1,
    double subsample = 0.9,
    int early_stop_window_length = 25,
    int random_seed = 1234,
    bool exclude_self = true) {
  return scenic_grnboost_tree_impl(
    expr, regulator_idx, target_idx, n_rounds, learning_rate, max_edges_per_target,
    max_depth, max_features, subsample, early_stop_window_length, random_seed,
    exclude_self, nullptr);
}

// [[Rcpp::export]]
DataFrame grnboost_tree_parallel(
    NumericMatrix expr,
    IntegerVector regulator_idx,
    IntegerVector target_idx,
    int n_rounds = 5000,
    double learning_rate = 0.01,
    int max_edges_per_target = 0,
    int max_depth = 3,
    double max_features = 0.1,
    double subsample = 0.9,
    int early_stop_window_length = 25,
    int random_seed = 1234,
    bool exclude_self = true,
    int cores = 1) {
  return scenic_grnboost_tree_impl(
    expr, regulator_idx, target_idx, n_rounds, learning_rate, max_edges_per_target,
    max_depth, max_features, subsample, early_stop_window_length, random_seed,
    exclude_self, nullptr, cores);
}

// [[Rcpp::export]]
DataFrame grnboost_tree_sparse(
    S4 expr,
    IntegerVector regulator_idx,
    IntegerVector target_idx,
    int n_rounds = 5000,
    double learning_rate = 0.01,
    int max_edges_per_target = 0,
    int max_depth = 3,
    double max_features = 0.1,
    double subsample = 0.9,
    int early_stop_window_length = 25,
    int random_seed = 1234,
    bool exclude_self = true) {
  ScenicSparseDgcMatrix sparse_expr(expr);
  return scenic_grnboost_tree_impl(
    sparse_expr, regulator_idx, target_idx, n_rounds, learning_rate, max_edges_per_target,
    max_depth, max_features, subsample, early_stop_window_length, random_seed,
    exclude_self, nullptr);
}

// [[Rcpp::export]]
DataFrame grnboost_tree_sparse_parallel(
    S4 expr,
    IntegerVector regulator_idx,
    IntegerVector target_idx,
    int n_rounds = 5000,
    double learning_rate = 0.01,
    int max_edges_per_target = 0,
    int max_depth = 3,
    double max_features = 0.1,
    double subsample = 0.9,
    int early_stop_window_length = 25,
    int random_seed = 1234,
    bool exclude_self = true,
    int cores = 1) {
  ScenicSparseDgcMatrix sparse_expr(expr);
  return scenic_grnboost_tree_impl(
    sparse_expr, regulator_idx, target_idx, n_rounds, learning_rate, max_edges_per_target,
    max_depth, max_features, subsample, early_stop_window_length, random_seed,
    exclude_self, nullptr, cores);
}

// [[Rcpp::export]]
List scenic_ctx_auc_avg2sd(
    IntegerMatrix ranks,
    int total_genes,
    int rank_threshold,
    int rank_cutoff,
    bool compute_recovery = true) {
  const int n_features = ranks.nrow();
  const int n_targets = ranks.ncol();
  rank_threshold = std::min(std::max(1, rank_threshold), std::max(1, total_genes - 1));
  if (rank_cutoff < 0 || rank_cutoff >= rank_threshold) {
    thisutils::log_message("auc_threshold and rank_threshold produce an invalid cisTarget rank cutoff", "error");
  }

  NumericVector auc_out(n_features);
  const double max_auc = static_cast<double>(rank_cutoff + 1) * n_targets;
  if (!compute_recovery && max_auc < 9007199254740992.0) {
    double* auc = auc_out.begin();
    const int* ranks_data = ranks.begin();
    for (int target = 0; target < n_targets; ++target) {
      const int* column = ranks_data + static_cast<std::size_t>(target) * n_features;
      for (int feature = 0; feature < n_features; ++feature) {
        const int rank = column[feature];
        if (rank >= 0 && rank < rank_cutoff) auc[feature] += rank_cutoff - rank;
      }
    }
    if (max_auc > 0.0) {
      for (int feature = 0; feature < n_features; ++feature) auc[feature] /= max_auc;
    }
    return List::create(_["auc"] = auc_out);
  }

  NumericVector avg2sd_out(rank_threshold);
  std::vector<double> recovery_sum_diff(rank_threshold + 1, 0.0);
  std::vector<double> recovery_sumsq_diff(rank_threshold + 1, 0.0);
  std::vector<int> selected;

  for (int feature = 0; feature < n_features; ++feature) {
    selected.clear();
    for (int target = 0; target < n_targets; ++target) {
      const int rank = ranks(feature, target);
      if (rank == NA_INTEGER) continue;
      if (rank >= 0 && rank < rank_threshold) selected.push_back(rank);
    }

    if (!selected.empty()) {
      std::sort(selected.begin(), selected.end());
      std::size_t auc_n = 0;
      while (auc_n < selected.size() && selected[auc_n] <= rank_cutoff) ++auc_n;
      double auc = 0.0;
      if (auc_n > 0) {
        int previous = selected[0];
        for (std::size_t i = 1; i < auc_n; ++i) {
          auc += static_cast<double>(selected[i] - previous) *
            static_cast<double>(i);
          previous = selected[i];
        }
        auc += static_cast<double>(rank_cutoff - previous) *
          static_cast<double>(auc_n);
        auc_out[feature] = auc / max_auc;
      }

      std::size_t pos = 0;
      double cumulative = 0.0;
      while (pos < selected.size()) {
        const int rank = selected[pos];
        std::size_t next_pos = pos + 1;
        while (next_pos < selected.size() && selected[next_pos] == rank) {
          ++next_pos;
        }
        cumulative += static_cast<double>(next_pos - pos);
        const int next_rank = (next_pos < selected.size()) ?
          selected[next_pos] : rank_threshold;
        if (next_rank > rank) {
          const double cumulative_sq = cumulative * cumulative;
          recovery_sum_diff[rank] += cumulative;
          recovery_sum_diff[next_rank] -= cumulative;
          recovery_sumsq_diff[rank] += cumulative_sq;
          recovery_sumsq_diff[next_rank] -= cumulative_sq;
        }
        pos = next_pos;
      }
    }
  }

  if (n_features > 0) {
    const double denom = static_cast<double>(n_features);
    double recovery_sum = 0.0;
    double recovery_sumsq = 0.0;
    for (int rank = 0; rank < rank_threshold; ++rank) {
      recovery_sum += recovery_sum_diff[rank];
      recovery_sumsq += recovery_sumsq_diff[rank];
      const double mean = recovery_sum / denom;
      const double variance = std::max(
        0.0,
        recovery_sumsq / denom - mean * mean
      );
      avg2sd_out[rank] = mean + 2.0 * std::sqrt(variance);
    }
  }

  return List::create(
    _["auc"] = auc_out,
    _["avg2sd_recovery"] = avg2sd_out
  );
}


// [[Rcpp::export]]
NumericVector scenicplus_region_gene_cor(
    NumericMatrix atac_log,
    NumericMatrix rna_log,
    IntegerVector region_idx,
    IntegerVector gene_idx,
    int cores = 1) {
  const int n_cells = atac_log.ncol();
  if (rna_log.ncol() != n_cells) {
    thisutils::log_message("ATAC and RNA matrices must have the same number of cells.", "error");
  }
  if (region_idx.size() != gene_idx.size()) {
    thisutils::log_message("Region and gene index vectors must have the same length.", "error");
  }
  const R_xlen_t pairs = region_idx.size();
  NumericVector scores(pairs, NA_REAL);
  if (n_cells < 2 || !pairs || !atac_log.nrow() || !rna_log.nrow()) return scores;
  const int nr = atac_log.nrow(), ng = rna_log.nrow();
  const double* a = atac_log.begin();
  const double* b = rna_log.begin();
  const int* regions = region_idx.begin();
  const int* genes = gene_idx.begin();
  double* output = scores.begin();
  constexpr int width = 128;
  const R_xlen_t tiles = (pairs + width - 1) / width;
  const int threads = omp_thread_count(cores, static_cast<int>(std::min<R_xlen_t>(tiles, 1024)));
  (void)threads;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static) if(threads > 1)
#endif
  for (R_xlen_t tile = 0; tile < tiles; ++tile) {
    const R_xlen_t first = tile * width;
    int rows[width], cols[width], offsets[width], count = 0;
    double mx[width] = {}, my[width] = {};
    double xx[width] = {}, yy[width] = {}, xy[width] = {};
    for (int k = 0; k < width && first + k < pairs; ++k) {
      const int r = regions[first + k], g = genes[first + k];
      if (r < 1 || r > nr || g < 1 || g > ng) continue;
      rows[count] = r - 1;
      cols[count] = g - 1;
      offsets[count++] = k;
    }
    for (int cell = 0; cell < n_cells; ++cell) {
      const double* ac = a + static_cast<R_xlen_t>(cell) * nr;
      const double* bc = b + static_cast<R_xlen_t>(cell) * ng;
      for (int k = 0; k < count; ++k) {
        const double x = ac[rows[k]], y = bc[cols[k]];
        mx[k] += std::isfinite(x) ? x : 0.0;
        my[k] += std::isfinite(y) ? y : 0.0;
      }
    }
    for (int k = 0; k < count; ++k) {
      mx[k] /= n_cells;
      my[k] /= n_cells;
    }
    for (int cell = 0; cell < n_cells; ++cell) {
      const double* ac = a + static_cast<R_xlen_t>(cell) * nr;
      const double* bc = b + static_cast<R_xlen_t>(cell) * ng;
      for (int k = 0; k < count; ++k) {
        const double u = ac[rows[k]], v = bc[cols[k]];
        const double x = (std::isfinite(u) ? u : 0.0) - mx[k];
        const double y = (std::isfinite(v) ? v : 0.0) - my[k];
        xy[k] += x * y;
        xx[k] += x * x;
        yy[k] += y * y;
      }
    }
    for (int k = 0; k < count; ++k) {
      const double denom = std::sqrt(xx[k] * yy[k]);
      if (denom > 0.0) output[first + offsets[k]] = xy[k] / denom;
    }
  }
  return scores;
}

// [[Rcpp::export]]
DataFrame scenicplus_triplets_cpp(
    CharacterVector tf_gene_tf,
    CharacterVector tf_gene_target,
    NumericVector tf_gene_importance,
    CharacterVector region_gene_region,
    CharacterVector region_gene_gene,
    NumericVector region_gene_score,
    CharacterVector tf_region_tf,
    CharacterVector tf_region_region,
    NumericVector tf_region_score) {
  std::unordered_map<std::string, double> tf_gene_weight;
  tf_gene_weight.reserve(tf_gene_tf.size() * 2 + 1);
  for (int i = 0; i < tf_gene_tf.size(); ++i) {
    if (!R_finite(tf_gene_importance[i])) continue;
    const std::string key = as<std::string>(tf_gene_tf[i]) + "\r" + as<std::string>(tf_gene_target[i]);
    if (tf_gene_weight.find(key) == tf_gene_weight.end()) {
      tf_gene_weight[key] = tf_gene_importance[i];
    }
  }

  std::unordered_map<std::string, std::vector<int> > region_gene_rows;
  region_gene_rows.reserve(region_gene_region.size() * 2 + 1);
  for (int i = 0; i < region_gene_region.size(); ++i) {
    region_gene_rows[as<std::string>(region_gene_region[i])].push_back(i);
  }

  std::vector<std::string> out_tf;
  std::vector<std::string> out_region;
  std::vector<std::string> out_gene;
  std::vector<double> out_score;

  for (int tr = 0; tr < tf_region_tf.size(); ++tr) {
    if (!R_finite(tf_region_score[tr])) continue;
    const std::string tf = as<std::string>(tf_region_tf[tr]);
    const std::string region = as<std::string>(tf_region_region[tr]);
    std::unordered_map<std::string, std::vector<int> >::const_iterator rg_it = region_gene_rows.find(region);
    if (rg_it == region_gene_rows.end()) continue;
    const std::vector<int>& rows = rg_it->second;
    for (std::size_t j = 0; j < rows.size(); ++j) {
      const int rg = rows[j];
      if (!R_finite(region_gene_score[rg])) continue;
      const std::string gene = as<std::string>(region_gene_gene[rg]);
      const std::string key = tf + "\r" + gene;
      std::unordered_map<std::string, double>::const_iterator weight_it = tf_gene_weight.find(key);
      if (weight_it == tf_gene_weight.end()) continue;
      out_tf.push_back(tf);
      out_region.push_back(region);
      out_gene.push_back(gene);
      out_score.push_back(std::fabs(region_gene_score[rg]));
    }
  }

  return DataFrame::create(
    _["TF"] = out_tf,
    _["region"] = out_region,
    _["gene"] = out_gene,
    _["score"] = out_score,
    _["stringsAsFactors"] = false
  );
}
