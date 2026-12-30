// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::depends(RcppEigen)]]
#include <RcppArmadillo.h>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <R_ext/RS.h>
#include <R_ext/Random.h>
#include <R_ext/Utils.h>
#include <thisutils/log_message.h>
#include "velocity_utils.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

using namespace Rcpp;
using namespace arma;

extern "C" {
void F77_CALL(dtrexc)(
    const char* compq,
    const arma::blas_int* n,
    double* t,
    const arma::blas_int* ldt,
    double* q,
    const arma::blas_int* ldq,
    arma::blas_int* ifst,
    arma::blas_int* ilst,
    double* work,
    arma::blas_int* info
#if defined(ARMA_USE_FORTRAN_HIDDEN_ARGS)
    , const arma::blas_len compq_len
#endif
);
}

namespace {

inline bool numpy126_double_less(double lhs, double rhs) {
  return lhs < rhs || (std::isnan(rhs) && !std::isnan(lhs));
}

std::vector<int> numpy126_aquicksort_indices(
    const std::vector<double>& values)
{
  const std::ptrdiff_t n = static_cast<std::ptrdiff_t>(values.size());
  std::vector<int> order(static_cast<size_t>(n));
  std::iota(order.begin(), order.end(), 0);
  if (n <= 1) return order;

  const auto less_index = [&](int lhs, int rhs) {
    return numpy126_double_less(values[lhs], values[rhs]);
  };
  const auto heap_sort = [&](std::ptrdiff_t offset, std::ptrdiff_t count) {
    const auto at = [&](std::ptrdiff_t one_based) -> int& {
      return order[static_cast<size_t>(offset + one_based - 1)];
    };
    std::ptrdiff_t i = 0;
    std::ptrdiff_t j = 0;
    std::ptrdiff_t l = 0;
    int tmp = 0;
    for (l = count >> 1; l > 0; --l) {
      tmp = at(l);
      for (i = l, j = l << 1; j <= count;) {
        if (j < count && less_index(at(j), at(j + 1))) ++j;
        if (less_index(tmp, at(j))) {
          at(i) = at(j);
          i = j;
          j += j;
        } else {
          break;
        }
      }
      at(i) = tmp;
    }
    for (std::ptrdiff_t remaining = count; remaining > 1;) {
      tmp = at(remaining);
      at(remaining) = at(1);
      --remaining;
      for (i = 1, j = 2; j <= remaining;) {
        if (j < remaining && less_index(at(j), at(j + 1))) ++j;
        if (less_index(tmp, at(j))) {
          at(i) = at(j);
          i = j;
          j += j;
        } else {
          break;
        }
      }
      at(i) = tmp;
    }
  };

  int most_significant_bit = 0;
  for (std::ptrdiff_t value = n; (value >>= 1);) ++most_significant_bit;
  int depth = most_significant_bit * 2;
  std::ptrdiff_t left = 0;
  std::ptrdiff_t right = n - 1;
  std::vector<std::ptrdiff_t> left_stack;
  std::vector<std::ptrdiff_t> right_stack;
  std::vector<int> depth_stack;
  left_stack.reserve(128);
  right_stack.reserve(128);
  depth_stack.reserve(128);

  for (;;) {
    if (depth < 0) {
      heap_sort(left, right - left + 1);
      goto stack_pop;
    }
    while ((right - left) > 15) {
      const std::ptrdiff_t middle = left + ((right - left) >> 1);
      if (less_index(order[middle], order[left])) {
        std::swap(order[middle], order[left]);
      }
      if (less_index(order[right], order[middle])) {
        std::swap(order[right], order[middle]);
      }
      if (less_index(order[middle], order[left])) {
        std::swap(order[middle], order[left]);
      }

      const int pivot = order[middle];
      std::ptrdiff_t lower = left;
      std::ptrdiff_t upper = right - 1;
      std::swap(order[middle], order[upper]);
      for (;;) {
        do { ++lower; } while (less_index(order[lower], pivot));
        do { --upper; } while (less_index(pivot, order[upper]));
        if (lower >= upper) break;
        std::swap(order[lower], order[upper]);
      }
      std::swap(order[lower], order[right - 1]);

      --depth;
      if (lower - left < right - lower) {
        left_stack.push_back(lower + 1);
        right_stack.push_back(right);
        depth_stack.push_back(depth);
        right = lower - 1;
      } else {
        left_stack.push_back(left);
        right_stack.push_back(lower - 1);
        depth_stack.push_back(depth);
        left = lower + 1;
      }
    }

    for (std::ptrdiff_t current = left + 1; current <= right; ++current) {
      const int value = order[current];
      std::ptrdiff_t destination = current;
      std::ptrdiff_t previous = current - 1;
      while (destination > left && less_index(value, order[previous])) {
        order[destination--] = order[previous--];
      }
      order[destination] = value;
    }

  stack_pop:
    if (left_stack.empty()) break;
    left = left_stack.back();
    left_stack.pop_back();
    right = right_stack.back();
    right_stack.pop_back();
    depth = depth_stack.back();
    depth_stack.pop_back();
  }
  return order;
}

arma::blas_int gpcca_select_no_eigenvalue(const double*, const double*) {
  return 0;
}

struct GpccaSchurBlock {
  int start;
  int size;
  double magnitude;
};

std::vector<GpccaSchurBlock> gpcca_schur_blocks(
    const std::vector<double>& schur_form,
    int n,
    int start)
{
  std::vector<GpccaSchurBlock> blocks;
  const double tolerance = 100.0 * std::numeric_limits<double>::epsilon();
  int index = start;
  while (index < n) {
    const bool is_pair = index + 1 < n &&
      std::abs(schur_form[(index + 1) + index * n]) > tolerance;
    if (!is_pair) {
      blocks.push_back({
        index,
        1,
        std::abs(schur_form[index + index * n])
      });
      ++index;
      continue;
    }
    const double a = schur_form[index + index * n];
    const double b = schur_form[index + (index + 1) * n];
    const double c = schur_form[(index + 1) + index * n];
    const double d = schur_form[(index + 1) + (index + 1) * n];
    blocks.push_back({
      index,
      2,
      std::sqrt(std::abs(a * d - b * c))
    });
    index += 2;
  }
  return blocks;
}

bool gpcca_dominant_real_schur(
    std::vector<double>& schur_form,
    int n,
    int n_components,
    NumericMatrix& schur_vectors,
    NumericVector& eigenvalues_real,
    NumericVector& eigenvalues_imaginary)
{
  if (n < 1 || schur_form.size() != static_cast<size_t>(n) * n) return false;
  const int requested = std::max(1, std::min(n_components, n));
  arma::blas_int lapack_n = static_cast<arma::blas_int>(n);
  arma::blas_int leading_dimension = lapack_n;
  char job_vectors = 'V';
  char no_sort = 'N';
  arma::blas_int selected_dimension = 0;
  arma::blas_int info = 0;

  std::vector<double> schur_basis(static_cast<size_t>(n) * n, 0.0);
  std::vector<double> real_values(n, 0.0);
  std::vector<double> imaginary_values(n, 0.0);
  std::vector<arma::blas_int> selected(n, 0);

  arma::blas_int workspace_size = -1;
  double workspace_query = 0.0;
  arma::lapack::gees(
    &job_vectors,
    &no_sort,
    reinterpret_cast<void*>(gpcca_select_no_eigenvalue),
    &lapack_n,
    schur_form.data(),
    &leading_dimension,
    &selected_dimension,
    real_values.data(),
    imaginary_values.data(),
    schur_basis.data(),
    &leading_dimension,
    &workspace_query,
    &workspace_size,
    selected.data(),
    &info
  );
  if (info != 0 || !std::isfinite(workspace_query)) return false;

  workspace_size = std::max<arma::blas_int>(
    3 * lapack_n,
    static_cast<arma::blas_int>(std::ceil(workspace_query))
  );
  std::vector<double> workspace(workspace_size, 0.0);
  info = 0;
  arma::lapack::gees(
    &job_vectors,
    &no_sort,
    reinterpret_cast<void*>(gpcca_select_no_eigenvalue),
    &lapack_n,
    schur_form.data(),
    &leading_dimension,
    &selected_dimension,
    real_values.data(),
    imaginary_values.data(),
    schur_basis.data(),
    &leading_dimension,
    workspace.data(),
    &workspace_size,
    selected.data(),
    &info
  );
  if (info != 0) return false;

  const char update_vectors = 'V';
  std::vector<double> reorder_workspace(std::max(1, n), 0.0);
  int destination = 0;
  while (destination < requested) {
    const int remaining = requested - destination;
    std::vector<GpccaSchurBlock> blocks = gpcca_schur_blocks(
      schur_form, n, destination
    );
    int best = -1;
    for (int block = 0; block < static_cast<int>(blocks.size()); ++block) {
      if (blocks[block].size > remaining) continue;
      if (best < 0 || blocks[block].magnitude > blocks[best].magnitude) {
        best = block;
      }
    }
    if (best < 0) return false;

    arma::blas_int from = static_cast<arma::blas_int>(blocks[best].start + 1);
    arma::blas_int to = static_cast<arma::blas_int>(destination + 1);
    info = 0;
    if (from != to) {
      F77_CALL(dtrexc)(
        &update_vectors,
        &lapack_n,
        schur_form.data(),
        &leading_dimension,
        schur_basis.data(),
        &leading_dimension,
        &from,
        &to,
        reorder_workspace.data(),
        &info
#if defined(ARMA_USE_FORTRAN_HIDDEN_ARGS)
        , static_cast<arma::blas_len>(1)
#endif
      );
      if (info != 0) return false;
    }
    const std::vector<GpccaSchurBlock> moved = gpcca_schur_blocks(
      schur_form, n, destination
    );
    if (moved.empty()) return false;
    destination += moved.front().size;
  }

  schur_vectors = NumericMatrix(n, requested);
  eigenvalues_real = NumericVector(requested);
  eigenvalues_imaginary = NumericVector(requested);
  int column = 0;
  while (column < requested) {
    for (int row = 0; row < n; ++row) {
      schur_vectors(row, column) = schur_basis[row + column * n];
    }
    const bool is_pair = column + 1 < requested &&
      std::abs(schur_form[(column + 1) + column * n]) >
        100.0 * std::numeric_limits<double>::epsilon();
    if (!is_pair) {
      eigenvalues_real[column] = schur_form[column + column * n];
      ++column;
      continue;
    }
    for (int row = 0; row < n; ++row) {
      schur_vectors(row, column + 1) = schur_basis[row + (column + 1) * n];
    }
    const double a = schur_form[column + column * n];
    const double b = schur_form[column + (column + 1) * n];
    const double c = schur_form[(column + 1) + column * n];
    const double d = schur_form[(column + 1) + (column + 1) * n];
    const double real_part = 0.5 * (a + d);
    const double discriminant =
      0.25 * (a - d) * (a - d) + b * c;
    const double imaginary_part = std::sqrt(std::max(0.0, -discriminant));
    eigenvalues_real[column] = real_part;
    eigenvalues_real[column + 1] = real_part;
    eigenvalues_imaginary[column] = imaginary_part;
    eigenvalues_imaginary[column + 1] = -imaginary_part;
    column += 2;
  }
  return true;
}

int reorder_projected_schur(arma::mat& H, arma::mat& U, int count) {
  const arma::blas_int n = H.n_rows;
  arma::vec work(n);
  const char update_vectors = 'V';
  for (arma::blas_int at = 0; at < count;) {
    arma::blas_int best = at;
    double score = -arma::datum::inf;
    for (arma::blas_int j = at; j < n;) {
      const bool pair = j + 1 < n && H(j + 1, j) != 0;
      const double x = H(j, j);
      if (x > score) {
        best = j;
        score = x;
      }
      j += 1 + pair;
    }
    arma::blas_int from = best + 1, to = at + 1, info = 0;
    if (from != to) {
      F77_CALL(dtrexc)(
        &update_vectors, &n, H.memptr(), &n, U.memptr(), &n, &from, &to,
        work.memptr(), &info
#if defined(ARMA_USE_FORTRAN_HIDDEN_ARGS)
        , static_cast<arma::blas_len>(1)
#endif
      );
    }
    if (info) return -1;
    at += 1 + (at + 1 < n && H(at + 1, at) != 0);
    if (at >= count) return at;
  }
  return 0;
}

arma::mat markov_fixed_space(const arma::sp_mat& A, const arma::sp_mat& at, int k) {
  const int n = A.n_rows;
  std::vector<int> order;
  order.reserve(n);
  std::vector<int> labels(n, -1), stack;
  std::vector<arma::uword> next(n);
  A.sync();
  for (int i = 0; i < n; ++i) {
    if (labels[i] >= 0) continue;
    labels[i] = 0;
    stack.push_back(i);
    next[i] = A.col_ptrs[i];
    while (!stack.empty()) {
      const int v = stack.back();
      if (next[v] == A.col_ptrs[v + 1]) {
        order.push_back(v);
        stack.pop_back();
      } else {
        const int u = A.row_indices[next[v]++];
        if (labels[u] >= 0) continue;
        labels[u] = 0;
        stack.push_back(u);
        next[u] = A.col_ptrs[u];
      }
    }
  }
  int count = 0;
  for (auto si = order.rbegin(); si != order.rend(); ++si) {
    if (labels[*si] > 0) continue;
    labels[*si] = ++count;
    stack.push_back(*si);
    while (!stack.empty()) {
      const int v = stack.back();
      stack.pop_back();
      for (auto u = at.begin_col(v); u != at.end_col(v); ++u) {
        if (labels[u.row()] > 0) continue;
        labels[u.row()] = count;
        stack.push_back(u.row());
      }
    }
  }
  std::vector<int> which(count + 1, 0);
  for (auto p = A.begin(); p != A.end(); ++p)
    if (labels[p.row()] != labels[p.col()]) which[labels[p.row()]] = -1;

  int classes = 0;
  for (int j = 1; j <= count; ++j) if (which[j] >= 0) which[j] = classes++;
  if (classes > k) thisutils::log_message("Requested dimension splits a repeated unit eigenvalue", "error");
  arma::mat basis(n, classes, arma::fill::zeros);
  basis.col(0).ones();
  if (classes == 1) return basis;

  std::vector<int> transient(n, -1);
  int nt = 0;
  for (int i = 0; i < n; ++i) {
    const int c = which[labels[i]];
    if (c < 0) transient[i] = nt++;
    else if (c > 0) basis(i, c) = 1;
  }
  if (!nt) return basis;

  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(A.n_nonzero + nt);
  Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero(nt, classes - 1);
  for (int i = 0; i < nt; ++i) triplets.emplace_back(i, i, 1.0);
  for (auto p = A.begin(); p != A.end(); ++p) {
    const int i = transient[p.row()];
    if (i < 0) continue;
    const int j = transient[p.col()];
    if (j >= 0) triplets.emplace_back(i, j, -*p);
    else {
      const int c = which[labels[p.col()]];
      if (c > 0) rhs(i, c - 1) += *p;
    }
  }
  Eigen::SparseMatrix<double> system(nt, nt);
  system.setFromTriplets(triplets.begin(), triplets.end());
  Eigen::SparseLU<Eigen::SparseMatrix<double>> solver(system);
  if (solver.info() != Eigen::Success) thisutils::log_message("Cannot factor transient Markov system", "error");
  const Eigen::MatrixXd h = solver.solve(rhs);
  if (solver.info() != Eigen::Success || !h.allFinite()) thisutils::log_message("Cannot solve transient Markov system", "error");
  for (int i = 0; i < n; ++i) {
    if (transient[i] < 0) continue;
    for (int c = 1; c < classes; ++c)
      basis(i, c) = h(transient[i], c - 1);
  }
  return basis;
}

List restarted_markov_schur(const arma::sp_mat& A, int k) {
  const int n = A.n_rows;
  if (A.n_cols != A.n_rows || k < 1 || k > n) thisutils::log_message("Invalid Schur dimensions", "error");
  const int m = std::min(n, std::max(2 * k + 8, 24));
  arma::mat V(n, m + 1, arma::fill::zeros), H(m + 1, m, arma::fill::zeros);
  std::mt19937 eng(123456);
  auto orthogonal = [&](arma::vec& v, int j) -> arma::vec {
    if (!j) return arma::vec();
    auto basis = V.head_cols(j);
    arma::vec p = basis.t() * v;
    v -= basis * p;
    arma::vec q = basis.t() * v;
    v -= basis * q;
    return p + q;
  };
  auto new_direction = [&](int j) {
    arma::vec result(n);
    for (int attempt = 0; attempt < 4; ++attempt) {
      for (auto& value : result) value = std::ldexp(static_cast<double>(eng()), -32) - 0.5;
      orthogonal(result, j);
      const double norm = arma::norm(result);
      if (norm > 1e-10) {
        result /= norm;
        return result;
      }
    }
    result.zeros();
    return result;
  };
  const arma::sp_mat at = A.t();
  const arma::mat unit = markov_fixed_space(A, at, k);
  int retain = unit.n_cols;
  for (int j = 0; j < retain; ++j) {
    arma::vec v = unit.col(j);
    orthogonal(v, j);
    const double norm = arma::norm(v);
    if (norm < 1e-14 || arma::norm(A * v - v, "inf") > 1e-12) thisutils::log_message("Invalid closed-class invariant space", "error");
    V.col(j) = v / norm;
    H(j, j) = 1.0;
  }
  if (retain == m)
    return List::create(_["Q"] = V.head_cols(k), _["R"] = H.submat(0, 0, k - 1, k - 1));
  V.col(retain) = new_direction(retain);
  arma::vec next(n, arma::fill::none);
  for (int cycle = 1; cycle <= 600; ++cycle) {
    checkUserInterrupt();
    for (int j = retain; j < m; ++j) {
      const double* v = V.colptr(j);
      for (int row = 0; row < n; ++row) {
        double sum = 0.0;
        for (arma::uword p = at.col_ptrs[row]; p < at.col_ptrs[row + 1]; ++p)
          sum += at.values[p] * v[at.row_indices[p]];
        next[row] = sum;
      }
      const arma::vec coeff = orthogonal(next, j + 1);
      H.col(j).head(j + 1) = coeff;
      H(j + 1, j) = arma::norm(next);
      if (H(j + 1, j) > 1e-14 && j + 1 < n) V.col(j + 1) = next / H(j + 1, j);
      else {
        H(j + 1, j) = 0;
        V.col(j + 1) = new_direction(j + 1);
      }
    }
    const auto basis = V.head_cols(m);
    arma::mat U, S;
    if (!arma::schur(U, S, H.head_rows(m))) thisutils::log_message("Projected Schur failed", "error");
    const int actual = reorder_projected_schur(S, U, k);
    if (actual < k) thisutils::log_message("Cannot reorder blocks", "error");
    arma::rowvec tail = H.row(m) * U;
    if (arma::norm(tail.head(actual), "inf") < 1e-13) {
      if (actual != k) k = actual;
      arma::mat Q = basis * U.head_cols(k);
      arma::mat R = S.submat(0, 0, k - 1, k - 1);
      if (arma::norm(A * Q - Q * R, "fro") > 1e-10)
        thisutils::log_message("Krylov–Schur invariant subspace residual is too large", "error");
      return List::create(_["Q"] = Q, _["R"] = R);
    }
    retain = std::min(m - 2, std::max(actual, m / 2));
    if (reorder_projected_schur(S, U, retain) < 0) thisutils::log_message("Cannot reorder restart blocks", "error");
    if (S(retain, retain - 1) != 0) ++retain;
    tail = H.row(m) * U;
    arma::mat leading = basis * U.head_cols(retain);
    V.head_cols(retain) = leading;
    V.col(retain) = V.col(m);
    H.zeros();
    H.submat(0, 0, retain - 1, retain - 1) = S.submat(0, 0, retain - 1, retain - 1);
    H.row(retain).head(retain) = tail.head(retain);
  }
  thisutils::log_message("Krylov–Schur did not converge", "error");
  return List();
}

std::vector<int> select_gpcca_terminal_representatives(
    const arma::mat& chi,
    int n_cells_terminal)
{
  const int n = chi.n_rows;
  const int M = chi.n_cols;
  const int requested = std::max(1, n_cells_terminal);
  std::vector<int> representative_lineage(n, -1);
  std::vector<char> used(n, 0);

  std::vector<std::pair<double, int>> lineage_priority;
  lineage_priority.reserve(M);
  for (int m = 0; m < M; ++m) {
    double best = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i) {
      if (std::isfinite(chi(i, m))) best = std::max(best, chi(i, m));
    }
    lineage_priority.push_back({best, m});
  }
  std::sort(
    lineage_priority.begin(), lineage_priority.end(),
    [](const std::pair<double, int>& left, const std::pair<double, int>& right) {
      if (left.first == right.first) return left.second < right.second;
      return left.first > right.first;
    }
  );

  int remaining_cells = n;
  for (int position = 0; position < M; ++position) {
    const int m = lineage_priority[position].second;
    const int remaining_lineages = M - position;
    const int target = std::max(
      1,
      std::min(requested, remaining_cells - (remaining_lineages - 1))
    );

    std::vector<std::pair<double, int>> candidates;
    candidates.reserve(n);
    for (int i = 0; i < n; ++i) {
      if (!used[i]) candidates.push_back({chi(i, m), i});
    }
    std::sort(
      candidates.begin(), candidates.end(),
      [](const std::pair<double, int>& left, const std::pair<double, int>& right) {
        if (left.first == right.first) return left.second < right.second;
        return left.first > right.first;
      }
    );

    int selected = 0;
    for (const auto& candidate : candidates) {
      if (selected >= target) break;
      const int cell = candidate.second;
      if (used[cell]) continue;
      used[cell] = 1;
      representative_lineage[cell] = m;
      ++selected;
      --remaining_cells;
    }
  }
  return representative_lineage;
}

// Precomputed row-major centered features sorted by descending L2 norm for
// exact Cauchy-Schwarz early-exit max_i(-f_i . w) evaluation in GPCCA ISA.
struct GpccaFeatureCache {
  int n = 0;
  int k = 0;
  std::vector<double> center;
  std::vector<double> rows;   // n x k row-major (f_i - center)
  std::vector<double> norms;  // descending ||f_i - center||_2
};

GpccaFeatureCache build_gpcca_feature_cache(const arma::mat& features) {
  GpccaFeatureCache cache;
  cache.n = static_cast<int>(features.n_rows);
  cache.k = static_cast<int>(features.n_cols) - 1;
  if (cache.n < 1 || cache.k < 1) return cache;
  cache.center.assign(cache.k, 0.0);
  for (int j = 0; j < cache.k; ++j) {
    const double* col = features.colptr(j + 1);
    double s = 0.0;
    for (int i = 0; i < cache.n; ++i) s += col[i];
    cache.center[j] = s / static_cast<double>(cache.n);
  }
  std::vector<std::pair<double, int>> order(cache.n);
  for (int i = 0; i < cache.n; ++i) {
    double n2 = 0.0;
    for (int j = 0; j < cache.k; ++j) {
      const double d = features(i, j + 1) - cache.center[j];
      n2 += d * d;
    }
    order[i] = {std::sqrt(n2), i};
  }
  std::sort(order.begin(), order.end(),
            [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
              return a.first > b.first;
            });
  cache.rows.resize(static_cast<std::size_t>(cache.n) * cache.k);
  cache.norms.resize(cache.n);
  for (int idx = 0; idx < cache.n; ++idx) {
    cache.norms[idx] = order[idx].first;
    const int src = order[idx].second;
    double* dst = cache.rows.data() + static_cast<std::size_t>(idx) * cache.k;
    for (int j = 0; j < cache.k; ++j) {
      dst[j] = features(src, j + 1) - cache.center[j];
    }
  }
  return cache;
}

bool fill_gpcca_rotation_cached(
    const arma::vec& alpha,
    const GpccaFeatureCache& cache,
    arma::mat& rotation,
    double& objective)
{
  const int k = cache.k;
  const int M = k + 1;
  if (k < 1 || alpha.n_elem != static_cast<arma::uword>(k * k)) return false;

  rotation.zeros(M, M);
  for (int row = 0; row < k; ++row) {
    for (int column = 0; column < k; ++column) {
      rotation(row + 1, column + 1) = alpha[row * k + column];
    }
  }
  for (int row = 1; row < M; ++row) {
    rotation(row, 0) = -arma::accu(rotation.submat(row, 1, row, M - 1));
  }

  const int n = cache.n;
  const double* rows_ptr = cache.rows.data();
  const double* norms_ptr = cache.norms.data();
  const double* center_ptr = cache.center.data();
  std::vector<double> w_col(k);
  for (int column = 0; column < M; ++column) {
    double w_n2 = 0.0;
    double c_dot = 0.0;
    for (int j = 0; j < k; ++j) {
      const double wj = -rotation(j + 1, column);
      w_col[j] = wj;
      w_n2 += wj * wj;
      c_dot += center_ptr[j] * wj;
    }
    const double w_norm = std::sqrt(w_n2);
    if (!std::isfinite(w_norm) || !std::isfinite(c_dot)) return false;
    double best = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < n; ++i) {
      if (norms_ptr[i] * w_norm <= best) break;
      const double* fi = rows_ptr + static_cast<std::size_t>(i) * k;
      double dot = 0.0;
      for (int j = 0; j < k; ++j) dot += fi[j] * w_col[j];
      if (dot > best) best = dot;
    }
    rotation(0, column) = best + c_dot;
    if (!std::isfinite(rotation(0, column))) return false;
  }
  const double scale = arma::accu(rotation.row(0));
  if (!std::isfinite(scale) || std::abs(scale) <= 1e-15) return false;
  rotation /= scale;
  if (rotation.row(0).min() <= 0.0) return false;

  objective = static_cast<double>(M);
  for (int column = 0; column < M; ++column) {
    const double numerator = arma::dot(
      rotation.col(column), rotation.col(column)
    );
    objective -= numerator / rotation(0, column);
  }
  return std::isfinite(objective);
}

bool optimize_gpcca_rotation(
    const arma::mat& features,
    arma::mat& rotation,
    int& evaluations,
    double& initial_objective,
    double& final_objective)
{
  const int M = features.n_cols;
  const int k = M - 1;
  const int dimension = k * k;
  if (dimension < 1) return false;

  const GpccaFeatureCache cache = build_gpcca_feature_cache(features);

  arma::vec initial(dimension);
  for (int row = 0; row < k; ++row) {
    for (int column = 0; column < k; ++column) {
      initial[row * k + column] = rotation(row + 1, column + 1);
    }
  }

  arma::mat feasible;
  if (!fill_gpcca_rotation_cached(
      initial, cache, feasible, initial_objective)) return false;

  arma::mat simplex(dimension + 1, dimension);
  simplex.row(0) = initial.t();
  for (int coordinate = 0; coordinate < dimension; ++coordinate) {
    simplex.row(coordinate + 1) = initial.t();
    double& value = simplex(coordinate + 1, coordinate);
    value = value != 0.0 ? 1.05 * value : 0.00025;
  }

  arma::vec values(dimension + 1);
  arma::mat candidate_rotation;
  evaluations = 0;
  for (int point = 0; point <= dimension; ++point) {
    double value = std::numeric_limits<double>::infinity();
    fill_gpcca_rotation_cached(
      simplex.row(point).t(), cache, candidate_rotation, value
    );
    values[point] = value;
    ++evaluations;
  }

  const int max_evaluations = std::max(200, 200 * dimension);
  const double x_tolerance = 1e-4;
  const double f_tolerance = 1e-4;
  bool converged = false;

  while (evaluations < max_evaluations) {
    const arma::uvec ordering = arma::sort_index(values);
    simplex = simplex.rows(ordering);
    values = values(ordering);

    double coordinate_spread = 0.0;
    for (int point = 1; point <= dimension; ++point) {
      coordinate_spread = std::max(
        coordinate_spread,
        arma::abs(simplex.row(point) - simplex.row(0)).max()
      );
    }
    const double objective_spread =
      arma::abs(values.tail(dimension) - values[0]).max();
    if (coordinate_spread <= x_tolerance && objective_spread <= f_tolerance) {
      converged = true;
      break;
    }

    const arma::rowvec centroid =
      arma::mean(simplex.rows(0, dimension - 1), 0);
    const arma::rowvec reflected =
      2.0 * centroid - simplex.row(dimension);
    double reflected_value = std::numeric_limits<double>::infinity();
    fill_gpcca_rotation_cached(
      reflected.t(), cache, candidate_rotation, reflected_value
    );
    ++evaluations;

    bool shrink = false;
    if (reflected_value < values[0]) {
      const arma::rowvec expanded =
        3.0 * centroid - 2.0 * simplex.row(dimension);
      double expanded_value = std::numeric_limits<double>::infinity();
      fill_gpcca_rotation_cached(
        expanded.t(), cache, candidate_rotation, expanded_value
      );
      ++evaluations;
      if (expanded_value < reflected_value) {
        simplex.row(dimension) = expanded;
        values[dimension] = expanded_value;
      } else {
        simplex.row(dimension) = reflected;
        values[dimension] = reflected_value;
      }
    } else if (reflected_value < values[dimension - 1]) {
      simplex.row(dimension) = reflected;
      values[dimension] = reflected_value;
    } else if (reflected_value < values[dimension]) {
      const arma::rowvec contracted =
        1.5 * centroid - 0.5 * simplex.row(dimension);
      double contracted_value = std::numeric_limits<double>::infinity();
      fill_gpcca_rotation_cached(
        contracted.t(), cache, candidate_rotation, contracted_value
      );
      ++evaluations;
      if (contracted_value <= reflected_value) {
        simplex.row(dimension) = contracted;
        values[dimension] = contracted_value;
      } else {
        shrink = true;
      }
    } else {
      const arma::rowvec contracted =
        0.5 * centroid + 0.5 * simplex.row(dimension);
      double contracted_value = std::numeric_limits<double>::infinity();
      fill_gpcca_rotation_cached(
        contracted.t(), cache, candidate_rotation, contracted_value
      );
      ++evaluations;
      if (contracted_value < values[dimension]) {
        simplex.row(dimension) = contracted;
        values[dimension] = contracted_value;
      } else {
        shrink = true;
      }
    }

    if (shrink) {
      for (int point = 1;
           point <= dimension && evaluations < max_evaluations;
           ++point) {
        simplex.row(point) = simplex.row(0) +
          0.5 * (simplex.row(point) - simplex.row(0));
        double value = std::numeric_limits<double>::infinity();
        fill_gpcca_rotation_cached(
          simplex.row(point).t(), cache, candidate_rotation, value
        );
        values[point] = value;
        ++evaluations;
      }
    }
  }

  const arma::uword best = values.index_min();
  if (!fill_gpcca_rotation_cached(
      simplex.row(best).t(), cache, rotation, final_objective)) return false;
  return converged;
}

bool build_gpcca_isa_membership(
    const NumericMatrix& schur_vectors,
    const NumericVector& input_distribution,
    arma::mat& membership,
    IntegerVector& macro,
    IntegerVector& simplex_indices,
    int& optimization_evaluations,
    double& objective_initial,
    double& objective_final,
    bool& optimization_converged)
{
  const int n = schur_vectors.nrow();
  const int M = schur_vectors.ncol();
  if (M < 2 || input_distribution.size() != n) return false;

  arma::vec weights(n);
  double weight_sum = 0.0;
  for (int i = 0; i < n; ++i) {
    double value = input_distribution[i];
    if (!std::isfinite(value) || value < 0.0) value = 0.0;
    weights(i) = value;
    weight_sum += value;
  }
  if (!std::isfinite(weight_sum) || weight_sum <= 1e-15) {
    weights.fill(1.0 / static_cast<double>(n));
  } else {
    weights /= weight_sum;
  }

  arma::mat features(n, M, arma::fill::zeros);
  features.col(0).ones();
  for (int column = 1; column < M; ++column) {
    arma::vec value(n);
    for (int i = 0; i < n; ++i) {
      const double scale = std::sqrt(std::max(weights(i), 1e-15));
      double entry = schur_vectors(i, column) / scale;
      value(i) = std::isfinite(entry) ? entry : 0.0;
    }
    for (int previous = 0; previous < column; ++previous) {
      const double projection = arma::dot(weights % value, features.col(previous));
      value -= projection * features.col(previous);
    }
    const double norm = std::sqrt(arma::dot(weights, arma::square(value)));
    if (!std::isfinite(norm) || norm <= 1e-12) return false;
    features.col(column) = value / norm;
  }

  arma::mat working = features;
  std::vector<arma::uword> indices(M, 0);
  arma::vec distances = arma::sqrt(arma::sum(arma::square(working), 1));
  indices[0] = distances.index_max();
  working.each_row() -= working.row(indices[0]);
  for (int column = 1; column < M; ++column) {
    arma::rowvec direction = working.row(indices[column - 1]);
    for (int i = 0; i < n; ++i) {
      const double projection = arma::dot(working.row(i), direction);
      working.row(i) -= projection * direction;
    }
    distances = arma::sqrt(arma::sum(arma::square(working), 1));
    indices[column] = distances.index_max();
    const double scale = distances(indices[column]);
    if (!std::isfinite(scale) || scale <= 1e-12) return false;
    working /= scale;
  }

  arma::mat vertices(M, M);
  for (int row = 0; row < M; ++row) vertices.row(row) = features.row(indices[row]);
  arma::mat rotation;
  if (!arma::pinv(rotation, vertices) || !rotation.is_finite()) return false;
  optimization_converged = optimize_gpcca_rotation(
    features,
    rotation,
    optimization_evaluations,
    objective_initial,
    objective_final
  );
  membership = features * rotation;
  if (!membership.is_finite()) return false;

  macro = IntegerVector(n);
  for (int i = 0; i < n; ++i) {
    double total = 0.0;
    for (int lineage = 0; lineage < M; ++lineage) {
      double value = membership(i, lineage);
      if (!std::isfinite(value) || value < 0.0) value = 0.0;
      membership(i, lineage) = value;
      total += value;
    }
    if (total <= 1e-12) {
      for (int lineage = 0; lineage < M; ++lineage) {
        membership(i, lineage) = 1.0 / static_cast<double>(M);
      }
    } else {
      membership.row(i) /= total;
    }
    macro[i] = membership.row(i).index_max() + 1;
  }

  simplex_indices = IntegerVector(M);
  for (int lineage = 0; lineage < M; ++lineage) {
    simplex_indices[lineage] = static_cast<int>(indices[lineage]) + 1;
  }
  return true;
}

std::array<int, 2> cellrank_terminal_reachability(const Eigen::SparseMatrix<double>& system,
                                                   const Eigen::MatrixXd& rhs) {
  const int n = system.cols();
  std::vector<unsigned char> status(n, 0);
  std::vector<int> queue;
  queue.reserve(n);
  const auto reverse = [&](unsigned char unmarked, unsigned char marked) {
    const int* cols = system.outerIndexPtr();
    const int* rows = system.innerIndexPtr();
    const double* value = system.valuePtr();
    for (std::size_t i = 0; i < queue.size(); ++i) {
      const int target = queue[i];
      for (int k = cols[target]; k < cols[target + 1]; ++k) {
        const int from = rows[k];
        if (value[k] < 0 && status[from] == unmarked) {
          status[from] = marked;
          queue.push_back(from);
        }
      }
    }
  };
  for (int i = 0; i < n; ++i)
    if (rhs.row(i).sum() > 0) { status[i] = 1; queue.push_back(i); }
  reverse(0, 1);
  const int unreachable = n - static_cast<int>(queue.size());
  queue.clear();
  for (int i = 0; i < n; ++i)
    if (status[i] == 0) { status[i] = 3; queue.push_back(i); }
  reverse(1, 2);
  return {unreachable, static_cast<int>(queue.size()) - unreachable};
}

static bool cellrank_bicgstab(const Eigen::SparseMatrix<double>& system,
                      const Eigen::MatrixXd& rhs, Eigen::MatrixXd& solution,
                      int& iterations) {
  const int n = system.rows();
  const Eigen::VectorXd inverse = system.diagonal().cwiseInverse();
  if (!inverse.allFinite()) return false;
  solution.setZero(n, rhs.cols());
  iterations = 0;
  Eigen::VectorXd r(n), shadow(n), direction(n), product(n), step(n), image(n);
  for (int m = 0; m < rhs.cols(); ++m) {
    auto x = solution.col(m);
    r = rhs.col(m);
    const double tolerance = 1e-12 * r.norm();
    if (r.isZero(0.0)) continue;
    shadow = r;
    double scale = shadow.norm();
    double previous = 0.0, alpha = 1.0, omega = 1.0;
    bool converged = false;
    for (int k = 0; k < 500; ++k) {
      ++iterations;
      double rho = shadow.dot(r);
      if (std::abs(rho) <= std::numeric_limits<double>::epsilon() * scale * r.norm()) {
        r = rhs.col(m) - system * x;
        scale = r.norm();
        if (scale <= tolerance) {
          converged = true;
          break;
        }
        shadow = r;
        rho = shadow.squaredNorm();
        previous = 0.0;
      }
      if (previous == 0.0) {
        direction = r;
      } else {
        const double beta = (rho / previous) * (alpha / omega);
        direction = r + beta * (direction - omega * product);
      }
      step = inverse.cwiseProduct(direction);
      product.noalias() = system * step;
      const double denominator = shadow.dot(product);
      if (denominator == 0.0 || !std::isfinite(denominator)) return false;
      alpha = rho / denominator;
      x += alpha * step;
      r -= alpha * product;
      if (r.norm() <= tolerance) {
        converged = true;
        break;
      }
      step = inverse.cwiseProduct(r);
      image.noalias() = system * step;
      const double norm2 = image.squaredNorm();
      if (norm2 == 0.0 || !std::isfinite(norm2)) return false;
      omega = image.dot(r) / norm2;
      if (omega == 0.0 || !std::isfinite(omega)) return false;
      x += omega * step;
      r -= omega * image;
      if (r.norm() <= tolerance) {
        converged = true;
        break;
      }
      previous = rho;
    }
    if (!converged || !x.allFinite()) return false;
  }
  return true;
}

bool solve_gpcca_cell_absorption(
    const NumericMatrix& transition,
    const arma::mat& chi,
    const std::vector<int>& representative_lineage,
    NumericMatrix& absorption,
    int& iterations,
    double& residual,
    std::string& method, const arma::sp_mat* sparse, std::array<int, 2>* reachability)
{
  const int n = sparse ? sparse->n_rows : transition.nrow();
  const int M = chi.n_cols;
  std::vector<int> transient_index;
  transient_index.reserve(n);
  std::vector<int> transient_position(n, -1);
  for (int i = 0; i < n; ++i) {
    if (representative_lineage[i] < 0) {
      transient_position[i] = transient_index.size();
      transient_index.push_back(i);
    }
  }

  const int nQ = transient_index.size();
  absorption = NumericMatrix(n, M);
  if (nQ == 0) {
    for (int i = 0; i < n; ++i) {
      const int lineage = representative_lineage[i];
      if (lineage >= 0 && lineage < M) absorption(i, lineage) = 1.0;
    }
    iterations = 0;
    residual = 0.0;
    method = "terminal_identity";
    return true;
  }

  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(nQ * 24);
  Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero(nQ, M);
  for (int qi = 0; qi < nQ; ++qi) {
    triplets.emplace_back(qi, qi, 1.0);
  }
  const auto scan_edges = [&](const auto& visit) {
    if (sparse) {
      for (int j = 0; j < n; ++j)
        for (auto it = sparse->begin_col(j); it != sparse->end_col(j); ++it) {
          int qi = transient_position[it.row()];
          if (qi >= 0 && std::isfinite(*it) && *it > 1e-15) visit(qi, j, *it);
        }
      return;
    }
    for (int j = 0; j < n; ++j) {
      const double* column = transition.begin() + static_cast<std::size_t>(j) * n;
      for (int qi = 0; qi < nQ; ++qi) {
        const double weight = column[transient_index[qi]];
        if (std::isfinite(weight) && weight > 1e-15) visit(qi, j, weight);
      }
    }
  };
  std::size_t edge_count = 0;
  scan_edges([&](int qi, int j, double weight) {
    ++edge_count;
    const int lineage = representative_lineage[j];
    const int qj = transient_position[j];
    if (lineage >= 0 && lineage < M) {
      rhs(qi, lineage) += weight;
    } else if (qj >= 0) {
      triplets.emplace_back(qi, qj, -weight);
    }
  });

  Eigen::SparseMatrix<double> system(nQ, nQ);
  system.setFromTriplets(triplets.begin(), triplets.end());
  system.makeCompressed();
  const std::array<int, 2> reach = cellrank_terminal_reachability(system, rhs);
  if (reachability) *reachability = reach;

  bool solved = false;
  Eigen::MatrixXd solution;
  std::string used_method = "sparse_lu";

  // For large transient graphs (nQ > 2000) where EVERY transient cell can reach
  // at least one terminal state (reach[0] == 0 => (I - Q) is a strictly non-singular
  // M-matrix with a unique solution), BiCGSTAB with diagonal preconditioning avoids
  // O(n^1.5..2) LU fill-in while verifying exact <1e-9 residual before accepting.
  if (nQ > 2000 && reach[0] == 0) {
    int total_bicg_iters = 0;
    if (cellrank_bicgstab(system, rhs, solution, total_bicg_iters)) {
      const double bicg_res = (system * solution - rhs).cwiseAbs().maxCoeff();
      if (std::isfinite(bicg_res) && bicg_res < 1e-9) {
        solved = true;
        residual = bicg_res;
        iterations = total_bicg_iters;
        used_method = "bicgstab";
      }
    }
  }

  if (!solved) {
    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
    solver.analyzePattern(system);
    solver.factorize(system);
    solved = solver.info() == Eigen::Success;
    if (solved) {
      solution = solver.solve(rhs);
      solved = solver.info() == Eigen::Success && solution.allFinite();
    }
    if (solved) {
      iterations = 1;
      residual = (system * solution - rhs).cwiseAbs().maxCoeff();
      used_method = "sparse_lu";
    }
  }

  if (solved) {
    for (int qi = 0; qi < nQ; ++qi) {
      const int i = transient_index[qi];
      for (int m = 0; m < M; ++m) absorption(i, m) = solution(qi, m);
    }
    method = used_method;
  } else {
    std::vector<std::vector<std::pair<int, double>>> outgoing;
    if (sparse || edge_count <= static_cast<std::size_t>(nQ) * n / 8) {
      outgoing.resize(nQ);
      scan_edges([&](int qi, int j, double weight) {
        outgoing[qi].emplace_back(j, weight);
      });
    }
    arma::mat probabilities = chi;
    for (int i = 0; i < n; ++i) {
      const int lineage = representative_lineage[i];
      if (lineage < 0) continue;
      probabilities.row(i).zeros();
      probabilities(i, lineage) = 1.0;
    }
    arma::mat next = probabilities;
    residual = std::numeric_limits<double>::infinity();
    const int max_iterations = 5000;
    for (iterations = 1; iterations <= max_iterations; ++iterations) {
      residual = 0.0;
      for (int qi = 0; qi < nQ; ++qi) {
        const int i = transient_index[qi];
        next.row(i).zeros();
        if (!outgoing.empty()) {
          for (const auto& edge : outgoing[qi]) {
            next.row(i) += edge.second * probabilities.row(edge.first);
          }
        } else {
          for (int j = 0; j < n; ++j) {
            const double weight = transition(i, j);
            if (std::isfinite(weight) && weight > 1e-15) {
              next.row(i) += weight * probabilities.row(j);
            }
          }
        }
        residual = std::max(
          residual,
          arma::abs(next.row(i) - probabilities.row(i)).max()
        );
      }
      probabilities.swap(next);
      if (residual < 1e-8) break;
    }
    for (int i = 0; i < n; ++i)
      for (int m = 0; m < M; ++m)
        absorption(i, m) = probabilities(i, m);
    method = "fixed_point";
    solved = residual < 1e-6;
  }

  for (int i = 0; i < n; ++i) {
    const int lineage = representative_lineage[i];
    if (lineage >= 0) {
      for (int m = 0; m < M; ++m) absorption(i, m) = (m == lineage) ? 1.0 : 0.0;
      continue;
    }
    double total = 0.0;
    for (int m = 0; m < M; ++m) {
      double value = absorption(i, m);
      if (!std::isfinite(value) || value < 0.0) value = 0.0;
      absorption(i, m) = value;
      total += value;
    }
    if (total <= 1e-12) {
      for (int m = 0; m < M; ++m) absorption(i, m) = chi(i, m);
      total = 1.0;
    }
    for (int m = 0; m < M; ++m) absorption(i, m) /= total;
  }
  return solved;
}

}


// [[Rcpp::export]]
Eigen::SparseMatrix<double> cellrank_hard_threshold_kernel_cpp(
    const Eigen::Map<Eigen::SparseMatrix<double> > connectivities,
    NumericVector pseudotime,
    double frac_to_keep = 0.3,
    bool backward = false)
{
  const int n_cells = connectivities.rows();
  if (connectivities.cols() != n_cells || pseudotime.size() != n_cells) {
    stop("CellRank connectivities and pseudotime dimensions do not agree");
  }
  if (!std::isfinite(frac_to_keep) || frac_to_keep < 0.0 || frac_to_keep > 1.0) {
    stop("frac_to_keep must be between 0 and 1");
  }

  std::vector<double> time(static_cast<size_t>(n_cells));
  double maximum_time = -std::numeric_limits<double>::infinity();
  for (int cell = 0; cell < n_cells; ++cell) {
    const double value = pseudotime[cell];
    if (!std::isfinite(value)) stop("CellRank pseudotime contains non-finite values");
    time[cell] = value;
    maximum_time = std::max(maximum_time, value);
  }
  if (backward) {
    for (double& value : time) value = maximum_time - value;
  }

  typedef Eigen::SparseMatrix<double, Eigen::RowMajor> RowSparseMatrix;
  RowSparseMatrix row_connectivities = connectivities;
  row_connectivities.makeCompressed();
  std::vector<Eigen::Triplet<double> > triplets;
  triplets.reserve(static_cast<size_t>(connectivities.nonZeros()) + n_cells);

  std::vector<int> columns;
  std::vector<double> weights;
  std::vector<unsigned char> retained;
  for (int cell = 0; cell < n_cells; ++cell) {
    columns.clear();
    weights.clear();
    for (RowSparseMatrix::InnerIterator entry(row_connectivities, cell);
         entry; ++entry) {
      const double weight = entry.value();
      if (!std::isfinite(weight) || weight <= 0.0) continue;
      columns.push_back(entry.col());
      weights.push_back(weight);
    }

    const int degree = static_cast<int>(weights.size());
    if (degree == 0) {
      triplets.emplace_back(cell, cell, 1.0);
      continue;
    }
    const int n_close = std::max(
      0,
      std::min(30, static_cast<int>(std::floor(degree * frac_to_keep)))
    );
    const std::vector<int> ascending = numpy126_aquicksort_indices(weights);
    retained.assign(static_cast<size_t>(degree), 0);
    double row_sum = 0.0;
    for (int rank = 0; rank < degree; ++rank) {
      const int index = ascending[static_cast<size_t>(degree - rank - 1)];
      const bool keep = rank < n_close ||
        time[cell] <= time[columns[static_cast<size_t>(index)]];
      if (!keep) continue;
      retained[static_cast<size_t>(index)] = 1;
      row_sum += weights[static_cast<size_t>(index)];
    }

    if (!std::isfinite(row_sum) || row_sum <= 1e-12) {
      triplets.emplace_back(cell, cell, 1.0);
      continue;
    }
    const double inverse_sum = 1.0 / row_sum;
    for (int index = 0; index < degree; ++index) {
      if (retained[static_cast<size_t>(index)] == 0) continue;
      triplets.emplace_back(
        cell,
        columns[static_cast<size_t>(index)],
        weights[static_cast<size_t>(index)] * inverse_sum
      );
    }
  }

  Eigen::SparseMatrix<double> transition(n_cells, n_cells);
  transition.setFromTriplets(triplets.begin(), triplets.end());
  transition.makeCompressed();
  return transition;
}


static List cellrank_validate_transition_matrix_cpp(
    NumericMatrix T_,
    double eps = 1e-10,
    double min_self_loop = 0.01,
    bool preserve_kernel = false)
{
  int n = T_.nrow();
  if (T_.ncol() != n) thisutils::log_message("Transition matrix must be square", "error");

  NumericMatrix T = clone(T_);
  int nans = 0, negs = 0, zeros = 0, loops = 0;
  if (preserve_kernel) {
    for (int i = 0; i < n; ++i) {
      double total = 0.0;
      for (int j = 0; j < n; ++j) {
        const double weight = T(i, j);
        if (!std::isfinite(weight) || weight < 0.0)
          thisutils::log_message("CellRank kernel contains an invalid transition weight", "error");
        total += weight;
      }
      if (std::abs(total - 1.0) > eps)
        thisutils::log_message("CellRank kernel rows must sum to one", "error");
    }
  } else {
    scop_util::validate_transition_matrix(T, eps, min_self_loop, &nans, &negs, &zeros, &loops);
  }

  return List::create(
    _["transition_matrix"] = T,
    _["nans_fixed"] = nans, _["negs_clipped"] = negs,
    _["zero_rows_fixed"] = zeros, _["self_loops_added"] = loops
  );
}


static NumericVector cellrank_sparse_stationary(
    const arma::sp_mat& transition, int max_iter, double tol)
{
  return scop_util::stationary_distribution_by_column(transition.n_rows, max_iter, tol,
    [&](const NumericVector& pi, int j) {
      double sum = 0.0;
      for (auto entry = transition.begin_col(j); entry != transition.end_col(j); ++entry)
        sum += pi[entry.row()] * *entry;
      return sum;
    });
}

// [[Rcpp::export]]
NumericVector cellrank_stationary_distribution_cpp(
    SEXP T_, int max_iter = 1000, double tol = 1e-10)
{
  if (Rf_inherits(T_, "dgCMatrix"))
    return cellrank_sparse_stationary(as<arma::sp_mat>(T_), max_iter, tol);
  return scop_util::stationary_distribution(as<NumericMatrix>(T_), max_iter, tol);
}

static List cellrank_schur_cpp(NumericMatrix T_, int n_components = 10, bool krylov = false, const arma::sp_mat* sparse = nullptr)
{
  int n = sparse ? sparse->n_rows : T_.nrow();
  if (n_components < 2) n_components = 2;
  if (n_components > n) n_components = n;

  NumericMatrix schur_vecs;
  NumericVector eigenvalues;
  NumericVector eigenvalues_imaginary;
  if (krylov) {
    arma::sp_mat computed;
    if (!sparse) {
      const arma::mat view(T_.begin(), n, n, false, true);
      computed = arma::sp_mat(view);
      sparse = &computed;
    }
    List decomposition = restarted_markov_schur(*sparse, n_components);
    schur_vecs = as<NumericMatrix>(decomposition["Q"]);
    arma::mat S = as<arma::mat>(decomposition["R"]);
    eigenvalues = NumericVector(S.n_rows);
    eigenvalues_imaginary = NumericVector(S.n_rows);
    for (arma::uword j = 0; j < S.n_rows; ++j) {
      eigenvalues[j] = S(j, j);
      if (j + 1 < S.n_rows && S(j + 1, j) != 0) {
        const double center = 0.5 * (S(j, j) + S(j + 1, j + 1));
        const double delta = S(j, j) - center;
        const double imaginary = std::sqrt(std::max(0.0,
          -(delta * delta + S(j, j + 1) * S(j + 1, j))));
        eigenvalues[j] = eigenvalues[j + 1] = center;
        eigenvalues_imaginary[j] = imaginary;
        eigenvalues_imaginary[++j] = -imaginary;
      }
    }
  } else {
    const double scale = std::sqrt(std::max(1.0 / static_cast<double>(n), 1e-15));
    std::vector<double> T_bar(T_.size());
    std::transform(T_.begin(), T_.end(), T_bar.begin(),
      [scale](double value) { return scale * value / scale; });

    if (!gpcca_dominant_real_schur(
        T_bar, n,
        n_components,
        schur_vecs,
        eigenvalues,
        eigenvalues_imaginary)) {
      stop("Unable to compute the dominant real Schur basis for CellRank GPCCA");
    }
  }
  const int nc = schur_vecs.ncol();

  IntegerVector macro(n);
  int start_component = (nc > 1 && std::abs(eigenvalues[0] - 1.0) < 1e-6) ? 1 : 0;
  for (int i = 0; i < n; ++i) {
    int best = start_component; double best_val = -1;
    for (int c = start_component; c < nc; ++c) {
      double v = std::abs(schur_vecs(i, c));
      if (v > best_val) { best_val = v; best = c; }
    }
    macro[i] = best + 1;
  }

  return List::create(
    _["eigenvalues"] = eigenvalues, _["schur_vectors"] = schur_vecs,
    _["eigenvalues_imaginary"] = eigenvalues_imaginary,
    _["macrostate_assignment"] = macro, _["n_macrostates"] = nc,
    _["method"] = krylov ? "krylov_schur" : "lapack_real_schur"
  );
}

// [[Rcpp::export]]
SEXP cellrank_velocity_kernel_cpp(
    NumericMatrix velocity_embedding,
    NumericMatrix embedding,
    IntegerMatrix knn_idx,
    bool backward = false,
    double softmax_scale = 4.0,
    int n_neighbors_velo = -1,
    bool sparse_output = false)
{
  const int n_cells = velocity_embedding.nrow();
  const int n_dims = velocity_embedding.ncol();
  const int n_neighbors = knn_idx.ncol();
  if (n_neighbors_velo <= 0) n_neighbors_velo = n_neighbors;

  NumericMatrix T(sparse_output ? 0 : n_cells, sparse_output ? 0 : n_cells);
  std::vector<double> row_weights(sparse_output ? n_cells : 0, 0.0);
  std::vector<Eigen::Triplet<double>> edges;
  if (sparse_output)
    edges.reserve(static_cast<std::size_t>(n_cells) * std::min(n_neighbors, n_neighbors_velo));
  std::vector<int> neighbors;
  neighbors.reserve(n_neighbors);

  for (int cell = 0; cell < n_cells; ++cell) {
    double vn = 0.0;
    for (int d = 0; d < n_dims; ++d)
      vn += velocity_embedding(cell, d) * velocity_embedding(cell, d);
    vn = std::sqrt(vn);
    if (vn < 1e-10) {
      if (sparse_output) edges.emplace_back(cell, cell, 1.0);
      else T(cell, cell) = 1.0;
      continue;
    }

    double row_sum = 0.0;
    neighbors.clear();
    for (int col = 0; col < n_neighbors_velo && col < n_neighbors; ++col) {
      int nb = knn_idx(cell, col);
      if (nb == NA_INTEGER) continue;
      nb -= 1;
      if (nb < 0 || nb >= n_cells || nb == cell) continue;

      double dot = 0.0, dn = 0.0;
      for (int d = 0; d < n_dims; ++d) {
        double delta = embedding(nb, d) - embedding(cell, d);
        if (backward) {
          dot += (-velocity_embedding(cell, d)) * delta;
        } else {
          dot += velocity_embedding(cell, d) * delta;
        }
        dn += delta * delta;
      }
      dn = std::sqrt(dn);
      if (dn < 1e-10) continue;

      double cosine = dot / (vn * dn);
      if (cosine > 0 && std::isfinite(cosine)) {
        double weight = std::exp(cosine * softmax_scale);
        double& value = sparse_output ? row_weights[nb] : T(cell, nb);
        if (value == 0.0 && weight != 0.0) neighbors.push_back(nb);
        value = weight;
        row_sum += weight;
      }
    }
    if (sparse_output) {
      if (!(row_sum > 0.0)) edges.emplace_back(cell, cell, 1.0);
      for (int j : neighbors) {
        const double weight = row_sum > 0.0 ? row_weights[j] / row_sum : row_weights[j];
        if (weight != 0.0) edges.emplace_back(cell, j, weight);
        row_weights[j] = 0.0;
      }
    } else if (row_sum > 0.0) {
      for (int j : neighbors) T(cell, j) /= row_sum;
    } else {
      T(cell, cell) = 1.0;
    }
  }

  if (!sparse_output) return T;
  arma::umat indices(2, edges.size());
  arma::vec weights(edges.size());
  for (std::size_t i = 0; i < edges.size(); ++i) {
    indices(0, i) = edges[i].row();
    indices(1, i) = edges[i].col();
    weights[i] = edges[i].value();
  }
  return Rcpp::wrap(arma::sp_mat(indices, weights, n_cells, n_cells, true, true));
}

// [[Rcpp::export(rng = false)]]
arma::sp_mat cellrank_gene_velocity_cpp(const arma::mat& x, const arma::mat& v,
    const arma::sp_mat& graph, double scale = 4.0, bool backward = false) {
  if (x.n_cols!=v.n_cols || x.n_rows!=v.n_rows ||
      graph.n_rows!=x.n_cols || graph.n_cols!=x.n_cols || !std::isfinite(scale))
    thisutils::log_message("CellRank requires aligned gene-space velocity inputs and a finite softmax scale", "error");
  enum {missing = 1, pos_inf = 2, neg_inf = 4, invalid_x = 8};
  std::vector<unsigned char> flags(v.n_rows, 0);
  for (arma::uword i = 0; i < v.n_cols; ++i) {
    const double* vi = v.colptr(i);
    const double* xi = x.colptr(i);
    for (arma::uword g = 0; g < v.n_rows; ++g) {
      const double value = vi[g];
      flags[g] |= std::isnan(value) ? missing : value == R_PosInf ? pos_inf : value == R_NegInf ? neg_inf : 0;
      flags[g] |= std::isfinite(xi[g]) ? 0 : invalid_x;
    }
  }
  arma::uvec genes(v.n_rows);
  arma::uword p = 0;
  for (arma::uword g = 0; g < v.n_rows; ++g) {
    const auto flag = flags[g];
    const auto infinite = pos_inf | neg_inf;
    if ((flag & missing) || (flag & infinite) == infinite) continue;
    if (flag) thisutils::log_message("CellRank gene-space velocity inputs must be finite after missing genes are removed", "error");
    genes[p++] = g;
  }
  const arma::sp_mat support=graph.t();

  arma::umat ij(2,support.n_nonzero);
  arma::vec probs(support.n_nonzero), d(p), means(x.n_cols), norms(x.n_cols), centered(p);
  std::vector<double> logits;
  std::vector<bool> accepted, zeros(x.n_cols, true);
  auto summarize = [&](arma::uword cell) {
    const double* vi = v.colptr(cell);
    double mu = 0.0, vn = 0.0;
    for (arma::uword g = 0; g < p; ++g) {
      const double value = vi[genes[g]];
      mu += value;
      zeros[cell] = zeros[cell] && value == 0.0;
    }
    means[cell] = p ? mu / p : 0.0;
    if (!zeros[cell]) {
      for (arma::uword g = 0; g < p; ++g) {
        const double value = vi[genes[g]] - means[cell];
        if (!backward) centered[g] = value;
        vn += value * value;
      }
    }
    norms[cell] = std::sqrt(vn);
  };
  if (backward) {
    for (arma::uword cell = 0; cell < x.n_cols; ++cell) summarize(cell);
  }
  arma::uword q = 0;
  for (arma::uword cell = 0; cell < x.n_cols; ++cell) {
    const arma::uword k = support.col_ptrs[cell + 1] - support.col_ptrs[cell];
    if (!k) thisutils::log_message("CellRank velocity graph contains a cell without neighbors", "error");
    if (!backward) summarize(cell);
    const bool uniform = !backward && zeros[cell];
    logits.resize(k);
    accepted.resize(k);
    double max_logit=R_NegInf;
    arma::uword j=0;
    for(auto edge=support.begin_col(cell);edge!=support.end_col(cell);++edge,++j) {
      const auto dest=edge.row();
      ij(0,q+j)=cell;ij(1,q+j)=dest;
      if (uniform) {probs[q+j]=1./k;continue;}
      const arma::uword vi=backward ? dest : cell;
      const double* source=v.colptr(vi);
      double dm=0.;
      for (arma::uword g=0; g<p; ++g) {
        const double delta=x(genes[g],dest)-x(genes[g],cell);
        d[g]=backward ? -delta : delta;
        dm+=d[g];
      }
      if (p) dm/=p;
      double dn=0., dot=0.;
      for (arma::uword g=0; g<p; ++g) {
        d[g]-=dm;
        dn+=d[g]*d[g];
        dot+=d[g]*(backward ? source[genes[g]]-means[vi] : centered[g]);
      }
      const double denom=norms[vi]*std::sqrt(dn);
      accepted[j]=denom!=0;
      logits[j]=scale*dot/(accepted[j]?denom:1.);
      max_logit=std::max(max_logit,logits[j]);
    }
    if(!uniform) {
      double total=0.;
      for (j=0;j<k;++j) {
        probs[q+j]=accepted[j] ? std::exp(logits[j]-max_logit) : 0.;
        total+=probs[q+j];
      }
      if (!(total>0) || !std::isfinite(total))
        thisutils::log_message("CellRank velocity row has no finite centered similarities", "error");
      for(j=0;j<k;++j) probs[q+j]/=total;
    }
    q+=k;
  }
  return arma::sp_mat(ij,probs,graph.n_rows,graph.n_cols,true,true);
}

// [[Rcpp::export]]
NumericMatrix cellrank_connectivity_kernel_cpp(
    IntegerMatrix knn_idx,
    NumericMatrix knn_dist)
{
  const int n_cells = knn_idx.nrow();
  const int n_neighbors = knn_idx.ncol();
  if (knn_dist.nrow() != n_cells || knn_dist.ncol() != n_neighbors) {
    thisutils::log_message("knn_idx and knn_dist must have the same dimensions", "error");
  }

  NumericMatrix T(n_cells, n_cells);
  double* T_ptr = REAL(T);
  const int* idx_ptr = INTEGER(knn_idx);
  const double* dist_ptr = REAL(knn_dist);
  std::vector<double> distances;
  distances.reserve(n_neighbors);
  std::vector<int> local_nb;
  std::vector<double> local_w;
  local_nb.reserve(n_neighbors);
  local_w.reserve(n_neighbors);
  for (int cell = 0; cell < n_cells; ++cell) {
    distances.clear();
    for (int k = 0; k < n_neighbors; ++k) {
      const double d = dist_ptr[cell + static_cast<std::size_t>(k) * n_cells];
      if (!NumericVector::is_na(d)) distances.push_back(d);
    }
    double sigma = 1.0;
    if (!distances.empty()) {
      const std::size_t m = distances.size();
      const std::size_t middle = m / 2;
      std::nth_element(distances.begin(), distances.begin() + middle, distances.end());
      if (m % 2 == 0) {
        const double upper = distances[middle];
        const double lower = *std::max_element(distances.begin(), distances.begin() + middle);
        sigma = (lower + upper) * 0.5;
      } else {
        sigma = distances[middle];
      }
      sigma += 1e-10;
    }

    const double inv_2sigma2 = -0.5 / (sigma * sigma);
    double row_sum = 0.0;
    local_nb.clear();
    local_w.clear();
    for (int k = 0; k < n_neighbors; ++k) {
      const std::size_t pos = cell + static_cast<std::size_t>(k) * n_cells;
      int neighbor = idx_ptr[pos];
      if (neighbor == NA_INTEGER) continue;
      neighbor -= 1;
      if (neighbor < 0 || neighbor >= n_cells || neighbor == cell) continue;
      const double d = dist_ptr[pos];
      if (NumericVector::is_na(d)) continue;
      const double weight = std::exp((d * d) * inv_2sigma2);
      local_nb.push_back(neighbor);
      local_w.push_back(weight);
      row_sum += weight;
    }
    if (row_sum > 0.0) {
      const double inv_row_sum = 1.0 / row_sum;
      for (std::size_t t = 0; t < local_nb.size(); ++t) {
        T_ptr[cell + static_cast<std::size_t>(local_nb[t]) * n_cells] = local_w[t] * inv_row_sum;
      }
    } else {
      T_ptr[cell + static_cast<std::size_t>(cell) * n_cells] = 1.0;
    }
  }
  return T;
}




// [[Rcpp::export]]
NumericMatrix cellrank_pseudotime_kernel_cpp(
    NumericVector pseudotime,
    IntegerMatrix knn_idx,
    NumericVector cell_weights,
    double bandwidth = 1.0,
    bool backward = false)
{
  const int n_cells = pseudotime.size();
  const int n_neighbors = knn_idx.ncol();

  NumericMatrix T(n_cells, n_cells);
  double* T_ptr = REAL(T);
  const int* idx_ptr = INTEGER(knn_idx);
  const double* pt_ptr = REAL(pseudotime);
  const bool has_weights = cell_weights.size() >= n_cells;
  const double* w_ptr = has_weights ? REAL(cell_weights) : nullptr;
  const double inv_2bw2 = -0.5 / (bandwidth * bandwidth);

  std::vector<int> local_nb;
  std::vector<double> local_w;
  local_nb.reserve(n_neighbors);
  local_w.reserve(n_neighbors);

  for (int cell = 0; cell < n_cells; ++cell) {
    const double pt_cell = pt_ptr[cell];

    double row_sum = 0.0;
    local_nb.clear();
    local_w.clear();
    for (int col = 0; col < n_neighbors; ++col) {
      int nb = idx_ptr[cell + static_cast<std::size_t>(col) * n_cells];
      if (nb == NA_INTEGER) continue;
      nb -= 1;
      if (nb < 0 || nb >= n_cells || nb == cell) continue;

      const double pt_nb = pt_ptr[nb];
      const double dt = backward ? (pt_cell - pt_nb) : (pt_nb - pt_cell);
      if (dt <= 0.0) continue;

      const double w_nb = has_weights ? w_ptr[nb] : 1.0;
      const double weight = w_nb * std::exp((dt * dt) * inv_2bw2);
      local_nb.push_back(nb);
      local_w.push_back(weight);
      row_sum += weight;
    }

    if (row_sum > 0.0) {
      const double inv_row_sum = 1.0 / row_sum;
      for (std::size_t t = 0; t < local_nb.size(); ++t) {
        T_ptr[cell + static_cast<std::size_t>(local_nb[t]) * n_cells] = local_w[t] * inv_row_sum;
      }
    } else {
      T_ptr[cell + static_cast<std::size_t>(cell) * n_cells] = 1.0;
    }
  }

  return T;
}


namespace {
class CellRankColumns {
  RObject input;
  int blocks;
  static constexpr size_t capacity = 48 * 1024 * 1024 / sizeof(uint16_t);
  std::unique_ptr<uint16_t[]> packed;
  size_t used = 0;
  int cached = 0, cached_blocks = 0;
  bool recording = false;

  bool append(int first, int last, const int* rows, const double* values) {
    if (capacity - used < 2) return false;
    const uint32_t n = last - first;
    packed[used++] = static_cast<uint16_t>(n);
    packed[used++] = static_cast<uint16_t>(n >> 16);
    int previous = 0;
    for (int j = first; j < last; ++j) {
      const double v = values[j];
      if (!(v >= 0 && v <= 4294967295.0) || static_cast<uint32_t>(v) != v) return false;
      const uint32_t gap = rows[j] - previous;
      previous = rows[j];
      if (gap < 8192 && v < 7) {
        if (used == capacity) return false;
        packed[used++] = static_cast<uint16_t>((gap << 3) | static_cast<uint32_t>(v));
      } else {
        if (capacity - used < 4) return false;
        packed[used++] = 7;
        packed[used++] = static_cast<uint16_t>(previous);
        packed[used++] = static_cast<uint16_t>(static_cast<uint32_t>(v));
        packed[used++] = static_cast<uint16_t>(static_cast<uint32_t>(v) >> 16);
      }
    }
    return true;
  }

  template<class Visit>
  void replay(Visit visit) const {
    std::vector<int> rows;
    std::vector<double> values;
    size_t pos = 0;
    for (int c = 0; pos < used; ++c) {
      if ((c & 1023) == 0) checkUserInterrupt();
      const int n = packed[pos] + (static_cast<uint32_t>(packed[pos + 1]) << 16);
      pos += 2;
      rows.resize(n);
      values.resize(n);
      int row = 0;
      for (int j = 0; j < n; ++j) {
        const uint16_t word = packed[pos++];
        if (word == 7) {
          row = packed[pos++];
          values[j] = packed[pos] + (static_cast<uint32_t>(packed[pos + 1]) << 16);
          pos += 2;
        } else {
          row += word >> 3;
          values[j] = word & 7;
        }
        rows[j] = row;
      }
      visit(c, 0, n, rows.data(), values.data());
    }
  }
public:
  int genes, cells;
  explicit CellRankColumns(SEXP x, bool reuse = true) : input(x), blocks(1) {
    IntegerVector shape;
    if (TYPEOF(x) == VECSXP) {
      List spec(x);
      shape = as<IntegerVector>(spec["shape"]);
      blocks = as<int>(spec["count"]);
    } else {
      if (!Rf_inherits(x, "dgCMatrix")) stop("Expected sparse CellRank expression");
      shape = S4(x).slot("Dim");
    }
    if (shape.size() != 2 || shape[0] < 0 || shape[1] < 1 || blocks < 1 || blocks > shape[1])
      stop("Invalid CellRank expression dimensions");
    genes = shape[0];
    cells = shape[1];
    recording = reuse && genes <= 65536 && TYPEOF(x) == VECSXP && List(x).containsElementNamed("stream");
  }

  template<class Visit>
  void scan(Visit visit) {
    if (cached) replay(visit);
    int offset = cached;
    for (int b = cached_blocks; b < blocks; ++b) {
      const size_t start = used;
      RObject block(input);
      if (TYPEOF(input) == VECSXP) {
        checkUserInterrupt();
        const bool stream = genes <= 65536 && List(input).containsElementNamed("stream");
        Function read = as<Function>(List(input)[stream ? "stream" : "read"]);
        block = read(b + 1);
      }
      if (!Rf_inherits(block, "dgCMatrix")) stop("Expected a dgCMatrix expression block");
      S4 mat(block);
      IntegerVector dims = mat.slot("Dim"), p = mat.slot("p"), i = mat.slot("i");
      NumericVector x = mat.slot("x");
      if (dims[0] != genes || dims[1] < 1 || dims[1] > cells - offset ||
          p.size() != static_cast<R_xlen_t>(dims[1]) + 1 || p[0] != 0 ||
          p[dims[1]] != i.size() || i.size() != x.size())
        stop("Invalid CellRank expression block");
      for (int c = 0; c < dims[1]; ++c) {
        if (p[c] > p[c + 1] || p[c + 1] > i.size()) stop("Invalid CellRank column offsets");
        if (TYPEOF(input) == VECSXP) {
          for (int j = p[c]; j < p[c + 1]; ++j)
            if (static_cast<unsigned>(i[j]) >= static_cast<unsigned>(genes))
              stop("Invalid CellRank expression row");
        }
        if (recording) {
          if (!packed) packed.reset(new uint16_t[capacity]);
          if (!append(p[c], p[c + 1], INTEGER(i), REAL(x))) {
            recording = false;
            used = start;
          }
        }
        visit(offset + c, p[c], p[c + 1], INTEGER(i), REAL(x));
      }
      offset += dims[1];
      if (recording) {
        cached = offset;
        cached_blocks = b + 1;
      }
    }
    if (offset != cells) stop("Incomplete CellRank expression blocks");
  }
};
}

// [[Rcpp::export]]
List cellrank_cytotrace_score_cpp(SEXP expr,const S4& graph, int n_genes = 200, SEXP moments = R_NilValue) {
  CellRankColumns data(expr);
  IntegerVector gdims=graph.slot("Dim");
  const int G=data.genes, N=data.cells;
  if(G<1 || N<2 || gdims[0]!=N || gdims[1]!=N || n_genes<1)
    thisutils::log_message("CytoTRACE expression and neighbor dimensions do not agree", "error");
  IntegerVector wp=graph.slot("p"), wi=graph.slot("i");
  NumericVector wx=graph.slot("x");

  const bool use_counts = TYPEOF(expr) == VECSXP && List(expr).containsElementNamed("detected");
  IntegerVector detected(N);
  if (use_counts) {
    Function read_counts = as<Function>(List(expr)["detected"]);
    detected = as<IntegerVector>(read_counts());
    if (detected.size() != N) stop("Invalid CytoTRACE detection count length");
  } else {
    data.scan([&](int c, int begin, int end, const int*, const double* xx) {
      for (int i = begin; i < end; ++i) {
        if (!std::isfinite(xx[i])) thisutils::log_message("CytoTRACE expression contains a non-finite value", "error");
        if (xx[i] > 0) ++detected[c];
      }
    });
  }
  const double mean_count=std::accumulate(detected.begin(),detected.end(),0.0)/N;
  std::vector<double> sx(G),sx2(G),sxy(G);
  double ssy=0;
  data.scan([&](int c, int begin, int end, const int* xi, const double* xx) {
    const double y=detected[c]-mean_count;
    ssy+=y*y;
    int observed = 0;
    for (int i = begin; i < end; ++i) {
      const int g=xi[i];
      const double x=xx[i];
      if (use_counts) {
        if (!std::isfinite(x)) stop("CytoTRACE expression contains a non-finite value");
        observed += x > 0;
      }
      sx[g]+=x; sx2[g]+=x*x; sxy[g]+=x*y;
    }
    if (use_counts && observed != detected[c]) stop("Inconsistent CytoTRACE detection counts");
  });
  NumericVector correlation(G,NA_REAL);
  std::vector<int> rank;
  for(int g=0;g<G;++g) {
    const double ssx=sx2[g]-sx[g]*sx[g]/N;
    if(ssx>0 && ssy>0) {
      const double value = sxy[g] / std::sqrt(ssx*ssy);
      if (std::abs(value) <= 1.0) {
        correlation[g] = value;
        rank.push_back(g);
      }
    }
  }
  const int keep=std::min(n_genes,G);
  if(static_cast<int>(rank.size())<keep)
    thisutils::log_message("CytoTRACE gene ranking contains too few finite correlations", "error");
  std::stable_sort(rank.begin(),rank.end(),[&](int a,int b){return correlation[a]>correlation[b];});
  bool boundary_tie=static_cast<int>(rank.size())>keep && correlation[rank[keep-1]]==correlation[rank[keep]];
  if (boundary_tie) {
    std::vector<bool> tied(G, false);
    int n_tied = 0;
    for (int g : rank) {
      if (correlation[g] == correlation[rank[keep-1]]) {
        tied[g] = true;
        ++n_tied;
      }
    }
    data.scan([&](int, int begin, int end, const int* xi, const double* xx) {
      int observed = 0;
      double value = 0;
      for (int i=begin;i<end;++i) {
        if (tied[xi[i]] && xx[i] != 0.0) {
          if (observed > 0 && xx[i] != value)
            thisutils::log_message("CytoTRACE cutoff ties contain different expression profiles", "error");
          value = xx[i];
          ++observed;
        }
      }
      if (observed != 0 && observed != n_tied)
        thisutils::log_message("CytoTRACE cutoff ties contain different expression profiles", "error");
    });
  }
  std::vector<bool> use_gene(G,false);
  IntegerVector selected(keep);
  for(int i=0;i<keep;++i) { use_gene[rank[i]]=true; selected[i]=rank[i]+1; }

  const bool have_moments = !Rf_isNull(moments);
  CellRankColumns source(have_moments ? moments : expr, false);
  if (source.genes != G || source.cells != N)
    thisutils::log_message("CytoTRACE moments must match the expression dimensions", "error");
  NumericVector score(N);
  (have_moments ? source : data).scan([&](int c, int begin, int end, const int* mi, const double* mx) {
    double sum = 0.0;
    for (int i = begin; i < end; ++i) {
      if (!use_gene[mi[i]]) continue;
      if (!std::isfinite(mx[i])) thisutils::log_message("CytoTRACE moments contain a non-finite value", "error");
      sum += mx[i];
    }
    score[c] = sum / keep;
  });
  if (!have_moments) {
    const NumericVector means = clone(score);
    NumericVector rows(N, 1.0);
    for (int c = 0; c < N; ++c)
      for (int i = wp[c]; i < wp[c + 1]; ++i) {
        if (!std::isfinite(wx[i]) || wx[i] < 0)
          thisutils::log_message("CytoTRACE graph weights must be finite and nonnegative", "error");
        rows[wi[i]] += wx[i];
        score[wi[i]] += wx[i] * means[c];
      }
    for (int c = 0; c < N; ++c) score[c] /= rows[c];
  }
  const auto limits=std::minmax_element(score.begin(),score.end());
  const double low=*limits.first,high=*limits.second;
  if(!(high>low)) thisutils::log_message("CytoTRACE scores are constant", "error");
  NumericVector pseudotime(N);
  for(int c=0;c<N;++c) { score[c]=(score[c]-low)/(high-low); pseudotime[c]=1-score[c]; }
  return List::create(_["score"]=score,_["pseudotime"]=pseudotime,
                      _["detected"]=detected,_["correlation"]=correlation,
                      _["selected"]=selected,_["boundary_tie"]=boundary_tie);
}


// [[Rcpp::export]]
List cellrank_cflare_cpp(
    NumericMatrix T_,
    int n_states = 5,
    int max_iter = 1000,
    double tol = 1e-6,
    bool preserve_kernel = false)
{
  int n = T_.nrow();
  if (n_states > n) n_states = n;

  List validated = cellrank_validate_transition_matrix_cpp(T_, 1e-10, 0.01, preserve_kernel);
  NumericMatrix T = validated["transition_matrix"];

  NumericVector pi = cellrank_stationary_distribution_cpp(T, max_iter, tol);

  List schur = cellrank_schur_cpp(T, n_states);
  NumericVector eigenvalues = schur["eigenvalues"];
  NumericMatrix schur_vecs = schur["schur_vectors"];
  IntegerVector macro = schur["macrostate_assignment"];
  int M = schur["n_macrostates"];

  NumericMatrix P_coarse(M, M);
  NumericVector sizes(M);
  for (int i = 0; i < n; ++i) sizes[macro[i] - 1] += 1.0;
  for (int i = 0; i < n; ++i) {
    int ai = macro[i] - 1;
    for (int j = 0; j < n; ++j) {
      int aj = macro[j] - 1;
      P_coarse(ai, aj) += T(i, j);
    }
  }
  for (int a = 0; a < M; ++a) {
    double rs = 0.0;
    for (int b = 0; b < M; ++b) rs += P_coarse(a, b);
    if (rs > 0) for (int b = 0; b < M; ++b) P_coarse(a, b) /= rs;
  }

  std::vector<int> is_terminal, term_idx, trans_idx;
  int n_terminal;
  scop_util::detect_terminal_states(P_coarse, M, is_terminal, term_idx, trans_idx, n_terminal);
  int nT = term_idx.size();
  int nQ = trans_idx.size();

  NumericMatrix abs_prob(n, std::max(nT, 1));
  IntegerVector term_state(n, NA_INTEGER);
  NumericVector fate_conf(n, 0.0);
  scop_util::compute_absorption_probabilities(P_coarse, macro, n, M, is_terminal, term_idx, trans_idx, nT, nQ, abs_prob, term_state, fate_conf);
  IntegerVector terminal_obs(n);
  for (int i = 0; i < n; ++i) {
    int m = macro[i] - 1;
    terminal_obs[i] = (m >= 0 && m < M && is_terminal[m]) ? (m + 1) : 0;
  }

  return List::create(
    _["transition_matrix"] = T,
    _["stationary_distribution"] = pi,
    _["eigenvalues"] = eigenvalues,
    _["schur_vectors"] = schur_vecs,
    _["macrostate_assignment"] = macro,
    _["n_macrostates"] = M,
    _["terminal_states"] = terminal_obs,
    _["lineage_assignment"] = term_state,
    _["fate_confidence"] = fate_conf,
    _["absorption_probabilities"] = abs_prob,
    _["n_terminal_states"] = nT,
    _["method"] = "CFLARE"
  );
}


static arma::sp_mat cellrank_validate_sparse(const arma::sp_mat& transition, bool preserve)
{
  const arma::uword n = transition.n_rows;
  if (transition.n_cols != n) thisutils::log_message("Transition matrix must be square", "error");
  NumericVector sums(n);
  if (preserve) {
    for (auto entry = transition.begin(); entry != transition.end(); ++entry) {
      if (!std::isfinite(*entry) || *entry < 0.0)
        thisutils::log_message("CellRank kernel contains an invalid transition weight", "error");
      sums[entry.row()] += *entry;
    }
    for (double sum : sums)
      if (std::abs(sum - 1.0) > 1e-10)
        thisutils::log_message("CellRank kernel rows must sum to one", "error");
    return transition;
  }
  transition.sync();
  arma::uvec rows(transition.n_nonzero + n, arma::fill::none);
  arma::uvec columns(n + 1, arma::fill::none);
  arma::vec weights(transition.n_nonzero + n, arma::fill::none);
  arma::uword used = 0;
  const auto append = [&](arma::uword row, double weight) {
    rows[used] = row;
    weights[used++] = weight;
    sums[row] += weight;
  };
  for (arma::uword j = 0; j < n; ++j) {
    columns[j] = used;
    bool diagonal = false;
    for (arma::uword k = transition.col_ptrs[j]; k < transition.col_ptrs[j + 1]; ++k) {
      const arma::uword i = transition.row_indices[k];
      if (!diagonal && i > j) {
        append(j, 0.01);
        diagonal = true;
      }
      const double value = transition.values[k];
      double weight = std::isfinite(value) && value > 0.0 ? value : 0.0;
      if (i == j) {
        diagonal = true;
        weight = std::max(weight, 0.01);
      }
      if (weight > 0.0) append(i, weight);
    }
    if (!diagonal) append(j, 0.01);
  }
  columns[n] = used;
  if (used == 0) return arma::sp_mat(n, n);
  for (arma::uword i = 0; i < used; ++i) weights[i] /= sums[rows[i]];
  const arma::uvec used_rows(rows.memptr(), used, false, true);
  const arma::vec used_weights(weights.memptr(), used, false, true);
  return arma::sp_mat(used_rows, columns, used_weights, n, n);
}

// [[Rcpp::export]]
List cellrank_gpcca_cpp(
    SEXP T_,
    int n_states = 5,
    int n_cells_terminal = 10,
    bool skip_perron = false,
    int schur_n_components = -1,
    bool preserve_kernel = false,
    bool krylov = false,
    bool check_terminal_reachability = false)
{
  const bool use_sparse = Rf_inherits(T_, "dgCMatrix");
  arma::sp_mat sparse;
  NumericMatrix T;
  int n;
  NumericVector pi;
  if (use_sparse) {
    if (!krylov) thisutils::log_message("Sparse transitions require Krylov–Schur", "error");
    sparse = cellrank_validate_sparse(as<arma::sp_mat>(T_), preserve_kernel);
    n = sparse.n_rows;
    pi = cellrank_sparse_stationary(sparse, 200, 1e-8);
  } else {
    List validated = cellrank_validate_transition_matrix_cpp(as<NumericMatrix>(T_), 1e-10, 0.01, preserve_kernel);
    T = as<NumericMatrix>(validated["transition_matrix"]);
    n = T.nrow();
    pi = cellrank_stationary_distribution_cpp(T, 200, 1e-8);
  }
  NumericVector eta(n, 1.0 / static_cast<double>(n));

  int schur_components = schur_n_components > 0 ?
    schur_n_components : (skip_perron ? (n_states + 2) : n_states);
  schur_components = std::max(n_states, std::min(schur_components, n));
  List schur_result = cellrank_schur_cpp(T, schur_components, krylov, use_sparse ? &sparse : nullptr);
  if (krylov) {
    NumericVector im = schur_result["eigenvalues_imaginary"];
    const int width = n_states + (skip_perron ? 1 : 0);
    if (width < im.size() && im[width - 1] > 0.0) ++n_states;
  }
  NumericVector eigenvalues_all = schur_result["eigenvalues"];
  NumericMatrix schur_vecs_all = schur_result["schur_vectors"];

  int start_comp = skip_perron ? 1 : 0;
  int M = std::min(n_states, schur_vecs_all.ncol() - start_comp);
  NumericVector eigenvalues(M);
  NumericMatrix schur_vecs(n, M);
  for (int j = 0; j < M; ++j) {
    eigenvalues[j] = eigenvalues_all[j + start_comp];
    for (int i = 0; i < n; ++i)
      schur_vecs(i, j) = schur_vecs_all(i, j + start_comp);
  }
  IntegerVector macro(n);
  for (int i = 0; i < n; ++i) {
    int best = 0; double best_val = -1;
    for (int c = 0; c < M; ++c) {
      double v = std::abs(schur_vecs(i, c));
      if (v > best_val) { best_val = v; best = c; }
    }
    macro[i] = best + 1;
  }

  arma::mat chi(n, M);
  IntegerVector simplex_indices;
  int optimization_evaluations = 0;
  double objective_initial = NA_REAL;
  double objective_final = NA_REAL;
  bool optimization_converged = false;
  bool isa_converged = build_gpcca_isa_membership(
    schur_vecs,
    eta,
    chi,
    macro,
    simplex_indices,
    optimization_evaluations,
    objective_initial,
    objective_final,
    optimization_converged
  );
  if (!isa_converged) {
    chi.zeros();
    simplex_indices = IntegerVector();
    for (int i = 0; i < n; ++i) {
      double row_sum = 0.0;
      for (int j = 0; j < M; ++j) {
        double v = std::abs(schur_vecs(i, j));
        if (!std::isfinite(v)) v = 0.0;
        chi(i, j) = v;
        row_sum += v;
      }
      if (row_sum > 1e-10) {
        chi.row(i) /= row_sum;
      } else {
        chi.row(i).fill(1.0 / static_cast<double>(M));
      }
      macro[i] = chi.row(i).index_max() + 1;
    }
  }

  arma::mat weighted_membership = chi.t();
  weighted_membership *= eta[0];
  arma::mat P_coarse_arma;
  if (use_sparse) {
    const arma::mat projected = arma::pinv(weighted_membership * chi) * weighted_membership;
    P_coarse_arma = (projected * sparse) * chi;
  } else {
    const arma::mat T_arma(T.begin(), n, n, false, true);
    P_coarse_arma = arma::pinv(weighted_membership * chi) * weighted_membership * T_arma * chi;
  }
  for (int i = 0; i < M; ++i) {
    double rs = arma::accu(P_coarse_arma.row(i));
    if (rs > 1e-12) {
      P_coarse_arma.row(i) /= rs;
    } else {
      P_coarse_arma(i, i) = 1.0;
    }
  }
  NumericMatrix P_coarse = Rcpp::wrap(P_coarse_arma);

  std::vector<int> representative_lineage =
    select_gpcca_terminal_representatives(chi, n_cells_terminal);
  NumericMatrix abs_prob;
  int absorption_iterations = 0;
  double absorption_residual = NA_REAL;
  std::string absorption_method;
  std::array<int, 2> reachability{0, 0};
  bool absorption_converged = solve_gpcca_cell_absorption(
    T, chi, representative_lineage, abs_prob,
    absorption_iterations, absorption_residual, absorption_method, use_sparse ? &sparse : nullptr,
    check_terminal_reachability ? &reachability : nullptr
  );

  IntegerVector terminal_obs(n, 0);
  IntegerVector term_state(n, NA_INTEGER);
  NumericVector fate_conf(n, 0.0);
  int terminal_cell_count = 0;
  for (int i = 0; i < n; ++i) {
    const int representative = representative_lineage[i];
    if (representative >= 0 && representative < M) {
      terminal_obs[i] = representative + 1;
      ++terminal_cell_count;
    }
    int best_lineage = 0;
    double best_probability = abs_prob(i, 0);
    for (int m = 1; m < M; ++m) {
      if (abs_prob(i, m) > best_probability) {
        best_probability = abs_prob(i, m);
        best_lineage = m;
      }
    }
    term_state[i] = best_lineage + 1;
    fate_conf[i] = best_probability;
  }

  List result = List::create(
    _["transition_matrix"] = use_sparse ? Rcpp::wrap(sparse) : static_cast<SEXP>(T),
    _["stationary_distribution"] = pi,
    _["eigenvalues"] = eigenvalues,
    _["schur_vectors"] = schur_vecs,
    _["chi"] = wrap(chi),
    _["simplex_indices"] = simplex_indices,
    _["membership_method"] = !isa_converged ?
      "absolute_schur_fallback" :
      (optimization_converged ?
        "optimized_inner_simplex" : "inner_simplex_optimization_limit"),
    _["membership_optimization_evaluations"] = optimization_evaluations,
    _["membership_objective_initial"] = objective_initial,
    _["membership_objective_final"] = objective_final,
    _["membership_optimization_converged"] = optimization_converged,
    _["coarse_transition"] = wrap(P_coarse),
    _["macrostate_assignment"] = macro,
    _["n_macrostates"] = M,
    _["terminal_states"] = terminal_obs,
    _["lineage_assignment"] = term_state,
    _["fate_confidence"] = fate_conf,
    _["absorption_probabilities"] = abs_prob,
    _["n_terminal_states"] = M,
    _["n_terminal_cells"] = terminal_cell_count,
    _["absorption_method"] = absorption_method,
    _["absorption_iterations"] = absorption_iterations,
    _["absorption_residual"] = absorption_residual,
    _["absorption_converged"] = absorption_converged,
    _["method"] = "GPCCA"
  );
  if (check_terminal_reachability)
    result["terminal_reachability"] = IntegerVector::create(
      _["unreachable"] = reachability[0], _["partial"] = reachability[1]);
  return result;
}


// [[Rcpp::export]]
List cellrank_lineage_drivers_cpp(
    SEXP expression,
    NumericMatrix abs_probs,
    IntegerVector lineage_idx = IntegerVector())
{
  const bool sparse = Rf_inherits(expression, "dgCMatrix") || TYPEOF(expression) == VECSXP;
  NumericMatrix dense;
  std::unique_ptr<CellRankColumns> columns;
  if (sparse) columns.reset(new CellRankColumns(expression));
  else dense = as<NumericMatrix>(expression);
  const int n_genes = sparse ? columns->genes : dense.nrow();
  const int n_cells = sparse ? columns->cells : dense.ncol();
  if (n_cells != abs_probs.nrow()) stop("Expression columns must match fate probability rows");
  const int n_lineages = abs_probs.ncol();

  if (lineage_idx.size() == 0) {
    lineage_idx = IntegerVector(n_lineages);
    for (int i = 0; i < n_lineages; ++i) lineage_idx[i] = i + 1;
  }

  int n_out = lineage_idx.size();
  NumericMatrix corr(n_genes, n_out);
  NumericMatrix pval(n_genes, n_out);
  NumericVector means(n_genes);
  NumericVector vars(n_genes);

  std::vector<int> zero_count(sparse ? n_genes : 0, n_cells);
  NumericVector first(n_genes);
  std::vector<bool> variable(n_genes, false);
  if (sparse) {
    columns->scan([&](int c, int begin, int end, const int* rows, const double* values) {
      for (int j = begin; j < end; ++j) {
        const int g = rows[j];
        const double value = values[j];
        means[g] += value;
        --zero_count[g];
        if (c == 0) first[g] = value;
        else if (value != first[g]) variable[g] = true;
      }
    });
  } else {
    for (int c = 0; c < n_cells; ++c) {
      const auto x = dense.column(c);
      for (int g = 0; g < n_genes; ++g) {
        means[g] += x[g];
        if (c == 0) first[g] = x[g];
        else if (x[g] != first[g]) variable[g] = true;
      }
    }
  }
  for (int g = 0; g < n_genes; ++g) means[g] /= n_cells;
  if (!sparse) {
    for (int c = 0; c < n_cells; ++c) {
      const auto x = dense.column(c);
      for (int g = 0; g < n_genes; ++g) {
        const double d = x[g] - means[g];
        vars[g] += d * d;
      }
    }
    for (int g = 0; g < n_genes; ++g) vars[g] /= n_cells - 1;
  }

  constexpr int width = 4;
  std::vector<double> delta_prob(static_cast<size_t>(n_cells) * width);
  std::vector<double> sparse_cov(sparse ? static_cast<size_t>(n_genes) * width : 0);
  std::vector<double> stored_delta(sparse_cov.size());
  for (int start = 0; start < n_out;) {
    const int count = std::min(width, n_out - start);
    double all_delta[width] = {};
    double var_prob[width] = {};
    bool variable_prob[width] = {};
    bool active[width] = {};
    for (int k = 0; k < count; ++k) {
      const int lineage = lineage_idx[start + k];
      if (lineage < 1 || lineage > n_lineages) continue;
      const int l = lineage - 1;
      active[k] = true;
      double mean_prob = 0.0;
      for (int c = 0; c < n_cells; ++c) mean_prob += abs_probs(c, l);
      mean_prob /= n_cells;
      for (int c = 0; c < n_cells; ++c) {
        const double value = abs_probs(c, l);
        if (value != abs_probs(0, l)) variable_prob[k] = true;
        const double d = value - mean_prob;
        var_prob[k] += d * d;
        delta_prob[static_cast<size_t>(c) * width + k] = d;
        if (sparse) all_delta[k] += d;
      }
      var_prob[k] /= n_cells - 1;
    }
    if (sparse) {
      std::fill(sparse_cov.begin(), sparse_cov.end(), 0.0);
      std::fill(stored_delta.begin(), stored_delta.end(), 0.0);
      const auto* mu = REAL(means);
      columns->scan([&](int c, int begin, int end, const int* indices, const double* x) {
        const auto* d = delta_prob.data() + static_cast<size_t>(c) * width;
        for (int j = begin; j < end; ++j) {
          const int g = indices[j];
          const auto base = static_cast<size_t>(g) * width;
          const double v = x[j] - mu[g];
          if (start == 0) vars[g] += v * v;
          for (int k = 0; k < width; ++k) {
            sparse_cov[base + k] += v * d[k];
            stored_delta[base + k] += d[k];
          }
        }
      });
      if (start == 0) {
        for (int g = 0; g < n_genes; ++g) {
          if (zero_count[g] > 0) {
            vars[g] += zero_count[g] * (means[g] * means[g]);
            if (first[g] != 0.0) variable[g] = true;
          }
          vars[g] /= n_cells - 1;
        }
      }
    }
    for (int k = 0; k < count; ++k) {
      if (!active[k]) continue;
      const int li = start + k;
      auto cov = corr.column(li);
      if (sparse) {
        for (int g = 0; g < n_genes; ++g) cov[g] = sparse_cov[static_cast<size_t>(g) * width + k];
      } else {
        for (int c = 0; c < n_cells; ++c) {
          const auto x = dense.column(c);
          const double delta = delta_prob[static_cast<size_t>(c) * width + k];
          for (int g = 0; g < n_genes; ++g) cov[g] += (x[g] - means[g]) * delta;
        }
      }
      for (int g = 0; g < n_genes; ++g) {
        if (sparse && zero_count[g] > 0)
          cov[g] -= means[g] * (all_delta[k] - stored_delta[static_cast<size_t>(g) * width + k]);
        if (!variable[g] || !variable_prob[k] || !std::isfinite(vars[g]) || !std::isfinite(var_prob[k])) {
          corr(g, li) = pval(g, li) = NA_REAL;
          continue;
        }
        double denom = std::sqrt(vars[g] * var_prob[k]);
        if (denom == 0.0 || !std::isfinite(denom))
          denom = std::sqrt(vars[g]) * std::sqrt(var_prob[k]);
        double r = denom > 0.0 ? (cov[g] / (n_cells - 1)) / denom : NA_REAL;
        if (r > 1.0) r = 1.0;
        if (r < -1.0) r = -1.0;
        corr(g, li) = r;

        const double z_score = std::atanh(r) * std::sqrt(static_cast<double>(n_cells) - 3.0);
        pval(g, li) = std::isfinite(r) && n_cells >= 3 ?
          2.0 * R::pnorm(-std::fabs(z_score), 0.0, 1.0, true, false) : NA_REAL;
      }
    }
    start += count;
  }

  return List::create(
    _["correlation"] = corr,
    _["pval"] = pval,
    _["lineage_idx"] = lineage_idx
  );
}

// [[Rcpp::export]]
Rcpp::IntegerMatrix cellrank_random_walks_cpp(Rcpp::S4 graph, Rcpp::IntegerVector starts, int n_sims, int max_iter) {
  const Rcpp::IntegerVector offsets = graph.slot("p");
  const Rcpp::IntegerVector targets = graph.slot("j");
  const Rcpp::NumericVector weights = graph.slot("x");
  const int n = offsets.size() - 1;
  struct Categorical {
    bool ready = false;
    int last = -1;
    double weight_sum = 0.0;
    std::vector<double> cdf;
    std::vector<int> ids;
  };
  const Rcpp::Function sum = Rcpp::Environment::base_env()["sum"];
  std::vector<Categorical> cache(n);
  std::vector<double> p(n);
  std::vector<int> order(n);
  std::vector<std::pair<double, int>> positive;
  const auto prepare_dense = [&](Categorical& c, int first, int end, double weight_sum) {
    double norm = 0;
    std::fill(p.begin(), p.end(), 0.0);
    for (int k = first; k < end; ++k) norm += p[targets[k]] = weights[k] / weight_sum;
    for (int k = first; k < end; ++k) p[targets[k]] /= norm;
    std::iota(order.begin(), order.end(), 0);
    Rf_revsort(p.data(), order.data(), n);
    c.last = order.back();
    const auto zero = std::find(p.begin(), p.end() - 1, 0.0);
    c.ids.assign(order.begin(), order.begin() + (zero - p.begin()));
    c.cdf.resize(c.ids.size());
    std::partial_sum(p.begin(), zero, c.cdf.begin());
  };
  Rcpp::IntegerMatrix states(max_iter, n_sims);
  std::fill(states.begin(), states.end(), NA_INTEGER);
  for (int i = 0; i < n_sims; ++i) {
    Rcpp::checkUserInterrupt();
    int cell = starts[static_cast<int>(R_unif_index(starts.size()))] - 1;
    states(0, i) = cell + 1;
    for (int j = 1; j < max_iter; ++j) {
      auto& c = cache[cell];
      if (!c.ready) {
        c.ready = true;
        const int first = offsets[cell], end = offsets[cell + 1];
        const double weight_sum = Rcpp::as<double>(
          sum(Rcpp::NumericVector(weights.begin() + first, weights.begin() + end))
        );
        if (weight_sum > 0) {
          if (end - first > 64 && end - first > n / 8) {
            prepare_dense(c, first, end, weight_sum);
          } else {
            positive.clear();
            double norm = 0;
            for (int k = first; k < end; ++k) {
              const double prob = weights[k] / weight_sum;
              norm += prob;
              if (prob > 0.0) positive.emplace_back(prob, targets[k]);
            }
            for (auto& entry : positive) entry.first /= norm;
            std::sort(positive.begin(), positive.end(), std::greater<std::pair<double, int>>());
            const auto tied = std::adjacent_find(positive.begin(), positive.end(),
              [](const auto& a, const auto& b) { return a.first == b.first; });
            if (positive.empty() || positive.size() >= static_cast<std::size_t>(n) || tied != positive.end()) {
              prepare_dense(c, first, end, weight_sum);
            } else {
              c.weight_sum = weight_sum;
              c.ids.reserve(positive.size());
              c.cdf.reserve(positive.size());
              double total = 0;
              for (const auto& entry : positive) {
                c.ids.push_back(entry.second);
                c.cdf.push_back(total += entry.first);
              }
            }
          }
        }
      }
      if (c.last < 0 && c.cdf.empty()) break;
      const double draw = unif_rand();
      if (c.last < 0 && draw > c.cdf.back()) {
        prepare_dense(c, offsets[cell], offsets[cell + 1], c.weight_sum);
      }
      const auto it = std::lower_bound(c.cdf.cbegin(), c.cdf.cend(), draw);
      cell = it == c.cdf.cend() ? c.last : c.ids[it - c.cdf.cbegin()];
      states(j, i) = cell + 1;
    }
  }
  return states;
}

// Fast exact C++ UMAP fuzzy simplicial set connectivities (replaces R n_cells x 64 bisection loop)
// [[Rcpp::export(rng = false)]]
S4 cellrank_umap_connectivities_cpp(const IntegerMatrix& knn_idx,
                                    const NumericMatrix& knn_dist) {
  const int n_cells = knn_idx.nrow();
  const int k = knn_idx.ncol();
  if (knn_dist.nrow() != n_cells || knn_dist.ncol() != k || n_cells < 1 || k < 1) {
    thisutils::log_message("CellRank KNN indices and distances must have the same dimensions", "error");
  }
  const int* idx_ptr = INTEGER(knn_idx);
  const double* dist_ptr = REAL(knn_dist);

  const int n_neighbors = k + 1;
  const double target = std::log2(static_cast<double>(n_neighbors));

  // global_mean = mean(c(rep(0, n_cells), knn_dist), na.rm = TRUE)
  double dist_sum = 0.0;
  std::size_t finite_cnt = static_cast<std::size_t>(n_cells);
  const std::size_t total_k = static_cast<std::size_t>(n_cells) * k;
  for (std::size_t pos = 0; pos < total_k; ++pos) {
    const double d = dist_ptr[pos];
    if (!Rcpp::NumericVector::is_na(d) && !std::isnan(d)) {
      dist_sum += d;
      ++finite_cnt;
    }
  }
  const double global_mean = finite_cnt > 0 ? (dist_sum / static_cast<double>(finite_cnt)) : 0.0;

  std::vector<double> pos_delta;
  pos_delta.reserve(k);

  // Build directed edges directly as Eigen triplets (handles duplicates & fuzzy union cleanly)
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(total_k);
  for (int cell = 0; cell < n_cells; ++cell) {
    double rho = std::numeric_limits<double>::infinity();
    double row_sum = 0.0;
    int row_cnt = 1; // includes self-distance 0
    for (int j = 0; j < k; ++j) {
      const double d = dist_ptr[cell + static_cast<std::size_t>(j) * n_cells];
      if (std::isfinite(d)) {
        if (d > 0.0 && d < rho) rho = d;
        row_sum += d;
        ++row_cnt;
      } else if (!Rcpp::NumericVector::is_na(d) && !std::isnan(d)) {
        row_sum += d;
        ++row_cnt;
      }
    }
    if (!std::isfinite(rho)) rho = 0.0;

    pos_delta.clear();
    double base_memberships = 0.0;
    for (int j = 0; j < k; ++j) {
      const double d = dist_ptr[cell + static_cast<std::size_t>(j) * n_cells];
      if (Rcpp::NumericVector::is_na(d) || std::isnan(d)) continue;
      const double delta = d - rho;
      if (delta > 0.0) {
        pos_delta.push_back(delta);
      } else {
        base_memberships += 1.0;
      }
    }

    double lower = 0.0;
    double upper = std::numeric_limits<double>::infinity();
    double sigma = 1.0;
    for (int it = 0; it < 64; ++it) {
      double s_mem = base_memberships;
      const double inv_sig = 1.0 / sigma;
      for (double pd : pos_delta) {
        s_mem += std::exp(-pd * inv_sig);
      }
      if (std::abs(s_mem - target) < 1e-5) break;
      if (s_mem > target) {
        upper = sigma;
        sigma = 0.5 * (lower + upper);
      } else {
        lower = sigma;
        sigma = std::isinf(upper) ? (sigma * 2.0) : (0.5 * (lower + upper));
      }
    }
    const double local_mean = (rho > 0.0) ? (row_sum / static_cast<double>(row_cnt)) : global_mean;
    if (sigma < 1e-3 * local_mean) sigma = 1e-3 * local_mean;
    const double inv_sig = 1.0 / sigma;

    for (int j = 0; j < k; ++j) {
      const int nb_raw = idx_ptr[cell + static_cast<std::size_t>(j) * n_cells];
      if (nb_raw == NA_INTEGER || nb_raw < 1 || nb_raw > n_cells) continue;
      const double d = dist_ptr[cell + static_cast<std::size_t>(j) * n_cells];
      if (Rcpp::NumericVector::is_na(d) || std::isnan(d)) continue;
      const double delta = d - rho;
      const double w = (delta <= 0.0) ? 1.0 : std::exp(-delta * inv_sig);
      if (std::isfinite(w) && w != 0.0) {
        triplets.emplace_back(cell, nb_raw - 1, w);
      }
    }
  }

  Eigen::SparseMatrix<double> D(n_cells, n_cells);
  D.setFromTriplets(triplets.begin(), triplets.end());
  D.makeCompressed();
  Eigen::SparseMatrix<double> DT = D.transpose();
  Eigen::SparseMatrix<double> res = D + DT - D.cwiseProduct(DT);
  res.prune(0.0, 0.0);
  res.makeCompressed();

  const int nnz = static_cast<int>(res.nonZeros());
  IntegerVector out_i(nnz);
  IntegerVector out_p(n_cells + 1);
  NumericVector out_x(nnz);
  const int* op = res.outerIndexPtr();
  const int* ii = res.innerIndexPtr();
  const double* vx = res.valuePtr();
  std::copy(op, op + n_cells + 1, out_p.begin());
  std::copy(ii, ii + nnz, out_i.begin());
  std::copy(vx, vx + nnz, out_x.begin());

  S4 mat("dgCMatrix");
  mat.slot("i") = out_i;
  mat.slot("p") = out_p;
  mat.slot("x") = out_x;
  mat.slot("Dim") = IntegerVector::create(n_cells, n_cells);
  mat.slot("Dimnames") = List::create(R_NilValue, R_NilValue);
  mat.slot("factors") = List::create();
  return mat;
}
