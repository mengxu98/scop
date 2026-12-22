#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "thread_utils.h"
#include <cmath>
#include <algorithm>
#include <numeric>
#include <vector>
#include <limits>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// [[Rcpp::export]]
List scanpy_normalize_cpp(
    NumericMatrix spliced,
    NumericMatrix unspliced,
    NumericVector initial_spliced_totals,
    NumericVector initial_unspliced_totals)
{
  int n_genes = spliced.nrow();
  int n_cells = spliced.ncol();
  if (unspliced.nrow() != n_genes || unspliced.ncol() != n_cells)
    thisutils::log_message("spliced and unspliced must have identical dimensions", "error");
  if (initial_spliced_totals.size() != n_cells || initial_unspliced_totals.size() != n_cells)
    thisutils::log_message("initial totals must match n_cells", "error");

  std::vector<double> sorted_s(n_cells), sorted_u(n_cells);
  for (int c = 0; c < n_cells; ++c) {
    sorted_s[c] = initial_spliced_totals[c];
    sorted_u[c] = initial_unspliced_totals[c];
  }
  std::sort(sorted_s.begin(), sorted_s.end());
  std::sort(sorted_u.begin(), sorted_u.end());
  const bool even = n_cells % 2 == 0;
  const int mid = n_cells / 2;
  double median_s = even
    ? 0.5 * (sorted_s[mid - 1] + sorted_s[mid])
    : sorted_s[mid];
  double median_u = even
    ? 0.5 * (sorted_u[mid - 1] + sorted_u[mid])
    : sorted_u[mid];
  if (median_s <= 0) median_s = 1.0;
  if (median_u <= 0) median_u = 1.0;

  for (int c = 0; c < n_cells; ++c) {
    double scale_s = initial_spliced_totals[c] > 0
      ? median_s / initial_spliced_totals[c] : 1.0;
    double scale_u = initial_unspliced_totals[c] > 0
      ? median_u / initial_unspliced_totals[c] : 1.0;
    for (int g = 0; g < n_genes; ++g) {
      spliced(g, c) *= scale_s;
      unspliced(g, c) *= scale_u;
    }
  }

  return List::create(
    _["spliced_norm"] = spliced,
    _["unspliced_norm"] = unspliced
  );
}



// [[Rcpp::export]]
List scanpy_knn_cpp(
    NumericMatrix coords,
    int n_neighbors = 10,
    bool exclude_self = true,
    int n_threads = 0)
{
  int n_cells = coords.nrow();
  int n_dims = coords.ncol();
  if (n_neighbors > n_cells) n_neighbors = n_cells;
  const int threads = omp_thread_count(n_threads, n_cells);
  (void)threads;

  IntegerMatrix idx(n_cells, n_neighbors);
  NumericMatrix dist(n_cells, n_neighbors);

  const auto dist_less = [](const std::pair<double, int>& a,
                            const std::pair<double, int>& b) {
    if (a.first < b.first) return true;
    if (a.first > b.first) return false;
    return a.second < b.second;
  };
  const int keep = std::min(n_neighbors, std::max(0, n_cells - static_cast<int>(exclude_self)));
  const bool bounded = n_dims > 0 && keep > 0 && keep <= n_cells / 2 &&
    std::all_of(coords.begin(), coords.end(), [](double v) { return std::isfinite(v); });
  std::vector<double> rows;
  if (bounded) {
    rows.resize(coords.size());
    for (int i = 0; i < n_cells; ++i) {
      for (int d = 0; d < n_dims; ++d) rows[static_cast<std::size_t>(i) * n_dims + d] = coords(i, d);
    }
  }

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) schedule(static)
#endif
  for (int i = 0; i < n_cells; ++i) {
    std::vector<std::pair<double, int>> dists;
    if (bounded) {
      dists.reserve(keep);
      const double* query = rows.data() + static_cast<std::size_t>(i) * n_dims;
      double bound = std::numeric_limits<double>::infinity();
      for (int j = 0; j < n_cells; ++j) {
        if (exclude_self && j == i) continue;
        const double* candidate = rows.data() + static_cast<std::size_t>(j) * n_dims;
        double d = 0.0;
        for (int dim = 0; dim < n_dims; ++dim) {
          double delta = query[dim] - candidate[dim];
          d += delta * delta;
          if (d > bound) break;
        }
        if (static_cast<int>(dists.size()) < keep) {
          dists.emplace_back(d, j);
          std::push_heap(dists.begin(), dists.end(), dist_less);
        } else if (d < bound) {
          std::pop_heap(dists.begin(), dists.end(), dist_less);
          dists.back() = {d, j};
          std::push_heap(dists.begin(), dists.end(), dist_less);
        }
        if (static_cast<int>(dists.size()) == keep) bound = dists.front().first;
      }
      std::sort_heap(dists.begin(), dists.end(), dist_less);
    } else if (keep > 0) {
      dists.reserve(n_cells);
      for (int j = 0; j < n_cells; ++j) {
        if (exclude_self && j == i) continue;
        double d = 0.0;
        for (int dim = 0; dim < n_dims; ++dim) {
          double delta = coords(i, dim) - coords(j, dim);
          d += delta * delta;
        }
        dists.emplace_back(d, j);
      }
      std::partial_sort(dists.begin(), dists.begin() + keep, dists.end(), dist_less);
    }

    for (int k = 0; k < keep; ++k) {
      idx(i, k) = dists[k].second + 1;
      dist(i, k) = std::sqrt(dists[k].first);
    }
    for (int k = keep; k < n_neighbors; ++k) {
      idx(i, k) = NA_INTEGER;
      dist(i, k) = NA_REAL;
    }
  }

  return List::create(_["idx"] = idx, _["dist"] = dist);
}

