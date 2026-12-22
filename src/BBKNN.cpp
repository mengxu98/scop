#include <Rcpp.h>
#include <thisutils/log_message.h>
#include <cmath>
#include <algorithm>
#include <utility>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export]]
List bbknn_fuzzy_membership_cpp(
    const IntegerMatrix& index,
    const NumericMatrix& distance,
    double local_connectivity = 1.0,
    double bandwidth = 1.0) {
  const int n = index.nrow();
  const int k = index.ncol();
  if (distance.nrow() != n || distance.ncol() != k || n < 2 || k < 2 ||
      local_connectivity < 0.0 || bandwidth <= 0.0) {
    thisutils::log_message("invalid BBKNN fuzzy-membership inputs", "error");
  }
  IntegerMatrix sorted_index(n, k);
  NumericMatrix sorted_distance(n, k);
  NumericMatrix membership(n, k);
  std::vector<std::pair<double, int> > neighbors(k);
  std::vector<double> nonzero;
  nonzero.reserve(k);
  const double target = std::log2(static_cast<double>(k)) * bandwidth;

  for (int row = 0; row < n; ++row) {
    for (int column = 0; column < k; ++column) {
      const int neighbor = index(row, column);
      const double d = distance(row, column);
      if (neighbor < 1 || neighbor > n || !R_finite(d) || d < 0.0) {
        thisutils::log_message("BBKNN neighbors contain invalid indices or distances", "error");
      }
      neighbors[column] = std::make_pair(d, neighbor);
    }
    std::stable_sort(
        neighbors.begin(), neighbors.end(),
        [](const std::pair<double, int>& left,
           const std::pair<double, int>& right) {
          if (left.first < right.first) return true;
          if (left.first > right.first) return false;
          return left.second < right.second;
        });

    nonzero.clear();
    for (int column = 0; column < k; ++column) {
      sorted_distance(row, column) = neighbors[column].first;
      sorted_index(row, column) = neighbors[column].second;
      if (neighbors[column].first > 0.0) {
        nonzero.push_back(neighbors[column].first);
      }
    }

    double rho = 0.0;
    if (!nonzero.empty()) {
      const int integer_connectivity =
          static_cast<int>(std::floor(local_connectivity));
      const double interpolation =
          local_connectivity - integer_connectivity;
      if (integer_connectivity > 0) {
        const int rho_index =
            std::min(integer_connectivity - 1,
                     static_cast<int>(nonzero.size()) - 1);
        rho = nonzero[rho_index];
        if (interpolation > 1e-5 &&
            rho_index + 1 < static_cast<int>(nonzero.size())) {
          rho += interpolation *
                 (nonzero[rho_index + 1] - nonzero[rho_index]);
        }
      } else {
        rho = interpolation * nonzero[0];
      }
    }

    double lower = 0.0;
    double upper = R_PosInf;
    double sigma = 1.0;
    for (int iteration = 0; iteration < 64; ++iteration) {
      double probability_sum = 0.0;
      for (int column = 1; column < k; ++column) {
        const double shifted = sorted_distance(row, column) - rho;
        probability_sum += shifted > 0.0 ? std::exp(-shifted / sigma) : 1.0;
      }
      if (std::abs(probability_sum - target) < 1e-5) {
        break;
      }
      if (probability_sum > target) {
        upper = sigma;
        sigma = (lower + upper) / 2.0;
      } else {
        lower = sigma;
        sigma = R_finite(upper) ? (lower + upper) / 2.0 : sigma * 2.0;
      }
    }
    double mean_distance = 0.0;
    for (int column = 0; column < k; ++column) {
      mean_distance += sorted_distance(row, column);
    }
    mean_distance /= static_cast<double>(k);
    sigma = std::max(sigma, 1e-3 * mean_distance);

    for (int column = 0; column < k; ++column) {
      if (sorted_index(row, column) == row + 1) {
        membership(row, column) = 0.0;
      } else {
        const double shifted = sorted_distance(row, column) - rho;
        membership(row, column) =
            shifted <= 0.0 ? 1.0 : std::exp(-shifted / sigma);
      }
    }
  }
  return List::create(
      _["idx"] = sorted_index,
      _["distance"] = sorted_distance,
      _["membership"] = membership
  );
}
