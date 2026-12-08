// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include <algorithm>
#include <cmath>
#include <limits>

using namespace Rcpp;

namespace {

inline bool velocity_value_missing(double v) {
  return R_IsNA(v) || R_IsNaN(v) || !std::isfinite(v);
}

struct VelocityWorkspace {
  arma::mat positions;
  arma::vec times;
  arma::vec distances;
  arma::vec weights;
  arma::rowvec velocity;

  VelocityWorkspace(int k, int dims) :
    positions(k, dims, arma::fill::none), times(k, arma::fill::none),
    distances(k, arma::fill::none), weights(k, arma::fill::none),
    velocity(dims, arma::fill::none) {}
};

int pseudotime_neighbor_differences(
    int i,
    const arma::mat& x_emb,
    const arma::vec& pseudotime,
    const IntegerMatrix& neighbors,
    int k_use,
    VelocityWorkspace& work
) {
  const int n_dims = x_emb.n_cols;
  int n_valid = 0;
  const double self_time = pseudotime(i);
  for (int j = 0; j < k_use; ++j) {
    const int label = neighbors(i, j);
    if (label == NA_INTEGER || label < 1 ||
        label > static_cast<int>(x_emb.n_rows)) break;
    const int nb = label - 1;
    work.times(j) = pseudotime(nb) - self_time;

    double d2 = 0.0;
    for (int dim = 0; dim < n_dims; ++dim) {
      const double delta = x_emb(nb, dim) - x_emb(i, dim);
      work.positions(j, dim) = delta;
      d2 += delta * delta;
    }
    const double distance = std::sqrt(std::max(d2, 0.0));
    work.distances(j) = distance < 1e-15 ? 1e-10 : distance;
    ++n_valid;
  }
  return n_valid;
}

void velocity_knn_single(VelocityWorkspace& work, int n_valid) {
  for (int j = 0; j < n_valid; ++j) {
    double weight = work.times(j) / work.distances(j);
    if (velocity_value_missing(weight)) weight = 0.0;
    for (arma::uword dim = 0; dim < work.velocity.n_elem; ++dim) {
      work.velocity(dim) += work.positions(j, dim) * weight;
    }
  }
  work.velocity /= static_cast<double>(n_valid);
}

void velocity_gradient_single(VelocityWorkspace& work, int n_valid, double smooth) {
  const arma::vec dists(work.distances.memptr(), n_valid, false, true);
  double sigma = arma::mean(dists) * smooth;
  if (sigma < 1e-15) sigma = 1e-10;
  const double neg_half_sigma2_inv = -0.5 / (sigma * sigma);

  double abs_sum = 0.0;
  for (int j = 0; j < n_valid; ++j) {
    const double gaussian = std::exp(dists(j) * dists(j) * neg_half_sigma2_inv);
    const double weight = gaussian * work.times(j);
    work.weights(j) = weight;
    abs_sum += std::abs(weight);
  }
  abs_sum += 1e-10;

  for (int j = 0; j < n_valid; ++j) {
    const double weight = work.weights(j);
    for (arma::uword dim = 0; dim < work.velocity.n_elem; ++dim) {
      work.velocity(dim) += work.positions(j, dim) * weight;
    }
  }
  work.velocity /= abs_sum;
}

void normalize_velocity_rows(arma::mat& v_emb) {
  const int n_cells = v_emb.n_rows;
  const int n_dims = v_emb.n_cols;

  arma::vec norms(n_cells);
  double sum_norm = 0.0;
  int n_nonzero = 0;

  for (int i = 0; i < n_cells; ++i) {
    double n2 = 0.0;
    for (int dim = 0; dim < n_dims; ++dim) {
      double val = v_emb(i, dim);
      n2 += val * val;
    }
    double n = std::sqrt(n2);
    norms(i) = n;
    if (n > 0) {
      sum_norm += n;
      ++n_nonzero;
    }
  }

  double mean_norm = (n_nonzero > 0) ? sum_norm / static_cast<double>(n_nonzero) : 1.0;

  for (int i = 0; i < n_cells; ++i) {
    double n = norms(i);
    if (n < 1e-15) {
      n = 1.0;
    }
    double scale = mean_norm / n;
    for (int dim = 0; dim < n_dims; ++dim) {
      v_emb(i, dim) *= scale;
    }
  }
}

template <typename Velocity>
NumericMatrix pseudotime_velocity_matrix(
    NumericMatrix& x_emb,
    NumericVector& pseudotime,
    const IntegerMatrix& neighbors,
    bool normalize,
    Velocity velocity
) {
  const int n_cells = x_emb.nrow();
  const int n_dims = x_emb.ncol();
  const int k_use = neighbors.ncol();

  if (pseudotime.size() != n_cells) {
    thisutils::log_message("pseudotime length must equal number of rows in x_emb", "error");
  }
  if (neighbors.nrow() != n_cells) {
    thisutils::log_message("neighbors must have the same number of rows as x_emb", "error");
  }

  arma::mat emb(x_emb.begin(), n_cells, n_dims, false);
  arma::vec pt(pseudotime.begin(), n_cells, false);

  NumericMatrix result(n_cells, n_dims);
  arma::mat v_emb(result.begin(), n_cells, n_dims, false, true);
  VelocityWorkspace work(k_use, n_dims);

  for (int i = 0; i < n_cells; ++i) {
    const int n_valid = pseudotime_neighbor_differences(i, emb, pt, neighbors, k_use, work);
    if (n_valid == 0) continue;
    work.velocity.zeros();
    velocity(work, n_valid);
    if (work.velocity.is_finite()) v_emb.row(i) = work.velocity;
  }

  if (normalize) {
    normalize_velocity_rows(v_emb);
  }

  List dimnames = x_emb.attr("dimnames");
  if (dimnames.size() > 0 && !Rf_isNull(dimnames[0])) {
    result.attr("dimnames") = List::create(dimnames[0], R_NilValue);
  }

  return result;
}

}

// [[Rcpp::export]]
NumericMatrix pseudotime_velocity_knn(
    NumericMatrix x_emb,
    NumericVector pseudotime,
    IntegerMatrix neighbors,
    bool normalize = true
) {
  return pseudotime_velocity_matrix(x_emb, pseudotime, neighbors, normalize, velocity_knn_single);
}

// [[Rcpp::export]]
NumericMatrix pseudotime_velocity_gradient(
    NumericMatrix x_emb,
    NumericVector pseudotime,
    IntegerMatrix neighbors,
    double smooth = 0.5,
    bool normalize = true
) {
  return pseudotime_velocity_matrix(
    x_emb, pseudotime, neighbors, normalize,
    [smooth](VelocityWorkspace& work, int n_valid) {
      velocity_gradient_single(work, n_valid, smooth);
    }
  );
}
