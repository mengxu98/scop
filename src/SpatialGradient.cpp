// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include "coordinate_index.h"
#include <optional>
#include <cstdint>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <cfloat>
#include <random>
#include <string>
#include <vector>

using namespace Rcpp;

namespace {

struct DgCSlots {
  int n_rows;
  int n_cols;
  IntegerVector row_idx;
  IntegerVector col_ptr;
  NumericVector values;
};

DgCSlots get_dgc_slots_spatial_gradient(S4 mat) {
  IntegerVector dims = mat.slot("Dim");
  IntegerVector row_idx = mat.slot("i");
  IntegerVector col_ptr = mat.slot("p");
  NumericVector values = mat.slot("x");
  if (dims.size() != 2 || col_ptr.size() != dims[1] + 1 || row_idx.size() != values.size()) {
    thisutils::log_message("expr must be a valid dgCMatrix.", "error");
  }
  return DgCSlots{dims[0], dims[1], row_idx, col_ptr, values};
}

struct Entry {
  int col;
  double value;
};

struct FitStats {
  double intercept = NA_REAL;
  double slope = NA_REAL;
  double r2 = NA_REAL;
};

struct GradientStats {
  double tot_var;
  double norm_var;
  double rel_var;
  double p_value;
};

inline bool finite2(double x, double y) {
  return std::isfinite(x) && std::isfinite(y);
}

struct LinearMoments {
  int n = 0;
  double sx = 0.0, sy = 0.0, sx2 = 0.0, sy2 = 0.0, sxy = 0.0;

  void add(double x, double y) {
    ++n;
    sx += x;
    sy += y;
    sx2 += x * x;
    sy2 += y * y;
    sxy += x * y;
  }

  double r2() const {
    const double den_x = n * sx2 - sx * sx;
    const double den_y = n * sy2 - sy * sy;
    if (n < 3 || !(den_x > 0.0) || !(den_y > 0.0)) return NA_REAL;
    double r = (n * sxy - sx * sy) / std::sqrt(den_x * den_y);
    if (r > 1.0) r = 1.0;
    if (r < -1.0) r = -1.0;
    return std::isfinite(r) ? r * r : NA_REAL;
  }
};

FitStats fit_linear(const LinearMoments& fit) {
  FitStats out;
  const double den = fit.n * fit.sx2 - fit.sx * fit.sx;
  if (fit.n < 3 || !(den > 0.0)) return out;
  out.slope = (fit.n * fit.sxy - fit.sx * fit.sy) / den;
  out.intercept = (fit.sy - out.slope * fit.sx) / fit.n;
  out.r2 = fit.r2();
  return out;
}

void normalize_minmax_into(const std::vector<double>& values, std::vector<double>& out) {
  double v_min = std::numeric_limits<double>::infinity();
  double v_max = -std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (std::isfinite(values[i])) {
      v_min = std::min(v_min, values[i]);
      v_max = std::max(v_max, values[i]);
    }
  }
  out.assign(values.size(), NA_REAL);
  if (!std::isfinite(v_min) || !std::isfinite(v_max) || !(v_max > v_min)) {
    return;
  }
  const double inv_denom = 1.0 / (v_max - v_min);
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (std::isfinite(values[i])) {
      out[i] = (values[i] - v_min) * inv_denom;
    }
  }
}

double total_variation_rescaled(const std::vector<double>& gradient) {
  double lo = std::numeric_limits<double>::infinity();
  double hi = -std::numeric_limits<double>::infinity();
  std::size_t count = 0;
  for (double value : gradient) {
    if (std::isfinite(value)) {
      lo = std::min(lo, value);
      hi = std::max(hi, value);
      ++count;
    }
  }
  if (count < 2) return NA_REAL;
  if (!(hi > lo)) return 0.0;

  const double range = hi - lo;
  double tv = 0.0, previous = NA_REAL;
  for (double value : gradient) {
    if (!std::isfinite(value)) continue;
    const double scaled = (value - lo) / range;
    if (std::isfinite(scaled) && std::isfinite(previous)) {
      tv += std::abs(scaled - previous);
    }
    previous = scaled;
  }
  return tv;
}

double relative_variation(const std::vector<double>& gradient, double tv) {
  if (!std::isfinite(tv)) {
    return NA_REAL;
  }
  double first = NA_REAL;
  double last = NA_REAL;
  for (std::size_t i = 0; i < gradient.size(); ++i) {
    if (std::isfinite(gradient[i])) {
      if (!std::isfinite(first)) {
        first = gradient[i];
      }
      last = gradient[i];
    }
  }
  if (!std::isfinite(first) || !std::isfinite(last)) {
    return NA_REAL;
  }
  const double net = std::abs(last - first);
  if (tv <= 0.0) {
    return 0.0;
  }
  return net / tv;
}

struct LocalGradientBin {
  std::vector<int> index;
  std::vector<double> eff_weight;
  bool valid = false;
};

std::vector<LocalGradientBin> prepare_local_gradient(
  const std::vector<double>& x,
  const NumericVector& centers,
  int n_bins
) {
  const int n = static_cast<int>(x.size());
  std::vector<LocalGradientBin> plan(static_cast<std::size_t>(centers.size()));
  if (n < 3) {
    return plan;
  }
  int k = static_cast<int>(std::ceil(static_cast<double>(n) / std::max(1, n_bins) * 3.0));
  k = std::max(3, std::min(n, k));
  std::vector<double> distances(static_cast<std::size_t>(n));
  std::vector<double> sorted(static_cast<std::size_t>(n));
  std::vector<double> tmp_w;
  std::vector<double> tmp_wx;
  tmp_w.reserve(static_cast<std::size_t>(k));
  tmp_wx.reserve(static_cast<std::size_t>(k));
  for (int c = 0; c < centers.size(); ++c) {
    if (!std::isfinite(centers[c])) {
      continue;
    }
    const double center = centers[c];
    for (int i = 0; i < n; ++i) {
      distances[i] = std::abs(x[i] - center);
    }
    sorted = distances;
    std::nth_element(sorted.begin(), sorted.begin() + k - 1, sorted.end());
    double bandwidth = sorted[k - 1];
    if (!(bandwidth > 0.0)) {
      bandwidth = *std::max_element(distances.begin(), distances.end());
    }
    if (!(bandwidth > 0.0)) {
      continue;
    }
    LocalGradientBin& bin = plan[c];
    tmp_w.clear();
    tmp_wx.clear();
    double sw = 0.0, sx = 0.0, sxx = 0.0;
    const double inv_bw = 1.0 / bandwidth;
    for (int i = 0; i < n; ++i) {
      const double d = distances[i] * inv_bw;
      if (d > 1.0) {
        continue;
      }
      const double u = 1.0 - d * d * d;
      const double w = u * u * u;
      const double xc = x[i] - center;
      const double wx = w * xc;
      bin.index.push_back(i);
      tmp_w.push_back(w);
      tmp_wx.push_back(wx);
      sw += w;
      sx += wx;
      sxx += wx * xc;
    }
    if (sw > 0.0) {
      const std::size_t m = bin.index.size();
      bin.eff_weight.resize(m);
      const double den = sw * sxx - sx * sx;
      if (den > 0.0) {
        const double inv_den = 1.0 / den;
        for (std::size_t j = 0; j < m; ++j) {
          bin.eff_weight[j] = (sxx * tmp_w[j] - sx * tmp_wx[j]) * inv_den;
        }
      } else {
        const double inv_sw = 1.0 / sw;
        for (std::size_t j = 0; j < m; ++j) {
          bin.eff_weight[j] = tmp_w[j] * inv_sw;
        }
      }
      bin.valid = true;
    }
  }
  return plan;
}

void local_linear_gradient(
  const std::vector<LocalGradientBin>& plan,
  const std::vector<double>& y,
  std::vector<double>& out
) {
  const double* y_ptr = y.data();
  for (std::size_t c = 0; c < plan.size(); ++c) {
    const LocalGradientBin& bin = plan[c];
    if (!bin.valid) {
      out[c] = NA_REAL;
      continue;
    }
    const int* idx_ptr = bin.index.data();
    const double* w_ptr = bin.eff_weight.data();
    const std::size_t m = bin.index.size();
    double acc = 0.0;
    for (std::size_t j = 0; j < m; ++j) {
      acc += w_ptr[j] * y_ptr[idx_ptr[j]];
    }
    out[c] = acc;
  }
}

GradientStats gradient_test(
  const std::vector<double>& x_valid,
  const std::vector<double>& y_valid,
  const std::vector<double>& gradient,
  const std::vector<LocalGradientBin>& plan,
  int n_random,
  int seed,
  int feature_index,
  std::vector<double>& random_y,
  std::vector<double>& random_gradient
) {
  GradientStats out;
  out.tot_var = total_variation_rescaled(gradient);
  out.norm_var = std::isfinite(out.tot_var) && gradient.size() > 0 ?
    out.tot_var / static_cast<double>(gradient.size()) : NA_REAL;
  out.rel_var = relative_variation(gradient, out.tot_var);
  out.p_value = NA_REAL;
  if (!std::isfinite(out.tot_var) || n_random <= 0 || x_valid.size() < 3) {
    return out;
  }

  using MT = std::mt19937;
  using MT32 = std::mersenne_twister_engine<std::uint32_t,
    MT::word_size, MT::state_size, MT::shift_size, MT::mask_bits, MT::xor_mask,
    MT::tempering_u, MT::tempering_d, MT::tempering_s, MT::tempering_b,
    MT::tempering_t, MT::tempering_c, MT::tempering_l, MT::initialization_multiplier>;
  MT32 rng(static_cast<std::uint32_t>(seed) + static_cast<std::uint32_t>(feature_index) * 104729u);
  int le = 0;
  int used = 0;
  const std::size_t n_y = y_valid.size();
  random_y.assign(y_valid.begin(), y_valid.end());
  random_gradient.resize(plan.size());
  for (int iter = 0; iter < n_random; ++iter) {
    for (std::size_t i = n_y - 1; i > 0; --i) {
      const std::uint32_t bound = static_cast<std::uint32_t>(i + 1);
      const std::uint32_t threshold = static_cast<std::uint32_t>(-bound) % bound;
      std::uint32_t r = rng();
      while (r < threshold) {
        r = rng();
      }
      const std::size_t j = static_cast<std::size_t>(r % bound);
      std::swap(random_y[i], random_y[j]);
    }
    local_linear_gradient(plan, random_y, random_gradient);
    const double random_tv = total_variation_rescaled(random_gradient);
    if (std::isfinite(random_tv)) {
      ++used;
      if (random_tv <= out.tot_var) {
        ++le;
      }
    }
  }
  if (used > 0) {
    out.p_value = static_cast<double>(le + 1) / static_cast<double>(used + 1);
  }
  return out;
}

void add_model_fit(
  const std::string& variable,
  const std::string& model,
  const std::vector<double>& gradient,
  const std::vector<double>& model_values,
  std::vector<std::string>& fit_variable,
  std::vector<std::string>& fit_model,
  std::vector<double>& fit_mae,
  std::vector<double>& fit_rmse,
  std::vector<double>& fit_r2,
  std::vector<double>& fit_slope,
  std::vector<double>& fit_intercept
) {
  double abs_sum = 0.0;
  double sq_sum = 0.0;
  LinearMoments fit;
  const std::size_t n = std::min(gradient.size(), model_values.size());
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isfinite(gradient[i]) && std::isfinite(model_values[i])) {
      const double err = gradient[i] - model_values[i];
      abs_sum += std::abs(err);
      sq_sum += err * err;
      fit.add(gradient[i], model_values[i]);
    }
  }
  if (fit.n == 0) {
    return;
  }
  fit_variable.push_back(variable);
  fit_model.push_back(model);
  fit_mae.push_back(abs_sum / static_cast<double>(fit.n));
  fit_rmse.push_back(std::sqrt(sq_sum / static_cast<double>(fit.n)));
  fit_r2.push_back(fit.r2());
  fit_slope.push_back(NA_REAL);
  fit_intercept.push_back(NA_REAL);
}

std::vector<double> annotation_distances(const NumericMatrix& coords, const LogicalVector& reference_spots) {
  const int n = coords.nrow();
  std::vector<int> refs;
  refs.reserve(n);
  for (int i = 0; i < n; ++i) {
    if (reference_spots[i] == TRUE && finite2(coords(i, 0), coords(i, 1))) {
      refs.push_back(i);
    }
  }
  if (refs.empty()) {
    thisutils::log_message("The annotation reference contains no finite spots.", "error");
  }
  std::vector<double> reference_xy;
  std::optional<scop::CoordinateIndex<double>> index;
  if (n >= 1024 && refs.size() >= 512) {
    reference_xy.reserve(refs.size() * 2);
    for (const int j : refs) {
      reference_xy.push_back(coords(j, 0));
      reference_xy.push_back(coords(j, 1));
    }
    index.emplace(reference_xy, 2, refs.size());
  }
  std::vector<double> dist(n, NA_REAL);
  for (int i = 0; i < n; ++i) {
    if ((i & 255) == 0) {
      Rcpp::checkUserInterrupt();
    }
    if (!finite2(coords(i, 0), coords(i, 1))) {
      continue;
    }
    if (reference_spots[i] == TRUE) {
      dist[i] = 0.0;
      continue;
    }
    double best = std::numeric_limits<double>::infinity();
    const double query[] = {coords(i, 0), coords(i, 1)};
    const auto check = [&](double px, double py) {
      const double dx = query[0] - px;
      const double dy = query[1] - py;
      const double d2 = dx * dx + dy * dy;
      if (d2 < best) best = d2;
    };
    if (index) {
      index->search(query, [&]() { return best; }, [&](int j) {
        const double* point = index->point(j);
        check(point[0], point[1]);
      });
    } else {
      for (const int j : refs) check(coords(j, 0), coords(j, 1));
    }
    dist[i] = std::sqrt(best);
  }
  return dist;
}

std::vector<double> trajectory_distances(const NumericMatrix& coords, const NumericMatrix& trajectory) {
  const int n = coords.nrow();
  const int k = trajectory.nrow();
  if (k < 2 || trajectory.ncol() != 2) {
    thisutils::log_message("trajectory must contain at least two x/y coordinates.", "error");
  }
  std::vector<double> seg_len(k - 1, 0.0);
  std::vector<double> cum(k - 1, 0.0);
  double total = 0.0;
  for (int s = 0; s < k - 1; ++s) {
    const double dx = trajectory(s + 1, 0) - trajectory(s, 0);
    const double dy = trajectory(s + 1, 1) - trajectory(s, 1);
    seg_len[s] = std::sqrt(dx * dx + dy * dy);
    cum[s] = total;
    total += seg_len[s];
  }
  if (!(total > 0.0)) {
    thisutils::log_message("trajectory length must be greater than zero.", "error");
  }

  std::vector<double> dist(n, NA_REAL);
  for (int i = 0; i < n; ++i) {
    if ((i & 255) == 0) {
      Rcpp::checkUserInterrupt();
    }
    if (!finite2(coords(i, 0), coords(i, 1))) {
      continue;
    }
    double best_d2 = std::numeric_limits<double>::infinity();
    double best_along = NA_REAL;
    for (int s = 0; s < k - 1; ++s) {
      if (!(seg_len[s] > 0.0)) {
        continue;
      }
      const double ax = trajectory(s, 0);
      const double ay = trajectory(s, 1);
      const double bx = trajectory(s + 1, 0);
      const double by = trajectory(s + 1, 1);
      const double vx = bx - ax;
      const double vy = by - ay;
      const double wx = coords(i, 0) - ax;
      const double wy = coords(i, 1) - ay;
      double t = (wx * vx + wy * vy) / (seg_len[s] * seg_len[s]);
      if (t < 0.0) {
        t = 0.0;
      } else if (t > 1.0) {
        t = 1.0;
      }
      const double px = ax + t * vx;
      const double py = ay + t * vy;
      const double dx = coords(i, 0) - px;
      const double dy = coords(i, 1) - py;
      const double d2 = dx * dx + dy * dy;
      if (d2 < best_d2) {
        best_d2 = d2;
        best_along = cum[s] + t * seg_len[s];
      }
    }
    dist[i] = best_along;
  }
  return dist;
}

IntegerVector make_bins(const std::vector<double>& dist, int n_bins, NumericVector& centers) {
  double d_min = std::numeric_limits<double>::infinity();
  double d_max = -std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < dist.size(); ++i) {
    if (std::isfinite(dist[i])) {
      d_min = std::min(d_min, dist[i]);
      d_max = std::max(d_max, dist[i]);
    }
  }
  if (!std::isfinite(d_min) || !std::isfinite(d_max)) {
    thisutils::log_message("No finite spatial distances are available.", "error");
  }
  if (!(d_max > d_min)) {
    n_bins = 1;
  }
  IntegerVector bins(dist.size(), NA_INTEGER);
  NumericVector sums(n_bins);
  IntegerVector counts(n_bins);
  for (std::size_t i = 0; i < dist.size(); ++i) {
    if (!std::isfinite(dist[i])) {
      continue;
    }
    int bin = 0;
    if (n_bins > 1) {
      bin = static_cast<int>(std::floor((dist[i] - d_min) / (d_max - d_min) * n_bins));
      if (bin >= n_bins) {
        bin = n_bins - 1;
      }
      if (bin < 0) {
        bin = 0;
      }
    }
    bins[i] = bin;
    sums[bin] += dist[i];
    counts[bin] += 1;
  }
  centers = NumericVector(n_bins, NA_REAL);
  for (int bin = 0; bin < n_bins; ++bin) {
    if (counts[bin] > 0) {
      centers[bin] = sums[bin] / counts[bin];
    }
  }
  return bins;
}

}

// [[Rcpp::export]]
List spatial_gradient_screening_cpp(
  S4 expr,
  NumericMatrix coords,
  LogicalVector reference_spots,
  NumericMatrix trajectory,
  CharacterVector variables,
  std::string mode,
  int n_bins = 50,
  int n_random = 0,
  int seed = 123,
  int min_spots = 3
) {
  DgCSlots mat = get_dgc_slots_spatial_gradient(expr);
  if (coords.nrow() != mat.n_cols || coords.ncol() != 2) {
    thisutils::log_message("coords must have one x/y row per expression column.", "error");
  }
  if (variables.size() != mat.n_rows) {
    thisutils::log_message("variables must contain one name per expression row.", "error");
  }
  if (n_bins < 1) {
    thisutils::log_message("n_bins must be positive.", "error");
  }
  if (n_random < 0) {
    thisutils::log_message("n_random must be non-negative.", "error");
  }
  if (min_spots < 1) {
    thisutils::log_message("min_spots must be positive.", "error");
  }

  std::vector<std::size_t> row_counts(static_cast<std::size_t>(mat.n_rows), 0);
  for (int col = 0; col < mat.n_cols; ++col) {
    for (int ptr = mat.col_ptr[col]; ptr < mat.col_ptr[col + 1]; ++ptr) {
      const int row = mat.row_idx[ptr];
      if (row < 0 || row >= mat.n_rows) {
        thisutils::log_message("expr row index is out of bounds.", "error");
      }
      const double value = mat.values[ptr];
      if (std::isfinite(value) && value != 0.0) {
        ++row_counts[static_cast<std::size_t>(row)];
      }
    }
  }
  std::vector<std::vector<Entry> > rows(static_cast<std::size_t>(mat.n_rows));
  for (int row = 0; row < mat.n_rows; ++row) {
    if (row_counts[static_cast<std::size_t>(row)] > 0) {
      rows[static_cast<std::size_t>(row)].reserve(row_counts[static_cast<std::size_t>(row)]);
    }
  }
  for (int col = 0; col < mat.n_cols; ++col) {
    for (int ptr = mat.col_ptr[col]; ptr < mat.col_ptr[col + 1]; ++ptr) {
      const double value = mat.values[ptr];
      if (std::isfinite(value) && value != 0.0) {
        rows[static_cast<std::size_t>(mat.row_idx[ptr])].push_back(Entry{col, value});
      }
    }
  }

  std::vector<double> dist = mode == "annotation" ?
    annotation_distances(coords, reference_spots) :
    trajectory_distances(coords, trajectory);

  NumericVector bin_centers;
  IntegerVector bins = make_bins(dist, n_bins, bin_centers);
  int n_nonempty_bins = 0;
  for (int b = 0; b < bin_centers.size(); ++b) {
    if (std::isfinite(bin_centers[b])) {
      ++n_nonempty_bins;
    }
  }

  const std::size_t n_rows_sz = static_cast<std::size_t>(mat.n_rows);
  const std::size_t fit_cap = n_rows_sz * 5u;
  const std::size_t sc_cap = n_rows_sz * static_cast<std::size_t>(std::max(1, n_nonempty_bins));

  std::vector<std::string> sig_variable; sig_variable.reserve(n_rows_sz);
  std::vector<double> sig_tot_var; sig_tot_var.reserve(n_rows_sz);
  std::vector<double> sig_norm_var; sig_norm_var.reserve(n_rows_sz);
  std::vector<double> sig_rel_var; sig_rel_var.reserve(n_rows_sz);
  std::vector<double> sig_p; sig_p.reserve(n_rows_sz);
  std::vector<int> sig_n; sig_n.reserve(n_rows_sz);
  std::vector<int> sig_n_nonzero; sig_n_nonzero.reserve(n_rows_sz);
  std::vector<double> sig_linear_r2; sig_linear_r2.reserve(n_rows_sz);
  std::vector<double> sig_linear_slope; sig_linear_slope.reserve(n_rows_sz);
  std::vector<double> sig_linear_intercept; sig_linear_intercept.reserve(n_rows_sz);

  std::vector<std::string> fit_variable; fit_variable.reserve(fit_cap);
  std::vector<std::string> fit_model; fit_model.reserve(fit_cap);
  std::vector<double> fit_mae; fit_mae.reserve(fit_cap);
  std::vector<double> fit_rmse; fit_rmse.reserve(fit_cap);
  std::vector<double> fit_r2; fit_r2.reserve(fit_cap);
  std::vector<double> fit_slope; fit_slope.reserve(fit_cap);
  std::vector<double> fit_intercept; fit_intercept.reserve(fit_cap);

  std::vector<std::string> sc_variable; sc_variable.reserve(sc_cap);
  std::vector<double> sc_distance; sc_distance.reserve(sc_cap);
  std::vector<double> sc_value; sc_value.reserve(sc_cap);
  std::vector<double> sc_estimate; sc_estimate.reserve(sc_cap);
  std::vector<std::string> sc_reference; sc_reference.reserve(sc_cap);
  std::vector<std::string> sc_mode; sc_mode.reserve(sc_cap);

  std::vector<double> x_valid;
  std::vector<int> valid_bins, positions(mat.n_cols, -1);
  x_valid.reserve(mat.n_cols);
  valid_bins.reserve(mat.n_cols);
  std::vector<int> base_bin_counts(static_cast<std::size_t>(bin_centers.size()), 0);
  LinearMoments x_moments;
  for (int col = 0; col < mat.n_cols; ++col) {
    if (std::isfinite(dist[col])) {
      positions[col] = static_cast<int>(x_valid.size());
      x_valid.push_back(dist[col]);
      const int bin = bins[col];
      valid_bins.push_back(bin);
      if (bin != NA_INTEGER) {
        ++base_bin_counts[static_cast<std::size_t>(bin)];
      }
      ++x_moments.n;
      x_moments.sx += dist[col];
      x_moments.sx2 += dist[col] * dist[col];
    }
  }
  std::vector<double> y_valid(x_valid.size()), bin_values(bin_centers.size());
  const std::vector<LocalGradientBin> shared_gradient_plan = x_valid.size() >= 3 ?
    prepare_local_gradient(x_valid, bin_centers, n_bins) :
    std::vector<LocalGradientBin>();
  std::vector<double> gradient(shared_gradient_plan.size(), NA_REAL);
  std::vector<double> gradient_scaled(shared_gradient_plan.size(), NA_REAL);
  std::vector<double> model_linear_raw(bin_centers.size(), NA_REAL);
  std::vector<double> model_linear(bin_centers.size(), NA_REAL);
  std::vector<double> random_y;
  std::vector<double> random_gradient;
  if (n_random > 0 && x_valid.size() >= 3) {
    random_y.resize(x_valid.size());
    random_gradient.resize(shared_gradient_plan.size(), NA_REAL);
  }

  double d_min = std::numeric_limits<double>::infinity();
  double d_max = -std::numeric_limits<double>::infinity();
  for (double d : bin_centers) {
    if (std::isfinite(d)) {
      d_min = std::min(d_min, d);
      d_max = std::max(d_max, d);
    }
  }
  const bool has_range = std::isfinite(d_min) && std::isfinite(d_max) && d_max > d_min;
  std::vector<double> model_ascending(bin_centers.size(), NA_REAL);
  std::vector<double> model_descending(bin_centers.size(), NA_REAL);
  std::vector<double> model_peak(bin_centers.size(), NA_REAL);
  std::vector<double> model_valley(bin_centers.size(), NA_REAL);
  if (has_range) {
    for (int bin = 0; bin < bin_centers.size(); ++bin) {
      if (!std::isfinite(bin_centers[bin])) continue;
      const double t = (bin_centers[bin] - d_min) / (d_max - d_min);
      model_ascending[bin] = t;
      model_descending[bin] = 1.0 - t;
      model_peak[bin] = 1.0 - std::abs(2.0 * t - 1.0);
      model_valley[bin] = std::abs(2.0 * t - 1.0);
    }
  }

  const double n_valid_d = static_cast<double>(x_valid.size());
  for (int row = 0; row < mat.n_rows; ++row) {
    if ((row & 31) == 0) {
      Rcpp::checkUserInterrupt();
    }
    const auto& entries = rows[static_cast<std::size_t>(row)];
    int n_nonzero = 0;
    double y_min = std::numeric_limits<double>::infinity();
    double y_max = -std::numeric_limits<double>::infinity();
    for (const auto& entry : entries) {
      if (positions[entry.col] < 0) continue;
      y_min = std::min(y_min, entry.value);
      y_max = std::max(y_max, entry.value);
      ++n_nonzero;
    }
    if (static_cast<std::size_t>(n_nonzero) < x_valid.size()) {
      y_min = std::min(y_min, 0.0);
      y_max = std::max(y_max, 0.0);
    }
    if (x_valid.size() < 3 || n_nonzero < min_spots || !std::isfinite(y_min) ||
        !std::isfinite(y_max) || !(y_max > y_min)) {
      continue;
    }
    const double inv_y_den = 1.0 / (y_max - y_min);
    const double y0 = (0.0 - y_min) * inv_y_den;
    const double y0_sq = y0 * y0;
    std::fill(y_valid.begin(), y_valid.end(), y0);
    LinearMoments moments = x_moments;
    moments.sy = n_valid_d * y0;
    moments.sy2 = n_valid_d * y0_sq;
    moments.sxy = x_moments.sx * y0;
    for (int bin = 0; bin < bin_centers.size(); ++bin) {
      bin_values[static_cast<std::size_t>(bin)] = static_cast<double>(base_bin_counts[static_cast<std::size_t>(bin)]) * y0;
    }
    for (const auto& entry : entries) {
      const int i = positions[entry.col];
      if (i < 0) continue;
      const double yi = (entry.value - y_min) * inv_y_den;
      y_valid[static_cast<std::size_t>(i)] = yi;
      const double dy = yi - y0;
      moments.sy += dy;
      moments.sy2 += yi * yi - y0_sq;
      moments.sxy += x_valid[static_cast<std::size_t>(i)] * dy;
      const int bin = valid_bins[static_cast<std::size_t>(i)];
      if (bin != NA_INTEGER) {
        bin_values[static_cast<std::size_t>(bin)] += dy;
      }
    }
    const FitStats fit = fit_linear(moments);
    local_linear_gradient(shared_gradient_plan, y_valid, gradient);
    normalize_minmax_into(gradient, gradient_scaled);
    GradientStats grad_stats = gradient_test(
      x_valid,
      y_valid,
      gradient,
      shared_gradient_plan,
      n_random,
      seed,
      row,
      random_y,
      random_gradient
    );
    if (!std::isfinite(grad_stats.tot_var)) {
      continue;
    }
    const std::string variable = as<std::string>(variables[row]);
    sig_variable.push_back(variable);
    sig_tot_var.push_back(grad_stats.tot_var);
    sig_norm_var.push_back(grad_stats.norm_var);
    sig_rel_var.push_back(grad_stats.rel_var);
    sig_p.push_back(grad_stats.p_value);
    sig_n.push_back(static_cast<int>(x_valid.size()));
    sig_n_nonzero.push_back(n_nonzero);
    sig_linear_r2.push_back(fit.r2);
    sig_linear_slope.push_back(fit.slope);
    sig_linear_intercept.push_back(fit.intercept);

    if (has_range && std::isfinite(fit.intercept) && std::isfinite(fit.slope)) {
      std::fill(model_linear_raw.begin(), model_linear_raw.end(), NA_REAL);
      for (int bin = 0; bin < bin_centers.size(); ++bin) {
        if (std::isfinite(bin_centers[bin])) {
          model_linear_raw[static_cast<std::size_t>(bin)] = fit.intercept + fit.slope * bin_centers[bin];
        }
      }
      normalize_minmax_into(model_linear_raw, model_linear);
    } else {
      std::fill(model_linear.begin(), model_linear.end(), NA_REAL);
    }
    add_model_fit(variable, "ascending", gradient_scaled, model_ascending, fit_variable, fit_model, fit_mae, fit_rmse, fit_r2, fit_slope, fit_intercept);
    add_model_fit(variable, "descending", gradient_scaled, model_descending, fit_variable, fit_model, fit_mae, fit_rmse, fit_r2, fit_slope, fit_intercept);
    add_model_fit(variable, "peak", gradient_scaled, model_peak, fit_variable, fit_model, fit_mae, fit_rmse, fit_r2, fit_slope, fit_intercept);
    add_model_fit(variable, "valley", gradient_scaled, model_valley, fit_variable, fit_model, fit_mae, fit_rmse, fit_r2, fit_slope, fit_intercept);
    add_model_fit(variable, "linear", gradient_scaled, model_linear, fit_variable, fit_model, fit_mae, fit_rmse, fit_r2, fit_slope, fit_intercept);

    for (int bin = 0; bin < bin_centers.size(); ++bin) {
      const int cnt = base_bin_counts[static_cast<std::size_t>(bin)];
      if (!std::isfinite(bin_centers[bin]) || cnt == 0) continue;
      const double bin_value = bin_values[static_cast<std::size_t>(bin)] / cnt;
      if (!std::isfinite(bin_value)) {
        continue;
      }
      sc_variable.push_back(variable);
      sc_distance.push_back(bin_centers[bin]);
      sc_value.push_back(bin_value);
      sc_estimate.push_back(gradient_scaled[static_cast<std::size_t>(bin)]);
      sc_reference.push_back(mode);
      sc_mode.push_back(mode);
    }
  }

  DataFrame significance = DataFrame::create(
    _["variable"] = sig_variable,
    _["tot_var"] = sig_tot_var,
    _["p_value"] = sig_p,
    _["fdr"] = NumericVector(sig_p.size(), NA_REAL),
    _["norm_var"] = sig_norm_var,
    _["rel_var"] = sig_rel_var,
    _["n_spots"] = sig_n,
    _["n_nonzero"] = sig_n_nonzero,
    _["linear_r2"] = sig_linear_r2,
    _["linear_slope"] = sig_linear_slope,
    _["linear_intercept"] = sig_linear_intercept,
    _["stringsAsFactors"] = false
  );
  DataFrame model_fits = DataFrame::create(
    _["variable"] = fit_variable,
    _["model"] = fit_model,
    _["mae"] = fit_mae,
    _["rmse"] = fit_rmse,
    _["r2"] = fit_r2,
    _["slope"] = fit_slope,
    _["intercept"] = fit_intercept,
    _["stringsAsFactors"] = false
  );
  DataFrame screening = DataFrame::create(
    _["variable"] = sc_variable,
    _["distance"] = sc_distance,
    _["value"] = sc_value,
    _["estimate"] = sc_estimate,
    _["reference"] = sc_reference,
    _["mode"] = sc_mode,
    _["stringsAsFactors"] = false
  );

  return List::create(
    _["screening"] = screening,
    _["significance"] = significance,
    _["model_fits"] = model_fits
  );
}
