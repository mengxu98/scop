#include <array>
#include <Rcpp.h>
#include <R_ext/Random.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

double rbits(int bits) {
  int_least64_t v = 0;
  for (int n = 0; n <= bits; n += 16) {
    int v1 = (int) std::floor(unif_rand() * 65536.0);
    v = 65536 * v + v1;
  }
  const int_least64_t one64 = 1L;
  return static_cast<double>(v & ((one64 << bits) - 1));
}

double r_unif_index(double dn, bool rounding, int bits) {
  if (rounding) {
    return std::floor(dn * unif_rand());
  }
  if (dn <= 0.0) {
    return 0.0;
  }
  double dv;
  do {
    dv = rbits(bits);
  } while (dn <= dv);
  return dv;
}

struct MoranObservedWeights {
  const double* data = nullptr;
  int n = 0;
  std::vector<double> rs;
  std::vector<int> edge_i;
  std::vector<int> edge_j;
  std::vector<double> values;
  double sum = 0.0;
  bool sparse = true;
  double get(std::size_t idx) const { return data[idx] / rs[idx % n]; }
};

MoranObservedWeights prepare_observed_weights_dense(const NumericMatrix& weight, int n) {
  MoranObservedWeights out;
  out.data = weight.begin();
  out.n = n;
  out.rs.assign(n, 0.0);
  const std::size_t size = static_cast<std::size_t>(n) * n;
  const std::size_t edge_limit = size / 8;
  for (int j = 0; j < n; ++j) {
    const std::size_t col_off = static_cast<std::size_t>(j) * n;
    for (int i = 0; i < n; ++i) {
      const double value = out.data[col_off + i];
      out.rs[i] += value;
      if (out.sparse && value != 0.0) {
        if (out.edge_i.size() == edge_limit) {
          std::vector<int>().swap(out.edge_i);
          std::vector<int>().swap(out.edge_j);
          out.sparse = false;
        } else {
          out.edge_i.push_back(i);
          out.edge_j.push_back(j);
        }
      }
    }
  }
  for (auto& sum : out.rs) {
    if (!std::isfinite(sum)) out.sparse = false;
    if (sum == 0.0) sum = 1.0;
  }
  long double sum = 0.0L;
  if (out.sparse) {
    const std::size_t ne = out.edge_i.size();
    out.values.resize(ne);
    for (std::size_t e = 0; e < ne; ++e) {
      const int i = out.edge_i[e];
      const int j = out.edge_j[e];
      const double w = out.data[static_cast<std::size_t>(j) * n + i] / out.rs[i];
      out.values[e] = w;
      sum += static_cast<long double>(w);
    }
  } else {
    out.edge_i.clear();
    out.edge_j.clear();
    out.values.resize(size);
    for (int j = 0; j < n; ++j) {
      const std::size_t col_off = static_cast<std::size_t>(j) * n;
      for (int i = 0; i < n; ++i) {
        const double w = out.data[col_off + i] / out.rs[i];
        out.values[col_off + i] = w;
        sum += static_cast<long double>(w);
      }
    }
  }
  out.sum = static_cast<double>(sum);
  return out;
}

MoranObservedWeights prepare_observed_weights_sparse(const S4& weight, int n) {
  IntegerVector dims = weight.slot("Dim");
  if (dims.size() != 2 || dims[0] != n || dims[1] != n) {
    stop("weight must be a square matrix matching the expression columns");
  }
  IntegerVector i_vec = weight.slot("i");
  IntegerVector p_vec = weight.slot("p");
  NumericVector x_vec = weight.slot("x");
  const int* row_idx = i_vec.begin();
  const int* col_ptr = p_vec.begin();
  const double* vals = x_vec.begin();

  MoranObservedWeights out;
  out.data = nullptr;
  out.n = n;
  out.rs.assign(n, 0.0);

  std::size_t nnz_pos = 0;
  for (int j = 0; j < n; ++j) {
    for (int k = col_ptr[j]; k < col_ptr[j + 1]; ++k) {
      const double v = vals[k];
      out.rs[row_idx[k]] += v;
      if (v != 0.0) ++nnz_pos;
    }
  }
  bool all_finite = true;
  for (auto& s : out.rs) {
    if (!std::isfinite(s)) all_finite = false;
    if (s == 0.0) s = 1.0;
  }

  if (all_finite) {
    out.sparse = true;
    out.edge_i.reserve(nnz_pos);
    out.edge_j.reserve(nnz_pos);
    out.values.reserve(nnz_pos);
    long double sum = 0.0L;
    for (int j = 0; j < n; ++j) {
      for (int k = col_ptr[j]; k < col_ptr[j + 1]; ++k) {
        const double v = vals[k];
        if (v != 0.0) {
          const int i = row_idx[k];
          const double w = v / out.rs[i];
          out.edge_i.push_back(i);
          out.edge_j.push_back(j);
          out.values.push_back(w);
          sum += static_cast<long double>(w);
        }
      }
    }
    out.sum = static_cast<double>(sum);
  } else {
    out.sparse = false;
    const std::size_t size = static_cast<std::size_t>(n) * n;
    out.values.assign(size, 0.0);
    for (int j = 0; j < n; ++j) {
      const std::size_t col_off = static_cast<std::size_t>(j) * n;
      for (int k = col_ptr[j]; k < col_ptr[j + 1]; ++k) {
        out.values[col_off + row_idx[k]] = vals[k];
      }
    }
    long double sum = 0.0L;
    for (int j = 0; j < n; ++j) {
      const std::size_t col_off = static_cast<std::size_t>(j) * n;
      for (int i = 0; i < n; ++i) {
        const double w = out.values[col_off + i] / out.rs[i];
        out.values[col_off + i] = w;
        sum += static_cast<long double>(w);
      }
    }
    out.sum = static_cast<double>(sum);
  }
  return out;
}

double moran_i_centered(
    const double* centered,
    int n,
    const MoranObservedWeights& weights
) {
  bool complete = true;
  long double v_l = 0.0L;
  for (int i = 0; i < n; ++i) {
    complete = complete && std::isfinite(centered[i]);
    v_l += static_cast<long double>(centered[i]) * centered[i];
  }
  double v = static_cast<double>(v_l);
  if (v <= 0.0) {
    return NA_REAL;
  }
  long double cv_l = 0.0L;
  if (weights.sparse && complete) {
    const std::size_t ne = weights.values.size();
    const int* ei = weights.edge_i.data();
    const int* ej = weights.edge_j.data();
    const double* ev = weights.values.data();
    for (std::size_t e = 0; e < ne; ++e) {
      cv_l += static_cast<long double>(ev[e]) * centered[ei[e]] * centered[ej[e]];
    }
  } else if (weights.sparse && weights.data == nullptr) {
    // Non-finite centered values propagate NaN/NA cleanly without dense weight storage.
    cv_l = v_l;
  } else {
    for (int j = 0; j < n; ++j) {
      const std::size_t col_off = static_cast<std::size_t>(j) * n;
      for (int i = 0; i < n; ++i) {
        const std::size_t idx = col_off + i;
        const double wn = weights.sparse ? (weights.data[idx] / weights.rs[i]) : weights.values[idx];
        cv_l += static_cast<long double>(wn) * centered[i] * centered[j];
      }
    }
  }
  double cv = static_cast<double>(cv_l);
  return (static_cast<double>(n) / weights.sum) * (cv / v);
}


struct MoranEdge {
  int i;
  int j;
  double weight;
};

template <std::size_t Lanes>
void moran_permutation_batch(
    const double* z, const int* sample_indices, int n,
    const std::vector<MoranEdge>& edges, double S0,
    std::vector<std::array<double, Lanes>>& centered,
    std::vector<double>& sim
) {
  std::array<long double, Lanes> sums{};
  for (int i = 0; i < n; ++i) {
    for (std::size_t lane = 0; lane < Lanes; ++lane) {
      const double v = z[sample_indices[lane * n + i]];
      centered[i][lane] = v;
      sums[lane] += static_cast<long double>(v);
    }
  }
  std::array<double, Lanes> means, variances{}, numerators{};
  for (std::size_t lane = 0; lane < Lanes; ++lane) {
    means[lane] = static_cast<double>(sums[lane] / static_cast<long double>(n));
  }
  for (int i = 0; i < n; ++i) {
    for (std::size_t lane = 0; lane < Lanes; ++lane) {
      auto& value = centered[i][lane];
      value -= means[lane];
      variances[lane] += value * value;
    }
  }
  for (const auto& edge : edges) {
    const auto& left = centered[edge.i];
    const auto& right = centered[edge.j];
    for (std::size_t lane = 0; lane < Lanes; ++lane) {
      numerators[lane] += edge.weight * left[lane] * right[lane];
    }
  }
  for (std::size_t lane = 0; lane < Lanes; ++lane) {
    if (variances[lane] <= 0.0) continue;
    const double statistic = (static_cast<double>(n) / S0) *
      (numerators[lane] / variances[lane]);
    if (!std::isnan(statistic)) sim.push_back(statistic);
  }
}

std::vector<MoranEdge> nonzero_edges(const MoranObservedWeights& weights, int n) {
  std::vector<MoranEdge> edges;
  if (weights.sparse) {
    const std::size_t ne = weights.values.size();
    edges.reserve(ne);
    for (std::size_t e = 0; e < ne; ++e) {
      const double value = weights.values[e];
      if (value != 0.0) edges.push_back({weights.edge_i[e], weights.edge_j[e], value});
    }
    std::sort(edges.begin(), edges.end(), [](const MoranEdge& a, const MoranEdge& b) {
      return a.i == b.i ? a.j < b.j : a.i < b.i;
    });
  } else {
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        const double weight = weights.values[static_cast<std::size_t>(j) * n + i];
        if (weight != 0.0) edges.push_back({i, j, weight});
      }
    }
  }
  return edges;
}

}

struct MoranWeightStats {
  double s1;
  double s2;
  double expected;
  double c1;
  double c2;
  double inv_denom;
  double exp2;
};

inline MoranWeightStats compute_moran_weight_stats(
    int n, const MoranObservedWeights& weights
) {
  long double s1_l = 0.0L;
  long double s2_l = 0.0L;
  std::vector<double> rs(n, 0.0), cs(n, 0.0);
  if (weights.sparse) {
    struct UnorderedEdge {
      int a;
      int b;
      double w;
    };
    const std::size_t ne = weights.values.size();
    std::vector<UnorderedEdge> uedges;
    uedges.reserve(ne);
    for (std::size_t e = 0; e < ne; ++e) {
      const int i = weights.edge_i[e];
      const int j = weights.edge_j[e];
      const double w = weights.values[e];
      rs[i] += w;
      cs[j] += w;
      uedges.push_back({i <= j ? i : j, i <= j ? j : i, w});
    }
    std::sort(uedges.begin(), uedges.end(), [](const UnorderedEdge& x, const UnorderedEdge& y) {
      return x.a != y.a ? x.a < y.a : x.b < y.b;
    });
    std::size_t idx = 0;
    while (idx < ne) {
      const int a = uedges[idx].a;
      const int b = uedges[idx].b;
      double w_sum = uedges[idx].w;
      ++idx;
      while (idx < ne && uedges[idx].a == a && uedges[idx].b == b) {
        w_sum += uedges[idx].w;
        ++idx;
      }
      if (a == b) {
        const double t = 2.0 * w_sum;
        s1_l += static_cast<long double>(t) * t;
      } else {
        s1_l += 2.0L * static_cast<long double>(w_sum) * w_sum;
      }
    }
  } else {
    for (int j = 0; j < n; ++j) {
      const std::size_t col_off = static_cast<std::size_t>(j) * n;
      for (int i = 0; i < n; ++i) {
        const double wn = weights.values[col_off + i];
        const double t = wn + weights.values[static_cast<std::size_t>(i) * n + j];
        s1_l += static_cast<long double>(t) * t;
        rs[i] += wn;
        cs[j] += wn;
      }
    }
  }
  for (int i = 0; i < n; ++i) {
    const double t = rs[i] + cs[i];
    s2_l += static_cast<long double>(t) * t;
  }
  const double s1 = 0.5 * static_cast<double>(s1_l);
  const double s2 = static_cast<double>(s2_l);
  const double n_d = static_cast<double>(n);
  const double S0 = weights.sum;
  const double S0_2 = S0 * S0;
  const double expected = -1.0 / (n_d - 1.0);
  const double c1 = n_d * ((n_d * n_d - 3.0 * n_d + 3.0) * s1 - n_d * s2 + 3.0 * S0_2);
  const double c2 = n_d * (n_d - 1.0) * s1 - 2.0 * n_d * s2 + 6.0 * S0_2;
  const double denom = (n_d - 1.0) * (n_d - 2.0) * (n_d - 3.0) * S0_2;
  return MoranWeightStats{
    s1, s2, expected, c1, c2, 1.0 / denom, expected * expected
  };
}

inline void moran_test_statistics_fast(
    const double* z,
    int n,
    const std::string& alt_norm,
    const MoranWeightStats& ws,
    const MoranObservedWeights& weights,
    double& observed,
    double& expected,
    double& sd,
    double& p_value,
    std::vector<double>& zc
) {
  long double sum_l = 0.0L;
  for (int i = 0; i < n; ++i) {
    sum_l += static_cast<long double>(z[i]);
  }
  const double mean_z = static_cast<double>(sum_l / static_cast<long double>(n));
  long double z2_l = 0.0L;
  long double z4_l = 0.0L;
  for (int i = 0; i < n; ++i) {
    const double ci = z[i] - mean_z;
    zc[i] = ci;
    const long double c2 = static_cast<long double>(ci) * ci;
    z2_l += c2;
    z4_l += c2 * c2;
  }

  observed = moran_i_centered(zc.data(), n, weights);
  expected = ws.expected;

  const double n_d = static_cast<double>(n);
  const double m2 = static_cast<double>(z2_l) / n_d;
  const double k = (static_cast<double>(z4_l) / n_d) / (m2 * m2);
  const double vi = (ws.c1 - k * ws.c2) * ws.inv_denom - ws.exp2;
  sd = std::sqrt(vi);

  double pv = R::pnorm(observed, expected, sd, TRUE, FALSE);
  if (alt_norm == "two.sided") {
    p_value = (observed <= expected) ? 2.0 * pv : 2.0 * (1.0 - pv);
  } else if (alt_norm == "greater") {
    p_value = 1.0 - pv;
  } else {
    p_value = pv;
  }
}

// [[Rcpp::export]]
NumericMatrix meringue_moran_matrix_cpp(
    NumericMatrix expr,
    SEXP weight,
    String alternative,
    bool rounding_sample = false,
    int n_perm = 0,
    int n_threads = 1
) {
  Rcpp::RNGScope rng_scope;
  const int n_genes = expr.nrow();
  const int n = expr.ncol();
  const std::string alt = alternative;

  if (n_perm < 0) {
    stop("n_perm must be non-negative");
  }
  n_threads = std::max(1, std::min(n_threads, std::max(1, n_genes)));

  if (alt != "greater" && alt != "less" && alt != "two.sided") {
    stop("invalid Moran test alternative");
  }

  MoranObservedWeights weights;
  if (Rf_isS4(weight) && Rf_inherits(weight, "dgCMatrix")) {
    weights = prepare_observed_weights_sparse(S4(weight), n);
  } else if (Rf_isMatrix(weight) && (TYPEOF(weight) == REALSXP || TYPEOF(weight) == INTSXP)) {
    NumericMatrix weight_mat = as<NumericMatrix>(weight);
    if (weight_mat.nrow() != n || weight_mat.ncol() != n) {
      stop("weight must be a square matrix matching the expression columns");
    }
    weights = prepare_observed_weights_dense(weight_mat, n);
  } else {
    stop("weight must be a square numeric matrix or dgCMatrix matching the expression columns");
  }
  const double* values = REAL(expr);
  if (n_perm <= 0) {
    NumericMatrix out(n_genes, 4);
    colnames(out) = CharacterVector::create("observed", "expected", "sd", "p_value");
    rownames(out) = rownames(expr);

    MoranWeightStats ws = compute_moran_weight_stats(n, weights);

#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads)
#endif
    {
      std::vector<double> z(n), zc(n);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (int g = 0; g < n_genes; ++g) {
        for (int j = 0; j < n; ++j) {
          z[j] = values[static_cast<std::size_t>(j) * n_genes + g];
        }
        double observed, expected, sd, p_value;
        moran_test_statistics_fast(z.data(), n, alt, ws, weights, observed, expected, sd, p_value, zc);
        out(g, 0) = observed;
        out(g, 1) = expected;
        out(g, 2) = sd;
        out(g, 3) = p_value;
      }
    }
    return out;
  }

  long double S0_l = 0.0L;
  const auto edges = nonzero_edges(weights, n);
  for (const auto& edge : edges) {
    S0_l += static_cast<long double>(edge.weight);
  }
  const double S0 = static_cast<double>(S0_l);

  const double n_d = static_cast<double>(n);
  const int bits = n > 0 ? static_cast<int>(std::ceil(std::log2(n_d))) : 0;
  std::vector<int> sample_indices(static_cast<std::size_t>(n_perm) * n);
  for (int p = 0; p < n_perm; ++p) {
    for (int i = 0; i < n; ++i) {
      sample_indices[static_cast<std::size_t>(p) * n + i] =
        static_cast<int>(r_unif_index(n_d, rounding_sample, bits));
    }
  }

  const int n_out = 5;
  std::vector<double> results(
    static_cast<std::size_t>(n_genes) * n_out,
    NA_REAL
  );

#ifdef _OPENMP
#pragma omp parallel num_threads(n_threads)
#endif
  {
    std::vector<double> z(n), zc(n), sim;
    constexpr int lanes = 4;
    std::vector<std::array<double, lanes>> centered_batch(n_perm >= lanes ? n : 0);
    std::vector<std::array<double, 1>> centered_tail(n_perm % lanes ? n : 0);
    sim.reserve(static_cast<std::size_t>(n_perm));
#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
    for (int g = 0; g < n_genes; ++g) {
      for (int j = 0; j < n; ++j) {
        z[j] = values[static_cast<std::size_t>(j) * n_genes + g];
      }
      long double sum_l = 0.0L;
      for (int i = 0; i < n; ++i) {
        sum_l += static_cast<long double>(z[i]);
      }
      const double mean_z = static_cast<double>(sum_l / static_cast<long double>(n));
      for (int i = 0; i < n; ++i) {
        zc[i] = z[i] - mean_z;
      }
      const double observed = moran_i_centered(zc.data(), n, weights);

      sim.clear();
      const int aligned = n_perm - n_perm % lanes;
      for (int p = 0; p < aligned; p += lanes) {
        moran_permutation_batch(z.data(), sample_indices.data() + static_cast<std::size_t>(p) * n,
          n, edges, S0, centered_batch, sim);
      }
      for (int p = aligned; p < n_perm; ++p) {
        moran_permutation_batch(z.data(), sample_indices.data() + static_cast<std::size_t>(p) * n,
          n, edges, S0, centered_tail, sim);
      }

      const int n_sim = static_cast<int>(sim.size());
      double expected = NA_REAL;
      double sd = NA_REAL;
      double p_value = NA_REAL;
      if (n_sim > 0) {
        long double sim_sum = 0.0L;
        for (int i = 0; i < n_sim; ++i) {
          sim_sum += static_cast<long double>(sim[i]);
        }
        expected = static_cast<double>(sim_sum / static_cast<long double>(n_sim));

        if (n_sim > 1) {
          long double dev_sum = 0.0L;
          for (int i = 0; i < n_sim; ++i) {
            const double d = sim[i] - expected;
            dev_sum += static_cast<long double>(d) * d;
          }
          sd = std::sqrt(
            static_cast<double>(dev_sum) / static_cast<double>(n_sim - 1)
          );
        }
      }
      if (!std::isnan(observed)) {
        int count = 0;
        for (double null_value : sim) {
          if (alt == "two.sided") {
            count += std::abs(null_value) >= std::abs(observed);
          } else if (alt == "greater") {
            count += null_value >= observed;
          } else {
            count += null_value <= observed;
          }
        }
        p_value = static_cast<double>(count + 1) /
          static_cast<double>(n_sim + 1);
      }

      const std::size_t out_offset = static_cast<std::size_t>(g) * n_out;
      results[out_offset] = observed;
      results[out_offset + 1] = expected;
      results[out_offset + 2] = sd;
      results[out_offset + 3] = p_value;
      results[out_offset + 4] = static_cast<double>(n_perm);

    }
  }

  NumericMatrix out(n_genes, n_out);
  for (int g = 0; g < n_genes; ++g) {
    for (int j = 0; j < n_out; ++j) {
      out(g, j) = results[static_cast<std::size_t>(g) * n_out + j];
    }
  }
  colnames(out) = CharacterVector::create(
    "observed", "expected", "sd", "p_value", "N"
  );
  rownames(out) = rownames(expr);
  return out;
}

namespace {
NumericVector edge_lengths(const NumericVector& dx, const NumericVector& dy) {
  if (dx.size() != dy.size()) stop("Coordinate lengths differ");
  NumericVector result(dx.size());
  for (R_xlen_t i = 0; i < dx.size(); ++i) {
    result[i] = std::sqrt(std::fma(dy[i], dy[i], dx[i] * dx[i]));
  }
  return result;
}
}

RCPP_MODULE(edge_metrics) {
  Rcpp::function("edge_lengths", &edge_lengths);
}
