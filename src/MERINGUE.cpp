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
  const double* data;
  int n;
  std::vector<double> rs;
  std::vector<double> values;
  std::vector<std::size_t> edges;
  double sum = 0.0;
  bool sparse = true;
  double get(std::size_t idx) const { return data[idx] / rs[idx % n]; }
};

MoranObservedWeights prepare_observed_weights(const NumericMatrix& weight, int n) {
  MoranObservedWeights out{weight.begin(), n, std::vector<double>(n)};
  const std::size_t size = static_cast<std::size_t>(n) * n;
  const std::size_t edge_limit = size / 8;
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      const std::size_t index = static_cast<std::size_t>(j) * n + i;
      const double value = out.data[index];
      out.rs[i] += value;
      if (out.sparse && value != 0.0) {
        if (out.edges.size() == edge_limit) {
          std::vector<std::size_t>().swap(out.edges);
          out.sparse = false;
        } else {
          out.edges.push_back(index);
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
    out.values.reserve(out.edges.size());
    for (std::size_t idx : out.edges) {
      const double w = out.get(idx);
      out.values.push_back(w);
      sum += static_cast<long double>(w);
    }
  } else {
    out.edges.clear();
    out.values.resize(size);
    for (std::size_t idx = 0; idx < size; ++idx) {
      const double w = out.get(idx);
      out.values[idx] = w;
      sum += static_cast<long double>(w);
    }
  }
  out.sum = static_cast<double>(sum);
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
    for (std::size_t e = 0; e < weights.edges.size(); ++e) {
      const std::size_t index = weights.edges[e];
      cv_l += static_cast<long double>(weights.values[e]) *
        centered[index % n] * centered[index / n];
    }
  } else {
    for (int j = 0; j < n; ++j) {
      for (int i = 0; i < n; ++i) {
        const auto idx = static_cast<std::size_t>(j) * n + i;
        const double wn = weights.sparse ? weights.get(idx) : weights.values[idx];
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
    edges.reserve(weights.edges.size());
    for (std::size_t e = 0; e < weights.edges.size(); ++e) {
      const std::size_t idx = weights.edges[e];
      const double value = weights.values[e];
      if (value != 0.0) edges.push_back({static_cast<int>(idx % n), static_cast<int>(idx / n), value});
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
};

inline MoranWeightStats compute_moran_weight_stats(
    int n, const MoranObservedWeights& weights
) {
  long double s1_l = 0.0L;
  long double s2_l = 0.0L;
  std::vector<double> rs(n), cs(n);
  if (weights.sparse) {
    std::vector<std::size_t> both = weights.edges;
    both.reserve(2 * weights.edges.size());
    for (const std::size_t idx : weights.edges) {
      const int i = idx % n, j = idx / n;
      both.push_back(static_cast<std::size_t>(i) * n + j);
      rs[i] += weights.get(idx);
      cs[j] += weights.get(idx);
    }
    std::sort(both.begin(), both.end());
    both.erase(std::unique(both.begin(), both.end()), both.end());
    for (const std::size_t idx : both) {
      const double t = weights.get(idx) + weights.get((idx % n) * n + idx / n);
      s1_l += static_cast<long double>(t) * t;
    }
  } else {
    for (int j = 0; j < n; ++j) {
      for (int i = 0; i < n; ++i) {
        const double wn = weights.values[static_cast<std::size_t>(j) * n + i];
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
  return MoranWeightStats{
    0.5 * static_cast<double>(s1_l),
    static_cast<double>(s2_l)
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
  for (int i = 0; i < n; ++i) {
    zc[i] = z[i] - mean_z;
  }

  observed = moran_i_centered(zc.data(), n, weights);
  expected = -1.0 / static_cast<double>(n - 1);

  long double z2_l = 0.0L;
  long double z4_l = 0.0L;
  for (int i = 0; i < n; ++i) {
    z2_l += static_cast<long double>(zc[i]) * zc[i];
    long double z4 = static_cast<long double>(zc[i]) * zc[i];
    z4_l += z4 * z4;
  }

  const double S0 = weights.sum;
  const double s1 = ws.s1;
  const double s2 = ws.s2;
  const double n_d = static_cast<double>(n);
  const double k = (static_cast<double>(z4_l) / n_d) /
    std::pow(static_cast<double>(z2_l) / n_d, 2.0);
  const double vi =
    (n_d * ((std::pow(n_d, 2.0) - 3.0 * n_d + 3.0) * s1 - n_d * s2 + 3.0 * std::pow(S0, 2.0)) -
     k * (n_d * (n_d - 1.0) * s1 - 2.0 * n_d * s2 + 6.0 * std::pow(S0, 2.0))) /
      ((n_d - 1.0) * (n_d - 2.0) * (n_d - 3.0) * std::pow(S0, 2.0)) -
    std::pow(expected, 2.0);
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
    NumericMatrix weight,
    String alternative,
    bool rounding_sample = false,
    int n_perm = 0,
    int n_threads = 1
) {
  Rcpp::RNGScope rng_scope;
  const int n_genes = expr.nrow();
  const int n = expr.ncol();
  const std::string alt = alternative;

  if (weight.nrow() != n || weight.ncol() != n) {
    stop("weight must be a square matrix matching the expression columns");
  }
  if (n_perm < 0) {
    stop("n_perm must be non-negative");
  }
  n_threads = std::max(1, std::min(n_threads, std::max(1, n_genes)));

  if (alt != "greater" && alt != "less" && alt != "two.sided") {
    stop("invalid Moran test alternative");
  }

  const MoranObservedWeights weights = prepare_observed_weights(weight, n);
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
