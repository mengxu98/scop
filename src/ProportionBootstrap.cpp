// [[Rcpp::depends(RcppArmadillo, cli)]]
#include <RcppArmadillo.h>
#include <thisutils/cli_progress.h>
#include <thisutils/log_message.h>
#include <R_ext/Random.h>
#include <cmath>
#include <random>
#include <vector>

using namespace Rcpp;

namespace {

double quantile_type7(const std::vector<double>& sorted, double prob) {
  const int n_valid = static_cast<int>(sorted.size());
  if (n_valid == 0) return NA_REAL;
  if (n_valid == 1) return sorted[0];
  double index = prob * (n_valid - 1);
  int lo = static_cast<int>(std::floor(index));
  int hi = static_cast<int>(std::ceil(index));
  double gamma = index - lo;

  if (lo < 0) lo = 0;
  if (hi >= n_valid) hi = n_valid - 1;

  return (1.0 - gamma) * sorted[lo] + gamma * sorted[hi];
}

double bootstrap_sample_mean(
    const std::vector<double>& v,
    int n,
    std::mt19937& rng
) {
  std::uniform_int_distribution<int> dist(0, static_cast<int>(v.size()) - 1);
  double sum = 0.0;
  int count = 0;
  for (int i = 0; i < n; ++i) {
    int idx = dist(rng);
    double val = v[idx];
    if (!R_IsNA(val) && !R_IsNaN(val) && std::isfinite(val)) {
      sum += val;
      ++count;
    }
  }
  return (count > 0) ? sum / count : NA_REAL;
}

template<typename MeanAcc>
NumericVector paired_ratios(NumericVector v1, NumericVector v2, int n_bootstrap, double pseudocount) {
  const int n = v1.size();
  NumericVector ratios(n_bootstrap);
  std::vector<int> indices(n);
  const double* a = REAL(v1);
  const double* b = REAL(v2);
  for (int i = 0; i < n_bootstrap; ++i) {
    if ((i & 255) == 0) checkUserInterrupt();
    MeanAcc sa = 0., sb = 0.;
    for (int& j : indices) {
      j = static_cast<int>(R_unif_index(n));
      sa += a[j];
      sb += b[j];
    }
    sa /= n;
    sb /= n;
    MeanAcc ca = 0., cb = 0.;
    for (const int j : indices) {
      ca += a[j] - sa;
      cb += b[j] - sb;
    }
    const double ma = static_cast<double>(sa + ca / n);
    const double mb = static_cast<double>(sb + cb / n);
    ratios[i] = (ma + pseudocount) / (mb + pseudocount);
  }
  return ratios;
}

}

static NumericVector proportion_bootstrap_log2fd(
    NumericVector v1,
    NumericVector v2,
    int n_bootstrap = 1000,
    double pseudocount = 1e-5,
    bool verbose = false
) {
  int n1 = v1.size();
  int n2 = v2.size();

  if (n_bootstrap <= 0 || n1 == 0 || n2 == 0) {
    NumericVector result(1);
    result[0] = NA_REAL;
    return result;
  }

  std::vector<double> vec1(n1), vec2(n2);
  for (int i = 0; i < n1; ++i) vec1[i] = v1[i];
  for (int i = 0; i < n2; ++i) vec2[i] = v2[i];

  int seed = static_cast<int>(std::floor(R::runif(0.0, 1.0) * 2147483647.0));
  std::mt19937 rng(seed);

  NumericVector boot(n_bootstrap);
  thisutils::cli_progress progress(
    n_bootstrap,
    verbose,
    "Bootstrap proportion log2 fold differences"
  );

  for (int b = 0; b < n_bootstrap; ++b) {
    if (thisutils::should_check_interrupt(b, n_bootstrap, verbose)) {
      Rcpp::checkUserInterrupt();
    }
    progress.set(b);
    double mean1 = bootstrap_sample_mean(vec1, n1, rng);
    double mean2 = bootstrap_sample_mean(vec2, n2, rng);

    if (R_IsNA(mean1) || R_IsNaN(mean1) || !std::isfinite(mean1) ||
        R_IsNA(mean2) || R_IsNaN(mean2) || !std::isfinite(mean2)) {
      boot[b] = NA_REAL;
    } else {
      boot[b] = std::log2((mean1 + pseudocount) / (mean2 + pseudocount));
    }
  }
  progress.set(n_bootstrap, true);

  return boot;
}

// [[Rcpp::export]]
List proportion_bootstrap_stats(
    NumericVector v1,
    NumericVector v2,
    int n_bootstrap = 1000,
    double pseudocount = 1e-5,
    bool verbose = false,
    bool paired = false
) {
  if (paired && n_bootstrap > 0 && v1.size() > 0) {
    if (v1.size() != v2.size()) {
      thisutils::log_message("Paired bootstrap requires equal sample counts.", "error");
    }
    Environment base = Environment::base_env();
    Function log2_r = base["log2"];
    Function mean_r = base["mean"];
    Function capabilities = base["capabilities"];
    Function quantile_r = Environment::namespace_env("stats")["quantile"];
    LogicalVector long_double = capabilities("long.double");
    NumericVector boot = log2_r(long_double[0] == TRUE
      ? paired_ratios<long double>(v1, v2, n_bootstrap, pseudocount)
      : paired_ratios<double>(v1, v2, n_bootstrap, pseudocount));
    NumericVector ci = quantile_r(boot, NumericVector::create(0.025, 0.975), Named("names") = false);
    return List::create(
      _["boot_mean_log2FD"] = mean_r(boot),
      _["boot_CI_2.5"] = ci[0],
      _["boot_CI_97.5"] = ci[1],
      _["boot_samples"] = boot
    );
  }
  NumericVector boot = proportion_bootstrap_log2fd(v1, v2, n_bootstrap, pseudocount, verbose);

  std::vector<double> valid;
  valid.reserve(boot.size());
  double sum = 0.0;
  for (double value : boot) {
    if (!R_IsNA(value) && !R_IsNaN(value) && std::isfinite(value)) {
      valid.push_back(value);
      sum += value;
    }
  }
  const double boot_mean = valid.empty() ? NA_REAL : sum / valid.size();
  std::sort(valid.begin(), valid.end());

  double boot_ci_low = quantile_type7(valid, 0.025);
  double boot_ci_high = quantile_type7(valid, 0.975);

  return List::create(
    _["boot_mean_log2FD"] = boot_mean,
    _["boot_CI_2.5"] = boot_ci_low,
    _["boot_CI_97.5"] = boot_ci_high,
    _["boot_samples"] = boot
  );
}
