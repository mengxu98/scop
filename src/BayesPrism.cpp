// [[Rcpp::depends(Rcpp)]]
#include <Rcpp.h>
#include <thisutils/log_message.h>
#include "thread_utils.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <thread>
#include <vector>

using namespace Rcpp;

namespace {

struct BayesPrismSampleSpec {
  std::vector<int> genes;
  std::vector<int> counts;
};

BayesPrismSampleSpec bayesprism_prepare_sample(
  const double* mixture_ptr,
  int n_samples,
  int n_genes,
  int sample_idx
) {
  BayesPrismSampleSpec spec;
  spec.genes.reserve(n_genes);
  spec.counts.reserve(n_genes);

  for (int g = 0; g < n_genes; ++g) {
    const double value = mixture_ptr[sample_idx + n_samples * g];
    if (!std::isfinite(value) || value < 0.0 ||
        value >= static_cast<double>(std::numeric_limits<int>::max()) + 1.0) {
      thisutils::log_message("mixture counts must be finite, nonnegative, and within the multinomial size range.", "error");
    }
    const int count = static_cast<int>(value);
    if (count > 0) {
      spec.genes.push_back(g);
      spec.counts.push_back(count);
    }
  }

  return spec;
}

int bayesprism_binomial(int count, double probability, std::mt19937_64& rng) {
#if defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 && defined(__GLIBC__)
  if (count <= 15) {
    const bool reflect = probability > 0.5;
    const double base = 1.0 - (reflect ? 1.0 - probability : probability);
    const auto draw_uniform_complement = [&]() {
      return 1.0 - std::generate_canonical<double, std::numeric_limits<double>::digits>(rng);
    };
    const double sampled = draw_uniform_complement();
    const double squared = base * base;
    double threshold = count == 1 ? base : count == 2 ? squared :
      count == 3 ? squared * base : squared * squared;
    if (count > 4) {
      threshold = (count % 2) ? base : 1.0;
      double power = squared;
      for (int half = count / 2; half > 0; half /= 2) {
        if (half % 2) threshold *= power;
        power *= power;
      }
    }
    constexpr double slack = 64.0 * std::numeric_limits<double>::epsilon();
    if (sampled < threshold - slack) return reflect ? count : 0;
    if (count == 1 && sampled > threshold + slack) return reflect ? 0 : 1;
    const double wait = -std::log(base);
    double elapsed = -std::log(sampled) / count;
    int drawn = 0;
    while (elapsed <= wait && ++drawn < count) {
      elapsed += -std::log(draw_uniform_complement()) / (count - drawn);
    }
    return reflect ? count - drawn : drawn;
  }
#endif
  return std::binomial_distribution<int>(count, probability)(rng);
}

void bayesprism_sample_multinomial(
  int total,
  const std::vector<double>& probs,
  double prob_total,
  std::vector<int>& out,
  std::mt19937_64& rng
) {
  const int k_total = static_cast<int>(probs.size());
  if (total <= 0 || k_total == 0) {
    std::fill(out.begin(), out.end(), 0);
    return;
  }
  if (k_total == 1) {
    out[0] = total;
    return;
  }

  int remaining = total;
  double remaining_prob = 1.0;
  int k = 0;
  for (; k < k_total - 1 && remaining > 0; ++k) {
    const double state_prob = probs[k] / prob_total;
    double prob = 0.0;
    if (remaining_prob > 0.0) {
      prob = state_prob / remaining_prob;
    }
    prob = std::max(0.0, std::min(1.0, prob));
    const int draw = bayesprism_binomial(remaining, prob, rng);
    out[k] = draw;
    remaining -= draw;
    remaining_prob -= state_prob;
  }
  std::fill(out.begin() + k, out.end() - 1, 0);
  out[k_total - 1] = remaining;
}

void bayesprism_sample_dirichlet(
  const std::vector<double>& alpha,
  std::vector<double>& out,
  std::mt19937_64& rng
) {
  const int k_total = static_cast<int>(alpha.size());
  double total = 0.0;
  for (int k = 0; k < k_total; ++k) {
    const double shape = std::max(alpha[k], 1e-12);
    std::gamma_distribution<double> gamma(shape, 1.0);
    out[k] = gamma(rng);
    total += out[k];
  }

  if (!std::isfinite(total) || total <= 0.0) {
    const double uniform = 1.0 / static_cast<double>(k_total);
    for (int k = 0; k < k_total; ++k) {
      out[k] = uniform;
    }
    return;
  }

  for (int k = 0; k < k_total; ++k) {
    out[k] /= total;
  }
}

struct BayesPrismGibbsInput {
  int max_iter;
  std::vector<unsigned char> keep_flag;
  int n_kept;
  const double* phi;
  std::vector<BayesPrismSampleSpec> samples;
};

BayesPrismGibbsInput bayesprism_prepare_gibbs(
  const NumericMatrix& mixture,
  const NumericMatrix& phi,
  const IntegerVector& gibbs_idx
) {
  const int n_samples = mixture.nrow();
  const int n_genes = mixture.ncol();
  if (phi.ncol() != n_genes) {
    thisutils::log_message("phi columns must match mixture columns.", "error");
  }
  if (gibbs_idx.size() == 0) {
    thisutils::log_message("gibbs_idx must contain at least one iteration.", "error");
  }

  int max_iter = 0;
  for (int i = 0; i < gibbs_idx.size(); ++i) {
    if (gibbs_idx[i] > max_iter) {
      max_iter = gibbs_idx[i];
    }
  }
  if (max_iter < 1) {
    thisutils::log_message("gibbs_idx must contain positive iteration indices.", "error");
  }

  BayesPrismGibbsInput input{
    max_iter,
    std::vector<unsigned char>(static_cast<std::size_t>(max_iter + 1), 0),
    0,
    nullptr,
    {}
  };
  for (int i = 0; i < gibbs_idx.size(); ++i) {
    const int idx = gibbs_idx[i];
    if (idx >= 1 && idx <= max_iter) {
      input.keep_flag[static_cast<std::size_t>(idx)] = 1;
    }
  }
  input.n_kept = std::count(input.keep_flag.begin(), input.keep_flag.end(), static_cast<unsigned char>(1));
  if (input.n_kept == 0) {
    thisutils::log_message("No retained Gibbs iterations after applying gibbs_idx.", "error");
  }

  const double* mixture_ptr = REAL(mixture);
  input.phi = REAL(phi);

  input.samples.resize(static_cast<std::size_t>(n_samples));
  for (int n = 0; n < n_samples; ++n) {
    input.samples[static_cast<std::size_t>(n)] =
      bayesprism_prepare_sample(mixture_ptr, n_samples, n_genes, n);
  }

  return input;
}

template <bool track_genes>
List bayesprism_gibbs(
  NumericMatrix mixture,
  NumericMatrix phi,
  IntegerVector gibbs_idx,
  double alpha,
  int seed,
  int cores
) {
  const int n_samples = mixture.nrow();
  const int n_genes = mixture.ncol();
  const int n_states = phi.nrow();
  const BayesPrismGibbsInput input = bayesprism_prepare_gibbs(mixture, phi, gibbs_idx);

  NumericVector z_out(track_genes ? static_cast<R_xlen_t>(n_samples) * n_genes * n_states : 0);
  NumericMatrix theta_out(n_samples, n_states);
  NumericMatrix theta_cv_out(n_samples, n_states);
  double* z_ptr = track_genes ? REAL(z_out) : nullptr;
  double* theta_ptr = REAL(theta_out);
  double* theta_cv_ptr = REAL(theta_cv_out);

  const int workers = worker_count(cores, n_samples);
  std::vector<std::thread> pool;
  pool.reserve(static_cast<std::size_t>(workers));

  auto worker_fun = [&](int worker_id) {
    for (int n = worker_id; n < n_samples; n += workers) {
      const BayesPrismSampleSpec& spec = input.samples[static_cast<std::size_t>(n)];
      std::mt19937_64 rng(
        static_cast<std::uint64_t>(seed) + 104729ULL * static_cast<std::uint64_t>(n + 1)
      );
      std::vector<double> theta(static_cast<std::size_t>(n_states), 1.0 / static_cast<double>(n_states));
      std::vector<double> theta_sum(static_cast<std::size_t>(n_states), 0.0);
      std::vector<double> theta_sq_sum(static_cast<std::size_t>(n_states), 0.0);
      std::vector<double> dirichlet_alpha(static_cast<std::size_t>(n_states), alpha);
      std::vector<double> probs(static_cast<std::size_t>(n_states), 0.0);
      std::vector<int> z_gene(static_cast<std::size_t>(n_states), 0);
      std::vector<double> z_state_sum(static_cast<std::size_t>(n_states), 0.0);
      std::vector<double> z_sum(track_genes ? static_cast<std::size_t>(n_genes) * n_states : 0, 0.0);

      for (int iter = 1; iter <= input.max_iter; ++iter) {
        std::fill(z_state_sum.begin(), z_state_sum.end(), 0.0);
        for (std::size_t idx = 0; idx < spec.genes.size(); ++idx) {
          const int g = spec.genes[idx];
          const int total = spec.counts[idx];
          double prob_total = 0.0;
          for (int k = 0; k < n_states; ++k) {
            const double value = input.phi[k + n_states * g] * theta[static_cast<std::size_t>(k)];
            probs[static_cast<std::size_t>(k)] = value;
            prob_total += value;
          }
          if (!std::isfinite(prob_total) || prob_total <= 0.0) {
            const double uniform = 1.0 / static_cast<double>(n_states);
            std::fill(probs.begin(), probs.end(), uniform);
            prob_total = 1.0;
          }

          bayesprism_sample_multinomial(total, probs, prob_total, z_gene, rng);
          for (int k = 0; k < n_states; ++k) {
            const double draw = static_cast<double>(z_gene[static_cast<std::size_t>(k)]);
            z_state_sum[static_cast<std::size_t>(k)] += draw;
            if constexpr (track_genes) {
              if (input.keep_flag[static_cast<std::size_t>(iter)]) {
                z_sum[static_cast<std::size_t>(g) + static_cast<std::size_t>(n_genes) * k] += draw;
              }
            }
          }
        }

        for (int k = 0; k < n_states; ++k) {
          dirichlet_alpha[static_cast<std::size_t>(k)] =
            z_state_sum[static_cast<std::size_t>(k)] + alpha;
        }
        bayesprism_sample_dirichlet(dirichlet_alpha, theta, rng);

        if (input.keep_flag[static_cast<std::size_t>(iter)]) {
          for (int k = 0; k < n_states; ++k) {
            const double value = theta[static_cast<std::size_t>(k)];
            theta_sum[static_cast<std::size_t>(k)] += value;
            theta_sq_sum[static_cast<std::size_t>(k)] += value * value;
          }
        }
      }

      for (int k = 0; k < n_states; ++k) {
        const double mean = theta_sum[static_cast<std::size_t>(k)] / static_cast<double>(input.n_kept);
        const double second = theta_sq_sum[static_cast<std::size_t>(k)] / static_cast<double>(input.n_kept);
        const double variance = std::max(0.0, second - mean * mean);
        theta_ptr[n + n_samples * k] = mean;
        theta_cv_ptr[n + n_samples * k] =
          (mean > 0.0) ? std::sqrt(variance) / mean : NA_REAL;
      }

      if constexpr (track_genes) {
        for (int g = 0; g < n_genes; ++g) {
          for (int k = 0; k < n_states; ++k) {
            z_ptr[n + n_samples * g + static_cast<R_xlen_t>(n_samples) * n_genes * k] =
              z_sum[static_cast<std::size_t>(g) + static_cast<std::size_t>(n_genes) * k] /
              static_cast<double>(input.n_kept);
          }
        }
      }
    }
  };

  for (int worker = 0; worker < workers; ++worker) {
    pool.emplace_back(worker_fun, worker);
  }
  for (std::size_t i = 0; i < pool.size(); ++i) {
    pool[i].join();
  }

  theta_out.attr("dimnames") = List::create(R_NilValue, R_NilValue);
  theta_cv_out.attr("dimnames") = List::create(R_NilValue, R_NilValue);

  if constexpr (track_genes) {
    z_out.attr("dim") = IntegerVector::create(n_samples, n_genes, n_states);
    return List::create(
      _["Z"] = z_out,
      _["theta"] = theta_out,
      _["theta_cv"] = theta_cv_out,
      _["constant"] = 0.0
    );
  }
  return List::create(
    _["theta"] = theta_out,
    _["theta_cv"] = theta_cv_out
  );
}

}

// [[Rcpp::export]]
List bayesprism_gibbs_initial_cpp(
  NumericMatrix mixture,
  NumericMatrix phi,
  IntegerVector gibbs_idx,
  double alpha = 1.0,
  int seed = 123,
  int cores = 1
) {
  return bayesprism_gibbs<true>(mixture, phi, gibbs_idx, alpha, seed, cores);
}

// [[Rcpp::export]]
List bayesprism_gibbs_final_cpp(
  NumericMatrix mixture,
  NumericMatrix phi,
  IntegerVector gibbs_idx,
  double alpha = 1.0,
  int seed = 123,
  int cores = 1
) {
  return bayesprism_gibbs<false>(mixture, phi, gibbs_idx, alpha, seed, cores);
}
