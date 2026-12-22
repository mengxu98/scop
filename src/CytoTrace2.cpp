// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <thisutils/log_message.h>
#include "thread_utils.h"
#include "cytotrace_ordered_blas.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
#include <random>
#include <utility>
#include <thread>
#include <atomic>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

static int cytotrace_worker_count(int requested, int n_tasks) {
  int n = requested;
  if (n <= 0) {
    n = static_cast<int>(std::thread::hardware_concurrency());
    if (n < 1) {
      n = 1;
    }
  }
  return worker_count(n, n_tasks);
}


// [[Rcpp::export]]
List cytotrace2_preprocess_numeric(const arma::mat& expression_mapped, int n_threads = 0) {
  int n_genes = expression_mapped.n_rows;
  int n_cells = expression_mapped.n_cols;

  arma::mat ranked_data(n_cells, n_genes);
  arma::mat log2_data(n_cells, n_genes);
  int count_cells_few_genes = 0;
  const int threads = omp_thread_count(n_threads, n_cells);
  (void)threads;

#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) reduction(+:count_cells_few_genes) schedule(dynamic, 32)
#endif
  for (int cell = 0; cell < n_cells; cell++) {
    std::vector<std::pair<double, int>> values;
    values.reserve(n_genes);
    double col_sum = 0.0;
    int expressed = 0;
    for (int gene = 0; gene < n_genes; gene++) {
      double value = expression_mapped(gene, cell);
      values.push_back(std::make_pair(value, gene));
      col_sum += value;
      if (value > 0.0) {
        expressed++;
      }
    }
    if (expressed < 500) {
      count_cells_few_genes++;
    }

    std::sort(
      values.begin(),
      values.end(),
      [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
        if (a.first > b.first) return true;
        if (a.first < b.first) return false;
        return a.second < b.second;
      }
    );

    int start = 0;
    while (start < n_genes) {
      int end = start + 1;
      while (end < n_genes && values[end].first == values[start].first) {
        end++;
      }
      double avg_rank = (static_cast<double>(start + 1) + static_cast<double>(end)) / 2.0;
      for (int pos = start; pos < end; pos++) {
        ranked_data(cell, values[pos].second) = avg_rank;
      }
      start = end;
    }

    if (col_sum > 0.0) {
      double scale = 1000000.0 / col_sum;
      for (int gene = 0; gene < n_genes; gene++) {
        log2_data(cell, gene) = std::log2(expression_mapped(gene, cell) * scale + 1.0);
      }
    } else {
      log2_data.row(cell).zeros();
    }
  }

  return List::create(
    Named("ranked_data") = ranked_data,
    Named("log2_data") = log2_data,
    Named("count_cells_few_genes") = count_cells_few_genes
  );
}

// [[Rcpp::export]]
List cytotrace2_preprocess_sparse_numeric(const S4& expression_mapped, int n_threads = 0) {
  IntegerVector dims = expression_mapped.slot("Dim");
  IntegerVector row_idx = expression_mapped.slot("i");
  IntegerVector col_ptr = expression_mapped.slot("p");
  NumericVector values_x = expression_mapped.slot("x");

  const int n_genes = dims[0];
  const int n_cells = dims[1];
  const int* p_ptr = INTEGER(col_ptr);
  const int* i_ptr = INTEGER(row_idx);
  const double* x_ptr = REAL(values_x);

  NumericMatrix ranked_output(no_init_matrix(n_cells, n_genes));
  NumericMatrix log2_output(no_init_matrix(n_cells, n_genes));
  arma::mat ranked_data(ranked_output.begin(), n_cells, n_genes, false, true);
  arma::mat log2_data(log2_output.begin(), n_cells, n_genes, false, true);
  int count_cells_few_genes = 0;
  constexpr int tile_size = 64;
  const int n_tiles = n_cells / tile_size + (n_cells % tile_size != 0);
  const int threads = omp_thread_count(n_threads, n_tiles);
  (void)threads;
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads) reduction(+:count_cells_few_genes) schedule(static)
#endif
  for (int tile = 0; tile < n_tiles; ++tile) {
    const int from = tile * tile_size;
    const int count = std::min(tile_size, n_cells - from);
    std::array<double, tile_size> zero_ranks, totals;
    for (int i = 0; i < count; ++i) {
      const int cell = from + i;
      int expressed = 0;
      double total = 0.0;
      for (int j = p_ptr[cell]; j < p_ptr[cell + 1]; ++j) {
        const double value = x_ptr[j];
        if (value > 0.0) {
          ++expressed;
          total += value;
        }
      }
      totals[i] = total;
      zero_ranks[i] = (static_cast<double>(expressed + 1) + static_cast<double>(n_genes)) / 2.0;
      count_cells_few_genes += expressed < 500;
    }
    for (int gene = 0; gene < n_genes; ++gene) {
      std::copy_n(zero_ranks.begin(), count, ranked_data.colptr(gene) + from);
      std::fill_n(log2_data.colptr(gene) + from, count, 0.0);
    }

    std::vector<std::pair<double, int>> positive_values;
    for (int i = 0; i < count; ++i) {
      const int cell = from + i;
      const int p_start = p_ptr[cell], p_end = p_ptr[cell + 1];
      positive_values.clear();
      positive_values.reserve(p_end - p_start);
      for (int ptr = p_start; ptr < p_end; ++ptr) {
        const double value = x_ptr[ptr];
        if (value > 0.0) positive_values.emplace_back(value, i_ptr[ptr]);
      }
      const int n_pos = static_cast<int>(positive_values.size());
      const double col_sum = totals[i];
      const double scale = col_sum > 0.0 ? 1000000.0 / col_sum : 0.0;
      std::sort(
        positive_values.begin(), positive_values.end(),
        [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
          if (a.first > b.first) return true;
          if (a.first < b.first) return false;
          return a.second < b.second;
        }
      );
      for (int start = 0; start < n_pos;) {
        int end = start + 1;
        while (end < n_pos && positive_values[end].first == positive_values[start].first) ++end;
        const double avg_rank = (static_cast<double>(start + 1) + static_cast<double>(end)) / 2.0;
        const double log_value = col_sum > 0.0 ? std::log2(positive_values[start].first * scale + 1.0) : 0.0;
        for (int pos = start; pos < end; ++pos) {
          const int gene = positive_values[pos].second;
          ranked_data(cell, gene) = avg_rank;
          log2_data(cell, gene) = log_value;
        }
        start = end;
      }
    }
  }

  return List::create(
    Named("ranked_data") = ranked_output,
    Named("log2_data") = log2_output,
    Named("count_cells_few_genes") = count_cells_few_genes
  );
}

inline arma::mat softmax_rows(const arma::mat& X) {
  arma::mat Y = arma::exp(X);
  arma::vec rowsum = arma::sum(Y, 1);
  Y.each_col() /= rowsum;
  return Y;
}


struct LayerParams {
  arma::sp_mat weight;
  arma::rowvec n_vec;
  double maxrank_norm;
  arma::sp_mat gs_backgrounds;
  arma::rowvec scale_factors;
  arma::rowvec running_mean;
  arma::rowvec running_var;
  arma::rowvec out_weight;
  double out_bias;
};

LayerParams extract_layer_params(const List& layer_dict) {
  LayerParams p;
  p.weight = as<arma::sp_mat>(layer_dict["weight"]);
  p.n_vec = as<arma::rowvec>(layer_dict["n"]);
  p.maxrank_norm = as<double>(layer_dict["maxrank_norm"]);
  p.gs_backgrounds = as<arma::sp_mat>(layer_dict["gs.backgrounds"]);
  p.scale_factors = as<arma::rowvec>(layer_dict["scale.factors"]);
  p.running_mean = as<arma::rowvec>(layer_dict["running_mean"]);
  p.running_var = as<arma::rowvec>(layer_dict["running_var"]);
  p.out_weight = as<arma::rowvec>(layer_dict["out.weight"]);
  p.out_bias = as<double>(layer_dict["out.bias"]);
  return p;
}

arma::vec binary_module_forward(
    const arma::mat& rank_data,
    const arma::mat& log2_data,
    const LayerParams& p,
    const arma::sp_mat* log2_sparse,
    double eps = 1e-5
) {
  int n_cells = rank_data.n_rows;
  int hidden_size = p.n_vec.n_elem;

  arma::vec rank_weight(hidden_size);
  double rank_bias = p.out_bias;
  for (int j = 0; j < hidden_size; ++j) {
    const double n = p.n_vec(j);
    const double denom = n * p.maxrank_norm;
    const double w = p.out_weight(j) / std::sqrt(p.running_var(j) + eps);
    rank_weight(j) = -w / denom;
    rank_bias += w * (1.0 + (n * (n + 1.0) / 2.0) / denom - p.running_mean(j));
  }

  arma::vec out(n_cells, arma::fill::value(rank_bias));
  const arma::vec rank_coefficients = p.weight * rank_weight;
  for (arma::uword gene = 0; gene < rank_coefficients.n_elem; ++gene) {
    const double weight = rank_coefficients(gene);
    if (weight == 0.0) continue;
    const double* rank_col = rank_data.colptr(gene);
    const double maxrank = p.maxrank_norm;
    for (int cell = 0; cell < n_cells; ++cell) {
      out(cell) += std::min(rank_col[cell], maxrank) * weight;
    }
  }
  arma::vec ams_weight(hidden_size);
  double ams_bias = 0.0;
  for (int j = 0; j < hidden_size; j++) {
    const int all_j = hidden_size + j;
    ams_weight(j) = p.out_weight(all_j) / std::sqrt(p.running_var(all_j) + eps);
    ams_bias -= p.running_mean(all_j) * ams_weight(j);
  }
  arma::vec ams_coefficients = p.weight * (ams_weight / p.n_vec.t()) -
    p.gs_backgrounds * (ams_weight / p.scale_factors.t());
  if (log2_sparse != nullptr && ams_coefficients.is_finite()) {
    for (arma::uword j = 0; j < log2_sparse->n_cols; ++j) {
      const double value = ams_coefficients[j];
      if (value == 0.0) continue;
      for (arma::uword i = log2_sparse->col_ptrs[j];
           i < log2_sparse->col_ptrs[j + 1]; ++i) {
        out[log2_sparse->row_indices[i]] += value * log2_sparse->values[i];
      }
    }
  } else {
    out += log2_data * ams_coefficients;
  }
  out += ams_bias;

  return out;
}


typedef std::vector<LayerParams> ModelParams;

void extract_model_params(const List& model_dict, ModelParams& mp) {
  int n_layers = model_dict.size();
  mp.resize(n_layers);
  for (int layer = 0; layer < n_layers; layer++) {
    mp[layer] = extract_layer_params(model_dict[layer]);
  }
}

void binary_encoder_forward(
    const arma::mat& rank_data,
    const arma::mat& log2_data,
    const ModelParams& model_params,
    const arma::sp_mat* log2_sparse,
    arma::mat& prob_pred_out,
    arma::vec& prob_order_out
) {
  int n_layers = model_params.size();
  int n_cells = rank_data.n_rows;

  arma::mat preds(n_cells, n_layers);
  for (int layer = 0; layer < n_layers; layer++) {
    preds.col(layer) = binary_module_forward(rank_data, log2_data, model_params[layer], log2_sparse);
  }

  prob_pred_out = softmax_rows(preds);

  prob_order_out.zeros(n_cells);
  for (int j = 0; j < n_layers; j++) {
    prob_order_out += prob_pred_out.col(j) * (static_cast<double>(j) / 5.0);
  }
}


List cytotrace2_ensemble_predict(
    const arma::mat& rank_data,
    const arma::mat& log2_data,
    const List& parameter_dict,
    int cores = 1
) {
  int n_models = parameter_dict.size();
  int n_cells = rank_data.n_rows;
  int n_workers = cytotrace_worker_count(cores, n_models);

  arma::mat sum_probs(n_cells, 6, arma::fill::zeros);
  arma::vec sum_order(n_cells, arma::fill::zeros);

  if (n_workers == 1) {
    arma::sp_mat sparse;
    if (n_cells >= 1600 && cytotrace_ordered_blas()) {
      arma::uword nonzero = 0;
      bool finite = true;
      for (double value : log2_data) {
        if (!std::isfinite(value)) {
          finite = false;
          break;
        }
        nonzero += value != 0.0;
      }
      if (finite && nonzero <= log2_data.n_elem / 4) {
        sparse = arma::sp_mat(log2_data);
      }
    }
    const arma::sp_mat* scaled = sparse.n_cols > 0 ? &sparse : nullptr;
    arma::mat prob_pred;
    arma::vec prob_order;
    for (int m = 0; m < n_models; m++) {
      ModelParams mp;
      extract_model_params(parameter_dict[m], mp);
      binary_encoder_forward(rank_data, log2_data, mp, scaled, prob_pred, prob_order);
      sum_probs += prob_pred;
      sum_order += prob_order;
    }
  } else {
    std::vector<ModelParams> model_params(n_models);
    for (int m = 0; m < n_models; m++) {
      extract_model_params(parameter_dict[m], model_params[m]);
    }

    std::vector<arma::mat> model_probs(n_models);
    std::vector<arma::vec> model_orders(n_models);
    std::atomic<int> next_model(0);
    std::vector<std::thread> workers;
    workers.reserve(n_workers);

    for (int worker = 0; worker < n_workers; worker++) {
      workers.emplace_back([&]() {
        while (true) {
          int m = next_model.fetch_add(1);
          if (m >= n_models) break;
          binary_encoder_forward(
            rank_data, log2_data, model_params[m], nullptr, model_probs[m], model_orders[m]
          );
        }
      });
    }

    for (std::thread& worker : workers) {
      worker.join();
    }

    for (int m = 0; m < n_models; m++) {
      sum_probs += model_probs[m];
      sum_order += model_orders[m];
    }
  }

  arma::vec predicted_score = sum_order / static_cast<double>(n_models);
  arma::mat avg_probs = sum_probs / static_cast<double>(n_models);

  arma::uvec cat_idx = arma::index_max(avg_probs, 1);
  IntegerVector predicted_category(n_cells);
  for (int i = 0; i < n_cells; i++) {
    predicted_category[i] = static_cast<int>(cat_idx(i)) + 1;
  }

  return List::create(
    Named("score") = predicted_score,
    Named("category") = predicted_category,
    Named("probabilities") = avg_probs
  );
}


arma::vec compute_dispersion(const arma::mat& X) {
  arma::vec dispersion(X.n_cols);
  const arma::uword n = X.n_rows;
  for (arma::uword j = 0; j < X.n_cols; ++j) {
    const double* values = X.colptr(j);
    long double total = 0.0;
    for (arma::uword i = 0; i < n; ++i) total += values[i];
    long double center = total / n;
    if (!std::isfinite(static_cast<double>(center))) {
      const double m = arma::mean(X.col(j));
      dispersion[j] = m == 0.0 ? 0.0 : arma::var(X.col(j)) / m;
      continue;
    }
    long double residual = 0.0;
    for (arma::uword i = 0; i < n; ++i) residual += values[i] - center;
    const double mean = static_cast<double>(center + residual / n);
    if (mean == 0.0 || n <= 1) {
      dispersion[j] = 0.0;
      continue;
    }
    long double squares = 0.0;
    for (arma::uword i = 0; i < n; ++i) {
      const long double delta = static_cast<long double>(values[i]) - mean;
      squares += delta * delta;
    }
    const double variance = static_cast<double>(squares / (n - 1));
    dispersion[j] = variance / mean;
  }
  return dispersion;
}

arma::mat build_markov_matrix(const arma::mat& sub_mat) {

  arma::mat D = arma::cor(sub_mat.t());

  D.diag().zeros();

  D.replace(arma::datum::nan, 0.0);

  double cutoff = std::max(arma::mean(arma::mean(D)), 0.0);
  D.elem(arma::find(D < cutoff)).zeros();

  arma::vec row_sums = arma::sum(D, 1) + 1e-5;
  arma::mat A = D.each_col() / row_sums;

  return A;
}

arma::vec smoothing_by_diffusion(
    const arma::vec& init_score,
    const arma::mat& markov_mat,
    int maxiter = 10000
) {
  arma::vec prev_score = init_score;
  double init_mean = arma::mean(init_score) + 1e-6;

  for (int iter = 0; iter < maxiter; iter++) {
    arma::vec cur_score = 0.9 * (markov_mat * prev_score) + 0.1 * init_score;

    double change = arma::mean(arma::abs(cur_score - prev_score)) / init_mean;
    if (change < 1e-6) {
      return cur_score;
    }
    prev_score = cur_score;
  }

  return prev_score;
}

arma::vec cytotrace2_diffusion_smooth(
  const arma::mat& log2_data,
  const arma::vec& raw_scores,
  const IntegerVector& smooth_groups
) {
  int n_cells = log2_data.n_rows;
  int n_genes = log2_data.n_cols;
  if (smooth_groups.size() != n_cells) {
    thisutils::log_message("smooth_groups must have one entry per cell", "error");
  }

  arma::vec dispersion = compute_dispersion(log2_data);
  int n_top = std::min(1000, n_genes);
  arma::uvec top_idx = arma::sort_index(dispersion, "descend");
  top_idx = top_idx.head(n_top);

  arma::mat sub_mat = log2_data.cols(top_idx);

  arma::vec smoothed_scores(n_cells);

  IntegerVector group_levels = sort_unique(smooth_groups);
  for (int chunk = 0; chunk < group_levels.size(); chunk++) {
    int group = group_levels[chunk];
    std::vector<arma::uword> idx_vec;
    idx_vec.reserve(n_cells);
    for (int i = 0; i < n_cells; i++) {
      if (smooth_groups[i] == group) {
        idx_vec.push_back(static_cast<arma::uword>(i));
      }
    }
    if (idx_vec.empty()) continue;

    arma::uvec chunk_idx(idx_vec);
    arma::mat chunk_log2 = sub_mat.rows(chunk_idx);
    arma::vec chunk_scores = raw_scores(chunk_idx);

    arma::mat markov = build_markov_matrix(chunk_log2);
    arma::vec smoothed = smoothing_by_diffusion(chunk_scores, markov);

    for (int i = 0; i < static_cast<int>(chunk_idx.n_elem); i++) {
      smoothed_scores(chunk_idx(i)) = smoothed(i);
    }
  }

  return smoothed_scores;
}


List cytotrace2_bin_data(
    const arma::vec& smoothed_scores,
    const IntegerVector& categories,
    const StringVector& category_labels
) {
  int n_cells = smoothed_scores.n_elem;
  arma::vec binned_scores(n_cells);
  StringVector binned_categories(n_cells);

  arma::vec limits = arma::linspace(0.0, 1.0, 7);

  for (int cat = 0; cat < 6; cat++) {
    double lower = limits(cat);
    double upper = limits(cat + 1);

    std::vector<int> cell_indices;
    std::vector<double> cell_scores;
    for (int i = 0; i < n_cells; i++) {
      if (categories[i] == cat + 1) {
        cell_indices.push_back(i);
        cell_scores.push_back(smoothed_scores(i));
      }
    }

    int n_in_cat = cell_indices.size();
    if (n_in_cat == 0) continue;

    std::vector<std::pair<double, int>> score_idx;
    for (int i = 0; i < n_in_cat; i++) {
      score_idx.push_back({cell_scores[i], cell_indices[i]});
    }
    std::sort(score_idx.begin(), score_idx.end());

    double feat_low = lower + 1e-8;
    double feat_high = upper - 1e-8;

    for (int i = 0; i < n_in_cat; i++) {
      int cell_i = score_idx[i].second;
      if (n_in_cat == 1) {
        binned_scores(cell_i) = (feat_low + feat_high) / 2.0;
      } else {
        double frac = static_cast<double>(i) / static_cast<double>(n_in_cat - 1);
        binned_scores(cell_i) = feat_low + frac * (feat_high - feat_low);
      }
      binned_categories[cell_i] = category_labels[cat];
    }
  }

  return List::create(
    Named("preKNN_score") = binned_scores,
    Named("preKNN_potency") = binned_categories
  );
}


int map_score_to_potency(double score) {
  if (score <= 1.0 / 6.0) return 0;
  else if (score <= 2.0 / 6.0) return 1;
  else if (score <= 3.0 / 6.0) return 2;
  else if (score <= 4.0 / 6.0) return 3;
  else if (score <= 5.0 / 6.0) return 4;
  else return 5;
}

int shortest_consensus(const arma::vec& neighbor_scores) {
  int len = neighbor_scores.n_elem;
  int idx_use = 2;
  bool last_part = false;
  int max_i = len / 2;

  for (int i = 2; i <= max_i; i++) {
    double mean1 = arma::mean(neighbor_scores.subvec(0, i - 1));
    double mean2 = arma::mean(neighbor_scores.subvec(i, std::min(2 * i, len) - 1));

    int pot1 = map_score_to_potency(mean1);
    int pot2 = map_score_to_potency(mean2);

    if (pot1 == pot2 && !last_part) {
      idx_use = i;
      last_part = true;
    }
  }

  return 2 * idx_use;
}

List cytotrace2_knn_smooth(
    const arma::mat& pca_coords,
    const arma::vec& preKNN_scores,
    const StringVector& preKNN_potency,
    int cores = 1,
    int seed = 14
) {
  int n_cells = pca_coords.n_rows;

  if (n_cells < 100) {
    StringVector final_potency(n_cells);
    for (int i = 0; i < n_cells; i++) {
      final_potency[i] = preKNN_potency[i];
    }
    return List::create(
      Named("CytoTRACE2_Score") = preKNN_scores,
      Named("CytoTRACE2_Potency") = final_potency
    );
  }

  arma::vec final_scores(n_cells);

  auto smooth_one_cell = [&](int i) {
    arma::vec dists(n_cells, arma::fill::zeros);
    for (arma::uword pc = 0; pc < pca_coords.n_cols; ++pc) {
      const double* coords = pca_coords.colptr(pc);
      const double origin = coords[i];
      for (int j = 0; j < n_cells; ++j) {
        const double delta = coords[j] - origin;
        dists[j] += delta * delta;
      }
    }
    dists = arma::sqrt(dists);

    double max_dist = dists.max();
    if (max_dist > 0) {
      dists /= max_dist;
    }

    int n_neighbors = std::min(30, n_cells);
    std::vector<std::pair<double, int>> distance_idx;
    distance_idx.reserve(n_cells);
    for (int j = 0; j < n_cells; j++) {
      distance_idx.push_back(std::make_pair(dists(j), j));
    }
    std::partial_sort(
      distance_idx.begin(),
      distance_idx.begin() + n_neighbors,
      distance_idx.end(),
      [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
        if (a.first < b.first) return true;
        if (a.first > b.first) return false;
        return a.second < b.second;
      }
    );

    arma::vec neighbor_scores(n_neighbors);
    arma::vec neighbor_dists(n_neighbors);
    for (int k = 0; k < n_neighbors; k++) {
      int neighbor_idx = distance_idx[k].second;
      neighbor_scores(k) = preKNN_scores(neighbor_idx);
      neighbor_dists(k) = dists(neighbor_idx);
    }

    int num_neighbors_keep = shortest_consensus(neighbor_scores);

    if (num_neighbors_keep > 1) {
      double weight_sum = 0.0;
      double score_sum = 0.0;
      for (int k = 0; k < num_neighbors_keep; k++) {
        double w = std::pow(1.0 - neighbor_dists(k), 2.0);
        weight_sum += w;
        score_sum += w * neighbor_scores(k);
      }
      final_scores(i) = score_sum / weight_sum;
    } else {
      final_scores(i) = preKNN_scores(i);
    }
  };

  int n_workers = cytotrace_worker_count(cores, n_cells);
  if (n_workers == 1) {
    for (int i = 0; i < n_cells; i++) {
      smooth_one_cell(i);
    }
  } else {
    std::atomic<int> next_cell(0);
    std::vector<std::thread> workers;
    workers.reserve(n_workers);
    for (int worker = 0; worker < n_workers; worker++) {
      workers.emplace_back([&]() {
        while (true) {
          int i = next_cell.fetch_add(1);
          if (i >= n_cells) break;
          smooth_one_cell(i);
        }
      });
    }
    for (std::thread& worker : workers) {
      worker.join();
    }
  }

  StringVector final_potency(n_cells);
  StringVector labels = StringVector::create(
    "Differentiated", "Unipotent", "Oligopotent",
    "Multipotent", "Pluripotent", "Totipotent"
  );

  for (int i = 0; i < n_cells; i++) {
    int cat_idx = map_score_to_potency(final_scores(i));
    final_potency[i] = labels[cat_idx];
  }

  return List::create(
    Named("CytoTRACE2_Score") = final_scores,
    Named("CytoTRACE2_Potency") = final_potency
  );
}


// [[Rcpp::export]]
List cytotrace2_main(
    const arma::mat& rank_data,
    const arma::mat& log2_data,
    const List& parameter_dict,
    const IntegerVector& smooth_groups,
    int cores,
    int seed,
    const arma::mat& pca_coords
) {
  int n_cells = rank_data.n_rows;

  List pred_result = cytotrace2_ensemble_predict(rank_data, log2_data, parameter_dict, cores);
  arma::vec raw_scores = as<arma::vec>(pred_result["score"]);
  IntegerVector raw_categories = as<IntegerVector>(pred_result["category"]);

  StringVector cat_labels = StringVector::create(
    "Differentiated", "Unipotent", "Oligopotent",
    "Multipotent", "Pluripotent", "Totipotent"
  );
  StringVector preKNN_potency(n_cells);
  for (int i = 0; i < n_cells; i++) {
    preKNN_potency[i] = cat_labels[raw_categories[i] - 1];
  }

  arma::vec smoothed = cytotrace2_diffusion_smooth(
    log2_data, raw_scores, smooth_groups
  );

  if (n_cells <= 10) {
    return List::create(
      Named("CytoTRACE2_Score") = smoothed,
      Named("CytoTRACE2_Potency") = preKNN_potency,
      Named("CytoTRACE2_Relative") = arma::vec(n_cells, arma::fill::zeros),
      Named("preKNN_CytoTRACE2_Score") = smoothed,
      Named("preKNN_CytoTRACE2_Potency") = preKNN_potency
    );
  }

  List bin_result = cytotrace2_bin_data(smoothed, raw_categories, cat_labels);
  arma::vec binned_scores = as<arma::vec>(bin_result["preKNN_score"]);
  StringVector binned_potency = as<StringVector>(bin_result["preKNN_potency"]);

  List knn_result;
  if (n_cells > 100 && pca_coords.n_rows == static_cast<arma::uword>(n_cells) && pca_coords.n_cols > 0) {
    knn_result = cytotrace2_knn_smooth(pca_coords, binned_scores, binned_potency, cores, seed);
  } else {
    knn_result = List::create(
      Named("CytoTRACE2_Score") = binned_scores,
      Named("CytoTRACE2_Potency") = binned_potency
    );
  }

  arma::vec final_scores = as<arma::vec>(knn_result["CytoTRACE2_Score"]);
  StringVector final_potency = as<StringVector>(knn_result["CytoTRACE2_Potency"]);

  double min_score = final_scores.min();
  double max_score = final_scores.max();
  double range = max_score - min_score;
  arma::vec relative_scores(n_cells);
  if (range > 0) {
    relative_scores = (final_scores - min_score) / range;
  } else {
    relative_scores.zeros();
  }

  return List::create(
    Named("CytoTRACE2_Score") = final_scores,
    Named("CytoTRACE2_Potency") = final_potency,
    Named("CytoTRACE2_Relative") = relative_scores,
    Named("preKNN_CytoTRACE2_Score") = binned_scores,
    Named("preKNN_CytoTRACE2_Potency") = binned_potency
  );
}
