#' @title Combine multi-dataset and multi-seed benchmark results
#'
#' @md
#' @description
#' Pool results from [RunBenchmark()] or [EvaluateBenchmark()] for one task.
#' Check the evaluation rules before comparing methods. The original predictions
#' are never refitted.
#'
#' @details
#' Technical repeats are summarized within each fold. Folds have equal weight
#' within a cross-validation round. Rounds and independent biological samples
#' are summarized before the final dataset comparison. Results from separate
#' jobs with matching inputs, partitions and seeds form a paired comparison
#' when the method sets are disjoint. The original `result_id` is retained for
#' each record. The shared `panel_id` identifies the comparison.
#' Use `conflicts = "split"` to separate integration representations and
#' spatial cluster-count policies even within a single result. Identical
#' measured inputs cannot represent different independent units.
#' Incompatible measurement panels and overlapping annotation references
#' retain diagnostic values without quality ranks. Utility differences
#' within 1e-12 are treated as ties.
#' Seed stability uses
#' distinct recorded seeds for a fixed sample and partition. A single seed
#' cannot establish stability.
#'
#' Raw values are retained. The comparison utility is the observed value for
#' a higher-is-better metric, its negative for a lower-is-better metric, or the
#' negative absolute distance to the target for each observation. Higher
#' utility is always preferable. Positive paired differences favor method 1.
#' Pairwise estimates use runs with both methods evaluable. Signed-rank tests
#' and percentile intervals require at least three independent paired units.
#' P values are adjusted by Benjamini-Hochberg within each metric. Intervals
#' for mean ranks and median utilities use the same unit as the point estimate.
#'
#' @name benchmark_collection
#' @param ... Results or collections for `c()`, optionally named by dataset.
#'   Use `do.call(c, results)` for a list. For summaries, additional arguments
#'   can override the saved inference settings. Use `metrics` to filter exported metric rows.
#' @param recursive Must be false. Results are combined without flattening.
#' @param use.names Use supplied names as dataset labels.
#' @details Extract stored results with [GetResult()]. Keep one dataset
#' identifier for all repeats of the same input.
#' @param dataset Optional dataset labels matching the input list. List names
#'   are used when available. Labels cannot replace recorded dataset identities.
#' @param seed Optional run labels, one per input. Reported, requested, effective
#'   and backend seeds are kept separately in the run and metric tables.
#' @param task Optional task selector for stored results.
#' @param sample_id Optional independent biological sample or donor identifiers
#'   within each dataset. Saved split identities take precedence.
#' @param fold Optional fold labels. Multiple seeds of a fold share a round
#'   unless a different round is explicitly supplied.
#' @param replicate_id Optional repeat or cross-validation round identifiers.
#' @param conflicts Reject incompatible evaluations or return separate
#'   collections with the conflicting fields in the `conflicts` attribute.
#' @param inference_unit Use independent datasets or explicitly identified
#'   biological samples for comparisons, ranks and confidence intervals.
#' @param weights Optional positive, named metric weights. A weighted score
#'   requires all selected metrics to be comparable, rankable and observed.
#' @param bounds Named list matching `weights`. Each element gives fixed raw
#'   anchors such as `c(worst = 1, best = 0)` for an error. Scores are clipped
#'   to the unit interval after conversion to utility and before weighting.
#' @param n_bootstrap Number of resamples. Use zero to omit intervals.
#' @param conf_level Confidence level for bootstrap intervals.
#' @param bootstrap_seed Optional random seed for reproducible resampling.
#'
#' @return A `benchmark_collection` with input design, runs, long metrics,
#'   sample, dataset and method summaries, paired comparisons, separate
#'   rankings and original results. With `conflicts = "split"`, a named list
#'   of collections. Summary and conversion methods return data frames.
#' @seealso [RunBenchmark()], [EvaluateBenchmark()], [BenchmarkPlot()]
#' @examples
#' truth <- stats::setNames(c("T", "B", "B", "T"), letters[1:4])
#' pred <- list(First = truth, Second = replace(truth, 2L, "T"))
#' result <- EvaluateBenchmark(pred, "annotation", truth)
#' pooled <- c(Study = result)
#' summary(pooled, metrics = "accuracy")
#' summary(pooled, by = "pairwise", metrics = "accuracy", scope = "common")
#' as.data.frame(pooled, what = "availability")
#' @method c benchmark_result
#' @export
c.benchmark_result <- function(
  ...,
  recursive = FALSE,
  use.names = TRUE,
  dataset = NULL,
  seed = NULL,
  task = NULL,
  sample_id = NULL,
  fold = NULL,
  replicate_id = NULL,
  conflicts = c("error", "split"),
  inference_unit = NULL,
  n_bootstrap = NULL,
  conf_level = NULL,
  bootstrap_seed = 42L,
  weights = NULL,
  bounds = NULL
) {
  controls <- setdiff(names(formals(c.benchmark_result)), "...")
  supplied <- as.list(sys.call())[-1L]
  keys <- names(supplied)
  named <- intersect(keys, controls)
  if (length(named)) {
    values <- mget(named, inherits = FALSE)
    reserved <- names(Filter(
      function(x) inherits(x, c("benchmark_result", "benchmark_collection")),
      values
    ))
    if (length(reserved)) {
      args <- list(...)
      at <- !keys %in% named
      supplied[at] <- args
      supplied[!at] <- values[keys[!at]]
      take <- at | keys %in% reserved
      labels <- keys[take]
      if (any(!nzchar(labels))) {
        labels[!nzchar(labels)] <- paste0("Dataset_", which(!nzchar(labels)))
      }
      return(do.call(
        c.benchmark_result,
        c(unname(supplied[take]), supplied[!take], list(dataset = labels))
      ))
    }
  }
  if (!identical(recursive, FALSE)) {
    stop("Cannot flatten benchmark results.", call. = FALSE)
  }
  validate_scalar_flag(use.names, "use.names")
  results <- list(...)
  if (!use.names) {
    results <- unname(results)
  }
  configs <- lapply(
    Filter(function(x) inherits(x, "benchmark_collection"), results),
    function(x) x$stats_config
  )
  options <- list()
  for (key in c(
    "inference_unit",
    "weights",
    "bounds",
    "n_bootstrap",
    "conf_level",
    "bootstrap_seed"
  )) {
    value <- get(key, inherits = FALSE)
    supplied <- if (key == "bootstrap_seed") {
      !missing(bootstrap_seed)
    } else {
      !is.null(value)
    }
    if (supplied) {
      options[key] <- list(value)
    } else if (length(configs)) {
      choices <- unique(lapply(configs, "[[", key))
      if (length(choices) > 1L) {
        stop("Specify a common ", key, " for these collections.", call. = FALSE)
      }
      if (!is.null(choices[[1L]]) || key == "bootstrap_seed") {
        options[key] <- choices
      }
    }
  }
  do.call(
    benchmark_combine,
    c(
      list(
        results = results,
        dataset = dataset,
        seed = seed,
        task = task,
        sample_id = sample_id,
        fold = fold,
        replicate_id = replicate_id,
        conflicts = match.arg(conflicts)
      ),
      options
    )
  )
}

#' @rdname benchmark_collection
#' @method c benchmark_collection
#' @export
c.benchmark_collection <- c.benchmark_result

benchmark_pool <- function(results) {
  if (
    length(results) == 1L && inherits(results[[1L]], "benchmark_collection")
  ) {
    return(benchmark_checked_collection(results[[1L]]))
  }
  labels <- names(results)
  if (is.null(labels) || !any(labels %in% names(formals(c.benchmark_result)))) {
    return(do.call(c, results))
  }
  labels[!nzchar(labels)] <- paste0("Dataset_", which(!nzchar(labels)))
  do.call(c.benchmark_result, c(unname(results), list(dataset = labels)))
}

benchmark_result_list <- function(x) {
  is.list(x) &&
    !is.object(x) &&
    length(x) > 0L &&
    all(vapply(
      x,
      function(y) benchmark_is_result(y) || inherits(y, "benchmark_collection"),
      logical(1)
    ))
}

benchmark_combine <- function(
  results,
  dataset = NULL,
  seed = NULL,
  task = NULL,
  n_bootstrap = 500L,
  conf_level = 0.95,
  bootstrap_seed = 42L,
  sample_id = NULL,
  fold = NULL,
  replicate_id = NULL,
  conflicts = c("error", "split"),
  inference_unit = c("dataset", "sample"),
  weights = NULL,
  bounds = NULL
) {
  if (!is.list(results) || length(results) == 0L) {
    log_message(
      "{.arg results} must be a non-empty list of {.cls benchmark_result} objects",
      message_type = "error"
    )
  }
  if (
    !is.numeric(n_bootstrap) ||
      length(n_bootstrap) != 1L ||
      !is.finite(n_bootstrap) ||
      n_bootstrap < 0 ||
      n_bootstrap > .Machine$integer.max ||
      n_bootstrap != floor(n_bootstrap)
  ) {
    log_message(
      "{.arg n_bootstrap} must be a single non-negative 32-bit integer",
      message_type = "error"
    )
  }
  n_bootstrap <- as.integer(n_bootstrap)
  if (
    !is.numeric(conf_level) ||
      length(conf_level) != 1L ||
      !is.finite(conf_level) ||
      conf_level <= 0 ||
      conf_level >= 1
  ) {
    log_message(
      "{.arg conf_level} must be a single finite number strictly between 0 and 1",
      message_type = "error"
    )
  }
  conf_level <- as.numeric(conf_level)
  if (
    !is.null(bootstrap_seed) &&
      (!is.numeric(bootstrap_seed) ||
        length(bootstrap_seed) != 1L ||
        !is.finite(bootstrap_seed) ||
        abs(bootstrap_seed) > .Machine$integer.max ||
        bootstrap_seed != floor(bootstrap_seed))
  ) {
    log_message(
      "{.arg bootstrap_seed} must be {.code NULL} or a single finite 32-bit integer",
      message_type = "error"
    )
  }
  bootstrap_seed_int <- if (is.null(bootstrap_seed)) {
    NULL
  } else {
    as.integer(bootstrap_seed)
  }
  inputs <- benchmark_collection_inputs(
    results,
    task,
    dataset,
    seed,
    sample_id,
    fold,
    replicate_id
  )
  conflicts <- match.arg(conflicts)
  if (
    conflicts == "split" && inputs$task %in% c("integration", "spatial_domain")
  ) {
    inputs <- benchmark_split_method_groups(inputs)
  }
  grouping <- benchmark_comparison_groups(
    inputs$results,
    inputs$meta,
    conflicts
  )
  config <- list(
    conf_level = conf_level,
    n_bootstrap = n_bootstrap,
    bootstrap_seed = bootstrap_seed_int,
    test_small_sample = "exact_signed_rank",
    test_large_sample = "wilcoxon_asymptotic",
    exact_max_nonzero = 15L,
    p_adjust_method = "BH",
    p_adjust_scope = "per_metric",
    ci_method = "percentile_bootstrap_median_diff",
    inference_unit = match.arg(inference_unit),
    weights = weights,
    bounds = bounds,
    pairing = "shared_evaluable_runs",
    aggregation = "median_seeds_mean_folds_median_repeats_median_samples",
    target_utility = "negative_absolute_distance_before_aggregation"
  )
  out <- lapply(seq_along(grouping$groups), function(j) {
    idx <- grouping$groups[[j]]
    benchmark_assemble_collection(
      inputs$results[idx],
      inputs$meta[idx, , drop = FALSE],
      config,
      grouping$rules[[j]]
    )
  })
  if (conflicts == "error") {
    return(out[[1L]])
  }
  names(out) <- paste0("Group_", seq_along(out))
  attr(out, "conflicts") <- grouping$conflicts
  out
}

benchmark_exact_signed_rank_pvalue <- function(
  diff_adv,
  tol = 1e-12,
  exact_max_nonzero = 15L
) {
  nz <- as.numeric(diff_adv[is.finite(diff_adv) & abs(diff_adv) > tol])
  m <- length(nz)
  if (m == 0L) {
    return(list(p_value = 1, p_method = "exact_signed_rank"))
  }
  if (m <= as.integer(exact_max_nonzero)) {
    ranks <- rank(abs(nz), ties.method = "average")
    t_obs <- abs(sum(sign(nz) * ranks))
    sums <- 0
    for (rk in ranks) {
      sums <- c(sums + rk, sums - rk)
    }
    p_val <- mean(abs(sums) >= t_obs - 1e-12)
    return(list(
      p_value = min(1, max(0, as.numeric(p_val))),
      p_method = "exact_signed_rank"
    ))
  }
  p_val <- tryCatch(
    as.numeric(suppressWarnings(
      stats::wilcox.test(nz, mu = 0, exact = FALSE)$p.value
    )),
    error = function(e) NA_real_
  )
  list(p_value = p_val, p_method = "wilcoxon_asymptotic")
}

benchmark_collection_method_summary <- function(
  dataset_summary,
  runs_df,
  datasets
) {
  if (!is.data.frame(dataset_summary) || nrow(dataset_summary) == 0L) {
    return(data.frame())
  }
  n_ds_total <- length(datasets)
  all_methods <- unique(c(
    if (is.data.frame(runs_df) && "method" %in% colnames(runs_df)) {
      as.character(runs_df$method)
    } else {
      character()
    },
    as.character(dataset_summary$method)
  ))
  n_methods_total <- max(1L, length(all_methods))

  common_rank_map <- list()
  for (m in unique(dataset_summary$metric)) {
    sub_m <- dataset_summary[dataset_summary$metric == m, , drop = FALSE]
    ds_eval_sets <- lapply(all_methods, function(meth) {
      s <- sub_m[sub_m$method == meth, , drop = FALSE]
      unique(s$dataset[is.finite(s$value_median) & s$n_success > 0L])
    })
    common_ds <- if (length(ds_eval_sets) > 0L) {
      Reduce(intersect, ds_eval_sets)
    } else {
      character()
    }
    common_rank_map[[m]] <- common_ds
  }

  keys <- paste(dataset_summary$method, dataset_summary$metric, sep = "\r")
  groups <- split(seq_len(nrow(dataset_summary)), keys)
  rows <- lapply(groups, function(idx) {
    sub <- dataset_summary[idx, , drop = FALSE]
    meth <- sub$method[[1L]]
    m <- sub$metric[[1L]]
    tgt <- if ("target" %in% colnames(sub)) {
      as.numeric(sub$target[[1L]])
    } else {
      NA_real_
    }
    eval_mask <- is.finite(sub$value_median) & sub$n_success > 0L
    vals <- sub$value_median[eval_mask]
    utility <- sub$utility_median[eval_mask & is.finite(sub$utility_median)]
    ranks <- sub$rank[eval_mask & is.finite(sub$rank)]
    sds <- sub$seed_sd[eval_mask & is.finite(sub$seed_sd)]
    n_ds_eval <- sum(eval_mask)

    r_sub <- if (is.data.frame(runs_df) && nrow(runs_df) > 0L) {
      runs_df[runs_df$method == meth, , drop = FALSE]
    } else {
      data.frame()
    }
    n_runs_att <- nrow(r_sub)
    n_runs_ok <- if (n_runs_att > 0L && "status" %in% colnames(r_sub)) {
      sum(r_sub$status == "success", na.rm = TRUE)
    } else {
      0L
    }
    n_ds_att <- if (n_runs_att > 0L) {
      length(unique(r_sub$dataset))
    } else {
      length(unique(sub$dataset))
    }
    n_ds_run_ok <- if (n_runs_att > 0L && "status" %in% colnames(r_sub)) {
      length(unique(r_sub$dataset[r_sub$status == "success"]))
    } else {
      n_ds_eval
    }

    penalized_ranks <- vapply(
      datasets,
      function(ds) {
        row_ds <- sub[sub$dataset == ds, , drop = FALSE]
        if (nrow(row_ds) == 1L && is.finite(row_ds$rank[[1L]])) {
          return(as.numeric(row_ds$rank[[1L]]))
        }
        ds_all <- dataset_summary[
          dataset_summary$dataset == ds & dataset_summary$metric == m,
          ,
          drop = FALSE
        ]
        n_ok_ds <- sum(is.finite(ds_all$rank))
        if (n_ok_ds >= n_methods_total) {
          as.numeric(n_methods_total)
        } else {
          mean(seq(n_ok_ds + 1L, n_methods_total))
        }
      },
      numeric(1)
    )
    pen_mean_rank <- if (length(ranks) > 0L) {
      mean(penalized_ranks)
    } else {
      NA_real_
    }

    common_ds <- common_rank_map[[m]] %||% character()
    common_sub <- sub[
      sub$dataset %in% common_ds & is.finite(sub$rank),
      ,
      drop = FALSE
    ]
    common_mean_rank <- if (nrow(common_sub) > 0L) {
      mean(common_sub$rank)
    } else {
      NA_real_
    }

    data.frame(
      method = meth,
      metric = m,
      direction = sub$direction[[1L]],
      target = tgt,
      category = sub$category[[1L]],
      comparable = sub$comparable[[1L]],
      ranking = sub$ranking[[1L]],
      n_datasets = as.integer(n_ds_total),
      n_datasets_attempted = as.integer(n_ds_att),
      n_datasets_run_success = as.integer(n_ds_run_ok),
      n_datasets_evaluable = as.integer(n_ds_eval),
      n_datasets_success = as.integer(n_ds_eval),
      n_datasets_common = as.integer(length(common_ds)),
      n_runs_attempted = as.integer(n_runs_att),
      n_runs_success = as.integer(n_runs_ok),
      n_samples = sum(sub$n_samples),
      n_folds = sum(sub$n_folds),
      n_evaluable_runs = sum(sub$n_success),
      n_effective_seeds = length(unique(stats::na.omit(r_sub$effective_seed))),
      execution_success_rate = if (n_runs_att) {
        mean(r_sub$execution_status == "success")
      } else {
        NA_real_
      },
      evaluation_success_rate = if (n_runs_att) {
        mean(r_sub$evaluation_status == "success")
      } else {
        NA_real_
      },
      metric_success_rate = if (n_runs_att) {
        sum(sub$n_success) / n_runs_att
      } else {
        NA_real_
      },
      utility_median = if (length(utility)) {
        stats::median(utility)
      } else {
        NA_real_
      },
      utility_mean = if (length(utility)) mean(utility) else NA_real_,
      utility_q25 = if (length(utility)) {
        stats::quantile(utility, .25, names = FALSE)
      } else {
        NA_real_
      },
      utility_q75 = if (length(utility)) {
        stats::quantile(utility, .75, names = FALSE)
      } else {
        NA_real_
      },
      utility_sd = if (length(utility) > 1L) stats::sd(utility) else NA_real_,
      utility_iqr = if (length(utility)) stats::IQR(utility) else NA_real_,
      run_success_rate = if (n_runs_att > 0L) {
        n_runs_ok / n_runs_att
      } else {
        NA_real_
      },
      success_rate = n_ds_eval / max(1L, n_ds_total),
      median = if (length(vals) > 0L) stats::median(vals) else NA_real_,
      q25 = if (length(vals) > 0L) {
        as.numeric(stats::quantile(vals, 0.25, names = FALSE))
      } else {
        NA_real_
      },
      q75 = if (length(vals) > 0L) {
        as.numeric(stats::quantile(vals, 0.75, names = FALSE))
      } else {
        NA_real_
      },
      iqr = if (length(vals) > 0L) stats::IQR(vals) else NA_real_,
      mean = if (length(vals) > 0L) mean(vals) else NA_real_,
      sd = if (length(vals) > 1L) stats::sd(vals) else NA_real_,
      mean_rank = if (length(ranks) > 0L) mean(ranks) else NA_real_,
      penalized_mean_rank = pen_mean_rank,
      common_mean_rank = common_mean_rank,
      median_rank = if (length(ranks) > 0L) stats::median(ranks) else NA_real_,
      rank_sd = if (length(ranks) > 1L) stats::sd(ranks) else NA_real_,
      seed_sd_median = if (length(sds) > 0L) stats::median(sds) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

benchmark_collection_pairwise <- function(
  dataset_summary,
  method_order = NULL,
  n_bootstrap = 500L,
  conf_level = 0.95,
  bootstrap_seed = 42L,
  metrics_long = NULL
) {
  if (!is.data.frame(dataset_summary) || nrow(dataset_summary) == 0L) {
    return(data.frame())
  }
  methods <- if (!is.null(method_order)) {
    intersect(as.character(method_order), unique(dataset_summary$method))
  } else {
    unique(dataset_summary$method)
  }
  if (length(methods) < 2L) {
    return(data.frame())
  }
  alpha <- 1 - as.numeric(conf_level)
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  if (!is.null(bootstrap_seed) && is.finite(bootstrap_seed)) {
    set.seed(as.integer(bootstrap_seed))
  }

  tol <- 1e-12
  metrics <- unique(dataset_summary$metric)
  rows <- list()
  for (m in metrics) {
    sub <- dataset_summary[dataset_summary$metric == m, , drop = FALSE]
    if (!isTRUE(sub$comparable[[1L]]) || is.na(sub$direction[[1L]])) {
      next
    }
    if (!isTRUE(sub$ranking[1L]) && sub$category[1L] != "efficiency") {
      next
    }
    panel <- if (!is.null(metrics_long)) {
      metrics_long[metrics_long$metric == m, , drop = FALSE]
    }
    dir <- sub$direction[[1L]]
    tgt <- if ("target" %in% colnames(sub)) {
      as.numeric(sub$target[[1L]])
    } else {
      NA_real_
    }
    m_rows <- list()
    for (i in seq_len(length(methods) - 1L)) {
      for (j in seq(i + 1L, length(methods))) {
        m1 <- methods[[i]]
        m2 <- methods[[j]]
        if (!is.null(panel)) {
          diff_adv <- benchmark_paired_estimates(panel, m1, m2)
        } else {
          a <- sub[sub$method == m1, , drop = FALSE]
          b <- sub[sub$method == m2, , drop = FALSE]
          diff_adv <- a$utility_median -
            b$utility_median[match(a$dataset, b$dataset)]
        }
        diff_adv <- diff_adv[is.finite(diff_adv)]
        n_pair <- length(diff_adv)
        if (!n_pair) {
          next
        }
        ci_low <- NA_real_
        ci_high <- NA_real_
        p_val <- NA_real_
        p_method <- "insufficient_pairs"
        if (n_pair >= 3L) {
          if (is.finite(n_bootstrap) && n_bootstrap > 0L) {
            if (!is.null(bootstrap_seed)) {
              set.seed(bootstrap_seed)
            }
            boot_vals <- vapply(
              seq_len(as.integer(n_bootstrap)),
              function(b) {
                stats::median(diff_adv[sample.int(n_pair, replace = TRUE)])
              },
              numeric(1)
            )
            qs <- stats::quantile(
              boot_vals,
              probs = c(alpha / 2, 1 - alpha / 2),
              names = FALSE,
              na.rm = TRUE
            )
            ci_low <- as.numeric(qs[[1L]])
            ci_high <- as.numeric(qs[[2L]])
          }
          p_info <- benchmark_exact_signed_rank_pvalue(diff_adv, tol = tol)
          p_val <- p_info$p_value
          p_method <- p_info$p_method
        }
        win1 <- mean(diff_adv > tol)
        win2 <- mean(diff_adv < -tol)
        ties <- mean(abs(diff_adv) <= tol)
        m_rows[[length(m_rows) + 1L]] <- data.frame(
          metric = m,
          direction = dir,
          target = tgt,
          method_1 = m1,
          method_2 = m2,
          n_paired = as.integer(n_pair),
          median_diff = stats::median(diff_adv),
          ci_low = ci_low,
          ci_high = ci_high,
          mean_diff = mean(diff_adv),
          wins = sum(diff_adv > tol),
          ties = sum(abs(diff_adv) <= tol),
          losses = sum(diff_adv < -tol),
          win_rate = win1,
          win_rate_1 = win1,
          win_rate_2 = win2,
          tie_rate = ties,
          p_value = p_val,
          p_adj = NA_real_,
          p_method = p_method,
          p_adjust_scope = "per_metric",
          stringsAsFactors = FALSE
        )
      }
    }
    if (length(m_rows) > 0L) {
      mdf <- do.call(rbind, m_rows)
      fin_p <- is.finite(mdf$p_value)
      if (any(fin_p)) {
        mdf$p_adj[fin_p] <- stats::p.adjust(mdf$p_value[fin_p], method = "BH")
      }
      rows[[length(rows) + 1L]] <- mdf
    }
  }
  if (length(rows) == 0L) {
    return(data.frame())
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' @rdname benchmark_collection
#' @param x A `benchmark_collection` object.
#' @method print benchmark_collection
#' @export
print.benchmark_collection <- function(x, ...) {
  x <- benchmark_checked_collection(x)
  methods <- unique(x$runs$method)
  cat(sprintf(
    "<benchmark_collection> task: %s | datasets: %d | runs: %d | methods: %d\n",
    x$task,
    length(x$datasets),
    x$n_results,
    length(methods)
  ))
  if (is.data.frame(x$method_summary) && nrow(x$method_summary) > 0L) {
    ms <- x$method_summary
    acc <- ms[ms$category %in% c("accuracy", "quality"), , drop = FALSE]
    show <- if (nrow(acc) > 0L) acc else ms
    cols <- intersect(
      c(
        "method",
        "metric",
        "median",
        "iqr",
        "mean_rank",
        "n_datasets_success",
        "n_datasets"
      ),
      colnames(show)
    )
    print(utils::head(show[, cols, drop = FALSE], 12L), row.names = FALSE, ...)
  }
  invisible(x)
}

#' @rdname benchmark_collection
#' @param object A `benchmark_collection` object.
#' @param by Select a method, dataset, sample or pairwise table, or one of
#'   the quality, stability, efficiency and availability rankings.
#' @param scope Use all available observations or only runs evaluable for
#'   every method on a metric. Common scope is available for method, dataset,
#'   sample and pairwise summaries.
#' @param metrics Optional character vector of metrics to retain.
#' @method summary benchmark_collection
#' @export
summary.benchmark_collection <- function(
  object,
  by = c(
    "method",
    "dataset",
    "pairwise",
    "sample",
    "quality",
    "stability",
    "efficiency",
    "availability"
  ),
  metrics = NULL,
  scope = c("available", "common"),
  ...
) {
  object <- benchmark_checked_collection(object)
  overrides <- list(...)
  if (length(overrides)) {
    keys <- c(
      "inference_unit",
      "weights",
      "bounds",
      "n_bootstrap",
      "conf_level",
      "bootstrap_seed"
    )
    if (
      is.null(names(overrides)) ||
        anyDuplicated(names(overrides)) ||
        !all(names(overrides) %in% keys) ||
        inherits(object, "benchmark_table_view")
    ) {
      stop("Use named inference settings with complete results.", call. = FALSE)
    }
    settings <- object$stats_config[keys]
    settings[names(overrides)] <- overrides
    object <- do.call(benchmark_combine, c(list(results = object), settings))
  }
  by <- match.arg(by)
  scope <- match.arg(scope)
  if (scope == "common") {
    if (!by %in% c("dataset", "sample", "method", "pairwise")) {
      stop(
        "Choose a common dataset, sample, method or pairwise summary.",
        call. = FALSE
      )
    }
    df <- object$common[[by]]
  } else {
    df <- switch(
      by,
      method = object$method_summary,
      dataset = object$dataset_summary,
      sample = object$sample_summary,
      pairwise = object$pairwise,
      object$rankings[[by]]
    )
  }
  df <- benchmark_filter_metrics(df, metrics, object)
  if (!is.data.frame(df) || nrow(df) == 0L) {
    return(data.frame())
  }
  rownames(df) <- NULL
  df
}

benchmark_export_metrics <- function(dots) {
  if (length(dots) && !identical(names(dots), "metrics")) {
    stop(
      "Only metrics can be supplied as an additional argument.",
      call. = FALSE
    )
  }
  dots[["metrics"]]
}

benchmark_filter_metrics <- function(df, metrics, object) {
  if (is.null(metrics)) {
    return(df)
  }
  benchmark_table_selection(
    unique((object$metrics_long %||% object$metrics)$metric),
    metrics,
    "metrics"
  )
  if (!"metric" %in% names(df)) {
    if (!NROW(df)) {
      return(df)
    }
    stop("This table does not support filtering by metrics.", call. = FALSE)
  }
  df[df$metric %in% metrics, , drop = FALSE]
}

#' @rdname benchmark_collection
#' @param row.names Optional row names passed to [as.data.frame()].
#' @param optional Passed to [as.data.frame()].
#' @param what Export long metrics, runs or one of the summary tables.
#' @method as.data.frame benchmark_collection
#' @export
as.data.frame.benchmark_collection <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  what = c(
    "metrics",
    "runs",
    "dataset",
    "method",
    "pairwise",
    "sample",
    "quality",
    "stability",
    "efficiency",
    "availability"
  ),
  ...
) {
  x <- benchmark_checked_collection(x)
  what <- match.arg(what)
  metrics <- benchmark_export_metrics(list(...))
  out <- switch(
    what,
    metrics = x$metrics_long,
    runs = x$runs,
    dataset = x$dataset_summary,
    method = x$method_summary,
    pairwise = x$pairwise,
    sample = x$sample_summary,
    x$rankings[[what]]
  )
  out <- benchmark_filter_metrics(out, metrics, x)
  if (!is.data.frame(out)) {
    out <- data.frame()
  } else {
    out <- as.data.frame(out, stringsAsFactors = FALSE)
    if (nrow(out) > 0L && !"task" %in% colnames(out)) {
      out <- cbind(
        data.frame(task = rep(x$task, nrow(out)), stringsAsFactors = FALSE),
        out
      )
    }
  }
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  if (what == "metrics") {
    attr(out, "benchmark_settings") <- x$stats_config
    attr(out, "benchmark_metrics") <- if (is.null(metrics)) {
      x$default_metrics
    } else {
      unique(out$metric)
    }
  }
  out
}

benchmark_collection_plot <- function(
  collection,
  plot_type = "auto",
  metrics = NULL,
  methods = NULL,
  sort_by = c("quality", "method", "runtime", "memory"),
  show_values = TRUE,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  palette = "Chinese",
  palcolor = NULL,
  theme_use = NULL,
  theme_args = list(),
  reference_method = NULL,
  show_pareto = FALSE,
  verbose = TRUE
) {
  sort_by <- match.arg(sort_by)
  allowed <- c(
    "bar",
    "heatmap",
    "rank",
    "paired",
    "forest",
    "tradeoff",
    "stability",
    "coverage",
    "failure",
    "scaling",
    "funkyheatmap",
    "quality",
    "overview"
  )
  requested <- benchmark_validate_plot_types(
    plot_type = plot_type,
    allowed = allowed,
    default_auto = "bar"
  )
  if (
    isTRUE(collection$ambiguous) &&
      any(
        requested %in%
          c(
            "paired",
            "forest",
            "tradeoff",
            "coverage",
            "failure",
            "scaling",
            "stability"
          )
      )
  ) {
    stop(
      "Identify repeated observations with result_id or explicit seed and fold labels for this plot.",
      call. = FALSE
    )
  }
  all_methods <- unique(collection$runs$method)
  methods <- benchmark_selected_names(methods, all_methods, collection$task)
  reference_method <- benchmark_selected_names(
    reference_method,
    all_methods,
    collection$task
  )
  full_palette <- if (is.null(palcolor) || is.null(names(palcolor))) {
    benchmark_collection_palette(all_methods, palette, palcolor)
  } else {
    palcolor
  }
  collection <- benchmark_subset_collection(collection, methods)
  if (!is.null(reference_method)) {
    validate_scalar_string(reference_method, "reference_method")
    if (!reference_method %in% collection$runs$method) {
      stop("Unknown or excluded reference_method.", call. = FALSE)
    }
  }
  ms_df <- collection$method_summary
  sample_unit <- identical(collection$stats_config$inference_unit, "sample")
  ds_df <- if (sample_unit) {
    collection$sample_summary
  } else {
    collection$dataset_summary
  }
  if (sample_unit && nrow(ds_df)) {
    ds_df$dataset <- paste(
      utils::URLencode(
        as.character(ds_df$dataset),
        reserved = TRUE,
        repeated = TRUE
      ),
      ds_df$sample_id,
      sep = "/"
    )
  }
  avail_metrics <- unique(ms_df$metric)
  if (!is.null(metrics)) {
    metrics_use <- benchmark_table_selection(avail_metrics, metrics, "metrics")
  } else {
    metrics_use <- intersect(collection$default_metrics, avail_metrics)
    if (!length(metrics_use)) {
      metrics_use <- benchmark_default_metrics(
        list(task = collection$task, metrics = collection$metrics_long),
        avail_metrics
      )
    }
  }
  stat_theme <- benchmark_prepare_stat_theme(
    theme_use %||% "theme_scop",
    theme_args
  )
  if (!length(avail_metrics)) {
    if (!all(requested %in% c("failure", "scaling"))) {
      stop("The selected runs contain no metrics.", call. = FALSE)
    }
    special <- lapply(requested, function(pt) {
      benchmark_run_plot(collection, pt, metrics_use, full_palette, stat_theme)
    })
    return(benchmark_finalize_plots(
      stats::setNames(special, requested),
      combine,
      nrow,
      ncol,
      byrow
    ))
  }
  ds_sub <- ds_df[ds_df$metric %in% metrics_use, , drop = FALSE]
  ms_sub <- ms_df[ms_df$metric %in% metrics_use, , drop = FALSE]

  if (
    !any(is.finite(ms_sub$median)) &&
      any(!requested %in% c("failure", "coverage", "scaling", "stability"))
  ) {
    log_message(
      "Selected metrics contain no finite values in this {.cls benchmark_collection}",
      message_type = "error"
    )
  }

  all_sub_methods <- unique(c(
    as.character(ms_sub$method),
    as.character(collection$runs$method)
  ))
  if ("paired" %in% requested) {
    panel <- benchmark_common_panel(collection$metrics_long, all_sub_methods)
    panel <- panel[panel$metric %in% metrics_use, , drop = FALSE]
    if (length(all_sub_methods) < 2L || !nrow(panel)) {
      stop(
        "No jointly evaluable selected methods for a paired plot.",
        call. = FALSE
      )
    }
    if (sample_unit) {
      panel$dataset <- paste(
        utils::URLencode(
          as.character(panel$dataset),
          reserved = TRUE,
          repeated = TRUE
        ),
        panel$sample_id,
        sep = "/"
      )
    }
    paired <- benchmark_collection_dataset_summary(panel)
  }
  if (identical(sort_by, "method")) {
    method_levels <- sort(all_sub_methods)
  } else if (identical(sort_by, "runtime")) {
    rt_sub <- ms_df[
      ms_df$metric == "runtime_s" & ms_df$method %in% all_sub_methods,
      ,
      drop = FALSE
    ]
    rt_vals <- rep(Inf, length(all_sub_methods))
    names(rt_vals) <- all_sub_methods
    if (nrow(rt_sub) > 0L) {
      fin_rt <- is.finite(rt_sub$median)
      rt_vals[rt_sub$method[fin_rt]] <- rt_sub$median[fin_rt]
    }
    method_levels <- all_sub_methods[order(rt_vals, all_sub_methods)]
  } else if (identical(sort_by, "memory")) {
    pm_sub <- ms_df[
      ms_df$metric == "peak_memory_mb" & ms_df$method %in% all_sub_methods,
      ,
      drop = FALSE
    ]
    pm_vals <- rep(Inf, length(all_sub_methods))
    names(pm_vals) <- all_sub_methods
    if (nrow(pm_sub) > 0L) {
      fin_pm <- is.finite(pm_sub$median)
      pm_vals[pm_sub$method[fin_pm]] <- pm_sub$median[fin_pm]
    }
    method_levels <- all_sub_methods[order(pm_vals, all_sub_methods)]
  } else {
    rank_col <- if (
      "penalized_mean_rank" %in%
        colnames(ms_sub) &&
        any(is.finite(ms_sub$penalized_mean_rank))
    ) {
      "penalized_mean_rank"
    } else {
      "mean_rank"
    }
    rank_rows <- is.finite(ms_sub[[rank_col]]) & ms_sub$ranking
    if (any(rank_rows)) {
      rank_df <- ms_sub[rank_rows, , drop = FALSE]
      rank_agg <- stats::aggregate(
        stats::as.formula(paste(rank_col, "~ method")),
        data = rank_df,
        FUN = mean
      )
      rank_agg <- rank_agg[
        order(rank_agg[[rank_col]], rank_agg$method),
        ,
        drop = FALSE
      ]
      method_levels <- unique(c(rank_agg$method, all_sub_methods))
    } else {
      method_levels <- all_sub_methods
    }
  }
  method_colors <- benchmark_collection_palette(
    method_levels,
    palette,
    full_palette
  )
  plots <- list()
  for (pt in requested) {
    plots[[pt]] <- switch(
      pt,
      stability = ,
      coverage = ,
      failure = ,
      scaling = benchmark_run_plot(
        collection,
        pt,
        metrics_use,
        full_palette,
        stat_theme,
        method_levels
      ),
      funkyheatmap = benchmark_funky_summary(ms_sub, metrics_use, verbose),
      quality = ,
      bar = benchmark_collection_bar_plot(
        ms_sub = ms_sub,
        metrics_use = metrics_use,
        method_levels = method_levels,
        method_colors = method_colors,
        show_values = show_values,
        stat_theme = stat_theme,
        task = collection$task
      ),
      heatmap = benchmark_collection_heatmap_plot(
        ms_sub = ms_sub,
        metrics_use = metrics_use,
        method_levels = method_levels,
        show_values = show_values,
        theme_use = theme_use %||% "theme_scop",
        theme_args = theme_args,
        task = collection$task
      ),
      rank = benchmark_collection_rank_plot(
        ds_sub = ds_sub,
        method_levels = method_levels,
        method_colors = method_colors,
        stat_theme = stat_theme,
        n_datasets = length(unique(ds_df$dataset))
      ),
      paired = benchmark_collection_paired_plot(
        ds_sub = paired,
        metrics_use = metrics_use,
        method_levels = method_levels,
        method_colors = method_colors,
        stat_theme = stat_theme
      ),
      forest = benchmark_collection_forest_plot(
        collection = collection,
        metrics_use = metrics_use,
        method_levels = method_levels,
        method_colors = method_colors,
        stat_theme = stat_theme,
        reference_method = reference_method
      ),
      tradeoff = benchmark_collection_tradeoff_plot(
        collection,
        metrics_use,
        method_levels,
        method_colors,
        stat_theme,
        show_pareto = show_pareto
      ),
      overview = {
        p_bar <- benchmark_collection_bar_plot(
          ms_sub = ms_sub,
          metrics_use = metrics_use,
          method_levels = method_levels,
          method_colors = method_colors,
          show_values = show_values,
          stat_theme = stat_theme,
          task = collection$task
        )
        p_rank <- benchmark_collection_rank_plot(
          ds_sub = ds_sub,
          method_levels = method_levels,
          method_colors = method_colors,
          stat_theme = stat_theme,
          n_datasets = length(unique(ds_df$dataset))
        )
        if (sample_unit) {
          p_bar <- p_bar +
            ggplot2::labs(
              title = gsub(
                "dataset",
                "sample",
                p_bar$labels$title,
                fixed = TRUE
              )
            )
          p_rank <- p_rank +
            ggplot2::labs(
              title = gsub(
                "dataset",
                "sample",
                p_rank$labels$title,
                fixed = TRUE
              ),
              x = "Per-sample rank (1 = best)"
            )
        }
        check_r("patchwork", install = FALSE, verbose = FALSE)
        patchwork::wrap_plots(
          benchmark_free_panel(p_bar),
          p_rank,
          nrow = 1L,
          widths = c(1.35, 1)
        ) +
          patchwork::plot_annotation(tag_levels = "a")
      }
    )
    if (
      sample_unit && pt %in% c("bar", "quality", "rank", "paired", "forest")
    ) {
      labels <- plots[[pt]]$labels
      rename <- function(x) {
        if (!is.null(x)) gsub("dataset", "sample", x, fixed = TRUE)
      }
      plots[[pt]] <- plots[[pt]] +
        ggplot2::labs(title = rename(labels$title), x = rename(labels$x))
    }
  }

  benchmark_finalize_plots(
    plots = plots,
    combine = combine,
    nrow = nrow,
    ncol = ncol,
    byrow = byrow
  )
}

benchmark_collection_palette <- function(
  methods,
  palette = "Chinese",
  palcolor = NULL
) {
  cols <- spatial_palette_colors(
    x = methods,
    type = "discrete",
    palette = palette,
    palcolor = palcolor
  )
  stats::setNames(as.character(cols), methods)
}

benchmark_collection_task_title <- function(task) {
  switch(
    task,
    spatial_domain = "Spatial domain benchmark",
    integration = "Integration benchmark",
    annotation = "Annotation benchmark",
    deconvolution = "Deconvolution benchmark",
    grn = "GRN benchmark",
    ccc = "CCC benchmark",
    cnv = "CNV benchmark",
    metabolism = "Metabolism benchmark",
    atac = "Chromatin accessibility benchmark",
    multiome = "Multiome benchmark",
    "Benchmark"
  )
}

benchmark_collection_bar_plot <- function(
  ms_sub,
  metrics_use,
  method_levels,
  method_colors,
  show_values,
  stat_theme,
  task
) {
  df <- ms_sub
  target <- which(df$direction == "target" & df$comparable)
  df$raw_median <- df$median
  df$median[target] <- -df$utility_median[target]
  df$value <- df$median
  df$q25[target] <- -df$utility_q75[target]
  df$q75[target] <- -df$utility_q25[target]
  df$method <- factor(df$method, levels = rev(method_levels))
  metric_labels <- benchmark_metric_labels(metrics_use)
  if (length(target)) {
    names_target <- unique(df$metric[target])
    metric_labels[names_target] <- paste0(
      metric_labels[names_target],
      " (absolute error)"
    )
  }
  df$metric_label <- factor(
    unname(metric_labels[df$metric]),
    levels = unname(metric_labels[metrics_use])
  )
  df$val_label <- vapply(
    seq_len(nrow(df)),
    function(i) {
      if (!is.finite(df$median[[i]])) {
        return("NA")
      }
      benchmark_format_metric(df$median[[i]], df$metric[[i]])
    },
    character(1)
  )
  y_idx <- seq_along(levels(df$method))
  stripe_df <- data.frame(
    ymin = y_idx[y_idx %% 2L == 1L] - 0.5,
    ymax = y_idx[y_idx %% 2L == 1L] + 0.5
  )

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$median, y = .data$method, fill = .data$method)
  ) +
    ggplot2::geom_rect(
      data = stripe_df,
      ggplot2::aes(
        xmin = -Inf,
        xmax = Inf,
        ymin = .data$ymin,
        ymax = .data$ymax
      ),
      inherit.aes = FALSE,
      fill = "#EEF2F7",
      alpha = 0.5,
      colour = NA
    ) +
    ggplot2::geom_col(
      width = 0.62,
      colour = "#1F2937",
      linewidth = 0.25,
      na.rm = TRUE
    ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = .data$q25, xmax = .data$q75),
      width = 0.22,
      linewidth = 0.4,
      colour = "#1F2937",
      orientation = "y",
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(values = method_colors, guide = "none") +
    ggplot2::scale_x_continuous(
      breaks = function(lims) benchmark_bar_x_breaks(lims, length(metrics_use)),
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = c(0, 0.36))
    ) +
    ggplot2::facet_wrap(
      ~metric_label,
      scales = "free_x",
      ncol = min(4L, length(metrics_use)),
      labeller = ggplot2::label_wrap_gen(width = 18)
    ) +
    ggplot2::labs(
      title = paste0(
        benchmark_collection_task_title(task),
        if (any(df$inference_unit == "sample")) {
          " across samples (median and IQR)"
        } else if (any(df$n_datasets_attempted > 1L)) {
          " across datasets (median and IQR)"
        } else if (any(df$n_runs_attempted > 1L)) {
          " (within-dataset summary)"
        } else {
          ""
        }
      ),
      x = NULL,
      y = NULL
    ) +
    stat_theme +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.major.x = plot_grid_line(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.spacing = grid::unit(8, "pt"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", size = 9.5),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 10.5,
        face = "plain"
      )
    )
  if (isTRUE(show_values)) {
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(
          x = pmax(.data$median, .data$q75, na.rm = TRUE),
          label = .data$val_label
        ),
        hjust = -0.18,
        size = 2.6,
        colour = "#1F2937",
        na.rm = TRUE
      )
  }
  p
}

benchmark_collection_heatmap_plot <- function(
  ms_sub,
  metrics_use,
  method_levels,
  show_values,
  theme_use,
  theme_args,
  task
) {
  df <- ms_sub
  df$scaled <- NA_real_
  for (m in metrics_use) {
    idx <- which(df$metric == m)
    if (length(idx) > 0L && isTRUE(df$comparable[idx[1L]])) {
      dir <- df$direction[idx[[1L]]]
      tgt <- if ("target" %in% colnames(df)) {
        as.numeric(df$target[idx[[1L]]])
      } else {
        NA_real_
      }
      df$scaled[idx] <- if (identical(dir, "target")) {
        benchmark_normalize_metric(
          df$utility_median[idx],
          "higher"
        )
      } else {
        benchmark_normalize_metric(
          df$median[idx],
          dir,
          target = tgt
        )
      }
    }
  }
  df$method <- factor(df$method, levels = rev(method_levels))
  metric_labels <- benchmark_metric_labels(metrics_use)
  target <- which(df$direction == "target" & df$comparable)
  df$raw_median <- df$median
  if (length(target)) {
    df$median[target] <- -df$utility_median[target]
    keys <- unique(df$metric[target])
    metric_labels[keys] <- paste0(metric_labels[keys], " (absolute error)")
  }
  df$metric_label <- factor(
    unname(metric_labels[df$metric]),
    levels = unname(metric_labels[metrics_use])
  )
  df$val_label <- vapply(
    seq_len(nrow(df)),
    function(i) {
      if (!is.finite(df$median[[i]])) {
        return("NA")
      }
      benchmark_format_metric(df$median[[i]], df$metric[[i]])
    },
    character(1)
  )
  df$text_tone <- ifelse(
    is.finite(df$scaled) & df$scaled > 0.68,
    "light",
    "dark"
  )
  plot_theme <- apply_plot_theme(theme_use, theme_args)
  border <- ggplot2::calc_element("panel.border", plot_theme)
  if (inherits(border, "element_rect")) {
    border$fill <- NA
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$metric_label, y = .data$method, fill = .data$scaled)
  ) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradientn(
      colours = palette_colors(palette = "Reds"),
      limits = c(0, 1),
      na.value = "white",
      name = "Relative\nmedian",
      guide = plot_colorbar(
        theme = ggplot2::theme(legend.frame = border)
      )
    ) +
    ggplot2::scale_x_discrete(expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_discrete(
      labels = benchmark_wrap_method,
      expand = ggplot2::expansion(add = 0.5)
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = paste0(benchmark_collection_task_title(task), " summary matrix"),
      x = NULL,
      y = NULL
    ) +
    plot_theme +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1, vjust = 1),
      legend.title = ggplot2::element_text(lineheight = 0.95),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 10.5,
        face = "plain"
      ),
      plot.margin = ggplot2::margin(5, 8, 5, 5)
    )
  if (isTRUE(show_values)) {
    p <- p +
      ggplot2::geom_text(
        ggplot2::aes(label = .data$val_label, colour = .data$text_tone),
        size = 2.8,
        show.legend = FALSE
      ) +
      ggplot2::scale_color_manual(values = c(light = "white", dark = "black"))
  }
  p
}

benchmark_collection_rank_plot <- function(
  ds_sub,
  method_levels,
  method_colors,
  stat_theme,
  n_datasets
) {
  rank_rows <- is.finite(ds_sub$rank) & ds_sub$ranking
  if (!any(rank_rows)) {
    log_message(
      "No finite per-dataset ranks are available for {.val rank} plot",
      message_type = "error"
    )
  }
  per_ds <- ds_sub[
    rank_rows,
    c("dataset", "method", "metric", "rank"),
    drop = FALSE
  ]
  per_ds$metric <- factor(
    per_ds$metric,
    levels = unique(per_ds$metric),
    labels = unname(benchmark_metric_labels(unique(per_ds$metric)))
  )
  per_ds$method <- factor(per_ds$method, levels = rev(method_levels))
  mean_df <- stats::aggregate(rank ~ method + metric, data = per_ds, FUN = mean)
  mean_df$label <- sprintf("%.2f", mean_df$rank)
  k <- length(method_levels)
  y_idx <- seq_along(levels(per_ds$method))
  stripe_df <- data.frame(
    ymin = y_idx[y_idx %% 2L == 1L] - 0.5,
    ymax = y_idx[y_idx %% 2L == 1L] + 0.5
  )

  ggplot2::ggplot(
    per_ds,
    ggplot2::aes(x = .data$rank, y = .data$method, fill = .data$method)
  ) +
    ggplot2::geom_rect(
      data = stripe_df,
      ggplot2::aes(
        xmin = -Inf,
        xmax = Inf,
        ymin = .data$ymin,
        ymax = .data$ymax
      ),
      inherit.aes = FALSE,
      fill = "#EEF2F7",
      alpha = 0.5,
      colour = NA
    ) +
    ggplot2::geom_vline(
      xintercept = seq_len(k),
      colour = "grey85",
      linetype = 2,
      linewidth = 0.35
    ) +
    ggplot2::geom_boxplot(
      width = 0.42,
      alpha = 0.35,
      colour = "#334155",
      linewidth = 0.35,
      outlier.shape = NA
    ) +
    ggplot2::geom_jitter(
      ggplot2::aes(colour = .data$method),
      position = ggplot2::position_jitter(height = .14, width = 0, seed = 42L),
      size = 2.1,
      alpha = 0.85,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = mean_df,
      ggplot2::aes(x = .data$rank, y = .data$method),
      inherit.aes = FALSE,
      shape = 23,
      size = 3.0,
      fill = "white",
      colour = "#111827",
      stroke = 0.8
    ) +
    ggplot2::geom_text(
      data = mean_df,
      ggplot2::aes(x = k + 0.25, y = .data$method, label = .data$label),
      inherit.aes = FALSE,
      hjust = 0,
      size = 2.7,
      colour = "#1F2937"
    ) +
    ggplot2::scale_fill_manual(values = method_colors, guide = "none") +
    ggplot2::scale_colour_manual(values = method_colors, guide = "none") +
    ggplot2::scale_x_continuous(
      breaks = seq_len(k),
      limits = c(0.75, k + 0.85)
    ) +
    ggplot2::facet_wrap(~metric) +
    ggplot2::labs(
      title = sprintf(
        "Method ranks (%d %s)",
        n_datasets,
        if (n_datasets == 1L) "dataset" else "datasets"
      ),
      x = "Per-dataset rank (1 = best)",
      y = NULL
    ) +
    stat_theme +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 10.5,
        face = "plain"
      )
    )
}

benchmark_collection_paired_plot <- function(
  ds_sub,
  metrics_use,
  method_levels,
  method_colors,
  stat_theme
) {
  df <- ds_sub[is.finite(ds_sub$value_median), , drop = FALSE]
  target <- which(df$direction == "target" & df$comparable)
  df$raw_median <- df$value_median
  df$value_median[target] <- -df$utility_median[target]
  df$method <- factor(df$method, levels = method_levels)
  metric_labels <- benchmark_metric_labels(metrics_use)
  if (length(target)) {
    names_target <- unique(df$metric[target])
    metric_labels[names_target] <- paste0(
      metric_labels[names_target],
      " (absolute error)"
    )
  }
  df$metric_label <- factor(
    unname(metric_labels[df$metric]),
    levels = unname(metric_labels[metrics_use])
  )
  med_df <- stats::aggregate(
    value_median ~ method + metric_label,
    data = df,
    FUN = stats::median
  )

  ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data$method,
      y = .data$value_median,
      group = .data$dataset
    )
  ) +
    ggplot2::geom_line(
      colour = "#94A3B8",
      linewidth = 0.45,
      alpha = 0.75
    ) +
    ggplot2::geom_point(
      ggplot2::aes(colour = .data$method),
      size = 2.0,
      alpha = 0.8,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = med_df,
      ggplot2::aes(
        x = .data$method,
        y = .data$value_median,
        fill = .data$method
      ),
      inherit.aes = FALSE,
      shape = 23,
      size = 3.2,
      colour = "#111827",
      stroke = 0.7,
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_manual(values = method_colors, guide = "none") +
    ggplot2::scale_fill_manual(values = method_colors, guide = "none") +
    ggplot2::facet_wrap(
      ~metric_label,
      scales = "free_y",
      nrow = 1L
    ) +
    ggplot2::labs(
      title = "Paired comparison across datasets",
      x = NULL,
      y = NULL
    ) +
    stat_theme +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = plot_grid_line(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", size = 9.5),
      axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 10.5,
        face = "plain"
      )
    )
}

benchmark_collection_forest_plot <- function(
  collection,
  metrics_use,
  method_levels,
  method_colors,
  stat_theme,
  reference_method = NULL
) {
  if (length(method_levels) < 2L) {
    log_message(
      "{.val forest} plot requires at least 2 methods",
      message_type = "error"
    )
  }
  ref <- reference_method %||% method_levels[[1L]]
  if (!ref %in% method_levels) {
    stop("Unknown or excluded reference_method.", call. = FALSE)
  }
  pw <- collection$pairwise
  if (!is.data.frame(pw) || nrow(pw) == 0L) {
    log_message(
      "No paired comparisons available for {.val forest} plot",
      message_type = "error"
    )
  }
  ms <- collection$method_summary
  f_metrics <- intersect(metrics_use, ms$metric[ms$ranking])
  if (length(f_metrics) == 0L) {
    f_metrics <- metrics_use
  }
  pw_sub <- pw[
    pw$metric %in% f_metrics & (pw$method_1 == ref | pw$method_2 == ref),
    ,
    drop = FALSE
  ]
  if (nrow(pw_sub) == 0L) {
    log_message(
      "No paired comparisons against {.val {ref}} found for selected metrics",
      message_type = "error"
    )
  }

  other_methods <- setdiff(method_levels, ref)
  rows <- lapply(seq_len(nrow(pw_sub)), function(i) {
    r <- pw_sub[i, , drop = FALSE]
    if (identical(r$method_2, ref)) {
      meth <- r$method_1
      est <- r$median_diff
      lo <- r$ci_low
      hi <- r$ci_high
      win <- if ("win_rate_1" %in% colnames(r)) r$win_rate_1 else r$win_rate
    } else {
      meth <- r$method_2
      est <- -r$median_diff
      lo <- if (is.finite(r$ci_high)) -r$ci_high else NA_real_
      hi <- if (is.finite(r$ci_low)) -r$ci_low else NA_real_
      win <- if ("win_rate_2" %in% colnames(r)) {
        r$win_rate_2
      } else {
        tie_r <- if ("tie_rate" %in% colnames(r)) r$tie_rate else 0
        max(0, 1 - r$win_rate - tie_r)
      }
    }
    if (!meth %in% other_methods) {
      return(NULL)
    }
    data.frame(
      method = meth,
      metric = r$metric,
      n_paired = r$n_paired,
      median_diff = est,
      ci_low = lo,
      ci_high = hi,
      win_rate = win,
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, Filter(Negate(is.null), rows))
  if (!is.data.frame(df) || nrow(df) == 0L) {
    log_message(
      "No paired method differences could be plotted for {.val forest}",
      message_type = "error"
    )
  }
  df$method <- factor(df$method, levels = rev(other_methods))
  metric_labels <- benchmark_metric_labels(f_metrics)
  df$metric_label <- factor(
    unname(metric_labels[df$metric]),
    levels = unname(metric_labels[f_metrics])
  )
  n_unique <- unique(df$n_paired[is.finite(df$n_paired)])
  varies_n <- length(n_unique) > 1L
  df$label <- if (varies_n) {
    sprintf("%+.2f (n=%d)", df$median_diff, df$n_paired)
  } else {
    sprintf("%+.2f", df$median_diff)
  }
  y_idx <- seq_along(levels(df$method))
  stripe_df <- data.frame(
    ymin = y_idx[y_idx %% 2L == 1L] - 0.5,
    ymax = y_idx[y_idx %% 2L == 1L] + 0.5
  )
  has_ci <- any(is.finite(df$ci_low) & is.finite(df$ci_high))
  conf_val <- collection$stats_config$conf_level %||% 0.95
  conf_pct <- sub("\\.?0+$", "", sprintf("%.2f", 100 * conf_val))
  n_txt <- if (varies_n) {
    sprintf("n = %d-%d paired datasets", min(n_unique), max(n_unique))
  } else {
    sprintf(
      "n = %d %s",
      max(n_unique),
      if (max(n_unique) == 1L) "dataset" else "datasets"
    )
  }
  title_txt <- if (has_ci) {
    sprintf("Paired effect vs %s (%s, %s%% CI)", ref, n_txt, conf_pct)
  } else {
    sprintf("Paired effect vs %s (%s)", ref, n_txt)
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data$median_diff, y = .data$method)
  ) +
    ggplot2::geom_rect(
      data = stripe_df,
      ggplot2::aes(
        xmin = -Inf,
        xmax = Inf,
        ymin = .data$ymin,
        ymax = .data$ymax
      ),
      inherit.aes = FALSE,
      fill = "#EEF2F7",
      alpha = 0.5,
      colour = NA
    ) +
    ggplot2::geom_vline(
      xintercept = 0,
      colour = "#64748B",
      linetype = 2,
      linewidth = 0.5
    )
  if (has_ci) {
    p <- p +
      ggplot2::geom_errorbar(
        ggplot2::aes(xmin = .data$ci_low, xmax = .data$ci_high),
        orientation = "y",
        width = 0.22,
        linewidth = 0.45,
        colour = "#334155",
        na.rm = TRUE
      )
  }
  p +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data$method),
      shape = 23,
      size = 3.2,
      colour = "#111827",
      stroke = 0.65,
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        x = ifelse(
          is.finite(.data$ci_high),
          pmax(.data$median_diff, .data$ci_high),
          .data$median_diff
        ),
        label = .data$label
      ),
      hjust = -0.45,
      size = 2.65,
      colour = "#1F2937"
    ) +
    ggplot2::scale_fill_manual(values = method_colors, guide = "none") +
    ggplot2::scale_x_continuous(
      labels = benchmark_format_axis_number,
      expand = ggplot2::expansion(mult = c(0.12, 0.34))
    ) +
    ggplot2::facet_wrap(~metric_label, scales = "free_x", nrow = 1L) +
    ggplot2::labs(
      title = title_txt,
      x = "Median paired difference (positive = better)",
      y = NULL
    ) +
    stat_theme +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.major.x = plot_grid_line(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.spacing = grid::unit(8, "pt"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", size = 9.5),
      plot.title = ggplot2::element_text(
        hjust = 0.5,
        size = 10.5,
        face = "plain"
      )
    )
}
