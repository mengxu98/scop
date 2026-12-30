benchmark_nested_estimate <- function(x, value) {
  if (!length(value) || !any(is.finite(value))) {
    return(c(median = NA_real_, mean = NA_real_))
  }
  if (all(is.na(x$sample_id)) && all(is.na(x$fold))) {
    return(c(median = stats::median(value), mean = mean(value)))
  }
  samples <- benchmark_group_rows(x, "sample_id")
  estimates <- vapply(
    samples,
    function(i) {
      if (all(is.na(x$fold[i]))) {
        return(c(stats::median(value[i]), mean(value[i])))
      }
      repeats <- benchmark_group_rows(x[i, , drop = FALSE], "round_id")
      per_repeat <- vapply(
        repeats,
        function(j) {
          ids <- i[j]
          folds <- split(value[ids], x$fold[ids])
          c(
            mean(vapply(folds, stats::median, numeric(1))),
            mean(vapply(folds, mean, numeric(1)))
          )
        },
        numeric(2)
      )
      c(stats::median(per_repeat[1L, ]), mean(per_repeat[2L, ]))
    },
    numeric(2)
  )
  c(median = stats::median(estimates[1L, ]), mean = mean(estimates[2L, ]))
}

benchmark_seed_deviation <- function(ok) {
  if (nrow(ok) < 2L) {
    return(NA_real_)
  }
  seed <- ok$backend_seed
  seed[is.na(seed)] <- ok$effective_seed[is.na(seed)]
  known <- !is.na(seed)
  if (length(unique(seed[known])) < 2L) {
    return(NA_real_)
  }
  sub <- ok[known, , drop = FALSE]
  sub$actual_seed <- seed[known]
  sub$partition <- ifelse(is.na(sub$fold), "single", sub$round_id)
  if (!is.null(sub$allocation_hash)) {
    known <- !is.na(sub$allocation_hash)
    sub$partition[known] <- sub$allocation_hash[known]
  }
  groups <- benchmark_group_rows(sub, c("sample_id", "partition", "fold"))
  sds <- vapply(
    groups,
    function(i) {
      estimates <- vapply(
        split(sub$value[i], sub$actual_seed[i]),
        stats::median,
        numeric(1)
      )
      if (length(estimates) > 1L) stats::sd(estimates) else NA_real_
    },
    numeric(1)
  )
  if (any(is.finite(sds))) stats::median(sds, na.rm = TRUE) else NA_real_
}

benchmark_collection_dataset_summary <- function(metrics_long) {
  if (!is.data.frame(metrics_long) || !nrow(metrics_long)) {
    return(data.frame())
  }
  groups <- benchmark_group_rows(metrics_long, c("dataset", "method", "metric"))
  rows <- lapply(groups, function(idx) {
    x <- metrics_long[idx, , drop = FALSE]
    ok <- x[x$usable, , drop = FALSE]
    raw <- benchmark_nested_estimate(ok, ok$value)
    utility <- benchmark_nested_estimate(ok, ok$utility)
    count <- function(values) length(unique(values[!is.na(values)]))
    seeds <- count(ok$effective_seed)
    n <- nrow(ok)
    data.frame(
      dataset = x$dataset[1L],
      method = x$method[1L],
      metric = x$metric[1L],
      direction = x$direction[1L],
      target = x$target[1L],
      category = x$category[1L],
      comparable = x$comparable[1L],
      ranking = x$ranking[1L],
      value_median = unname(raw[1]),
      value_mean = unname(raw[2]),
      value_sd = if (n > 1L) stats::sd(ok$value) else NA_real_,
      value_iqr = if (n) stats::IQR(ok$value) else NA_real_,
      utility_median = unname(utility[1]),
      utility_mean = unname(utility[2]),
      utility_sd = if (n > 1L && all(is.finite(ok$utility))) {
        stats::sd(ok$utility)
      } else {
        NA_real_
      },
      n_attempted = nrow(x),
      n_success = n,
      n_seeds = if (seeds) seeds else count(ok$seed),
      seed_sd = benchmark_seed_deviation(ok),
      n_seed_labels = count(x$seed),
      n_effective_seeds = seeds,
      n_replicates = count(ok$round_id),
      n_samples = count(ok$sample_id),
      n_folds = if (any(!is.na(ok$fold))) {
        nrow(unique(ok[c("sample_id", "round_id", "fold")]))
      } else {
        0L
      },
      execution_success_rate = mean(x$execution_status == "success"),
      evaluation_success_rate = if (x$category[1L] == "efficiency") {
        NA_real_
      } else {
        mean(x$evaluation_status == "success")
      },
      success_rate = n / nrow(x),
      stringsAsFactors = FALSE
    )
  })
  benchmark_collection_assign_dataset_ranks(do.call(rbind, rows))
}

benchmark_average_ranks <- function(x, tolerance = 1e-12) {
  i <- order(x, na.last = NA)
  if (length(i) > 1L) {
    start <- i[1L]
    for (j in i[-1L]) {
      if (isTRUE(x[j] - x[start] <= tolerance)) {
        x[j] <- x[start]
      } else {
        start <- j
      }
    }
  }
  rank(x, ties.method = "average", na.last = "keep")
}

benchmark_collection_assign_dataset_ranks <- function(df) {
  if (!is.data.frame(df) || !nrow(df)) {
    return(df)
  }
  df$rank <- NA_real_
  for (i in benchmark_group_rows(df, c("dataset", "metric"))) {
    rankable <- df$comparable[i] &
      (df$ranking[i] | df$category[i] == "efficiency") &
      is.finite(df$utility_median[i])
    if (any(rankable)) {
      df$rank[i[rankable]] <- benchmark_average_ranks(
        -df$utility_median[i[rankable]]
      )
    }
  }
  df
}

benchmark_common_panel <- function(metrics, methods) {
  if (!nrow(metrics)) {
    return(metrics)
  }
  eligible <- metrics$usable & metrics$comparable & metrics$method %in% methods
  if (!any(eligible)) {
    return(metrics[FALSE, , drop = FALSE])
  }
  usable <- metrics[eligible, , drop = FALSE]
  key <- paste(usable$panel_id %||% usable$result_id, usable$metric, sep = "/")
  usable[
    tabulate(match(key, unique(key)))[match(key, unique(key))] ==
      length(methods),
    ,
    drop = FALSE
  ]
}

benchmark_paired_estimates <- function(panel, method_1, method_2) {
  a <- panel[panel$method == method_1 & panel$usable, , drop = FALSE]
  b <- panel[panel$method == method_2 & panel$usable, , drop = FALSE]
  i <- match(a$panel_id %||% a$result_id, b$panel_id %||% b$result_id)
  present <- !is.na(i)
  if (!any(present)) {
    return(NULL)
  }
  right <- b$utility[i[present]]
  left <- a[present, , drop = FALSE]
  order <- order(left$dataset, method = "radix")
  left <- left[order, , drop = FALSE]
  right <- right[order]
  groups <- benchmark_group_rows(left, "dataset")
  vapply(
    groups,
    function(idx) {
      z <- left[idx, , drop = FALSE]
      benchmark_nested_estimate(z, z$utility)[[1L]] -
        benchmark_nested_estimate(z, right[idx])[[1L]]
    },
    numeric(1)
  )
}

benchmark_collection_intervals <- function(
  summary,
  ds,
  conf_level,
  n_bootstrap,
  seed
) {
  if (!nrow(summary)) {
    return(summary)
  }
  summary$rank_ci_low <- summary$rank_ci_high <- summary$utility_ci_low <- summary$utility_ci_high <- NA_real_
  if (!n_bootstrap) {
    return(summary)
  }
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  probs <- c(1 - conf_level, 1 + conf_level) / 2
  for (i in seq_len(nrow(summary))) {
    index <- ds$method == summary$method[i] &
      ds$metric == summary$metric[i] &
      is.finite(ds$rank)
    n <- sum(index)
    if (n < 3L) {
      next
    }
    sub <- ds[index, , drop = FALSE]
    sub <- sub[order(sub$dataset, method = "radix"), , drop = FALSE]
    if (!is.null(seed)) {
      set.seed(seed)
    }
    draws <- vapply(
      seq_len(n_bootstrap),
      function(k) {
        j <- sample.int(n, replace = TRUE)
        c(mean(sub$rank[j]), stats::median(sub$utility_median[j]))
      },
      numeric(2)
    )
    summary[i, c("rank_ci_low", "rank_ci_high")] <- as.list(stats::quantile(
      draws[1L, ],
      probs,
      names = FALSE
    ))
    summary[
      i,
      c("utility_ci_low", "utility_ci_high")
    ] <- as.list(stats::quantile(draws[2L, ], probs, names = FALSE))
  }
  summary
}

benchmark_weighted_scores <- function(mt, weights, bounds) {
  if (is.null(weights) && is.null(bounds)) {
    return(mt)
  }
  if (
    !is.numeric(weights) ||
      !length(weights) ||
      !is.null(dim(weights)) ||
      any(!is.finite(weights)) ||
      any(weights <= 0) ||
      is.null(names(weights)) ||
      anyDuplicated(names(weights)) ||
      !is.finite(sum(weights)) ||
      !all(names(weights) %in% mt$metric) ||
      !is.list(bounds) ||
      anyDuplicated(names(bounds)) ||
      !setequal(names(weights), names(bounds)) ||
      "weighted_score" %in% mt$metric
  ) {
    stop(
      "Provide positive named weights and fixed bounds for the same available metrics.",
      call. = FALSE
    )
  }
  selected <- mt[mt$metric %in% names(weights), , drop = FALSE]
  if (any(!selected$comparable | !selected$ranking)) {
    stop(
      "Only comparable ranking metrics can contribute to a score.",
      call. = FALSE
    )
  }
  selected$piece <- NA_real_
  for (key in names(weights)) {
    i <- which(selected$metric == key)
    b <- bounds[[key]]
    if (
      !is.numeric(b) ||
        length(b) != 2L ||
        !setequal(names(b), c("worst", "best")) ||
        any(!is.finite(b))
    ) {
      stop(
        "Specify finite named worst and best values for ",
        key,
        ".",
        call. = FALSE
      )
    }
    scale <- benchmark_metric_utility(
      b[c("worst", "best")],
      selected$direction[i[1L]],
      selected$target[i[1L]]
    )
    if (!all(is.finite(scale)) || scale[2L] <= scale[1L]) {
      stop("Inverted utility bounds for ", key, ".", call. = FALSE)
    }
    selected$piece[i] <- weights[[key]] *
      pmax(0, pmin(1, (selected$utility[i] - scale[1L]) / diff(scale)))
  }
  groups <- benchmark_group_rows(selected, c("result_id", "method"))
  rows <- lapply(groups, function(i) {
    w <- selected[i[1L], names(mt), drop = FALSE]
    complete <- length(i) == length(weights) && all(selected$usable[i])
    w$metric <- "weighted_score"
    w$category <- "quality"
    w$n_evaluated <- NA_integer_
    w$direction <- "higher"
    w$target <- NA_real_
    w$value <- w$utility <- if (complete) {
      sum(selected$piece[i]) / sum(weights)
    } else {
      NA_real_
    }
    for (field in intersect(c("scaled", "raw_value"), names(w))) {
      w[[field]] <- w$value
    }
    w$usable <- complete
    w$evaluation_status <- if (complete) "success" else "unscorable"
    w
  })
  dplyr::bind_rows(c(list(mt), rows))
}

benchmark_rankings <- function(methods, runs, datasets) {
  status <- lapply(unique(runs$method), function(m) {
    r <- runs[runs$method == m, , drop = FALSE]
    data.frame(
      method = m,
      attempted = nrow(r),
      completed = sum(r$status == "success" & r$evaluation_status == "success"),
      partial = sum(r$evaluation_status == "partial"),
      dataset_coverage = length(unique(r$dataset)) / length(datasets),
      evaluable_coverage = length(unique(r$dataset[
        r$evaluation_status %in% c("success", "partial")
      ])) /
        length(datasets),
      execution_success_rate = mean(r$execution_status == "success"),
      evaluation_success_rate = mean(r$evaluation_status == "success"),
      completion_rate = mean(
        r$status == "success" & r$evaluation_status == "success"
      )
    )
  })
  availability <- do.call(rbind, status)
  availability$rank <- rank(
    -availability$completion_rate * availability$dataset_coverage,
    ties.method = "average"
  )
  rank_metrics <- function(df, field, descending) {
    if (!nrow(df)) {
      return(data.frame())
    }
    df$rank <- NA_real_
    for (i in benchmark_group_rows(df, "metric")) {
      score <- df[[field]][i]
      if (descending) {
        score <- -score
      }
      df$rank[i] <- benchmark_average_ranks(score)
    }
    df
  }
  if (!nrow(methods)) {
    return(list(
      quality = data.frame(),
      stability = data.frame(),
      efficiency = data.frame(),
      availability = availability
    ))
  }
  quality <- methods[
    methods$ranking & methods$comparable & methods$category != "efficiency",
    ,
    drop = FALSE
  ]
  efficiency <- methods[
    methods$category == "efficiency" & methods$comparable,
    ,
    drop = FALSE
  ]
  stability <- quality[is.finite(quality$seed_sd_median), , drop = FALSE]
  list(
    quality = rank_metrics(quality, "utility_median", TRUE),
    stability = rank_metrics(stability, "seed_sd_median", FALSE),
    efficiency = rank_metrics(efficiency, "utility_median", TRUE),
    availability = availability
  )
}

benchmark_collection_summary_tables <- function(mt, runs, datasets, config) {
  by_dataset <- benchmark_collection_dataset_summary(mt)
  sample_summary <- data.frame()
  panel <- mt
  units <- datasets
  ds <- by_dataset
  if (any(!is.na(runs$sample_id)) && nrow(mt)) {
    samples <- unique(runs[
      !is.na(runs$sample_id),
      c("dataset", "sample_id"),
      drop = FALSE
    ])
    identify <- function(x) {
      paste(
        utils::URLencode(
          as.character(x$dataset),
          reserved = TRUE,
          repeated = TRUE
        ),
        x$sample_id,
        sep = "/"
      )
    }
    sample_panel <- mt[!is.na(mt$sample_id), , drop = FALSE]
    if (nrow(sample_panel)) {
      sample_panel$dataset <- identify(sample_panel)
      sample_summary <- benchmark_collection_dataset_summary(sample_panel)
      key <- match(sample_summary$dataset, identify(samples))
      if (config$inference_unit == "sample") {
        panel <- sample_panel
        units <- identify(samples)
        runs$dataset <- identify(runs)
        ds <- sample_summary
      }
      sample_summary$dataset <- samples$dataset[key]
      sample_summary$sample_id <- samples$sample_id[key]
    }
  }
  ms <- benchmark_collection_method_summary(ds, runs, units)
  ms <- benchmark_collection_intervals(
    ms,
    ds,
    config$conf_level,
    config$n_bootstrap,
    config$bootstrap_seed
  )
  pw <- benchmark_collection_pairwise(
    ds,
    unique(runs$method),
    config$n_bootstrap,
    config$conf_level,
    config$bootstrap_seed,
    metrics_long = panel
  )
  if (nrow(ms)) {
    ms$inference_unit <- config$inference_unit
    ms$n_units <- length(units)
    ms$n_units_evaluable <- ms$n_datasets_evaluable
    ms$n_units_common <- ms$n_datasets_common
    if (config$inference_unit == "sample") {
      runs$dataset <- samples$dataset[match(runs$dataset, units)]
      original <- benchmark_collection_method_summary(
        by_dataset,
        runs,
        datasets
      )
      fields <- grep("^n_datasets", names(ms), value = TRUE)
      ms[fields] <- original[fields]
    }
  }
  if (nrow(pw)) {
    pw$inference_unit <- config$inference_unit
  }
  list(
    dataset = by_dataset,
    sample = sample_summary,
    method = ms,
    pairwise = pw
  )
}

benchmark_assemble_collection <- function(results, meta, config, rules) {
  id <- c("dataset", "sample_id", "round_id", "fold", "seed", "parameter_set")
  meta$input_hash <- vapply(
    results,
    function(x) {
      p <- x$provenance
      rlang::hash(list(
        p$input$identifiers,
        p$input$content,
        p$dataset$checksum,
        p$reference$fingerprint,
        p$reference$content,
        p$reference$training_labels,
        p$resampling$allocation_hash,
        p$resampling$partition_hash,
        p$solution$fingerprint
      ))
    },
    character(1)
  )
  known <- vapply(
    results,
    function(x) !is.null(x$provenance$input$content),
    logical(1)
  )
  for (i in split(which(known), meta$input_hash[known])) {
    if (
      length(unique(meta$dataset[i])) > 1L ||
        length(unique(meta$sample_id[i])) > 1L
    ) {
      stop(
        "Identical inputs cannot represent independent datasets or samples. Use one dataset identifier for repeated fits.",
        call. = FALSE
      )
    }
  }
  observations <- vapply(
    results,
    function(x) {
      p <- x$provenance
      p$resampling$observations %||% p$input$observations %||% NA_character_
    },
    character(1)
  )
  for (i in split(seq_along(observations), observations)) {
    if (length(unique(meta$dataset[i])) > 1L) {
      stop(
        "Identical observations cannot represent independent datasets.",
        call. = FALSE
      )
    }
  }
  samples <- vapply(
    results,
    function(x) {
      x$provenance$input$observations %||% NA_character_
    },
    character(1)
  )
  for (i in split(seq_along(samples), samples)) {
    if (length(unique(meta$sample_id[i])) > 1L) {
      stop(
        "Identical observations cannot represent independent samples.",
        call. = FALSE
      )
    }
  }
  groups <- benchmark_group_rows(meta, id)
  meta$panel_id <- integer(nrow(meta))
  for (j in seq_along(groups)) {
    i <- groups[[j]]
    meta$panel_id[i] <- j
    if (length(i) < 2L) {
      next
    }
    methods <- unlist(
      lapply(results[i], function(x) as.character(x$runs$method)),
      use.names = FALSE
    )
    if (anyDuplicated(methods)) {
      stop(
        "Duplicate dataset, sample, fold, replicate and seed labels for the same method.",
        call. = FALSE
      )
    }
    unidentified <- vapply(
      results[i],
      function(x) {
        p <- x$provenance
        identical(p$producer, "RunBenchmark") &&
          is.null(p$dataset$checksum) &&
          (is.null(p$input$content) ||
            (!is.null(p$reference$fingerprint) && is.null(p$reference$content)))
      },
      logical(1)
    )
    if (any(unidentified) || length(unique(meta$input_hash[i])) != 1L) {
      stop(
        "Separately executed methods require identical inputs and partitions with recorded content hashes.",
        call. = FALSE
      )
    }
  }
  if (config$inference_unit == "sample" && anyNA(meta$sample_id)) {
    stop(
      "Identify every independent biological sample for sample-level inference.",
      call. = FALSE
    )
  }
  for (name in unique(meta$dataset)) {
    x <- meta[meta$dataset == name, , drop = FALSE]
    if (length(unique(x$dataset_version)) > 1L) {
      stop("Incompatible dataset versions for ", name, ".", call. = FALSE)
    }
    if (
      length(unique(is.na(x$sample_id))) > 1L ||
        length(unique(is.na(x$fold))) > 1L
    ) {
      stop(
        "Do not mix assigned and unassigned biological units or folds in a dataset.",
        call. = FALSE
      )
    }
  }
  meta$result_id <- seq_len(nrow(meta))
  records <- benchmark_collection_records(results, meta)
  runs <- records$runs
  mt <- benchmark_weighted_scores(
    records$metrics,
    config$weights,
    config$bounds
  )
  if (nrow(mt)) {
    mt$inference_unit <- config$inference_unit
    mt$comparison_hash <- rlang::hash(list(
      rules,
      config$weights,
      config$bounds
    ))
  }
  datasets <- unique(meta$dataset)
  summaries <- benchmark_collection_summary_tables(mt, runs, datasets, config)
  common <- benchmark_common_panel(mt, unique(runs$method))
  shared <- if (nrow(common) == nrow(mt)) {
    summaries
  } else {
    benchmark_collection_summary_tables(common, runs, datasets, config)
  }
  ms <- summaries$method
  if (nrow(ms)) {
    ms$n_units_common <- ms$n_datasets_common <- 0L
    ms$common_mean_rank <- NA_real_
    if (nrow(shared$method)) {
      key <- function(x) {
        paste(
          utils::URLencode(
            as.character(x$method),
            reserved = TRUE,
            repeated = TRUE
          ),
          x$metric,
          sep = "/"
        )
      }
      idx <- match(key(ms), key(shared$method))
      good <- !is.na(idx)
      ms$n_units_common[good] <- shared$method$n_units_evaluable[idx[good]]
      ms$n_datasets_common[good] <- shared$method$n_datasets_evaluable[idx[
        good
      ]]
      ms$common_mean_rank[good] <- shared$method$mean_rank[idx[good]]
    }
  }
  out <- structure(
    list(
      schema_version = benchmark_schema_version(),
      task = results[[1L]]$task,
      datasets = datasets,
      seeds = unique(meta$seed),
      n_results = length(results),
      stats_config = config,
      comparison = rules,
      design = meta,
      design_hash = rlang::hash(meta),
      runs = runs,
      metrics_long = mt,
      sample_summary = summaries$sample,
      dataset_summary = summaries$dataset,
      method_summary = ms,
      pairwise = summaries$pairwise,
      common = shared,
      rankings = benchmark_rankings(ms, runs, datasets),
      default_metrics = benchmark_default_metrics(
        results[[1L]],
        unique(mt$metric)
      ),
      results = results
    ),
    class = c("benchmark_collection", "list")
  )
  if (identical(rules$contract, "historical")) {
    out$rankings$availability$rank <- NA_real_
  }
  out <- benchmark_restore_folds(out)
  out$table_hash <- benchmark_collection_digest(out)
  out
}
