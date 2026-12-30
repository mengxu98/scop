benchmark_report_json <- function(x) {
  as.character(jsonlite::toJSON(
    x,
    auto_unbox = TRUE,
    dataframe = "rows",
    null = "null",
    na = "null",
    digits = NA,
    pretty = FALSE,
    force = FALSE
  ))
}

benchmark_report_alias <- function(x, prefix) {
  x <- as.character(x)
  i <- match(x, unique(x[!is.na(x)]))
  ifelse(is.na(i), NA_character_, paste(prefix, i))
}

benchmark_report_settings <- function(x, policy = FALSE, tuned = FALSE) {
  if (!is.list(x) || !length(names(x))) {
    return(list())
  }
  allowed <- c(
    "feature_source",
    "distance_metric",
    "return_type",
    "linear_reduction",
    "nonlinear_reduction",
    "method",
    "backend",
    "mode",
    "algorithm",
    "execution",
    "distance",
    "metric",
    "normalization.method",
    "normalization",
    "test.use",
    "layer",
    "assay",
    "reduction",
    "model",
    "kernel",
    "flavor",
    "solver",
    "organism",
    "species",
    "coordinate_system",
    "genome",
    "scenario",
    "pairing",
    "direction",
    "network_layer",
    "scale",
    "strategy",
    "search"
  )
  if (policy) {
    allowed <- c(
      allowed,
      "contract",
      "metric_version",
      "parameter_set",
      "resampling",
      "split_scope",
      "evidence",
      "rare_rule",
      "unassigned_handling",
      "ari_nmi",
      "assignment_source",
      "novelty",
      "brier",
      "calibration",
      "graph_lisi",
      "embedding_lisi",
      "silhouette",
      "sampling",
      "max_cells",
      "root_source",
      "trajectory_distance",
      "feature_rule",
      "isolated_label",
      "k_mode",
      "matching",
      "boundary_matching",
      "truth_scale",
      "prediction_scale",
      "missing_celltype_fill",
      "missing_spot",
      "coverage",
      "JSD",
      "celltype_JS_distance",
      "zero_mass",
      "candidate_space_source",
      "k_rule",
      "denominator",
      "negative_policy",
      "self_loops",
      "duplicate_edges",
      "ap_definition",
      "tie_handling",
      "evidence_ties",
      "prior_handling",
      "response_rule",
      "holdout_source",
      "granularity",
      "selection",
      "signal_mode",
      "null_model",
      "colocalization",
      "universe",
      "breakpoints",
      "overlap",
      "rank_scores",
      "aggregation",
      "identity_source",
      "evidence_types",
      "unit",
      "inference_unit",
      "test_small_sample",
      "test_large_sample",
      "p_adjust_method",
      "p_adjust_scope",
      "ci_method",
      "target_utility",
      "split_strategy",
      "decision",
      "tie_break",
      "selection_scope",
      "recommendation"
    )
  }
  numeric_keys <- c(
    "seed",
    "threads",
    "omp",
    "openblas",
    "mkl",
    "accelerate",
    "mc_cores",
    "cores",
    "ncores",
    "timeout",
    "memory_limit_mb",
    "poll_interval",
    "k",
    "k_graph",
    "k.anchor",
    "k.weight",
    "k.filter",
    "k.score",
    "k.param",
    "n_clusters",
    "nfeatures",
    "nfeatures.use",
    "n_pcs",
    "npcs",
    "nHVF",
    "dims",
    "n_neighbors",
    "min_dist",
    "linear_reduction_dims",
    "linear_reduction_dims_use",
    "top_k",
    "filter_lowfreq",
    "num_threads",
    "min_fraction",
    "min_cells",
    "min_spots",
    "min.features",
    "min.cells",
    "n_top",
    "minGSSize",
    "maxGSSize",
    "thresh",
    "alpha",
    "beta",
    "theta",
    "lambda",
    "tau",
    "delta",
    "sigma",
    "eps",
    "p",
    "q",
    "threshold",
    "score_threshold",
    "resolution",
    "radius",
    "n_iter",
    "max_iter",
    "permutations",
    "perplexity",
    "min_overlap",
    "rare_threshold",
    "calibration_bins",
    "bio_weight",
    "batch_weight",
    "block_size",
    "n_threads",
    "n_trees",
    "distance_breaks",
    "thresholds",
    "breakpoint_tolerance",
    "baseline",
    "seed.use",
    "random_state",
    "num.cores",
    "n_jobs",
    "hvg_n"
  )
  keys <- names(x)
  excluded <- grepl(
    "token|pass(word|phrase)?|secret|credential|auth|key|sample|barcode|donor|patient|subject|cell[._]?id|file|path|cache|dir$|url|email|name$|label|group[._]?by|identity|reference_cells|^id$|^data$|matrix|counts|(^|[._])features$|(^|[._])genes$|^x$|^y$",
    keys,
    ignore.case = TRUE
  ) &
    !(policy &
      keys %in%
        c(
          "identity_masked",
          "identity_source",
          "isolated_label",
          "test_small_sample",
          "test_large_sample"
        ))
  keys <- keys[
    !is.na(keys) & grepl("^[A-Za-z.][A-Za-z0-9._-]{0,63}$", keys) & !excluded
  ]
  out <- list()
  for (key in keys) {
    v <- x[[key]]
    if (is.null(v) || !is.null(dim(v)) || is.object(v) || !length(v)) {
      next
    }
    if (
      key %in%
        c("params", "spatial", "normalized_weights", "threads", "hardware") &&
        is.list(v)
    ) {
      out[[key]] <- benchmark_report_settings(v, policy, tuned)
    } else if (
      (is.logical(v) ||
        (is.numeric(v) && (policy || tuned || key %in% numeric_keys))) &&
        (length(v) == 1L ||
          (length(v) <= 100L &&
            key %in%
              c(
                "dims",
                "linear_reduction_dims_use",
                "thresholds",
                "distance_breaks",
                "normalized_weights",
                "fixed_k"
              )))
    ) {
      out[[key]] <- if (any(is.infinite(v))) {
        as.character(unname(v))
      } else {
        unname(v)
      }
    } else if (
      key %in%
        allowed &&
        is.character(v) &&
        length(v) <= 10L &&
        !anyNA(v) &&
        all(nchar(v) <= 180L) &&
        !any(grepl(
          "[/\\\\@<>~]|[[:cntrl:]]|[Tt]oken=|[Ss]ecret=|\\.(rds|rda|csv|tsv|h5|h5ad|txt|json|yaml|pkl|gz)$",
          v,
          ignore.case = TRUE
        ))
    ) {
      out[[key]] <- unname(v)
    }
  }
  out
}

benchmark_report_versions <- function(x) {
  if (!length(x)) {
    return(list())
  }
  v <- unlist(x, use.names = TRUE)
  v <- v[
    !is.na(v) &
      grepl("^[[:alnum:]._-]+$", names(v)) &
      grepl("^[0-9][[:alnum:].+_-]{0,40}$", v)
  ]
  as.list(v)
}

benchmark_report_environment <- function(p) {
  list(
    scop = p$scop_version,
    R = p$r_version,
    platform = p$platform,
    execution = p$execution,
    memory_method = p$memory_method,
    timing_scope = p$timing_scope,
    rng_kind = p$rng_kind,
    machine = p$hardware$machine,
    available_cores = p$hardware$available_cores,
    threads = benchmark_report_settings(lapply(p$threads, function(z) {
      suppressWarnings(as.integer(z))
    })),
    versions = benchmark_report_versions(p$dependency_versions)
  )
}

benchmark_report_source <- function(meta) {
  if (
    is.null(meta) ||
      !length(meta$evidence) ||
      identical(meta$evidence, "custom")
  ) {
    return(list(
      evidence = "User supplied",
      ground_truth = "Privately supplied reference",
      public_comparison = FALSE
    ))
  }
  keys <- c(
    "dataset_id",
    "dataset_version",
    "species",
    "tissue",
    "technology",
    "modality",
    "reference_genome",
    "source",
    "license",
    "citation",
    "evidence",
    "ground_truth",
    "independence",
    "limitations",
    "split_definition",
    "evaluation_scope",
    "preprocessing",
    "public_comparison",
    "checksum",
    "split_checksum"
  )
  meta[intersect(names(meta), keys)]
}

benchmark_report_reason <- function(reason, status) {
  if (!length(status)) {
    return(character())
  }
  safe <- c(
    "no_matching_compositions",
    "missing_prediction",
    "missing_dependency",
    "no_reference",
    "insufficient_support",
    "unscorable",
    "not_run",
    "timeout",
    "memory_limit",
    "no_predictions",
    "unavailable",
    "missing_evidence",
    "invalid_prediction",
    "no_matching_labels",
    "no_overlap",
    "not_applicable",
    "no_positive_edges",
    "incomplete",
    "missing_value",
    "missing_scores",
    "no_shared_cells"
  )
  out <- as.character(status)
  i <- which(reason %in% safe)
  out[i] <- as.character(reason[i])
  out[is.na(out) | !nzchar(out)] <- "unavailable"
  out
}

benchmark_report_table <- function(data, section, title, fields = NULL) {
  if (!is.data.frame(data) || !nrow(data)) {
    return(NULL)
  }
  if (!is.null(fields)) {
    data <- data[, intersect(fields, names(data)), drop = FALSE]
  }
  data <- data[, !vapply(data, is.list, logical(1)), drop = FALSE]
  if (!ncol(data)) {
    return(NULL)
  }
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  rownames(data) <- NULL
  list(section = section, title = title, rows = data)
}

benchmark_report_folds <- function(x) {
  if (is.null(x$split) && is.null(x$folds)) {
    return(NULL)
  }
  if (
    !is.data.frame(x$split) ||
      !identical(rlang::hash(x$split), x$provenance$partition_hash)
  ) {
    stop("The saved cross-validation assignment has changed.", call. = FALSE)
  }
  indexed <- "result_id" %in% names(x$split)
  parts <- if (indexed) {
    split(seq_len(nrow(x$split)), x$split$result_id)
  } else {
    benchmark_split_rows(x$split)
  }
  if (length(parts) != length(x$results)) {
    stop("The saved folds are incomplete.", call. = FALSE)
  }
  out <- dplyr::bind_rows(lapply(seq_along(parts), function(i) {
    part <- x$split[parts[[i]], , drop = FALSE]
    r <- x$results[[i]]
    if (indexed) {
      if (!all(part$result_id == i)) {
        stop("Invalid fold index.", call. = FALSE)
      }
      part <- r$artifacts$resampling
    }
    rownames(part) <- NULL
    if (!identical(rlang::hash(part), r$provenance$resampling$partition_hash)) {
      stop(
        "The cross-validation folds do not match the saved results.",
        call. = FALSE
      )
    }
    data.frame(
      result_id = i,
      fold = part$fold[1L],
      replicate_id = part$replicate_id[1L],
      seed = part$fold_seed[1L],
      n_train = sum(part$role == "train"),
      n_validation = sum(part$role == "validation"),
      n_test = sum(part$role == "test"),
      n_excluded = sum(part$role == "excluded")
    )
  }))
  for (key in setdiff(names(out), "result_id")) {
    if (!identical(out[[key]], x$folds[[key]])) {
      stop("The recorded fold counts or identifiers disagree.", call. = FALSE)
    }
  }
  out
}

benchmark_report_collection <- function(x) {
  x <- benchmark_checked_collection(x, check_results = TRUE)
  folds <- benchmark_report_folds(x)
  runs <- as.data.frame(x, what = "runs")
  metrics <- as.data.frame(x, what = "metrics")
  if (!nrow(runs)) {
    stop("There are no recorded runs to report.", call. = FALSE)
  }
  sources <- lapply(x$results, function(z) {
    if (isTRUE(z$provenance[["legacy"]])) {
      return(list(
        evidence = "Historical result",
        ground_truth = "Not verified",
        evaluation_scope = "Descriptive only",
        limitations = "Evaluation conditions are incomplete. Excluded from rankings.",
        public_comparison = FALSE
      ))
    }
    benchmark_report_source(z$provenance$dataset)
  })
  aliases <- vapply(
    seq_along(x$datasets),
    function(i) {
      source <- sources[[match(x$datasets[i], x$design$dataset)]]
      source$dataset_id %||% paste("Study", i)
    },
    character(1)
  )
  aliases <- make.unique(aliases)
  dataset <- function(id) aliases[match(id, x$datasets)]
  fields <- c(
    "dataset",
    "method",
    "result_id",
    "panel_id",
    "sample_id",
    "fold",
    "replicate_id",
    "round_id",
    "parameter_set",
    "seed"
  )
  sample <- summary(x, by = "sample")
  if (nrow(sample)) {
    sample$dataset <- dataset(sample$dataset)
  }
  prefixes <- c(
    sample_id = "Unit",
    fold = "Fold",
    replicate_id = "Repeat",
    round_id = "Round",
    seed = "Seed"
  )
  for (key in names(prefixes)) {
    labels <- as.character(runs[[key]])
    if (
      !length(labels) ||
        (key == "seed" && all(is.na(labels) | grepl("^[0-9]+$", labels)))
    ) {
      next
    }
    aliases_for_field <- benchmark_report_alias(labels, prefixes[[key]])
    map <- function(v) aliases_for_field[match(as.character(v), labels)]
    runs[[key]] <- map(runs[[key]])
    if (key %in% names(metrics)) {
      metrics[[key]] <- map(metrics[[key]])
    }
    if (key %in% names(folds)) {
      folds[[key]] <- map(folds[[key]])
    }
    if (key %in% names(sample)) sample[[key]] <- map(sample[[key]])
  }
  runs$dataset <- dataset(runs$dataset)
  if (nrow(metrics)) {
    metrics$dataset <- dataset(metrics$dataset)
  }
  runs$outcome <- benchmark_report_reason(
    runs$reason,
    ifelse(
      runs$execution_status == "success",
      runs$evaluation_status,
      runs$execution_status
    )
  )
  if (nrow(metrics)) {
    metrics$outcome <- benchmark_report_reason(
      metrics$reason,
      metrics$evaluation_status
    )
  }
  d <- summary(x, by = "dataset")
  if (nrow(d)) {
    d$dataset <- dataset(d$dataset)
  }
  policies <- lapply(seq_along(x$results), function(i) {
    y <- x$results[[i]]
    list(
      result_id = i,
      dataset = dataset(x$design$dataset[i]),
      source = sources[[i]],
      evaluation = benchmark_report_settings(
        benchmark_comparison_rules(y)$shared,
        TRUE
      ),
      environment = benchmark_report_environment(y$provenance),
      parameters = benchmark_report_settings(y$parameters),
      prior_audit = benchmark_report_settings(
        y$provenance$evaluation_policy$prior_audit,
        TRUE
      ),
      diagnostic_reason = intersect(
        y$provenance$evaluation_policy$diagnostic_reason,
        c("different_profile_support", "reference_overlap")
      ),
      dataset_hash = y$provenance$dataset_hash,
      partition_hash = y$provenance$resampling$partition_hash,
      result_hash = benchmark_result_hash(y)
    )
  })
  records <- lapply(seq_len(nrow(runs)), function(i) {
    list(
      result_id = runs$result_id[i],
      method = runs$method[i],
      dataset = runs$dataset[i],
      sample_id = runs$sample_id[i],
      fold = runs$fold[i],
      replicate_id = runs$replicate_id[i],
      round_id = runs$round_id[i],
      seed = runs$effective_seed[i],
      requested_seed = runs$requested_seed[i],
      parameters = benchmark_report_settings(runs$parameters[[i]]),
      backend_versions = benchmark_report_versions(runs$backend_versions[[i]])
    )
  })
  studies <- dplyr::bind_rows(lapply(seq_along(sources), function(i) {
    s <- sources[[i]]
    y <- x$results[[i]]
    structure <- y$provenance$resampling
    data.frame(
      dataset = dataset(x$design$dataset[i]),
      evidence = s$evidence,
      reference = s$ground_truth %||% "Unspecified",
      scope = s$evaluation_scope %||% "User defined",
      split = structure$strategy %||%
        s$split_definition %||%
        "No split recorded",
      limitations = s$limitations %||% NA_character_,
      public_comparison = isTRUE(s$public_comparison)
    )
  }))
  primary <- summary(x, by = "method")
  main <- primary[primary$metric %in% x$default_metrics, , drop = FALSE]
  if (!nrow(main)) {
    main <- primary
  }
  if (nrow(main) && any(main$direction %in% "target")) {
    main$absolute_error_median <- ifelse(
      main$direction == "target",
      -main$utility_median,
      NA_real_
    )
    main$absolute_error_q25 <- ifelse(
      main$direction == "target",
      -main$utility_q75,
      NA_real_
    )
    main$absolute_error_q75 <- ifelse(
      main$direction == "target",
      -main$utility_q25,
      NA_real_
    )
  }
  key_metrics <- c(
    fields,
    "task",
    "metric",
    "value",
    "raw_value",
    "scaled",
    "direction",
    "target",
    "category",
    "outcome",
    "n_evaluated",
    "comparable",
    "ranking",
    "status",
    "execution_status",
    "evaluation_status",
    "run_evaluation_status",
    "usable",
    "utility",
    "effective_seed",
    "backend_seed",
    "requested_seed",
    "seed_source",
    "input_size",
    "n_features",
    "execution",
    "timing_scope",
    "inference_unit",
    "comparison_hash",
    "allocation_hash"
  )
  invalid <- if (nrow(metrics)) {
    metrics[
      !is.finite(metrics$value) | metrics$evaluation_status != "success",
      ,
      drop = FALSE
    ]
  }
  domain <- if (nrow(metrics)) {
    metrics[metrics$category != "efficiency", , drop = FALSE]
  }
  stat <- function(by, scope = "available") summary(x, by = by, scope = scope)
  overview <- c(
    "method",
    "metric",
    "median",
    "direction",
    "target",
    "absolute_error_median",
    "absolute_error_q25",
    "absolute_error_q75",
    "q25",
    "q75",
    "n_units_evaluable",
    "n_units",
    "n_datasets_success",
    "metric_success_rate",
    "common_mean_rank"
  )
  run_fields <- c(
    fields,
    "status",
    "execution_status",
    "evaluation_status",
    "outcome",
    "execution",
    "requested_seed",
    "effective_seed",
    "backend_seed",
    "seed_source",
    "input_size",
    "n_features"
  )
  resource <- c(
    fields,
    "input_size",
    "n_features",
    "timing_scope",
    "runtime_s",
    "fit_time_s",
    "evaluation_time_s",
    "extraction_time_s",
    "startup_time_s",
    "execution_wall_time_s",
    "wall_time_s",
    "tuning_time_s",
    "memory_method",
    "baseline_memory_mb",
    "peak_memory_mb",
    "memory_delta_mb",
    "gpu_memory_mb",
    "output_size_mb"
  )
  table <- benchmark_report_table
  tabs <- list(
    main = table(main, "overview", "Selected measures", overview),
    studies = table(unique(studies), "design", "Reference and study scope"),
    folds = table(folds, "design", "Cross-validation partitions"),
    methods = table(primary, "performance", "Method summaries"),
    datasets = table(d, "performance", "Performance by dataset"),
    units = table(sample, "performance", "Performance by independent unit"),
    availability = table(
      stat("availability"),
      "performance",
      "Coverage and completion"
    ),
    stability = table(
      stat("stability"),
      "performance",
      "Repeated-run stability"
    ),
    quality = table(stat("quality"), "comparison", "Quality rankings"),
    pairwise = table(
      stat("pairwise"),
      "comparison",
      "Paired utility differences"
    ),
    common = table(
      stat("method", "common"),
      "comparison",
      "Methods on shared units"
    ),
    common_pairs = table(
      stat("pairwise", "common"),
      "comparison",
      "Pairs on shared units"
    ),
    resources = table(runs, "efficiency", "Recorded resource use", resource),
    efficiency = table(stat("efficiency"), "efficiency", "Efficiency rankings"),
    domain = table(domain, "domain", "Task-specific evidence", key_metrics),
    outcomes = table(
      runs,
      "quality",
      "All execution and evaluation outcomes",
      run_fields
    ),
    missing = table(
      invalid,
      "quality",
      "Missing or unevaluable measures",
      key_metrics
    ),
    parameters = table(
      dplyr::bind_rows(lapply(records, function(z) {
        data.frame(
          result_id = z$result_id,
          dataset = z$dataset,
          method = z$method,
          settings = benchmark_report_json(z$parameters),
          versions = benchmark_report_json(z$backend_versions)
        )
      })),
      "reproducibility",
      "Parameters and recorded backend versions"
    ),
    metrics = table(metrics, "export", "Long-form measurements", key_metrics)
  )
  list(
    task = x$task,
    kind = if (!is.null(folds)) {
      "Cross-validation"
    } else if (length(x$results) == 1L) {
      "Single result"
    } else {
      "Collection"
    },
    datasets = as.list(aliases),
    methods = as.list(unique(runs$method)),
    metrics = as.list(unique(metrics$metric)),
    attempts = nrow(runs),
    completed = sum(
      runs$execution_status == "success" & runs$evaluation_status == "success"
    ),
    tables = Filter(Negate(is.null), tabs),
    settings = list(
      schema = x$schema_version,
      task = x$task,
      datasets = policies,
      runs = records,
      statistics = benchmark_report_settings(x$stats_config, TRUE),
      weights = as.list(x$stats_config$weights),
      bounds = x$stats_config$bounds,
      table_hash = x$table_hash
    )
  )
}

benchmark_report_tuning <- function(x) {
  benchmark_validate_tuning(x)
  final <- x$test_results
  if (length(x$validation_split) == 1L) {
    final <- list(final)
  }
  models <- Filter(Negate(is.null), do.call(c, unname(final)))
  invisible(lapply(models, benchmark_validate_evidence))
  source <- benchmark_report_source(x$provenance$source)
  dataset <- source$dataset_id %||% "Study 1"
  aliases <- lapply(c("outer", "fold", "replicate_id"), function(key) {
    all_ids <- unique(as.character(c(
      x$test_summary[[key]],
      x$search_history[[key]],
      x$validation_results[[key]],
      x$split[[key]]
    )))
    stats::setNames(benchmark_report_alias(all_ids, key), all_ids)
  })
  names(aliases) <- c("outer", "fold", "replicate_id")
  prepare <- function(d) {
    if (!nrow(d)) {
      return(d)
    }
    d$dataset <- dataset
    d$method <- x$method
    d$metric <- x$metric
    d$error <- NULL
    if (!is.null(d$params)) {
      d$settings <- vapply(
        d$params,
        function(p) {
          benchmark_report_json(benchmark_report_settings(p, tuned = TRUE))
        },
        character(1)
      )
    }
    for (key in intersect(names(d), names(aliases))) {
      d[[key]] <- aliases[[key]][match(d[[key]], names(aliases[[key]]))]
    }
    d
  }
  tests <- prepare(x$test_summary)
  trials <- prepare(x$search_history)
  valid <- prepare(x$validation_results)
  counts <- dplyr::bind_rows(lapply(benchmark_split_rows(x$split), function(i) {
    d <- x$split[i, , drop = FALSE]
    data.frame(
      fold = d$fold[1L],
      replicate_id = d$replicate_id[1L],
      n_train = sum(d$role == "train"),
      n_validation = sum(d$role == "validation"),
      n_test = sum(d$role == "test"),
      n_excluded = sum(d$role == "excluded")
    )
  }))
  reference <- data.frame(
    dataset = dataset,
    evidence = source$evidence,
    ground_truth = source$ground_truth,
    split = x$provenance$split_strategy,
    selection = x$provenance$decision,
    search = x$provenance$search,
    nested = x$provenance$nested,
    seed = x$provenance$seed
  )
  table <- benchmark_report_table
  tabs <- list(
    main = table(
      tests,
      "overview",
      "Default and tuned results on the outer test",
      c(
        "outer",
        "method",
        "parameter_set",
        "metric",
        "value",
        "direction",
        "target",
        "status",
        "seed"
      )
    ),
    studies = table(reference, "design", "Evaluation design"),
    folds = table(prepare(counts), "design", "Outer partitions"),
    search = table(trials, "performance", "Validation search history"),
    stability = table(
      prepare(x$stability),
      "performance",
      "Selection across outer partitions"
    ),
    comparison = table(
      tests,
      "comparison",
      "Default and tuned methods on the same test partitions"
    ),
    runtime = table(
      data.frame(
        search_time_s = x$runtime$search_time_s,
        comparison_time_s = x$runtime$comparison_time_s,
        total_time_s = x$runtime$total_time_s,
        search_peak_mb = x$memory$search_peak_mb,
        comparison_peak_mb = x$memory$comparison_peak_mb
      ),
      "efficiency",
      "Total search and test costs"
    ),
    validation = table(
      valid,
      "domain",
      "Validation by candidate and inner fold"
    ),
    outcomes = table(
      trials,
      "quality",
      "Candidate outcomes",
      c(
        "outer",
        "trial",
        "candidate",
        "status",
        "selected",
        "successful",
        "n_validation"
      )
    ),
    missing = table(
      tests[tests$status != "success", , drop = FALSE],
      "quality",
      "Unavailable test runs"
    ),
    parameters = table(
      trials,
      "reproducibility",
      "Candidate parameters",
      c("outer", "trial", "candidate", "settings", "selected")
    ),
    metrics = table(tests, "export", "Test measurements and resource costs")
  )
  list(
    task = x$task,
    kind = "Tuning",
    datasets = list(dataset),
    methods = list(x$method),
    metrics = list(x$metric),
    attempts = nrow(trials),
    completed = sum(trials$status == "success"),
    tables = Filter(Negate(is.null), tabs),
    settings = list(
      schema = x$schema_version,
      task = x$task,
      method = x$method,
      metric = x$metric,
      source = source,
      search = benchmark_report_settings(x$provenance, TRUE),
      constraints = x$provenance$constraints,
      partition_hash = x$provenance$partition_hash,
      record_hash = x$provenance$record_hash,
      parameters = benchmark_report_settings(x$best_params, tuned = TRUE),
      selected_by_fold = unname(lapply(
        x$best_params_by_fold,
        benchmark_report_settings,
        tuned = TRUE
      )),
      attempted = unname(lapply(
        x$search_history$params,
        benchmark_report_settings,
        tuned = TRUE
      )),
      environments = unname(lapply(models, function(z) {
        benchmark_report_environment(z$provenance)
      }))
    )
  )
}
