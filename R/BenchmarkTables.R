benchmark_table_selection <- function(available, chosen, field) {
  if (is.null(chosen)) {
    return(available)
  }
  if (
    !is.character(chosen) ||
      !length(chosen) ||
      anyNA(chosen) ||
      any(!nzchar(trimws(chosen)))
  ) {
    stop("Select one or more non-empty ", field, ".", call. = FALSE)
  }
  missing <- setdiff(chosen, available)
  if (length(missing)) {
    stop(
      "Unknown ",
      field,
      ": ",
      paste(missing, collapse = ", "),
      ". Available ",
      field,
      ": ",
      paste(available, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  unique(chosen)
}

benchmark_collection_digest <- function(x) {
  rlang::hash(x[c(
    "task",
    "stats_config",
    "comparison",
    "default_metrics",
    "datasets",
    "design",
    "runs",
    "metrics_long",
    "sample_summary",
    "dataset_summary",
    "method_summary",
    "pairwise",
    "common",
    "rankings"
  )])
}

benchmark_checked_collection <- function(x, check_results = TRUE) {
  if (!inherits(x, "benchmark_collection") || !is.list(x)) {
    stop("Expected a benchmark collection.", call. = FALSE)
  }
  if (is.null(x[["table_hash"]])) {
    if (!is.null(x[["design_hash"]])) {
      stop("The collection is missing table provenance.", call. = FALSE)
    }
    return(benchmark_combine(x))
  }
  if (!identical(x$table_hash, benchmark_collection_digest(x))) {
    stop(
      "The recorded collection tables or design have changed.",
      call. = FALSE
    )
  }
  if (check_results && !inherits(x, "benchmark_table_view")) {
    if (
      length(x$results) != nrow(x$design) ||
        !identical(
          unname(vapply(x$results, benchmark_result_hash, character(1))),
          x$design$result_hash
        )
    ) {
      stop(
        "The collection design does not match the saved results.",
        call. = FALSE
      )
    }
    if (!is.null(x$folds) || !is.null(x$split)) {
      benchmark_report_folds(x)
    }
    expected <- x[["resampling_hash"]]
    if (!is.null(expected) && !identical(expected, benchmark_fold_hash(x))) {
      stop(
        "The cross-validation folds, predictions or provenance have changed.",
        call. = FALSE
      )
    }
    for (y in x$results) {
      benchmark_validate_evidence(y)
    }
  }
  x
}

benchmark_default_metrics <- function(x, available) {
  mt <- x$metrics
  specified <- x$parameters[["metrics"]] %||%
    x$provenance$evaluation_policy[["metrics"]]
  saved <- intersect(as.character(specified), available)
  if (length(saved)) {
    return(saved)
  }
  priority <- switch(
    x$task,
    spatial_domain = c("ARI", "NMI", "purity"),
    integration = c("overall", "bio", "batch"),
    annotation = c("accuracy", "macro_f1", "ARI", "NMI"),
    deconvolution = c("Pearson", "Spearman", "RMSE", "JSD"),
    grn = c("AUPRC", "AUROC", "F1_topK"),
    ccc = if (isTRUE(x$artifacts$has_gold)) {
      c("F1", "precision", "recall", "mean_jaccard")
    } else {
      c("mean_jaccard", "consensus_rate")
    },
    character()
  )
  valid <- unique(mt$metric[is.finite(mt$value)])
  choices <- intersect(priority, intersect(available, valid))
  if (length(choices)) {
    return(choices)
  }
  choices <- intersect(
    available,
    unique(mt$metric[mt$ranking %in% TRUE & is.finite(mt$value)])
  )
  if (!length(choices)) {
    choices <- intersect(
      available,
      unique(mt$metric[mt$category != "efficiency" & is.finite(mt$value)])
    )
  }
  if (!length(choices)) {
    choices <- intersect(
      available,
      unique(mt$metric[mt$category != "efficiency"])
    )
  }
  utils::head(if (length(choices)) choices else available, 4L)
}

benchmark_table_panels <- function(mt, runs, config, task, metrics = NULL) {
  datasets <- unique(runs$dataset)
  tabs <- benchmark_collection_summary_tables(mt, runs, datasets, config)
  x <- structure(
    list(
      task = task,
      datasets = datasets,
      stats_config = config,
      metrics_long = mt,
      runs = runs,
      method_summary = tabs$method,
      dataset_summary = tabs$dataset,
      sample_summary = tabs$sample,
      pairwise = tabs$pairwise,
      default_metrics = metrics
    ),
    class = c("benchmark_table_view", "benchmark_collection", "list")
  )
  x$table_hash <- benchmark_collection_digest(x)
  x
}

benchmark_table_frame <- function(data, task = NULL) {
  if (
    !nrow(data) ||
      !all(c("metric", "value") %in% names(data)) ||
      anyDuplicated(names(data))
  ) {
    stop(
      "Supply a non-empty long table with metric and value columns.",
      call. = FALSE
    )
  }
  config <- attr(data, "benchmark_settings", exact = TRUE)
  defaults <- attr(data, "benchmark_metrics", exact = TRUE)
  mt <- as.data.frame(data, stringsAsFactors = FALSE)
  for (field in intersect(
    c(
      "method",
      "metric",
      "dataset",
      "status",
      "evaluation_status",
      "execution_status",
      "task",
      "direction",
      "category",
      "seed",
      "sample_id",
      "round_id",
      "replicate_id",
      "fold",
      "result_id",
      "panel_id"
    ),
    names(mt)
  )) {
    mt[[field]] <- as.character(mt[[field]])
  }
  mt$method <- mt$method %||% "Method1"
  mt$dataset <- mt$dataset %||% "Dataset_1"
  for (key in c("method", "metric", "dataset")) {
    if (anyNA(mt[[key]]) || any(!nzchar(trimws(mt[[key]])))) {
      stop("Missing ", key, " in the metric table.", call. = FALSE)
    }
  }
  if (!is.numeric(mt$value) || any(is.infinite(mt$value))) {
    stop("Metric values must be numeric and finite or NA.", call. = FALSE)
  }
  if (length(unique(mt$workflow)) > 1L) {
    stop("Choose one workflow for this comparison.", call. = FALSE)
  }
  task <- if (!is.null(task)) benchmark_normalize_task(task)
  tasks <- unique(mt$task %||% task %||% "external")
  if (
    length(tasks) != 1L || anyNA(tasks) || (!is.null(task) && tasks != task)
  ) {
    stop("The table must contain one matching task.", call. = FALSE)
  }
  if (
    length(unique(mt$comparison_hash)) > 1L ||
      length(unique(mt$inference_unit)) > 1L
  ) {
    stop("Incompatible comparison settings in the table.", call. = FALSE)
  }
  task <- tasks[[1L]]
  mt <- benchmark_complete_metrics(mt, task)
  if (is.logical(mt$target) && all(is.na(mt$target))) {
    mt$target <- NA_real_
  }
  mt$sample_id <- mt$sample_id %||% NA_character_
  mt$fold <- mt$fold %||% NA_character_
  mt$seed <- mt$seed %||% NA_character_
  mt$replicate_id <- mt$replicate_id %||% NA_character_
  mt$round_id <- mt$round_id %||%
    ifelse(is.na(mt$replicate_id), "1", mt$replicate_id)
  mt$effective_seed <- mt$effective_seed %||% NA_integer_
  mt$backend_seed <- mt$backend_seed %||% mt$effective_seed
  mt$status <- mt$status %||% "success"
  mt$execution_status <- mt$execution_status %||% mt$status
  mt$evaluation_status <- mt$evaluation_status %||%
    ifelse(
      mt$status != "success",
      "not_run",
      ifelse(is.finite(mt$value), "success", "unscorable")
    )
  derive_status <- is.null(mt$run_evaluation_status)
  if (
    any(
      !mt$status %in%
        c("success", "unavailable", "failed", "timeout", "skipped")
    ) ||
      any(
        !mt$execution_status %in%
          c("success", "unavailable", "failed", "timeout", "skipped")
      ) ||
      any(
        !mt$run_evaluation_status %in%
          c("success", "unscorable", "partial", "not_run", "failed")
      )
  ) {
    stop("Invalid run status in metric table.", call. = FALSE)
  }
  benchmark_validate_measures(list(metrics = mt, task = task))
  if (
    any(
      !is.na(mt$direction) & !mt$direction %in% c("higher", "lower", "target")
    ) ||
      any(mt$direction %in% "target" & !is.finite(mt$target))
  ) {
    stop("Invalid direction or missing target in table.", call. = FALSE)
  }
  identity_fields <- c("dataset", "sample_id", "round_id", "fold", "seed")
  ambiguous <- FALSE
  inferred <- is.null(mt$panel_id)
  explicit_results <- !is.null(mt$result_id)
  group_id <- function() {
    groups <- benchmark_group_rows(mt, identity_fields)
    id <- integer(nrow(mt))
    for (i in seq_along(groups)) {
      id[groups[[i]]] <- i
    }
    id
  }
  if (is.null(mt$result_id)) {
    mt$result_id <- group_id()
    if (anyDuplicated(mt[c("result_id", "method", "metric")])) {
      if (any(!is.na(mt$seed) | !is.na(mt$fold))) {
        stop("Duplicate result, method and metric in table.", call. = FALSE)
      }
      ambiguous <- TRUE
      mt$result_id <- seq_len(nrow(mt))
    }
  }
  if (
    anyNA(mt$result_id) ||
      anyDuplicated(mt[c("result_id", "method", "metric")]) ||
      anyDuplicated(unique(mt[c("result_id", identity_fields)])$result_id)
  ) {
    stop(
      "Duplicated or inconsistent result identities in table.",
      call. = FALSE
    )
  }
  if (inferred) {
    mt$panel_id <- match(mt$result_id, unique(mt$result_id))
    if (explicit_results && !is.null(mt$input_hash)) {
      complete <- !is.na(mt$seed) &
        nzchar(trimws(mt$seed)) &
        !is.na(mt$input_hash) &
        nzchar(trimws(as.character(mt$input_hash)))
      eligible <- !mt$result_id %in% mt$result_id[!complete]
      for (i in benchmark_group_rows(mt, identity_fields)) {
        paired <- i[eligible[i]]
        if (length(paired)) mt$panel_id[paired] <- mt$panel_id[paired[1L]]
      }
    }
  }
  condition <- unique(mt[c("panel_id", identity_fields)])
  checks <- intersect(
    c(
      "replicate_id",
      "input_hash",
      "partition_hash",
      "allocation_hash",
      "dataset_version",
      "parameter_set"
    ),
    names(mt)
  )
  if (
    anyNA(mt$panel_id) ||
      any(!nzchar(mt$panel_id)) ||
      (!inferred && anyDuplicated(condition[identity_fields])) ||
      anyDuplicated(unique(mt[c("panel_id", checks)])$panel_id) ||
      anyDuplicated(condition$panel_id) ||
      anyDuplicated(unique(mt[c("panel_id", "result_id")])$result_id) ||
      anyDuplicated(unique(mt[c("panel_id", "method", "result_id")])[c(
        "panel_id",
        "method"
      )])
  ) {
    stop("Inconsistent paired benchmark panel identifiers.", call. = FALSE)
  }
  for (i in benchmark_group_rows(mt, "dataset")) {
    if (
      length(unique(is.na(mt$sample_id[i]))) > 1L ||
        length(unique(is.na(mt$fold[i]))) > 1L
    ) {
      stop(
        "Do not mix assigned and unassigned sample or fold identifiers.",
        call. = FALSE
      )
    }
  }
  if (derive_status) {
    mt$run_evaluation_status <- NA_character_
    for (i in benchmark_group_rows(mt, c("result_id", "method"))) {
      core <- i[mt$category[i] != "efficiency"]
      status <- unique(mt$evaluation_status[core])
      state <- if (!length(core) || all(mt$execution_status[i] != "success")) {
        "not_run"
      } else if (length(status) == 1L) {
        status
      } else if ("failed" %in% status) {
        "failed"
      } else {
        "partial"
      }
      mt$run_evaluation_status[i] <- state
    }
  }
  mt$usable <- benchmark_metric_observed(mt) &
    (mt$category == "efficiency" |
      !mt$ranking |
      mt$run_evaluation_status %in% c("success", "partial"))
  mt$utility <- NA_real_
  for (idx in benchmark_group_rows(mt, "metric")) {
    j <- idx[1L]
    if (isTRUE(mt$comparable[j])) {
      mt$utility[idx] <- benchmark_metric_utility(
        mt$value[idx],
        mt$direction[j],
        mt$target[j]
      )
    }
  }
  run_fields <- c(
    "result_id",
    "panel_id",
    "dataset",
    "method",
    "sample_id",
    "fold",
    "round_id",
    "seed",
    "effective_seed",
    "backend_seed",
    "status",
    "execution_status",
    "run_evaluation_status",
    "reason",
    "input_size",
    "n_features"
  )
  runs <- unique(mt[intersect(run_fields, names(mt))])
  if (anyDuplicated(runs[c("result_id", "method")])) {
    stop("Metrics for a method disagree on run metadata.", call. = FALSE)
  }
  runs$evaluation_status <- runs$run_evaluation_status
  if (is.null(config)) {
    config <- list(
      n_bootstrap = 500L,
      conf_level = .95,
      bootstrap_seed = 42L,
      inference_unit = unique(mt$inference_unit) %||% "dataset"
    )
  }
  if (
    length(config$inference_unit) != 1L ||
      !config$inference_unit %in% c("dataset", "sample") ||
      (config$inference_unit == "sample" && anyNA(runs$sample_id))
  ) {
    stop("Missing or incompatible inference units.", call. = FALSE)
  }
  x <- benchmark_table_panels(mt, runs, config, task, defaults)
  x$ambiguous <- ambiguous
  x
}

benchmark_subset_collection <- function(x, methods) {
  selected <- benchmark_table_selection(
    unique(as.character(x$runs$method)),
    methods,
    "methods"
  )
  if (is.null(methods)) {
    return(x)
  }
  runs <- x$runs[x$runs$method %in% selected, , drop = FALSE]
  mt <- x$metrics_long[x$metrics_long$method %in% selected, , drop = FALSE]
  section <- benchmark_table_panels(
    mt,
    runs,
    x$stats_config,
    x$task,
    x$default_metrics
  )
  section$opportunities <- benchmark_opportunities(x$runs)
  section
}

benchmark_visible_scores <- function(x) {
  mt <- x$metrics
  if (!nrow(mt) || is.null(x$runs$evaluation_status)) {
    return(x)
  }
  status <- x$runs$evaluation_status[match(mt$method, x$runs$method)]
  hidden <- is.finite(mt$value) &
    (!benchmark_metric_observed(mt) |
      (mt$ranking & !status %in% c("success", "partial")))
  if (!any(hidden)) {
    return(x)
  }
  for (i in which(hidden)) {
    j <- match(mt$method[i], x$summary$method)
    x$summary[[mt$metric[i]]][j] <- NA_real_
  }
  x$metrics$value[hidden] <- NA_real_
  x
}
