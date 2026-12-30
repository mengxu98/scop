benchmark_get_result <- function(
  object,
  task = NULL,
  tool_name = NULL
) {
  task_filter <- if (is.null(task)) NULL else benchmark_normalize_task(task)
  if (!is.null(tool_name)) {
    validate_scalar_string(tool_name, "tool_name")
  }
  if (benchmark_is_result(object)) {
    res <- benchmark_coerce_tool_entry(object)
    if (!is.null(tool_name) && !identical(res$artifacts$tool_name, tool_name)) {
      stop(
        "Requested tool_name conflicts with the benchmark result.",
        call. = FALSE
      )
    }
    if (!is.null(task_filter) && !identical(res$task, task_filter)) {
      log_message(
        "Benchmark result has task {.val {res$task}}, not {.val {task_filter}}",
        message_type = "error"
      )
    }
    return(res)
  }
  if (
    !inherits(object, "Seurat") &&
      !methods::is(object, "SummarizedExperiment")
  ) {
    log_message(
      "{.arg object} must be a {.cls Seurat}, {.cls SummarizedExperiment}, or {.cls benchmark_result} object",
      message_type = "error"
    )
  }
  tools <- if (inherits(object, "Seurat")) {
    object@tools
  } else {
    S4Vectors::metadata(object)
  }
  if (length(tools) == 0L) {
    log_message(
      "No stored benchmark results were found in {.code object@tools}",
      message_type = "error"
    )
  }
  if (!is.null(tool_name)) {
    if (!tool_name %in% names(tools)) {
      log_message(
        "Tool entry {.val {tool_name}} was not found in {.code object@tools}",
        message_type = "error"
      )
    }
    res <- benchmark_coerce_tool_entry(
      entry = tools[[tool_name]],
      object = object,
      tool_name = tool_name
    )
    if (is.null(res)) {
      log_message(
        "Tool entry {.val {tool_name}} is not a recognized benchmark result",
        message_type = "error"
      )
    }
    if (!is.null(task_filter) && !identical(res$task, task_filter)) {
      log_message(
        "Tool entry {.val {tool_name}} has task {.val {res$task}}, not {.val {task_filter}}",
        message_type = "error"
      )
    }
    return(res)
  }

  candidates <- list()
  for (nm in names(tools)) {
    res <- benchmark_coerce_tool_entry(
      entry = tools[[nm]],
      object = object,
      tool_name = nm
    )
    if (is.null(res)) {
      next
    }
    if (!is.null(task_filter) && !identical(res$task, task_filter)) {
      next
    }
    candidates[[nm]] <- res
  }
  if (length(candidates) == 0L) {
    if (!is.null(task_filter)) {
      log_message(
        "No stored benchmark result for task {.val {task_filter}} was found in {.code object@tools}",
        message_type = "error"
      )
    }
    log_message(
      "No stored benchmark results were found in {.code object@tools}",
      message_type = "error"
    )
  }
  if (length(candidates) > 1L) {
    avail <- names(candidates)
    log_message(
      "Multiple benchmark results were found in {.code object@tools} ({.val {avail}}); specify {.arg task} or {.arg tool_name}",
      message_type = "error"
    )
  }
  candidates[[1L]]
}

#' Summarize a benchmark result
#'
#' @md
#' @name benchmark_result
#' @param object A result from [RunBenchmark()] or [EvaluateBenchmark()].
#' @param x A `benchmark_result` object.
#' @param ... Printing arguments or named [benchmark_collection] summary
#'   settings. Use `metrics` to filter exported metric rows or summary columns.
#' @method print benchmark_result
#' @export
print.benchmark_result <- function(x, ...) {
  res <- benchmark_normalize_result(x)
  task_label <- res$task %||% "generic"
  schema <- res$schema_version %||% "1.0"
  summary_df <- res$summary
  n_total <- if (is.data.frame(summary_df)) nrow(summary_df) else 0L
  n_ok <- if (is.data.frame(summary_df) && "status" %in% colnames(summary_df)) {
    sum(summary_df$status == "success", na.rm = TRUE)
  } else {
    n_total
  }
  cat(sprintf(
    "<benchmark_result> task: %s | schema: %s | methods: %d (%d success)\n",
    task_label,
    schema,
    n_total,
    n_ok
  ))
  if (isTRUE(res$provenance[["legacy"]])) {
    cat(
      "Historical result. Evaluation conditions are incomplete and rankings are disabled.\n"
    )
  }
  if (is.data.frame(summary_df) && nrow(summary_df) > 0L) {
    show_cols <- intersect(
      c(
        "method",
        "status",
        "overall",
        "bio",
        "batch",
        "ARI",
        "NMI",
        "purity",
        "accuracy",
        "macro_f1",
        "Pearson",
        "RMSE",
        "JSD",
        "AUPRC",
        "AUROC",
        "EPR",
        "F1",
        "mean_jaccard",
        "runtime_s",
        "peak_memory_mb"
      ),
      colnames(summary_df)
    )
    if (length(show_cols) == 0L) {
      show_cols <- utils::head(colnames(summary_df), 8L)
    }
    preview <- summary_df[, show_cols, drop = FALSE]
    for (col in colnames(preview)) {
      if (is.numeric(preview[[col]])) {
        preview[[col]] <- round(preview[[col]], 3L)
      }
    }
    print(preview, row.names = FALSE)
  }
  invisible(x)
}

benchmark_schema_version <- function() {
  "1.0"
}

benchmark_selected_names <- function(chosen, available, task) {
  if (
    !is.character(chosen) ||
      !length(chosen) ||
      anyNA(chosen) ||
      any(!nzchar(trimws(chosen))) ||
      is.null(task)
  ) {
    return(chosen)
  }
  available <- unique(as.character(available))
  unmatched <- which(!chosen %in% available)
  if (!length(unmatched)) {
    return(chosen)
  }
  keys <- function(x) {
    vapply(
      x,
      function(method) result_method_key(task, method),
      character(1),
      USE.NAMES = FALSE
    )
  }
  actual <- keys(available)
  for (i in unmatched) {
    hits <- which(actual == keys(chosen[i]))
    if (length(hits) > 1L) {
      stop(
        "Ambiguous method alias: ",
        chosen[i],
        ". Supply the exact method name.",
        call. = FALSE
      )
    }
    if (length(hits)) chosen[i] <- available[hits]
  }
  chosen
}

benchmark_named_inputs <- function(values, fits, task) {
  if (!is.null(names(values))) {
    names(values) <- benchmark_selected_names(names(values), names(fits), task)
  }
  values
}

benchmark_normalize_task <- function(task) {
  validate_scalar_string(task, "task")
  key <- tolower(gsub("[^A-Za-z0-9]+", "_", trimws(task)))
  key <- gsub("^_+|_+$", "", key)
  aliases <- c(
    spatial = "spatial_domain",
    spatial_domain = "spatial_domain",
    spatialdomain = "spatial_domain",
    integration = "integration",
    integrate = "integration",
    deconvolution = "deconvolution",
    spatial_deconvolution = "deconvolution",
    bulk_deconvolution = "deconvolution",
    grn = "grn",
    regulatory_network = "grn",
    multi_omics = "multiome",
    multiomics = "multiome",
    chromatin_accessibility = "atac",
    sc_atac = "atac",
    scatac = "atac",
    copy_number = "cnv",
    copy_number_variation = "cnv",
    ccc = "ccc",
    communication = "ccc",
    cell_communication = "ccc",
    annotation = "annotation",
    cell_annotation = "annotation"
  )
  if (key %in% names(aliases)) {
    return(unname(aliases[[key]]))
  }
  key
}

benchmark_task_subclass <- function(task) {
  task <- benchmark_normalize_task(task)
  switch(
    task,
    spatial_domain = "spatial_benchmark_result",
    integration = "integration_benchmark_result",
    paste0(task, "_benchmark_result")
  )
}

benchmark_normalize_direction <- function(direction) {
  if (is.null(direction)) {
    return(character())
  }
  out <- tolower(trimws(as.character(direction)))
  map <- c(
    higher = "higher",
    maximize = "higher",
    max = "higher",
    lower = "lower",
    minimize = "lower",
    min = "lower",
    target = "target"
  )
  mapped <- unname(map[out])
  mapped[is.na(mapped)] <- out[is.na(mapped)]
  mapped
}

benchmark_infer_task <- function(x) {
  task <- x[["task"]]
  if (
    is.character(task) && length(task) == 1L && !is.na(task) && nzchar(task)
  ) {
    return(benchmark_normalize_task(task))
  }
  if (inherits(x, "spatial_benchmark_result")) {
    return("spatial_domain")
  }
  if (inherits(x, "integration_benchmark_result")) {
    return("integration")
  }
  if (is.data.frame(x$summary)) {
    cols <- colnames(x$summary)
    if (all(c("ARI", "NMI") %in% cols)) {
      return("spatial_domain")
    }
    if (all(c("bio", "batch") %in% cols) || "overall" %in% cols) {
      return("integration")
    }
  }
  "generic"
}

new_benchmark_result <- function(
  task,
  summary,
  metrics,
  predictions = NULL,
  artifacts = list(),
  runs = NULL,
  object = NULL,
  provenance = list(),
  parameters = list(),
  extra = list()
) {
  task <- benchmark_normalize_task(task)
  summary <- as.data.frame(summary, stringsAsFactors = FALSE)
  if (!"status" %in% colnames(summary)) {
    summary$status <- "success"
  }
  if (!"error" %in% colnames(summary)) {
    summary$error <- ""
  }
  if (!"runtime_s" %in% colnames(summary)) {
    summary$runtime_s <- NA_real_
  }
  if (!"peak_memory_mb" %in% colnames(summary)) {
    summary$peak_memory_mb <- NA_real_
  }

  metrics <- as.data.frame(metrics, stringsAsFactors = FALSE)
  if (nrow(metrics) > 0L) {
    metrics <- benchmark_complete_metrics(metrics, task)
    if (!"status" %in% colnames(metrics)) {
      if ("method" %in% colnames(metrics) && "method" %in% colnames(summary)) {
        idx <- match(metrics$method, summary$method)
        metrics$status <- ifelse(is.na(idx), "success", summary$status[idx])
      } else {
        metrics$status <- "success"
      }
    }
  }

  if (is.null(runs)) {
    runs <- data.frame(
      method = summary$method,
      status = summary$status,
      error = summary$error,
      runtime_s = summary$runtime_s,
      peak_memory_mb = summary$peak_memory_mb,
      stringsAsFactors = FALSE
    )
  } else {
    runs <- as.data.frame(runs, stringsAsFactors = FALSE)
  }

  if (nrow(runs)) {
    if (is.null(runs$execution_status)) {
      runs$execution_status <- runs$status
    }
    if (is.null(runs$evaluation_status)) {
      runs$evaluation_status <- ifelse(
        runs$status == "success",
        "success",
        "not_run"
      )
    }
    if (is.null(runs$backend_seed)) {
      runs$backend_seed <- runs$effective_seed %||% NA_integer_
    }
    idx <- match(summary$method, runs$method)
    summary$execution_status <- runs$execution_status[idx]
    summary$evaluation_status <- runs$evaluation_status[idx]
    if (nrow(metrics)) {
      idx <- match(metrics$method, runs$method)
      metrics$task <- task
      metrics$execution_status <- runs$execution_status[idx]
      if (is.null(metrics$evaluation_status)) {
        metrics$evaluation_status <- ifelse(
          runs$evaluation_status[idx] %in% c("not_run", "failed"),
          runs$evaluation_status[idx],
          ifelse(is.finite(metrics$value), "success", "unscorable")
        )
      }
    }
  }
  if (!is.list(artifacts)) {
    artifacts <- list()
  }
  if (!is.list(provenance)) {
    provenance <- list()
  }
  if (is.null(provenance$scop_version)) {
    provenance$scop_version <- tryCatch(
      as.character(utils::packageVersion("scop")),
      error = function(e) NA_character_
    )
  }

  fields <- list(
    schema_version = benchmark_schema_version(),
    task = task,
    summary = summary,
    metrics = metrics,
    predictions = predictions,
    artifacts = artifacts,
    runs = runs,
    object = object,
    provenance = provenance,
    parameters = parameters
  )
  if (length(extra) > 0L) {
    for (nm in names(extra)) {
      if (!nm %in% names(fields)) {
        fields[[nm]] <- extra[[nm]]
      }
    }
  }

  subclass <- benchmark_task_subclass(task)
  out <- structure(
    fields,
    class = unique(c(subclass, "benchmark_result", "list"))
  )
  if (identical(task, "integration")) {
    out <- benchmark_migrate_legacy_integration_metrics(out)
  }
  out$metrics <- benchmark_complete_metrics(out$metrics, task)
  if (nrow(out$metrics)) {
    out$summary <- benchmark_sync_summary(out$summary, out$metrics)
    idx <- match(out$metrics$method, out$runs$method)
    out$metrics$task <- task
    out$metrics$execution_status <- out$runs$execution_status[idx]
    missing <- is.na(out$metrics$evaluation_status)
    out$metrics$evaluation_status[missing] <- ifelse(
      out$metrics$execution_status[missing] == "success",
      ifelse(is.finite(out$metrics$value[missing]), "success", "unscorable"),
      "not_run"
    )
  }
  out$provenance$metric_contract <- benchmark_schema_version()
  out$provenance$metric_values_hash <- benchmark_metric_values_hash(out$metrics)
  out$provenance$metric_keys_hash <- benchmark_metric_keys_hash(out$metrics)
  out$provenance$diagnostic_hash <- benchmark_diagnostic_hash(out)
  validate_benchmark_result(out)
}

validate_benchmark_result <- function(x) {
  if (!inherits(x, "benchmark_result") || !is.list(x)) {
    log_message(
      "Object must inherit from {.cls benchmark_result}",
      message_type = "error"
    )
  }
  if (
    !is.null(x$schema_version) &&
      (!is.character(x$schema_version) ||
        length(x$schema_version) != 1L ||
        is.na(x$schema_version) ||
        !nzchar(x$schema_version))
  ) {
    log_message(
      "{.cls benchmark_result} {.field schema_version} must be a non-empty scalar string",
      message_type = "error"
    )
  }
  if (
    !is.character(x$task) ||
      length(x$task) != 1L ||
      is.na(x$task) ||
      !nzchar(x$task)
  ) {
    log_message(
      "{.cls benchmark_result} must define a non-empty scalar {.field task}",
      message_type = "error"
    )
  }
  if (!is.data.frame(x$summary) || !"method" %in% colnames(x$summary)) {
    log_message(
      "{.cls benchmark_result} {.field summary} must be a data.frame containing {.val method}",
      message_type = "error"
    )
  }
  if (nrow(x$summary) > 0L) {
    sm_meth <- as.character(x$summary$method)
    if (anyNA(sm_meth) || any(!nzchar(trimws(sm_meth)))) {
      log_message(
        "{.cls benchmark_result} {.field summary$method} cannot contain missing or empty names",
        message_type = "error"
      )
    }
    if (anyDuplicated(sm_meth) > 0L) {
      log_message(
        "{.cls benchmark_result} {.field summary} must contain unique {.val method} rows",
        message_type = "error"
      )
    }
    for (nc in intersect(
      c(
        "runtime_s",
        "fit_time_s",
        "evaluation_time_s",
        "peak_memory_mb",
        "baseline_memory_mb",
        "memory_delta_mb"
      ),
      colnames(x$summary)
    )) {
      vals <- suppressWarnings(as.numeric(x$summary[[nc]]))
      if (any(is.finite(vals) & vals < 0)) {
        log_message(
          "{.cls benchmark_result} {.field summary${nc}} cannot contain negative values",
          message_type = "error"
        )
      }
    }
  }
  allowed_st <- c("success", "failed", "timeout", "unavailable", "skipped")
  if (
    nrow(x$summary) > 0L &&
      "status" %in% colnames(x$summary)
  ) {
    raw_st <- as.character(x$summary$status)
    if (anyNA(raw_st) || any(!raw_st %in% allowed_st)) {
      bad_st <- unique(raw_st[is.na(raw_st) | !raw_st %in% allowed_st])
      log_message(
        "Unsupported benchmark run status value(s): {.val {bad_st}}",
        message_type = "error"
      )
    }
  }
  if (
    !is.data.frame(x$metrics) ||
      !all(c("method", "metric", "value") %in% colnames(x$metrics))
  ) {
    log_message(
      "{.cls benchmark_result} {.field metrics} must be a data.frame containing {.val method}, {.val metric}, and {.val value}",
      message_type = "error"
    )
  }
  if (nrow(x$metrics) > 0L) {
    mt_meth <- as.character(x$metrics$method)
    mt_met <- as.character(x$metrics$metric)
    if (anyNA(mt_meth) || any(!nzchar(trimws(mt_meth)))) {
      log_message(
        "{.cls benchmark_result} {.field metrics$method} cannot contain missing or empty names",
        message_type = "error"
      )
    }
    if (anyNA(mt_met) || any(!nzchar(trimws(mt_met)))) {
      log_message(
        "{.cls benchmark_result} {.field metrics$metric} cannot contain missing or empty names",
        message_type = "error"
      )
    }
    if (!is.numeric(x$metrics$value)) {
      log_message(
        "{.cls benchmark_result} {.field metrics$value} must be numeric",
        message_type = "error"
      )
    }
    if (anyDuplicated(paste(mt_meth, mt_met, sep = "\r")) > 0L) {
      log_message(
        "{.cls benchmark_result} {.field metrics} must contain unique (method, metric) rows",
        message_type = "error"
      )
    }
    if (nrow(x$summary) > 0L) {
      ghost <- setdiff(unique(mt_meth), as.character(x$summary$method))
      if (length(ghost) > 0L) {
        log_message(
          "{.cls benchmark_result} {.field metrics} references method(s) absent from {.field summary}: {.val {ghost}}",
          message_type = "error"
        )
      }
    }
    if ("direction" %in% colnames(x$metrics)) {
      dirs <- as.character(x$metrics$direction)
      non_na_dirs <- dirs[!is.na(dirs)]
      allowed <- c("higher", "lower", "target")
      invalid <- setdiff(unique(non_na_dirs), allowed)
      if (length(invalid) > 0L) {
        log_message(
          "Unsupported benchmark metric direction(s): {.val {invalid}}",
          message_type = "error"
        )
      }
      for (m in unique(mt_met)) {
        md <- unique(dirs[mt_met == m & !is.na(dirs)])
        if (length(md) > 1L) {
          log_message(
            "Conflicting directions for metric {.val {m}}: {.val {md}}",
            message_type = "error"
          )
        }
      }
      tgt_rows <- !is.na(dirs) & dirs == "target"
      if (any(tgt_rows)) {
        if (!"target" %in% colnames(x$metrics)) {
          log_message(
            "Metrics with {.code direction = 'target'} must provide a finite numeric {.field target} column",
            message_type = "error"
          )
        }
        tgts <- suppressWarnings(as.numeric(x$metrics$target[tgt_rows]))
        if (any(!is.finite(tgts))) {
          log_message(
            "Metrics with {.code direction = 'target'} must have finite numeric {.field target} values",
            message_type = "error"
          )
        }
      }
    }
    if (
      "status" %in% colnames(x$metrics) && "category" %in% colnames(x$metrics)
    ) {
      bad_fail <- x$metrics$status != "success" &
        !is.na(x$metrics$status) &
        x$metrics$category %in% c("accuracy", "quality", "bio", "batch") &
        is.finite(x$metrics$value)
      if (any(bad_fail)) {
        log_message(
          "Failed or non-success benchmark runs cannot carry finite accuracy metrics",
          message_type = "error"
        )
      }
    }
  }
  if (is.data.frame(x$runs)) {
    if (nrow(x$summary) > 0L && nrow(x$runs) == 0L) {
      log_message(
        "{.cls benchmark_result} {.field runs} cannot be empty when {.field summary} has rows",
        message_type = "error"
      )
    }
    if (nrow(x$runs) > 0L) {
      if (!"method" %in% colnames(x$runs)) {
        log_message(
          "{.cls benchmark_result} {.field runs} must include a {.field method} column",
          message_type = "error"
        )
      }
      if (
        all(x$runs$status %in% allowed_st) &&
          all(c("execution_status", "evaluation_status") %in% names(x$runs))
      ) {
        execution <- x$runs$execution_status
        evaluation <- x$runs$evaluation_status
        if (
          any(!execution %in% allowed_st) ||
            any(
              !evaluation %in%
                c("success", "partial", "failed", "not_run", "unscorable")
            ) ||
            any(execution != "success" & evaluation != "not_run") ||
            any(execution == "success" & evaluation == "not_run") ||
            any(
              (x$runs$status == "success") !=
                (execution == "success" & evaluation != "failed")
            )
        ) {
          stop(
            "Inconsistent benchmark execution and evaluation statuses.",
            call. = FALSE
          )
        }
      }
      run_methods <- as.character(x$runs$method)
      if (anyNA(run_methods) || any(!nzchar(trimws(run_methods)))) {
        log_message(
          "{.cls benchmark_result} {.field runs$method} cannot contain missing or empty names",
          message_type = "error"
        )
      }
      if (anyDuplicated(run_methods) > 0L) {
        log_message(
          "{.cls benchmark_result} {.field runs$method} must contain unique method names",
          message_type = "error"
        )
      }
      if ("status" %in% colnames(x$runs)) {
        all_rn_st <- as.character(x$runs$status)
        if (anyNA(all_rn_st) || any(!all_rn_st %in% allowed_st)) {
          log_message(
            "{.cls benchmark_result} {.field runs$status} contains missing or unsupported values",
            message_type = "error"
          )
        }
      }
      if (nrow(x$summary) > 0L) {
        sum_m <- as.character(x$summary$method)
        if (!setequal(sum_m, run_methods)) {
          log_message(
            "{.cls benchmark_result} {.field runs$method} must match {.field summary$method}",
            message_type = "error"
          )
        }
        if (
          "status" %in% colnames(x$runs) && "status" %in% colnames(x$summary)
        ) {
          m_idx <- match(sum_m, run_methods)
          rn_st <- as.character(x$runs$status[m_idx])
          if (any(as.character(x$summary$status) != rn_st)) {
            log_message(
              "{.cls benchmark_result} {.field summary$status} and {.field runs$status} disagree for shared methods",
              message_type = "error"
            )
          }
        }
      }
    }
  }
  if (
    is.data.frame(x$metrics) &&
      nrow(x$metrics) > 0L &&
      nrow(x$summary) > 0L &&
      "status" %in% colnames(x$metrics) &&
      "status" %in% colnames(x$summary)
  ) {
    m_sum_idx <- match(
      as.character(x$metrics$method),
      as.character(x$summary$method)
    )
    expected_st <- as.character(x$summary$status[m_sum_idx])
    actual_st <- as.character(x$metrics$status)
    if (any(is.na(actual_st) | actual_st != expected_st)) {
      log_message(
        "{.cls benchmark_result} {.field metrics$status} must match {.field summary$status} for every method",
        message_type = "error"
      )
    }
  }
  if (
    identical(x$provenance[["metric_contract"]], benchmark_schema_version())
  ) {
    if (!identical(x[["schema_version"]], benchmark_schema_version())) {
      stop("Unsupported benchmark schema version.", call. = FALSE)
    }
    required <- c("method", "status", "execution_status", "evaluation_status")
    if (
      !is.data.frame(x[["runs"]]) ||
        nrow(x$runs) != nrow(x$summary) ||
        (!nrow(x$summary) && nrow(x$metrics) > 0L) ||
        (nrow(x$summary) &&
          !all(required %in% intersect(names(x$runs), names(x$summary))))
    ) {
      stop(
        "Current benchmark results require complete summary and run statuses.",
        call. = FALSE
      )
    }
    if (
      nrow(x$metrics) &&
        !all(
          c(
            required,
            "task",
            "category",
            "direction",
            "target",
            "n_evaluated"
          ) %in%
            names(x$metrics)
        )
    ) {
      stop(
        "Current benchmark results require complete metric definitions and statuses.",
        call. = FALSE
      )
    }
    if (nrow(x$summary)) {
      rows <- match(x$summary$method, x$runs$method)
      for (field in c("execution_status", "evaluation_status")) {
        if (
          !identical(
            as.character(x$summary[[field]]),
            as.character(x$runs[[field]][rows])
          )
        ) {
          stop("Summary ", field, " disagrees with the run.", call. = FALSE)
        }
      }
    }
    benchmark_validate_measures(x)
    benchmark_sync_summary(x$summary, x$metrics, check = TRUE)
    expected <- x$provenance[["metric_values_hash"]]
    if (
      !is.null(expected) &&
        !identical(expected, benchmark_metric_values_hash(x$metrics))
    ) {
      stop(
        "Recorded metric values, direction or evaluation scope have changed.",
        call. = FALSE
      )
    }
  }
  if (
    !is.null(x[["object"]]) &&
      !inherits(x[["object"]], "Seurat") &&
      !methods::is(x[["object"]], "SummarizedExperiment")
  ) {
    log_message(
      "{.cls benchmark_result} {.field object} must be {.code NULL}, a {.cls Seurat}, or a {.cls SummarizedExperiment} object",
      message_type = "error"
    )
  }
  x
}

#' @rdname benchmark_result
#' @param metrics Optional character vector of metric columns to include.
#' @param include_failed Whether to retain non-success method rows.
#' @method summary benchmark_result
#' @export
summary.benchmark_result <- function(
  object,
  metrics = NULL,
  include_failed = TRUE,
  ...
) {
  res <- benchmark_normalize_result(object)
  dots <- list(...)
  if (length(dots)) {
    if (
      !isTRUE(include_failed) ||
        is.null(names(dots)) ||
        any(!nzchar(names(dots)))
    ) {
      stop(
        "Use named collection settings without include_failed.",
        call. = FALSE
      )
    }
    return(summary(benchmark_combine(res), metrics = metrics, ...))
  }
  df <- res$summary
  if (!is.data.frame(df) || nrow(df) == 0L) {
    return(data.frame())
  }
  if (!isTRUE(include_failed) && "status" %in% colnames(df)) {
    df <- df[df$status == "success", , drop = FALSE]
  }
  if (!is.null(metrics)) {
    benchmark_table_selection(names(df), metrics, "metrics")
    keep_cols <- unique(c(
      intersect(c("method", "status"), colnames(df)),
      intersect(as.character(metrics), colnames(df)),
      intersect(c("coverage", "runtime_s", "peak_memory_mb"), colnames(df))
    ))
    df <- df[, keep_cols, drop = FALSE]
  }
  rownames(df) <- NULL
  df
}

#' @rdname benchmark_result
#' @param row.names Optional row names passed to [as.data.frame()].
#' @param optional Passed to [as.data.frame()].
#' @param what Component table to export: `"metrics"`, `"summary"`, `"runs"`,
#'   or `"predictions"`.
#' @method as.data.frame benchmark_result
#' @export
as.data.frame.benchmark_result <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  what = c("metrics", "summary", "runs", "predictions"),
  ...
) {
  res <- benchmark_normalize_result(x)
  what <- match.arg(what)
  metrics <- benchmark_export_metrics(list(...))
  out <- switch(
    what,
    metrics = res$metrics,
    summary = if (is.null(metrics)) {
      res$summary
    } else {
      summary(res, metrics = metrics)
    },
    runs = res$runs,
    predictions = res$predictions
  )
  if (what != "summary") {
    out <- benchmark_filter_metrics(out, metrics, res)
  }
  if (!is.data.frame(out)) {
    out <- data.frame()
  } else {
    out <- as.data.frame(out, stringsAsFactors = FALSE)
    if (nrow(out) > 0L && !"task" %in% colnames(out)) {
      out <- cbind(
        data.frame(task = rep(res$task, nrow(out)), stringsAsFactors = FALSE),
        out
      )
    }
  }
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  out
}

benchmark_snap_distance <- function(d, target = 0, tol = 1e-12) {
  d <- as.numeric(d)
  fin <- is.finite(d)
  if (!any(fin)) {
    return(d)
  }
  scale_i <- pmax(1, abs(as.numeric(target)), abs(d[fin]))
  step <- tol * scale_i
  d[fin] <- round(d[fin] / step) * step
  d
}

benchmark_metric_utility <- function(
  values,
  direction = "higher",
  target = NA_real_
) {
  vals <- as.numeric(values)
  dir <- benchmark_normalize_direction(direction)
  if (identical(dir, "lower")) {
    return(-vals)
  }
  if (identical(dir, "target")) {
    if (!is.finite(target)) {
      return(rep(NA_real_, length(vals)))
    }
    dist <- benchmark_snap_distance(
      abs(vals - as.numeric(target)),
      target = target
    )
    return(-dist)
  }
  vals
}

benchmark_complete_metrics <- function(metrics, task) {
  if (!is.data.frame(metrics) || !nrow(metrics)) {
    return(metrics)
  }
  m <- as.character(metrics$metric)
  replace_missing <- function(column, default) {
    col <- metrics[[column]]
    if (is.null(col)) {
      return(rep_len(default, length(m)))
    }
    missing <- is.na(col) | !nzchar(trimws(as.character(col)))
    if (is.factor(col)) {
      col <- as.character(col)
    }
    col[missing] <- rep_len(default, length(m))[missing]
    col
  }
  efficiency <- m %in%
    c(
      "runtime_s",
      "fit_time_s",
      "extraction_time_s",
      "evaluation_time_s",
      "wall_time_s",
      "peak_memory_mb",
      "memory_delta_mb"
    )
  spatial <- task == "spatial_domain" & m %in% c("ARI", "NMI", "purity")
  category <- if (task == "integration") {
    integration_metric_category(m)
  } else {
    ifelse(spatial, "accuracy", "custom")
  }
  metrics$category <- replace_missing(
    "category",
    ifelse(efficiency, "efficiency", category)
  )
  metrics$direction <- benchmark_normalize_direction(replace_missing(
    "direction",
    ifelse(efficiency, "lower", ifelse(spatial, "higher", NA_character_))
  ))
  if (is.null(metrics$target)) {
    metrics$target <- NA_real_
  }
  known <- !is.na(metrics$direction) &
    !metrics$category %in% c("diagnostic", "custom", "other")
  metrics$comparable <- replace_missing("comparable", known)
  metrics$ranking <- replace_missing(
    "ranking",
    metrics$comparable &
      metrics$category %in% c("accuracy", "quality", "bio", "batch")
  )
  if (is.null(metrics$n_evaluated)) {
    metrics$n_evaluated <- NA_integer_
  }
  metrics
}

benchmark_sync_summary <- function(summary, metrics, check = FALSE) {
  for (m in unique(as.character(metrics$metric))) {
    rows <- which(metrics$metric == m)
    ids <- match(metrics$method[rows], summary$method)
    if (anyNA(ids)) {
      next
    }
    if (
      m %in%
        c(
          "method",
          "task",
          "status",
          "execution_status",
          "evaluation_status",
          "error",
          "reason"
        )
    ) {
      stop("Metric name conflicts with a run field: ", m, call. = FALSE)
    }
    if (is.null(summary[[m]])) {
      if (check) {
        stop("Missing summary column for metric ", m, ".", call. = FALSE)
      }
      summary[[m]] <- NA_real_
    }
    if (check) {
      left <- summary[[m]][ids]
      right <- metrics$value[rows]
      if (
        !is.numeric(left) ||
          !isTRUE(all.equal(
            as.numeric(left),
            as.numeric(right),
            tolerance = 1e-12
          ))
      ) {
        stop(
          "The summary disagrees with the recorded metric ",
          m,
          ".",
          call. = FALSE
        )
      }
    } else {
      summary[[m]][ids] <- metrics$value[rows]
    }
  }
  summary
}

benchmark_metric_values_hash <- function(metrics) {
  rows <- order(metrics$method, metrics$metric, method = "radix")
  rlang::hash(lapply(metrics, function(x) unname(x[rows])))
}

benchmark_metric_keys_hash <- function(metrics) {
  keys <- paste(metrics$method, metrics$metric, sep = "\r")
  rlang::hash(sort(keys, method = "radix"))
}

benchmark_validate_measures <- function(result) {
  mt <- result$metrics
  hash <- result$provenance[["metric_keys_hash"]]
  if (!is.null(hash) && !identical(hash, benchmark_metric_keys_hash(mt))) {
    stop(
      "The recorded set of method and metric pairs has changed.",
      call. = FALSE
    )
  }
  if (!nrow(mt)) {
    if (
      nrow(result$summary) && any(result$runs$evaluation_status == "success")
    ) {
      stop("A successful evaluation requires recorded metrics.", call. = FALSE)
    }
    return(invisible(TRUE))
  }
  for (key in c("comparable", "ranking")) {
    if (!is.logical(mt[[key]]) || anyNA(mt[[key]])) {
      stop("Invalid metric ", key, " flag.", call. = FALSE)
    }
  }
  if (
    identical(result$task, "integration") &&
      any(mt$category %in% c("bio", "batch"))
  ) {
    rows <- mt$category %in% c("bio", "batch")
    if (
      !is.numeric(mt[["raw_value"]]) ||
        !is.numeric(mt[["scaled"]]) ||
        !isTRUE(all.equal(mt$scaled[rows], mt$value[rows], tolerance = 1e-12))
    ) {
      stop(
        "Integration metrics require raw_value and consistent scaled scores.",
        call. = FALSE
      )
    }
  }
  if (
    any(mt$ranking & !mt$comparable) || any(mt$comparable & is.na(mt$direction))
  ) {
    stop(
      "Only comparable metrics with a declared direction can be ranked.",
      call. = FALSE
    )
  }
  if (any(is.infinite(mt$value)) || !is.numeric(mt$target)) {
    stop("Invalid numeric metric or target.", call. = FALSE)
  }
  if (
    any(
      !is.na(mt$n_evaluated) &
        (!is.finite(mt$n_evaluated) |
          mt$n_evaluated < 0 |
          mt$n_evaluated != floor(mt$n_evaluated))
    )
  ) {
    stop("Metric support must be a non-negative integer or NA.", call. = FALSE)
  }
  groups <- split(seq_len(nrow(mt)), mt$metric)
  for (key in c("direction", "category", "target", "ranking", "comparable")) {
    if (
      any(vapply(
        groups,
        function(i) length(unique(mt[[key]][i])) != 1L,
        logical(1)
      ))
    ) {
      stop(
        "Conflicting ",
        key,
        " definitions for the same metric.",
        call. = FALSE
      )
    }
  }
  if (!is.null(mt$evaluation_status)) {
    if (
      any(
        !mt$evaluation_status %in%
          c("success", "failed", "unscorable", "not_run", "partial")
      )
    ) {
      stop("Invalid metric evaluation status.", call. = FALSE)
    }
    if (any(mt$evaluation_status == "success" & !is.finite(mt$value))) {
      stop("A successful metric requires a finite value.", call. = FALSE)
    }
  }
  if (is.data.frame(result$runs) && nrow(result$runs)) {
    i <- match(mt$method, result$runs$method)
    if (
      any(
        mt$ranking &
          mt$evaluation_status == "unscorable" &
          is.finite(mt$value) &
          result$runs$evaluation_status[i] == "success"
      )
    ) {
      stop(
        "A successful evaluation cannot mark a finite ranking metric as unscorable.",
        call. = FALSE
      )
    }
    if (
      !identical(
        as.character(mt$execution_status),
        as.character(result$runs$execution_status[i])
      )
    ) {
      stop("Metric execution status disagrees with the run.", call. = FALSE)
    }
    if (
      !is.null(result$runs$evaluation_status) &&
        any(
          mt$category != "efficiency" &
            is.finite(mt$value) &
            result$runs$evaluation_status[i] %in% c("failed", "not_run")
        )
    ) {
      stop(
        "Failed or unevaluated runs cannot have finite scientific metrics.",
        call. = FALSE
      )
    }
    if (
      any(
        mt$category != "efficiency" &
          is.finite(mt$value) &
          mt$evaluation_status %in% c("failed", "not_run")
      )
    ) {
      stop(
        "A failed or unevaluated metric cannot have a finite value.",
        call. = FALSE
      )
    }
  }
  if (!is.null(mt$task) && !all(mt$task == result$task)) {
    stop("Inconsistent metric task.", call. = FALSE)
  }
  invisible(TRUE)
}

benchmark_strip_object <- function(x) {
  if (is.list(x) && "object" %in% names(x)) {
    x["object"] <- list(NULL)
  }
  x
}

benchmark_normalize_result <- function(x) {
  if (!is.list(x)) {
    log_message(
      "Benchmark result must be a list-backed {.cls benchmark_result}",
      message_type = "error"
    )
  }
  if (is.null(x[["provenance"]])) {
    x$provenance <- list()
  }
  if (!is.list(x$provenance)) {
    stop("Invalid benchmark provenance.", call. = FALSE)
  }
  if (!is.data.frame(x[["summary"]]) || !is.data.frame(x[["metrics"]])) {
    stop("Benchmark results require summary and metrics tables.", call. = FALSE)
  }
  source_version <- x[["schema_version"]]
  task <- benchmark_infer_task(x)
  legacy <- is.null(x$provenance[["metric_contract"]]) ||
    isTRUE(x$provenance[["legacy_coerced"]]) ||
    isTRUE(x$provenance[["legacy"]])
  if (
    !legacy &&
      !identical(x$provenance[["metric_contract"]], benchmark_schema_version())
  ) {
    stop(
      "Unknown metric contract. Re-evaluate this result with the current evaluator.",
      call. = FALSE
    )
  }
  if (legacy && is.null(source_version)) {
    x$schema_version <- benchmark_schema_version()
  }
  x$task <- task
  if (is.null(x[["artifacts"]]) || !is.list(x$artifacts)) {
    x$artifacts <- list()
  }
  if (legacy) {
    if (is.null(x$artifacts[["legacy_tables"]])) {
      x$artifacts$legacy_tables <- list(
        summary = x$summary,
        metrics = x$metrics,
        runs = x[["runs"]]
      )
    }
    x$provenance$legacy <- TRUE
    x$provenance$metric_contract <- NULL
    x$provenance$source_schema_version <- x$provenance[[
      "source_schema_version"
    ]] %||%
      source_version %||%
      NA_character_
    x$provenance$scop_version <- x$provenance[["scop_version"]] %||%
      NA_character_
  }
  if (legacy && is.data.frame(x$summary)) {
    run_table <- if (is.data.frame(x[["runs"]]) && nrow(x$runs)) x$runs
    fields <- list(
      status = "success",
      error = "",
      runtime_s = NA_real_,
      peak_memory_mb = NA_real_
    )
    missing <- setdiff(names(fields), names(x$summary))
    if (length(missing)) {
      run_index <- match(x$summary$method, run_table$method)
      for (field in missing) {
        x$summary[[field]] <- if (is.null(run_table[[field]])) {
          rep(fields[[field]], nrow(x$summary))
        } else {
          run_table[[field]][run_index]
        }
      }
    }
    if (
      !is.data.frame(x[["runs"]]) ||
        (nrow(x$runs) == 0L && nrow(x$summary) > 0L)
    ) {
      x$runs <- data.frame(
        method = as.character(x$summary$method),
        status = as.character(x$summary$status),
        error = as.character(x$summary$error),
        runtime_s = as.numeric(x$summary$runtime_s),
        peak_memory_mb = as.numeric(x$summary$peak_memory_mb),
        stringsAsFactors = FALSE
      )
    }
  }
  if (legacy && is.data.frame(x$metrics) && nrow(x$metrics) > 0L) {
    x$metrics <- benchmark_complete_metrics(x$metrics, task)
    if (is.null(x$runs$status)) {
      x$runs$status <- x$summary$status[match(x$runs$method, x$summary$method)]
    }
    if (is.null(x$metrics$status)) {
      x$metrics$status <- x$runs$status[match(x$metrics$method, x$runs$method)]
    }
  }
  if (identical(task, "integration")) {
    if (legacy) {
      x <- benchmark_migrate_legacy_integration_metrics(x)
    }
    if (is.null(x$artifacts[["batch"]]) && !is.null(x[["batch"]])) {
      x$artifacts$batch <- x$batch
    }
    if (is.null(x$artifacts[["celltype"]]) && !is.null(x[["celltype"]])) {
      x$artifacts$celltype <- x$celltype
    }
    if (is.null(x[["batch"]]) && !is.null(x$artifacts[["batch"]])) {
      x$batch <- x$artifacts$batch
    }
    if (is.null(x[["celltype"]]) && !is.null(x$artifacts[["celltype"]])) {
      x$celltype <- x$artifacts$celltype
    }
  }
  if (legacy && is.data.frame(x$metrics) && nrow(x$metrics) > 0L) {
    if (is.null(x$runs$execution_status)) {
      x$runs$execution_status <- x$runs$status
    }
    if (is.null(x$runs$evaluation_status)) {
      x$runs$evaluation_status <- ifelse(
        x$runs$status == "success",
        "success",
        "not_run"
      )
    }
    idx <- match(x$metrics$method, x$runs$method)
    x$metrics$execution_status <- x$runs$execution_status[idx]
    outcome <- x$runs$evaluation_status[idx]
    recorded <- x$metrics[["evaluation_status"]]
    if (is.null(recorded)) {
      recorded <- rep(NA_character_, nrow(x$metrics))
    }
    missing <- is.na(recorded) | !nzchar(recorded)
    inferred <- ifelse(is.finite(x$metrics$value), "success", "unscorable")
    recorded[missing] <- inferred[missing]
    inherit <- x$metrics$category != "efficiency" &
      outcome %in% c("failed", "not_run")
    recorded[inherit] <- outcome[inherit]
    x$metrics$evaluation_status <- recorded
    x$metrics$ranking <- x$metrics$comparable <- FALSE
    x$summary <- benchmark_sync_summary(x$summary, x$metrics)
  }
  if (!"object" %in% names(x)) {
    x["object"] <- list(NULL)
  }
  subclass <- benchmark_task_subclass(task)
  class(x) <- unique(c(subclass, "benchmark_result", "list"))
  benchmark_validate_evidence(x)
  x
}

benchmark_migrate_legacy_integration_metrics <- function(x) {
  if (!is.list(x)) {
    return(x)
  }
  if (
    is.data.frame(x$runs) &&
      nrow(x$runs) > 0L &&
      is.data.frame(x$summary) &&
      nrow(x$summary) > 0L &&
      "method" %in% colnames(x$runs) &&
      "method" %in% colnames(x$summary)
  ) {
    missing_sum <- setdiff(
      as.character(x$runs$method),
      as.character(x$summary$method)
    )
    if (length(missing_sum) > 0L) {
      sub_r <- x$runs[
        as.character(x$runs$method) %in% missing_sum,
        ,
        drop = FALSE
      ]
      pad <- x$summary[rep(1L, nrow(sub_r)), , drop = FALSE]
      for (col in colnames(pad)) {
        if (is.numeric(pad[[col]])) {
          pad[[col]] <- NA_real_
        } else if (is.logical(pad[[col]])) {
          pad[[col]] <- NA
        } else {
          pad[[col]] <- NA_character_
        }
      }
      pad$method <- as.character(sub_r$method)
      if ("status" %in% colnames(pad) && "status" %in% colnames(sub_r)) {
        pad$status <- as.character(sub_r$status)
      }
      if ("error" %in% colnames(pad)) {
        pad$error <- if ("error" %in% colnames(sub_r)) {
          as.character(sub_r$error)
        } else {
          ""
        }
      }
      if ("runtime_s" %in% colnames(pad) && "runtime_s" %in% colnames(sub_r)) {
        pad$runtime_s <- as.numeric(sub_r$runtime_s)
      }
      if (
        "peak_memory_mb" %in%
          colnames(pad) &&
          "peak_memory_mb" %in% colnames(sub_r)
      ) {
        pad$peak_memory_mb <- as.numeric(sub_r$peak_memory_mb)
      }
      x$summary <- rbind(x$summary, pad)
      rownames(x$summary) <- NULL
    }
  }
  if (!is.data.frame(x$metrics) || nrow(x$metrics) == 0L) {
    return(x)
  }
  mt <- x$metrics
  core_metrics <- unique(mt$metric[mt$category %in% c("bio", "batch")])
  has_scaled <- "scaled" %in% colnames(mt)
  has_raw <- "raw_value" %in% colnames(mt)
  if (has_scaled && !has_raw) {
    mt$raw_value <- as.numeric(mt$value)
    core_mask <- as.character(mt$metric) %in% core_metrics
    mt$value[core_mask] <- as.numeric(mt$scaled[core_mask])
    mt$direction[core_mask] <- "higher"
  } else if (!has_scaled && !has_raw) {
    clisi_rows <- which(as.character(mt$metric) == "cLISI")
    if (length(clisi_rows) > 0L) {
      clisi_vals <- as.numeric(mt$value[clisi_rows])
      clisi_dirs <- if ("direction" %in% colnames(mt)) {
        benchmark_normalize_direction(mt$direction[clisi_rows])
      } else {
        rep("higher", length(clisi_rows))
      }
      if (
        any(clisi_dirs == "higher", na.rm = TRUE) &&
          any(is.finite(clisi_vals) & clisi_vals > 1 + 1e-8)
      ) {
        if (!isTRUE(x$provenance[["legacy"]])) {
          log_message(
            "Unmigrated raw {.val cLISI} values (> 1) detected with {.code direction = 'higher'} and no {.field scaled} column; cannot determine scale safely",
            message_type = "error"
          )
        }
        mt$direction[clisi_rows] <- NA_character_
      }
    }
  }
  sm <- x$summary
  categories <- c(overall = "accuracy", bio = "bio", batch = "batch")
  aggregates <- intersect(names(categories), names(sm))
  if (length(aggregates) && nrow(sm)) {
    additions <- lapply(seq_len(nrow(sm)), function(i) {
      method <- as.character(sm$method[i])
      missing <- setdiff(aggregates, mt$metric[mt$method == method])
      if (!length(missing)) {
        return(NULL)
      }
      values <- as.numeric(unlist(
        sm[i, missing, drop = FALSE],
        use.names = FALSE
      ))
      rows <- data.frame(
        method = method,
        metric = missing,
        category = unname(categories[missing]),
        value = values,
        direction = "higher",
        status = as.character(sm$status[i]),
        stringsAsFactors = FALSE
      )
      if (has_scaled) {
        rows$scaled <- values
      }
      if ("raw_value" %in% names(mt)) {
        rows$raw_value <- values
      }
      rows
    })
    if (any(lengths(additions))) {
      mt <- dplyr::bind_rows(additions, mt)
      rownames(mt) <- NULL
    }
  }
  x$metrics <- mt
  x
}

benchmark_is_legacy_integration_bundle <- function(entry) {
  is.list(entry) &&
    !is.data.frame(entry) &&
    !inherits(entry, "benchmark_result") &&
    is.data.frame(entry[["summary"]]) &&
    is.data.frame(entry[["metrics"]]) &&
    is.data.frame(entry[["runs"]]) &&
    "method" %in% names(entry$summary) &&
    all(c("method", "metric", "value") %in% names(entry$metrics)) &&
    "method" %in% names(entry$runs) &&
    (all(c("bio", "batch") %in% names(entry$summary)) ||
      ("overall" %in% names(entry$summary) && !is.null(entry[["batch"]])))
}

benchmark_is_result <- function(x) {
  inherits(
    x,
    c(
      "benchmark_result",
      "spatial_benchmark_result",
      "integration_benchmark_result"
    )
  ) ||
    benchmark_is_legacy_integration_bundle(x)
}

benchmark_result_key <- function(entry) {
  entry[["artifacts"]][["tool_name"]] %||%
    if (benchmark_is_legacy_integration_bundle(entry)) {
      "IntegrationBenchmark"
    } else {
      "Benchmark"
    }
}

benchmark_coerce_tool_entry <- function(
  entry,
  object = NULL,
  tool_name = NULL
) {
  if (!benchmark_is_result(entry)) {
    return(NULL)
  }
  if (benchmark_is_legacy_integration_bundle(entry)) {
    entry$task <- "integration"
    if (is.null(entry[["provenance"]])) {
      entry$provenance <- list()
    }
    if (is.null(entry[["artifacts"]])) {
      entry$artifacts <- list()
    }
    entry$provenance$producer <- entry$provenance[["producer"]] %||%
      "RunIntegrationBenchmark"
    entry$provenance$legacy_coerced <- TRUE
    entry$parameters <- entry[["parameters"]] %||% list()
  }
  res <- benchmark_normalize_result(entry)
  if (is.null(tool_name)) {
    res$artifacts$tool_name <- benchmark_result_key(entry)
  }
  if (!is.null(object)) {
    res$object <- object
  }
  if (!is.null(tool_name)) {
    stored <- res$artifacts[["tool_name"]]
    if (!is.null(stored) && !identical(stored, tool_name)) {
      res$artifacts$source_tool_name <- stored
    }
    res$artifacts$tool_name <- tool_name
  }
  res
}

benchmark_validate_evidence <- function(x, check_reference = TRUE) {
  validate_benchmark_result(x)
  benchmark_saved_dataset(x)
  benchmark_saved_resampling(x)
  benchmark_retained_predictions(x)
  if (check_reference) {
    labels <- x$artifacts$evaluation_labels
    reference <- x$artifacts$evaluation_reference
    policy <- x$provenance$evaluation_policy
    solution <- x$provenance$solution$fingerprint
    if (
      (!is.null(policy$label_hash) &&
        !identical(rlang::hash(labels), policy$label_hash)) ||
        (x$task %in%
          c("annotation", "spatial_domain") &&
          !is.null(labels) &&
          !is.null(solution) &&
          !identical(benchmark_solution(labels)$fingerprint, solution))
    ) {
      stop("The retained evaluation labels have changed.", call. = FALSE)
    }
    if (
      !is.null(policy$evaluation_reference_hash) &&
        !identical(rlang::hash(reference), policy$evaluation_reference_hash)
    ) {
      stop(
        "The retained evaluation reference is missing or changed.",
        call. = FALSE
      )
    }
    if (
      x$task %in%
        c("grn", "ccc", "multiome") &&
        is.null(policy$evaluation_reference_hash) &&
        !is.null(reference) &&
        !is.null(solution) &&
        !identical(benchmark_solution(reference)$fingerprint, solution)
    ) {
      if (x$task == "multiome") {
        stop("The retained evaluation reference has changed.", call. = FALSE)
      }
      stop("The retained edge reference is missing or changed.", call. = FALSE)
    }
  }
  benchmark_validate_diagnostics(x)
  if (!is.null(x$artifacts$spatial_graph)) {
    benchmark_saved_geometry(x, rownames(x$artifacts$spatial_graph$coordinates))
  }
  invisible(TRUE)
}
