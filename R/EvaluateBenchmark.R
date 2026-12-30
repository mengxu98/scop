benchmark_measure <- function(
  metric,
  direction = "higher",
  category = "accuracy",
  target = NA_real_,
  comparable = TRUE,
  ranking = TRUE
) {
  data.frame(
    metric = metric,
    direction = direction,
    category = category,
    target = target,
    comparable = comparable,
    ranking = ranking,
    stringsAsFactors = FALSE
  )
}

benchmark_scored <- function(fits, evaluate, skip_failed) {
  scores <- lapply(names(fits), function(method) {
    fit <- fits[[method]]
    if (!identical(fit$status, "success")) {
      if (!skip_failed) {
        stop(fit$error, call. = FALSE)
      }
      return(list(evaluation_status = "not_run"))
    }
    start <- proc.time()[["elapsed"]]
    score <- tryCatch(
      {
        if (!is.null(fit$evaluation_error)) {
          stop(fit$evaluation_error, call. = FALSE)
        }
        evaluate(fit$value, method)
      },
      error = function(e) {
        if (!skip_failed) {
          stop(e)
        }
        list(
          evaluation_status = "failed",
          error = conditionMessage(e),
          reason = "evaluation_error"
        )
      }
    )
    score$evaluation_time_s <- unname(proc.time()[["elapsed"]] - start)
    score
  })
  stats::setNames(scores, names(fits))
}

benchmark_bind_table <- function(scores, field) {
  values <- lapply(names(scores), function(method) {
    tbl <- scores[[method]][[field]]
    if (is.null(tbl) || !nrow(tbl)) {
      return(NULL)
    }
    tbl$method <- method
    tbl
  })
  out <- dplyr::bind_rows(unname(values))
  if (!nrow(out)) {
    return(data.frame())
  }
  rownames(out) <- NULL
  out
}

benchmark_resource_metrics <- function(context, peak_memory_mb) {
  execution <- context$original_execution %||% context$execution
  c(
    "runtime_s",
    if (identical(execution, "isolated") || any(is.finite(peak_memory_mb))) {
      "peak_memory_mb"
    }
  )
}

benchmark_collect_scores <- function(
  task,
  fits,
  scores,
  measures,
  context,
  policy,
  artifacts = list(),
  parameters = list(),
  predictions = NULL
) {
  methods <- names(fits)
  if (
    !length(methods) ||
      anyNA(methods) ||
      any(!nzchar(trimws(methods))) ||
      anyDuplicated(methods)
  ) {
    stop("Predictions require unique non-empty method names.", call. = FALSE)
  }
  if (anyDuplicated(measures$metric)) {
    stop("An evaluator defined a metric more than once.", call. = FALSE)
  }
  support <- unique(unlist(
    lapply(scores, `[[`, "support_hash"),
    use.names = FALSE
  ))
  if (length(support)) {
    policy$profile_support <- sort(support, method = "radix")
  }
  if (length(support) > 1L || isFALSE(context$reference$independent)) {
    policy$diagnostic_reason <- if (length(support) > 1L) {
      "different_profile_support"
    } else {
      "reference_overlap"
    }
    measures$ranking <- measures$comparable <- FALSE
  }
  metrics <- runs <- summary <- list()
  efficient <- benchmark_resource_metrics(
    context,
    vapply(fits, function(x) x$peak_memory_mb %||% NA_real_, numeric(1))
  )
  measures <- rbind(
    measures,
    benchmark_measure(efficient, "lower", "efficiency", ranking = FALSE)
  )
  for (method in methods) {
    fit <- fits[[method]]
    score <- scores[[method]]
    values <- score$summary
    if (length(setdiff(names(values), measures$metric))) {
      stop(
        "Missing evaluation definition for ",
        paste(setdiff(names(values), measures$metric), collapse = ", "),
        call. = FALSE
      )
    }
    row <- measures
    row$task <- task
    row$method <- method
    row$value <- NA_real_
    if (length(values)) {
      row$value[match(names(values), row$metric)] <- as.numeric(values)
    }
    row$value[row$metric == "runtime_s"] <- fit$fit_time_s %||% NA_real_
    row$value[row$metric == "peak_memory_mb"] <- fit$peak_memory_mb %||%
      NA_real_
    core <- row$ranking
    if (!any(core)) {
      core <- !row$category %in% c("diagnostic", "efficiency", "completeness")
    }
    if (is.null(score$evaluation_status)) {
      if (!is.null(score$metric_support)) {
        empty <- names(score$metric_support)[score$metric_support == 0]
        core <- core & !row$metric %in% empty
      }
      finite <- is.finite(row$value[core])
      score$evaluation_status <- if (!any(finite)) {
        "unscorable"
      } else if (!all(finite)) {
        "partial"
      } else {
        "success"
      }
    }
    if (score$evaluation_status == "unscorable" && is.null(score$reason)) {
      score$reason <- "no_evaluable_units"
    }
    run <- benchmark_fit_summary(method, fit, score)
    runs[[method]] <- run
    row$status <- run$status
    row$execution_status <- run$execution_status
    row$evaluation_status <- ifelse(
      row$category == "efficiency",
      "not_run",
      if (run$evaluation_status %in% c("failed", "not_run")) {
        run$evaluation_status
      } else {
        ifelse(is.finite(row$value), "success", "unscorable")
      }
    )
    row$n_evaluated <- as.integer(score$n_evaluated %||% 0L)
    row$n_evaluated[row$category == "efficiency"] <- NA_integer_
    if (!is.null(score$metric_support)) {
      idx <- match(names(score$metric_support), row$metric)
      row$n_evaluated[idx] <- as.numeric(score$metric_support)
    }
    metrics[[method]] <- row
    wide <- as.data.frame(
      as.list(stats::setNames(row$value, row$metric)),
      check.names = FALSE
    )
    wide$peak_memory_mb <- run$peak_memory_mb
    wide$n_expected <- as.integer(score$n_expected %||% NA_integer_)
    wide$n_evaluated <- as.integer(score$n_evaluated %||% 0L)
    summary[[method]] <- cbind(
      run["method"],
      wide,
      run[c(
        "status",
        "execution_status",
        "evaluation_status",
        "error",
        "reason"
      )]
    )
  }
  runs <- do.call(rbind, runs)
  metrics <- do.call(rbind, metrics)
  summary <- do.call(rbind, summary)
  if (identical(task, "integration")) {
    metrics$raw_value <- metrics$scaled <- metrics$value
  }
  rownames(summary) <- rownames(runs) <- rownames(metrics) <- NULL
  if (isTRUE(context$retain_predictions)) {
    artifacts$raw_predictions <- lapply(fits, function(fit) fit$value)
    if (!is.null(context$evaluation_reference)) {
      artifacts$evaluation_reference <- context$evaluation_reference
      policy$evaluation_reference_hash <- rlang::hash(
        context$evaluation_reference
      )
    }
    artifacts$prediction_scope <- "complete"
    artifacts$prediction_hash <- rlang::hash(artifacts$raw_predictions)
  } else {
    artifacts$prediction_scope <- "summary"
  }
  if (!is.null(predictions)) {
    artifacts$table_hash <- rlang::hash(predictions)
  }
  policy$metric_version <- "1.0"
  parameters <- c(
    list(
      methods = methods,
      method_params = lapply(fits, function(x) x$parameters %||% list()),
      execution = context$execution,
      seed = context$seed,
      timeout = context$timeout
    ),
    parameters
  )
  provenance <- benchmark_collect_provenance(
    producer = context$producer,
    execution = context$execution,
    poll_interval = context$poll_interval,
    input_dimensions = context$dimensions,
    evaluation_policy = policy,
    extra = list(
      input = context$input,
      reference = context$reference,
      withheld = context$withheld,
      solution = context$solution,
      fitted_by = context$fitted_by,
      evaluated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
    )
  )
  new_benchmark_result(
    task = task,
    summary = summary,
    metrics = metrics,
    predictions = predictions,
    artifacts = artifacts,
    runs = runs,
    provenance = provenance,
    parameters = parameters
  )
}

benchmark_order_matrix <- function(x, rows = TRUE) {
  by_row <- rows && !is.null(rownames(x))
  by_col <- !is.null(colnames(x))
  if (!by_row && !by_col) {
    return(x)
  }
  i <- if (by_row) order(rownames(x), method = "radix") else seq_len(nrow(x))
  j <- if (by_col) order(colnames(x), method = "radix") else seq_len(ncol(x))
  x[i, j, drop = FALSE]
}

benchmark_solution <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  if (is.matrix(x)) {
    x <- benchmark_order_matrix(x)
  } else if (is.atomic(x) && !is.null(names(x))) {
    x <- x[order(names(x), method = "radix")]
    if (is.factor(x)) x <- stats::setNames(as.character(x), names(x))
  }
  list(class = class(x)[[1L]], fingerprint = rlang::hash(x))
}

benchmark_check_complete <- function(x) {
  if (
    isTRUE(attr(x, "truncated", exact = TRUE)) ||
      (is.list(x) && isTRUE(x[["truncated"]]))
  ) {
    stop(
      "Truncated predictions cannot be used for full evaluation.",
      call. = FALSE
    )
  }
}

benchmark_evaluation_context <- function(
  object,
  gold_standard,
  execution = "in_process",
  seed = NULL,
  timeout = NA_real_,
  poll_interval = NA_real_,
  retain_predictions = TRUE,
  reference = NULL,
  withheld = character(),
  producer = "RunBenchmark"
) {
  validate_scalar_flag(retain_predictions, "retain_predictions")
  list(
    input = benchmark_input_info(object),
    dimensions = list(n_features = nrow(object), n_cells = ncol(object)),
    solution = benchmark_solution(gold_standard),
    execution = execution,
    seed = seed,
    timeout = timeout,
    poll_interval = poll_interval,
    retain_predictions = retain_predictions,
    reference = reference,
    withheld = withheld,
    producer = producer
  )
}

benchmark_stored_prediction <- function(
  object,
  task,
  method,
  tool_name,
  assay,
  sample.by = NULL
) {
  benchmark_check_complete(object)
  selected <- resolve_stored_result(object, task, method, tool_name, assay)
  task <- selected$task[[1L]]
  key <- selected$key[[1L]]
  method <- selected$method[[1L]]
  entry <- GetResult(
    object,
    task = task,
    method = method,
    tool_name = key,
    assay = assay
  )
  if (task == "multiome") {
    value <- if (inherits(entry, "GRNResult")) {
      entry
    } else if (method == "LinkPeaks") {
      receipt <- SeuratObject::Misc(object[[selected$assay[[1L]]]], key)
      list(
        links = entry,
        receipt = receipt,
        scenario = "peak_gene",
        coordinate_system = "1-based-closed"
      )
    } else if (method %in% c("WNN", "MultiMAP", "GLUE")) {
      benchmark_multiome_representation(object, method, entry$outputs)
    } else {
      stop(
        "Select a stored joint representation, regulatory network or peak-gene result.",
        call. = FALSE
      )
    }
    return(list(
      method = method,
      value = value,
      status = "success",
      function_name = "stored",
      fit_time_s = NA_real_,
      parameters = list()
    ))
  }
  if (task == "atac") {
    a <- selected$assay[[1L]]
    if (is.na(a)) {
      a <- NULL
    }
    value <- if (method == "edgeR") {
      entry
    } else {
      key_use <- if (method == "GeneActivity") {
        a
      } else if (method == "Footprint") {
        names(entry)
      } else {
        key
      }
      benchmark_atac_output(object, method, a, key_use)
    }
    if (!is.list(value)) {
      stop("This ATAC result cannot be evaluated directly.", call. = FALSE)
    }
    resolved <- FALSE
    if (
      method %in% c("Peaks", "Recount", "StreamingLSI", "LSI", "GeneActivity")
    ) {
      if (
        is.character(sample.by) &&
          length(sample.by) == 1L &&
          is.null(names(sample.by))
      ) {
        value$sample <- benchmark_unit_vector(
          sample.by,
          colnames(object),
          "sample.by",
          object
        )
        resolved <- TRUE
      } else if ("sample" %in% names(object[[]])) {
        value$sample <- stats::setNames(
          object[[]][["sample"]],
          rownames(object[[]])
        )
      }
    }
    if (method == "Coaccessibility") {
      method <- "Cicero"
    }
    if (!is.null(a) && inherits(object[[a]], "ChromatinAssay")) {
      report <- CheckATACData(object, a)
      if (!report$valid) {
        stop(paste(report$errors, collapse = " "), call. = FALSE)
      }
      if (length(report$genome)) value$genome <- report$genome
    }
    value$scenario <- if (method == "Peaks") {
      "quantification"
    } else {
      benchmark_atac_scenario(method)
    }
    value$coordinate_system <- "1-based-closed"
    return(list(
      method = method,
      value = value,
      sample_resolved = resolved,
      status = "success",
      function_name = "stored",
      fit_time_s = NA_real_,
      parameters = list(assay = a)
    ))
  }
  if (
    task == "metabolism" &&
      method == "scFEA" &&
      identical(selected$storage[[1L]], "assays")
  ) {
    entry <- list(
      method = "scFEA",
      flux = if ("scFEAflux" %in% SeuratObject::Assays(object)) {
        GetAssayData5(object, assay = "scFEAflux", layer = "data")
      },
      balance = if ("scFEAbalance" %in% SeuratObject::Assays(object)) {
        GetAssayData5(object, assay = "scFEAbalance", layer = "data")
      }
    )
  }
  benchmark_check_complete(entry)
  value <- switch(
    task,
    annotation = benchmark_extract_task_output(
      object,
      "annotation",
      list(receipt = entry)
    ),
    spatial_domain = {
      column <- entry$result_index$cluster_colname %||%
        entry$parameters$cluster_colname
      stats::setNames(
        as.character(object[[column, drop = TRUE]]),
        colnames(object)
      )
    },
    deconvolution = if (methods::is(object, "SummarizedExperiment")) {
      benchmark_extract_task_output(
        object,
        "deconvolution_bulk",
        list(method = method, tool_name = key)
      )
    } else {
      entry$proportions %||% entry$theta %||% entry$weights
    },
    grn = {
      method <- grn_display_method(method)
      benchmark_extract_task_output(entry, "grn")
    },
    ccc = benchmark_ccc_predictions(entry),
    metabolism = benchmark_metabolism_output(entry),
    cnv = {
      entry$raw <- NULL
      if (
        is.null(entry$reference_cells) &&
          !is.null(entry$parameters$reference.by)
      ) {
        entry$reference_cells <- cnv_reference_cells(
          object,
          method,
          entry$parameters$reference.by,
          entry$parameters$reference
        )
      }
      entry
    },
    integration = {
      outputs <- entry$outputs
      benchmark_extract_task_output(
        object,
        "integration",
        list(
          method = method,
          linear_reduction = entry$parameters$linear_reduction %||% "pca",
          base_reductions = setdiff(
            SeuratObject::Reductions(object),
            outputs$reductions
          ),
          base_graphs = setdiff(SeuratObject::Graphs(object), outputs$graphs),
          base_neighbors = setdiff(
            SeuratObject::Neighbors(object),
            outputs$neighbors
          ),
          base_meta_cols = setdiff(names(object[[]]), outputs$meta.data),
          base_tools = names(object@tools)
        )
      )
    },
    entry
  )
  benchmark_check_complete(value)
  if (task == "grn") {
    benchmark_check_complete(value$edges)
  }
  if (is.null(value)) {
    stop(
      "The selected result does not contain the prediction needed for ",
      task,
      " evaluation.",
      call. = FALSE
    )
  }
  k <- mode <- NULL
  if (task == "spatial_domain") {
    k <- entry$provenance$k_supplied %||%
      entry$parameters[["q"]] %||%
      entry$parameters[["n_clusters"]]
    mode <- entry$provenance$k_mode %||%
      if (identical(method, "BANKSY")) {
        "inferred_k"
      } else if (isTRUE(is.finite(k))) {
        "fixed_k"
      } else {
        "unknown"
      }
  }
  list(
    method = method,
    value = value,
    status = "success",
    k_mode = mode,
    k_supplied = k,
    function_name = entry$provenance$producer %||% "stored",
    fit_time_s = entry$provenance$fit_time_s %||% NA_real_,
    parameters = entry$parameters %||% list()
  )
}

benchmark_replay_evidence <- function(previous, fits, dots) {
  hashes <- previous$provenance$evaluation_policy$evidence_hashes
  for (key in setdiff(names(hashes), names(dots))) {
    if (is.null(hashes[[key]])) {
      next
    }
    stored <- previous$artifacts$evidence_inputs[[key]]
    if (is.null(stored) || !identical(hashes[[key]], rlang::hash(stored))) {
      stop(
        "The saved ",
        key,
        " evidence is incomplete or changed. Supply it again.",
        call. = FALSE
      )
    }
    if (key == "replicates") {
      stored <- stored[intersect(names(stored), names(fits))]
      if (!length(stored)) next
    }
    dots[[key]] <- stored
  }
  dots
}

benchmark_retained_predictions <- function(previous) {
  table_hash <- previous$artifacts$table_hash
  if (
    !is.null(table_hash) &&
      !identical(rlang::hash(previous$predictions), table_hash)
  ) {
    stop("The prediction table has changed or was truncated.", call. = FALSE)
  }
  raw <- previous$artifacts$raw_predictions
  if (
    !is.null(previous$artifacts$prediction_hash) &&
      !identical(rlang::hash(raw), previous$artifacts$prediction_hash)
  ) {
    stop("Retained predictions have changed or were truncated.", call. = FALSE)
  }
  raw
}

benchmark_replay_fits <- function(
  previous,
  methods,
  task,
  skip_failed,
  check_reference = TRUE
) {
  benchmark_validate_evidence(previous, check_reference)
  if (!identical(task, previous$task)) {
    stop(
      "The requested task conflicts with the saved benchmark.",
      call. = FALSE
    )
  }
  runs <- previous$runs
  eligible <- runs$method[(runs$execution_status %||% runs$status) == "success"]
  methods <- benchmark_selected_names(methods, runs$method, task) %||% eligible
  if (anyDuplicated(methods)) {
    stop("Supply distinct method names after resolving aliases.", call. = FALSE)
  }
  if (!length(methods) || !all(methods %in% eligible)) {
    stop("No successful fit for the selected method(s).", call. = FALSE)
  }
  raw <- benchmark_retained_predictions(previous)
  fits <- lapply(methods, function(method) {
    i <- match(method, runs$method)
    fit <- lapply(runs, function(x) x[[i]])
    fit$status <- "success"
    fit$error <- ""
    fit$reason <- ""
    fit$value <- raw[[method]]
    if (is.null(fit$value) && task %in% c("spatial_domain", "annotation")) {
      table <- previous$predictions
      table <- table[table$method == method, , drop = FALSE]
      if (is.data.frame(table) && nrow(table)) {
        if (task == "spatial_domain") {
          fit$value <- stats::setNames(table$prediction, table$spot_id)
        } else {
          if (
            !is.null(previous$artifacts$calibration) &&
              method %in% previous$artifacts$calibration$method
          ) {
            stop(
              "Class probabilities were not retained. Supply the native result or fit with retain_predictions = TRUE.",
              call. = FALSE
            )
          }
          type <- unique(table$score_type) %||% "score"
          if ("input_present" %in% names(table)) {
            table <- table[table$input_present, , drop = FALSE]
          }
          fit$value <- list(
            cells = table$cell_id,
            prediction = table$prediction,
            score = table$score,
            reference_classes = previous$provenance$evaluation_policy$training_classes[[
              method
            ]],
            assigned = if (
              is.null(table$assignment_explicit) ||
                all(table$assignment_explicit)
            ) {
              table$assigned
            },
            score_type = type
          )
        }
      }
    }
    if (
      is.null(fit$value) &&
        skip_failed &&
        identical(fit$evaluation_status, "failed")
    ) {
      fit$evaluation_error <- runs$error[[i]]
      return(fit)
    }
    if (
      is.null(fit$value) &&
        task == "integration" &&
        inherits(previous[["object"]], "Seurat")
    ) {
      fit$value <- benchmark_stored_prediction(
        previous[["object"]],
        task,
        method,
        NULL,
        NULL
      )$value
    }
    if (is.null(fit$value)) {
      stop(
        "Complete predictions are unavailable for ",
        method,
        ". Supply the native result or use retain_predictions = TRUE when fitting.",
        call. = FALSE
      )
    }
    fit
  })
  stats::setNames(fits, methods)
}

benchmark_method_list <- function(object, task) {
  if (
    !is.list(object) || is.data.frame(object) || inherits(object, "GRNResult")
  ) {
    return(FALSE)
  }
  keys <- names(object)
  if (task == "ccc" && is.data.frame(object[["long_table"]])) {
    if (anyDuplicated(keys)) {
      stop(
        "Supply distinct method names or a single CCC result.",
        call. = FALSE
      )
    }
    if (
      is.character(object[["method"]]) || identical(object[["task"]], "ccc")
    ) {
      return(FALSE)
    }
    other <- setdiff(
      keys,
      c(
        "long_table",
        "primary_table",
        "consensus_table",
        "results",
        "result",
        "table"
      )
    )
    return(any(vapply(
      object[other],
      function(x) {
        inherits(x, "Seurat") ||
          (is.data.frame(x) && all(c("sender", "receiver") %in% names(x))) ||
          (is.list(x) && is.data.frame(x[["long_table"]]))
      },
      logical(1)
    )))
  }
  primary <- switch(
    task,
    annotation = "prediction",
    cnv = c(
      "prediction",
      "segments",
      "profile",
      "cnv_matrix",
      "cell_info",
      "cluster",
      "score"
    ),
    integration = c("embedding", "graph", "feature"),
    metabolism = c("scores", "flux", "balance", "activity"),
    multiome = c(
      "prediction",
      "embedding",
      "graph",
      "feature",
      "layers",
      "edges",
      "links",
      "matches",
      "distances",
      "rna",
      "atac"
    ),
    atac = c(
      "embedding",
      "graph",
      "feature",
      "peaks",
      "ranges",
      "counts",
      "activity",
      "connections",
      "results",
      "edgeR_models",
      "edges"
    ),
    character()
  )
  if (!any(keys %in% primary)) {
    return(TRUE)
  }
  fields <- switch(
    task,
    annotation = c(
      "cell_id",
      "cells",
      "assigned",
      "score",
      "score_type",
      "reference_classes",
      "probabilities"
    ),
    cnv = c("cell", "reference_cells", "bin_info", "parameters"),
    integration = c("assays", "reduction", "type", "method", "cells"),
    metabolism = c(
      "pathway_ids",
      "input_sizes",
      "matched_sizes",
      "changed",
      "pathways",
      "method",
      "residual",
      "scenario"
    ),
    multiome = c(
      "direction",
      "pairing",
      "scenario",
      "modality_weights",
      "group",
      "split",
      "identity_masked",
      "receipt",
      "sample",
      "method"
    ),
    atac = c(
      "sample",
      "receipt",
      "method",
      "assay",
      "cells",
      "group",
      "scenario"
    )
  )
  if (
    !all(keys %in% c(primary, fields, "task", "genome", "coordinate_system"))
  ) {
    return(TRUE)
  }
  if (
    anyDuplicated(keys) ||
      (length(object) > 1L &&
        task %in% c("annotation", "cnv") &&
        all(vapply(
          object,
          function(x) is.character(x) && !is.null(names(x)),
          logical(1)
        )))
  ) {
    stop(
      "Ambiguous prediction fields. Supply a prediction table or distinct method labels.",
      call. = FALSE
    )
  }
  FALSE
}

benchmark_external_fit <- function(
  x,
  task,
  method,
  tool_name = NULL,
  assay = NULL,
  sample.by = NULL
) {
  if (
    inherits(x, "Seurat") ||
      methods::is(x, "SummarizedExperiment") ||
      inherits(x, "GRNResult") ||
      (task == "ccc" &&
        is.list(x) &&
        !is.data.frame(x) &&
        is.data.frame(x[["long_table"]]))
  ) {
    return(benchmark_stored_prediction(
      x,
      task,
      method,
      tool_name,
      assay,
      sample.by
    ))
  }
  if (!is.null(tool_name) || !is.null(assay)) {
    stop("Storage selectors require a native stored result.", call. = FALSE)
  }
  benchmark_check_complete(x)
  value <- switch(
    task,
    annotation = {
      if (is.atomic(x) && is.null(dim(x))) {
        list(cells = names(x), prediction = as.character(x))
      } else {
        if (!is.list(x) || is.null(x[["prediction"]])) {
          stop("Expected named labels or a prediction table.", call. = FALSE)
        }
        types <- unique(x[["score_type"]])
        if (length(types) > 1L) {
          stop(
            "One annotation method cannot mix different score types.",
            call. = FALSE
          )
        }
        list(
          cells = x[["cell_id"]] %||%
            x[["cells"]] %||%
            names(x[["prediction"]]),
          prediction = x[["prediction"]],
          assigned = x[["assigned"]],
          score = x[["score"]],
          score_type = if (length(types)) {
            types
          } else if (!is.null(x[["score"]])) {
            "score"
          } else {
            "none"
          },
          reference_classes = x[["reference_classes"]],
          probabilities = x[["probabilities"]]
        )
      }
    },
    spatial_domain = if (is.data.frame(x)) {
      stats::setNames(x$prediction, x$spot_id)
    } else {
      x
    },
    grn = {
      if (!is.data.frame(x)) {
        stop("Supply a GRNResult or an untruncated edge table.", call. = FALSE)
      }
      list(
        edges = x,
        native_directed = attr(x, "directed", exact = TRUE) %||% NA
      )
    },
    ccc = {
      if (!is.data.frame(x)) {
        stop("Supply a complete interaction table.", call. = FALSE)
      }
      x
    },
    deconvolution = as.matrix(x),
    metabolism = if (
      is.list(x) && !is.data.frame(x) && !is.null(x[["pathway_ids"]])
    ) {
      benchmark_metabolism_output(x)
    } else {
      x
    },
    x
  )
  list(
    value = value,
    method = method %||% "Prediction",
    status = "success",
    function_name = "external",
    fit_time_s = attr(x, "fit_time_s", exact = TRUE) %||% NA_real_,
    parameters = list()
  )
}

benchmark_evaluation_truth <- function(object, gold_standard, spatial = FALSE) {
  if (inherits(object, "Seurat")) {
    return(benchmark_resolve_truth(
      object,
      gold_standard,
      min_classes = if (spatial) 2L else 1L
    ))
  }
  ids <- names(gold_standard)
  if (
    !is.atomic(gold_standard) ||
      !is.null(dim(gold_standard)) ||
      !length(ids) ||
      anyNA(ids) ||
      any(!nzchar(ids)) ||
      anyDuplicated(ids)
  ) {
    stop("Supply truth labels with unique non-empty unit names.", call. = FALSE)
  }
  labels <- stats::setNames(as.character(gold_standard), ids)
  labels[!nzchar(trimws(labels))] <- NA_character_
  list(labels = labels, source = list(type = "vector", column = NA_character_))
}

benchmark_evaluate_spatial <- function(
  fits,
  truth,
  context,
  object = NULL,
  skip_failed = FALSE,
  metrics = c("ARI", "NMI"),
  n_clusters = NULL,
  k_mode = NULL,
  spatial = NULL,
  replicates = NULL
) {
  geometry <- context$geometry %||%
    benchmark_spatial_geometry(spatial, names(truth$labels), object)
  if (is.null(object)) {
    object <- matrix(
      numeric(),
      nrow = 0,
      ncol = length(truth$labels),
      dimnames = list(NULL, names(truth$labels))
    )
  }
  methods <- names(fits)
  runs <- lapply(methods, function(method) {
    fit <- fits[[method]]
    defaults <- list(
      runtime_s = fit$fit_time_s %||% NA_real_,
      fit_time_s = NA_real_,
      wall_time_s = NA_real_,
      baseline_memory_mb = NA_real_,
      peak_memory_mb = NA_real_,
      memory_delta_mb = NA_real_,
      memory_method = "unknown",
      poll_interval = NA_real_,
      started_at = NA_character_,
      finished_at = NA_character_,
      cluster_colname = NA_character_,
      seed_source = "unknown",
      effective_seed = NA_integer_,
      requested_seed = NA_integer_,
      backend_versions = character(),
      parameters = list(),
      error = ""
    )
    n_truth <- length(unique(truth$labels[!is.na(truth$labels)]))
    if (!is.null(n_clusters)) {
      benchmark_assert_number(
        n_clusters,
        "n_clusters",
        lower = 1,
        integer = TRUE
      )
    }
    known <- !is.null(fit$k_mode) && !identical(fit$k_mode, "unknown")
    mode <- if (!is.null(k_mode)) {
      match.arg(k_mode, c("known_k", "fixed_k", "inferred_k"))
    } else if (known) {
      fit$k_mode
    } else if (!is.null(n_clusters)) {
      "fixed_k"
    } else {
      "unknown"
    }
    if (known && !identical(fit$k_mode, mode)) {
      stop("Conflicting cluster count provenance.", call. = FALSE)
    }
    if (mode == "inferred_k" && !is.null(n_clusters)) {
      stop(
        "An inferred cluster count cannot have a supplied n_clusters.",
        call. = FALSE
      )
    }
    if (
      !is.null(n_clusters) &&
        isTRUE(is.finite(fit$k_supplied)) &&
        n_clusters != fit$k_supplied
    ) {
      stop(
        "Cannot change the cluster count provided at fitting.",
        call. = FALSE
      )
    }
    if (
      !known &&
        mode == "known_k" &&
        !is.null(n_clusters) &&
        n_clusters != n_truth
    ) {
      stop("Known K must equal the number of truth classes.", call. = FALSE)
    }
    if (!known && mode == "fixed_k" && is.null(n_clusters)) {
      stop("Specify n_clusters for fixed_k predictions.", call. = FALSE)
    }
    fit$k_mode <- mode
    if (!known) {
      fit$k_supplied <- n_clusters %||%
        if (mode == "known_k") n_truth else NA_integer_
    }
    fit$prediction <- fit$value
    c(fit, defaults[setdiff(names(defaults), names(fit))])
  })
  names(runs) <- methods
  result <- benchmark_build_result(
    object,
    truth,
    methods,
    runs,
    benchmark_resolve_metrics(metrics),
    n_clusters %||% NA_integer_,
    FALSE,
    FALSE,
    NA_integer_,
    NA_real_,
    NA_real_,
    "in_process",
    geometry,
    replicates
  )
  if (!skip_failed && any(result$runs$evaluation_status == "failed")) {
    stop(
      result$runs$error[which(result$runs$evaluation_status == "failed")[[1L]]],
      call. = FALSE
    )
  }
  benchmark_spatial_retention(result, context$retain_predictions)
}

benchmark_integrated_input <- function(
  fits,
  object,
  batch,
  celltype,
  metadata,
  representation,
  skip_failed
) {
  ids <- if (inherits(object, "Seurat")) {
    colnames(object)
  } else {
    rownames(object) %||%
      rownames(metadata) %||%
      names(batch) %||%
      names(celltype)
  }
  extract <- function(method) {
    value <- fits[[method]]$value
    if (
      is.list(value) &&
        !is.data.frame(value) &&
        (!is.null(value$reductions) || !is.null(value$graphs))
    ) {
      return(value)
    }
    type <- representation
    if (is.list(value) && !is.data.frame(value)) {
      choices <- intersect(c("embedding", "graph", "feature"), names(value))
      if (length(choices) != 1L) {
        stop(
          "Specify one integration representation for each method.",
          call. = FALSE
        )
      }
      type <- choices[[1L]]
      value <- value[[type]]
    }
    if (
      length(dim(value)) != 2L ||
        is.null(rownames(value)) ||
        anyNA(rownames(value)) ||
        anyDuplicated(rownames(value)) ||
        any(!nzchar(rownames(value)))
    ) {
      stop(
        "An integration representation requires unique cell names on its rows.",
        call. = FALSE
      )
    }
    if (any(!is.finite(matrix_values(value)))) {
      stop("Non-finite integration representation.", call. = FALSE)
    }
    extracted <- list(
      latent = NA_character_,
      graph = NA_character_,
      cluster_col = NA_character_,
      umap = NA_character_,
      reductions = list(),
      graphs = list(),
      representation_type = type
    )
    key <- paste0("Evaluated", match(method, names(fits)))
    if (type == "graph") {
      if (
        ncol(value) != nrow(value) ||
          anyDuplicated(colnames(value)) ||
          !setequal(rownames(value), colnames(value)) ||
          any(matrix_values(value) < 0)
      ) {
        stop(
          "Expected a non-negative square graph with matching cell identifiers.",
          call. = FALSE
        )
      }
      extracted$graph <- key
      extracted$graphs[[key]] <- SeuratObject::as.Graph(Matrix::Matrix(
        value[, rownames(value), drop = FALSE],
        sparse = TRUE
      ))
    } else {
      value <- as.matrix(value)
      if (type == "feature") {
        extracted$features <- value
        value <- stats::prcomp(
          value,
          rank. = min(nrow(value) - 1L, ncol(value), 50L)
        )$x
      }
      extracted$latent <- key
      colnames(value) <- paste0(key, "_", seq_len(ncol(value)))
      extracted$reductions[[key]] <- SeuratObject::CreateDimReducObject(
        embeddings = value,
        key = paste0(key, "_"),
        assay = if (inherits(object, "Seurat")) {
          SeuratObject::DefaultAssay(object)
        } else {
          "Representation"
        }
      )
    }
    extracted
  }
  for (method in names(fits)) {
    if (!is.null(fits[[method]]$evaluation_error)) {
      next
    }
    value <- tryCatch(
      {
        x <- extract(method)
        is_graph <- is.null(x$latent) || is.na(x$latent)
        values <- if (is_graph) {
          x$graphs[[x$graph]]
        } else {
          SeuratObject::Embeddings(x$reductions[[x$latent]])
        }
        cells <- rownames(values)
        if (
          !length(cells) ||
            anyDuplicated(cells) ||
            (!is.null(ids) && !all(cells %in% ids))
        ) {
          stop("Inconsistent integration cell identities.", call. = FALSE)
        }
        ids <- ids %||% cells
        if (!setequal(ids, cells)) {
          stop("Inconsistent integration cell identities.", call. = FALSE)
        }
        if (is.null(object)) {
          object <- data.frame(row.names = ids)
        }
        x
      },
      error = identity
    )
    if (inherits(value, "error")) {
      if (!skip_failed) {
        stop(value)
      }
      fits[[method]]$evaluation_error <- conditionMessage(value)
      fits[[method]]$value <- NULL
    } else {
      fits[[method]]$value <- value
    }
  }
  if (is.null(object)) {
    object <- data.frame(row.names = ids)
  }
  if (!is.null(metadata)) {
    metadata <- as.data.frame(metadata)
    if (
      anyDuplicated(rownames(metadata)) || !all(ids %in% rownames(metadata))
    ) {
      stop("Metadata must match all cells.", call. = FALSE)
    }
    for (key in names(metadata)) {
      object[[key]] <- metadata[ids, key]
    }
  }
  columns <- if (inherits(object, "Seurat")) {
    names(object[[]])
  } else {
    names(object)
  }
  for (name in c("batch", "celltype")) {
    selector <- if (name == "batch") batch else celltype
    if (is.null(selector) && name == "celltype") {
      next
    }
    if (
      is.character(selector) && length(selector) == 1L && selector %in% columns
    ) {
      next
    }
    if (
      is.null(names(selector)) ||
        anyDuplicated(names(selector)) ||
        !setequal(ids, names(selector))
    ) {
      stop(
        "Supply ",
        name,
        " as a metadata column or a named per-cell vector.",
        call. = FALSE
      )
    }
    column <- make.unique(c(columns, name))[[length(columns) + 1L]]
    object[[column]] <- selector[ids]
    columns <- c(columns, column)
    if (name == "batch") batch <- column else celltype <- column
  }
  list(fits = fits, object = object, batch = batch, celltype = celltype)
}

#' @title Score fitted predictions without running the analysis again
#'
#' @md
#' @description
#' Evaluate a stored result, a named list of independent predictions, or a
#' previous benchmark with retained predictions. A method is never fitted by
#' this function. Original fit times remain unknown when the input lacks timing
#' information. Evaluation times refer to the current call.
#'
#' @param object A fitted object, a benchmark result, collection, tuning record, prediction table or
#'   matrix, a named vector of labels, or a named list with one result per method.
#' @param task Benchmark task. Inferred for typed results when unambiguous.
#' @param gold_standard Evaluation labels, a composition matrix, an edge table,
#'   or another task-specific reference. Named labels are aligned by identifier.
#' @param ... Task-specific scoring options such as `top_k`, `directed`,
#'   `candidate_edges`, `rare_threshold`, `thresh`, `batch`, or `celltype`.
#' @param methods A method name or names to select from the input. Exact names
#'   take precedence. An alias must identify a single available method.
#' @param tool_name,assay Exact selectors for a stored native result.
#' @param retain_predictions Keep the complete predictions to allow rescoring.
#'   Retain the scoring reference with the predictions, including the
#'   original composition scale, evidence for regulatory layers and
#'   coordinates for genomic tasks. Supply a new `gold_standard` to replace it.
#' @param skip_failed Record individual evaluation failures instead of stopping.
#' @param verbose Show evaluation messages.
#' @return A validated `benchmark_result`. A collection or tuning input returns
#'   the same type. Collection replay warns and omits jobs without any selected methods. Tuning replay
#'   evaluates the saved test fits without changing the validation search.
#'   To replace scoring inputs, select individual results first.
#' @seealso [RunBenchmark()], [GetResult()], [benchmark_collection]
#' @export
#' @examples
#' truth <- c(cell1 = "A", cell2 = "B", cell3 = "A")
#' EvaluateBenchmark(list(example = truth), "annotation", truth)
EvaluateBenchmark <- function(
  object,
  task = NULL,
  gold_standard = NULL,
  ...,
  methods = NULL,
  tool_name = NULL,
  assay = NULL,
  retain_predictions = TRUE,
  skip_failed = FALSE,
  verbose = FALSE
) {
  dots <- list(...)
  validate_method_arguments(dots)
  validate_scalar_flag(skip_failed, "skip_failed")
  validate_scalar_flag(verbose, "verbose")
  validate_scalar_flag(retain_predictions, "retain_predictions")
  start <- proc.time()[["elapsed"]]
  if (inherits(object, c("benchmark_collection", "benchmark_tuning"))) {
    if (
      !is.null(task) && !identical(benchmark_normalize_task(task), object$task)
    ) {
      stop("Task conflicts with the saved evaluation.", call. = FALSE)
    }
    if (
      !is.null(tool_name) ||
        !is.null(assay) ||
        !is.null(gold_standard) ||
        length(dots)
    ) {
      stop(
        "Change evaluation inputs on individual results only.",
        call. = FALSE
      )
    }
    replay <- function(x, selected = methods) {
      EvaluateBenchmark(
        x,
        methods = selected,
        retain_predictions = retain_predictions,
        skip_failed = skip_failed,
        verbose = verbose
      )
    }
    if (inherits(object, "benchmark_collection")) {
      object <- benchmark_checked_collection(object)
      if (!length(object$results)) {
        stop("No saved predictions to evaluate.", call. = FALSE)
      }
      design <- object$design
      results <- object$results
      if (is.null(methods)) {
        results <- lapply(results, replay)
      } else {
        available <- unique(object$runs$method)
        selected <- benchmark_selected_names(methods, available, object$task)
        benchmark_table_selection(available, selected, "methods")
        if (anyDuplicated(selected)) {
          stop(
            "Supply distinct method names after resolving aliases.",
            call. = FALSE
          )
        }
        choices <- lapply(results, function(x) {
          intersect(selected, x$runs$method)
        })
        keep <- lengths(choices) > 0L
        if (!all(keep)) {
          warning(
            "Omitting ",
            sum(!keep),
            " result(s) without selected methods.",
            call. = FALSE
          )
        }
        results <- Map(replay, results[keep], choices[keep])
        design <- design[keep, , drop = FALSE]
        rownames(design) <- NULL
      }
      design$result_hash <- vapply(results, benchmark_result_hash, character(1))
      rules <- benchmark_comparison_groups(results, design, "error")$rules[[1L]]
      out <- benchmark_assemble_collection(
        results,
        design,
        object$stats_config,
        rules
      )
      if (
        length(results) == length(object$results) &&
          !is.null(object$provenance$source)
      ) {
        out$provenance$source <- object$provenance$source
        out$resampling_hash <- benchmark_fold_hash(out)
      }
      return(out)
    }
    benchmark_validate_tuning(object)
    if (!is.null(methods)) {
      stop("A tuning result already selects one method.", call. = FALSE)
    }
    single <- length(object$validation_split) == 1L
    tests <- if (single) list(object$test_results) else object$test_results
    rows <- object$test_summary
    for (i in seq_along(tests)) {
      for (arm in names(tests[[i]])) {
        fit <- tests[[i]][[arm]]
        if (is.null(fit) || !all(fit$runs$evaluation_status == "success")) {
          next
        }
        z <- replay(fit)
        idx <- which(
          rows$outer == unique(rows$outer)[i] & rows$parameter_set == arm
        )
        if (length(idx) != 1L) {
          stop("Invalid tuning test design.", call. = FALSE)
        }
        score <- benchmark_objective(z, object$metric, list())
        for (key in c("value", "utility", "direction", "target")) {
          rows[[key]][idx] <- score[[key]]
        }
        rows$metrics[[idx]] <- z$metrics
        tests[[i]][[arm]] <- z
      }
    }
    object$test_summary <- rows
    object$test_results <- if (single) tests[[1L]] else tests
    object$provenance$record_hash <- benchmark_tuning_hash(object)
    return(object)
  }
  previous <- if (inherits(object, "benchmark_result")) object
  held <- benchmark_saved_resampling(previous)
  scored <- previous$provenance$resampling$scored_units
  dataset <- benchmark_saved_dataset(previous)
  if (!is.null(dataset)) {
    replaced <- !is.null(gold_standard) &&
      !identical(benchmark_solution(gold_standard), dataset$metadata$solution)
    if (replaced || length(dots)) {
      dataset$metadata$public_comparison <- FALSE
      dataset$metadata$replaced_evidence <- TRUE
    }
    if (replaced) {
      dataset$metadata$solution <- benchmark_solution(gold_standard)
      dataset$proof$gold_standard <- NULL
    }
    if (
      !previous$task %in% c("annotation", "spatial_domain") ||
        is.null(previous$artifacts$evaluation_labels)
    ) {
      gold_standard <- gold_standard %||% dataset$proof$gold_standard
    }
  }
  native <- inherits(object, "Seurat") ||
    methods::is(object, "SummarizedExperiment")
  if (
    !is.null(methods) &&
      (!is.character(methods) ||
        !length(methods) ||
        anyNA(methods) ||
        any(!nzchar(trimws(methods))) ||
        anyDuplicated(methods))
  ) {
    stop("Supply distinct non-empty method names.", call. = FALSE)
  }
  if (is.null(task)) {
    task <- if (!is.null(previous)) {
      previous$task
    } else if (inherits(object, "GRNResult")) {
      "grn"
    } else if (native) {
      resolve_stored_result(
        object,
        method = methods,
        tool_name = tool_name,
        assay = assay
      )$task[[1L]]
    } else if (is.list(object) && !is.data.frame(object)) {
      object[["task"]] %||% if (is.data.frame(object[["long_table"]])) "ccc"
    }
  }
  if (is.null(task)) {
    stop("Specify task for untyped predictions.", call. = FALSE)
  }
  task <- benchmark_normalize_task(task)
  source <- if (native) object else previous[["object"]]
  saved_truth <- NULL
  restored <- FALSE
  if (!is.null(previous)) {
    if (!is.null(tool_name) || !is.null(assay)) {
      stop("Select methods directly on a benchmark result.", call. = FALSE)
    }
    fits <- benchmark_replay_fits(
      previous,
      methods,
      task,
      skip_failed,
      is.null(gold_standard)
    )
    reference_hash <- previous$provenance$evaluation_policy$evaluation_reference_hash
    if (is.null(gold_standard) && !is.null(reference_hash)) {
      gold_standard <- previous$artifacts$evaluation_reference
      if (
        is.null(gold_standard) ||
          !identical(rlang::hash(gold_standard), reference_hash)
      ) {
        stop(
          "The retained evaluation reference is missing or changed. Supply gold_standard.",
          call. = FALSE
        )
      }
      restored <- TRUE
    }
    if (task %in% c("cnv", "atac", "multiome")) {
      genome <- previous$parameters$genome
      if (
        !is.null(genome) &&
          !is.null(dots$genome) &&
          benchmark_genome(genome) != benchmark_genome(dots$genome)
      ) {
        stop("Cannot change the recorded genome.", call. = FALSE)
      }
      if (
        "coordinate_system" %in%
          names(dots) &&
          !identical(
            dots$coordinate_system,
            previous$parameters$coordinate_system
          )
      ) {
        stop("Cannot change the recorded coordinate_system.", call. = FALSE)
      }
    }
    if (
      task %in%
        c("grn", "ccc") &&
        is.null(gold_standard) &&
        !is.null(previous$provenance$solution)
    ) {
      saved <- previous$artifacts$evaluation_reference
      if (
        is.null(saved) ||
          !identical(benchmark_solution(saved), previous$provenance$solution)
      ) {
        stop(
          "The retained edge reference is missing or changed. Supply gold_standard.",
          call. = FALSE
        )
      }
      gold_standard <- saved
    }
    selector <- if (is.list(previous$artifacts$gold_standard)) {
      previous$artifacts$gold_standard$column
    }
    if (
      task %in%
        c("annotation", "spatial_domain") &&
        (is.null(gold_standard) ||
          (is.null(source) &&
            is.character(selector) &&
            !anyNA(selector) &&
            identical(gold_standard, selector)))
    ) {
      saved_truth <- previous$artifacts$gold_standard
      gold_standard <- previous$artifacts$evaluation_labels
      if (is.null(gold_standard)) {
        p <- previous$predictions
        if (!nrow(p)) {
          stop(
            "No retained evaluation labels. Supply gold_standard.",
            call. = FALSE
          )
        }
        p <- p[p$method == p$method[[1L]], , drop = FALSE]
        gold_standard <- stats::setNames(
          p$gold_standard,
          p$cell_id %||% p$spot_id
        )
      }
      expected <- previous$provenance$solution$fingerprint
      if (
        !is.null(expected) &&
          !identical(benchmark_solution(gold_standard)$fingerprint, expected)
      ) {
        stop("The retained evaluation labels have changed.", call. = FALSE)
      }
    }
  } else if (native) {
    if (is.null(methods) && is.null(tool_name) && task == "integration") {
      matches <- ListResults(object, task = task)
      if (nrow(matches) > 1L && !anyDuplicated(matches$method)) {
        methods <- matches$method
      }
    }
    selected <- methods %||% list(NULL)
    fits <- lapply(selected, function(m) {
      tryCatch(
        benchmark_stored_prediction(
          object,
          task,
          m,
          tool_name,
          assay,
          dots[["sample.by"]]
        ),
        error = function(e) {
          if (!skip_failed || length(selected) == 1L) {
            stop(e)
          }
          list(
            method = m,
            status = "success",
            function_name = "stored",
            evaluation_error = conditionMessage(e)
          )
        }
      )
    })
    names(fits) <- vapply(fits, function(f) f$method, character(1))
    if (anyDuplicated(names(fits))) {
      stop("Duplicate native methods or aliases.", call. = FALSE)
    }
  } else {
    multi <- benchmark_method_list(object, task)
    if (multi) {
      ids <- names(object)
      if (
        !length(ids) ||
          anyNA(ids) ||
          any(!nzchar(trimws(ids))) ||
          anyDuplicated(ids)
      ) {
        stop("Use a named list with one entry per method.", call. = FALSE)
      }
      selected <- benchmark_selected_names(methods, ids, task) %||% ids
      if (anyDuplicated(selected)) {
        stop(
          "Supply distinct method names after resolving aliases.",
          call. = FALSE
        )
      }
      if (!all(selected %in% ids)) {
        stop("Unknown prediction method.", call. = FALSE)
      }
      fits <- stats::setNames(
        lapply(selected, function(m) {
          x <- object[[m]]
          fit <- tryCatch(
            benchmark_external_fit(
              x,
              task,
              NULL,
              tool_name,
              assay,
              dots[["sample.by"]]
            ),
            error = function(e) {
              if (!skip_failed) {
                stop(e)
              }
              list(
                status = "success",
                function_name = "external",
                evaluation_error = conditionMessage(e)
              )
            }
          )
          fit$method <- m
          fit
        }),
        selected
      )
      native_sources <- selected[vapply(
        selected,
        function(m) {
          inherits(object[[m]], "Seurat") &&
            is.null(fits[[m]]$evaluation_error)
        },
        logical(1)
      )]
      if (length(native_sources)) {
        source <- object[[native_sources[[1L]]]]
      }
      if (length(native_sources) > 1L) {
        fields <- c(
          list(gold_standard = gold_standard),
          dots[intersect(
            names(dots),
            c(
              "sample_map",
              "strata",
              "batch",
              "donor",
              "modality",
              "group.by",
              "reference.by",
              "sample.by"
            )
          )]
        )
        if (is.list(gold_standard) && !is.data.frame(gold_standard)) {
          fields <- c(
            fields,
            gold_standard[intersect(
              names(gold_standard),
              c("batch", "celltype", "labels", "modality", "donor")
            )]
          )
        }
        for (field in fields) {
          if (
            !is.character(field) ||
              length(field) != 1L ||
              !is.null(names(field)) ||
              is.na(field)
          ) {
            next
          }
          has <- vapply(
            object[native_sources],
            function(s) field %in% names(s[[]]),
            logical(1)
          )
          if (!any(has)) {
            next
          }
          if (!all(has)) {
            stop("Missing shared evaluation field: ", field, ".", call. = FALSE)
          }
          ids <- sort(colnames(source), method = "radix")
          for (s in object[native_sources]) {
            if (
              !setequal(colnames(s), ids) ||
                !identical(
                  as.character(s[[]][ids, field]),
                  as.character(source[[]][ids, field])
                )
            ) {
              stop(
                "Conflicting evaluation field across native objects: ",
                field,
                ". Supply an explicit shared reference.",
                call. = FALSE
              )
            }
          }
        }
      }
    } else {
      if (length(methods) > 1L) {
        stop("One prediction requires one method name.", call. = FALSE)
      }
      fit <- benchmark_external_fit(object, task, methods, tool_name, assay)
      fits <- stats::setNames(list(fit), fit$method)
    }
  }
  context <- benchmark_evaluation_context(
    source,
    gold_standard,
    retain_predictions = retain_predictions,
    producer = "EvaluateBenchmark"
  )
  context$original_execution <- previous$provenance$original_execution %||%
    previous$provenance$execution %||%
    "external"
  context$fitted_by <- previous$provenance$fitted_by %||%
    previous$provenance$producer %||%
    unique(vapply(
      fits,
      function(x) x$function_name %||% "external",
      character(1)
    ))
  if (!is.null(previous)) {
    context$withheld <- previous$provenance$withheld
    context$reference <- previous$provenance$reference
    context$input <- previous$provenance$input
    context$dimensions <- previous$provenance$input_dimensions
  }
  evaluate <- function(fun, arguments, defaults = list()) {
    conflict <- intersect(names(dots), names(arguments))
    if (length(conflict)) {
      stop(
        "Reserved evaluation arguments: ",
        paste(conflict, collapse = ", "),
        call. = FALSE
      )
    }
    args <- c(arguments, dots, defaults[setdiff(names(defaults), names(dots))])
    validate_method_arguments(args, fun)
    do.call(fun, args)
  }
  result <- switch(
    task,
    multiome = {
      context$source_object <- source
      context$mask_source <- previous$provenance$evaluation_policy$identity_source
      context$split <- previous$artifacts$split
      if (
        !identical(
          context$split,
          previous$provenance$evaluation_policy[["split"]]
        )
      ) {
        stop("The retained modality split has changed.", call. = FALSE)
      }
      defaults <- previous$parameters[intersect(
        names(previous$parameters),
        setdiff(
          names(formals(benchmark_evaluate_multiome)),
          c("fits", "gold_standard", "context", "skip_failed")
        )
      )]
      dots <- benchmark_replay_evidence(previous, fits, dots)
      if (is.null(dots$scenario) && is.null(defaults$scenario)) {
        scenarios <- unique(unlist(lapply(fits, function(fit) {
          x <- fit$value
          if (inherits(x, "GRNResult")) {
            "regulatory_network"
          } else if (is.list(x) && !is.data.frame(x)) {
            x[["scenario"]]
          }
        })))
        if (length(scenarios) != 1L) {
          stop(
            "Specify one multiome scenario for external predictions.",
            call. = FALSE
          )
        }
        dots$scenario <- scenarios
      }
      if (!is.null(previous)) {
        if (
          !is.null(dots$scenario) &&
            benchmark_multiome_scenario(dots$scenario) != defaults$scenario
        ) {
          stop(
            "A stored multiome result cannot change scenarios.",
            call. = FALSE
          )
        }
        for (key in c("pairing", "direction", "identity_masked")) {
          if (
            !is.null(dots[[key]]) && !identical(dots[[key]], defaults[[key]])
          ) {
            stop("Cannot change the recorded ", key, ".", call. = FALSE)
          }
        }
        if (
          !is.null(dots$network_layer) &&
            !identical(dots$network_layer, defaults$network_layer)
        ) {
          if (restored) {
            stop(
              "Supply gold_standard for the new network layer.",
              call. = FALSE
            )
          }
          if (
            !all(vapply(
              fits,
              function(fit) {
                inherits(fit$value, "GRNResult") ||
                  (is.list(fit$value) && !is.null(fit$value[["layers"]]))
              },
              logical(1)
            ))
          ) {
            stop("Complete multi-layer results are required.", call. = FALSE)
          }
          if (
            !any(c("candidate_edges", "negative_edges") %in% names(list(...)))
          ) {
            stop("Supply candidates for the new network layer.", call. = FALSE)
          }
          for (key in setdiff(
            names(previous$provenance$evaluation_policy$evidence_hashes),
            names(list(...))
          )) {
            dots[[key]] <- NULL
          }
          defaults$distance_breaks <- NULL
        }
      }
      field <- previous$artifacts$label_field
      if (
        !is.null(previous$artifacts$evaluation_reference) &&
          (is.null(gold_standard) ||
            (!is.null(field) &&
              identical(gold_standard, field) &&
              is.null(source)))
      ) {
        gold_standard <- previous$artifacts$evaluation_reference
        if (
          !identical(
            benchmark_solution(gold_standard)$fingerprint,
            previous$provenance$solution$fingerprint
          )
        ) {
          stop("The retained evaluation reference has changed.", call. = FALSE)
        }
        context$label_field <- field
      }
      if (is.list(gold_standard)) {
        for (key in intersect(
          c("original", "donor", "batch", "modality"),
          names(gold_standard)
        )) {
          defaults[[key]] <- NULL
        }
        if (
          !is.null(gold_standard[["celltype"]]) &&
            identical(defaults$scenario, "matching")
        ) {
          defaults$strata <- NULL
        }
      }
      if (is.null(defaults$genome) && is.null(dots$genome)) {
        builds <- unique(unlist(lapply(fits, function(fit) {
          if (is.list(fit$value) && is.list(fit$value[["receipt"]])) {
            fit$value[["receipt"]][["genome"]]
          }
        })))
        if (length(builds) == 1L) dots$genome <- builds
      }
      evaluate(
        benchmark_evaluate_multiome,
        list(
          fits = fits,
          gold_standard = gold_standard,
          context = context,
          skip_failed = skip_failed
        ),
        defaults
      )
    },
    atac = {
      context$source_object <- source
      defaults <- previous$parameters[intersect(
        names(previous$parameters),
        setdiff(
          names(formals(benchmark_atac_evaluate)),
          c("fits", "gold_standard", "context", "skip_failed")
        )
      )]
      dots <- benchmark_replay_evidence(previous, fits, dots)
      if (is.null(dots$scenario) && is.null(defaults$scenario)) {
        scenarios <- unique(unlist(lapply(fits, function(fit) {
          if (is.list(fit$value)) fit$value[["scenario"]]
        })))
        if (length(scenarios) != 1L) {
          stop(
            "Specify one ATAC scenario for external predictions.",
            call. = FALSE
          )
        }
        dots$scenario <- scenarios
      }
      if (
        !is.null(previous) &&
          !is.null(dots$scenario) &&
          benchmark_atac_scenario(dots$scenario) != defaults$scenario
      ) {
        stop("A stored ATAC result cannot change scenarios.", call. = FALSE)
      }
      if (is.null(dots$genome) && is.null(defaults$genome)) {
        builds <- unique(unlist(lapply(fits, function(fit) {
          if (is.list(fit$value)) {
            fit$value[["genome"]] %||%
              if (is.list(fit$value[["receipt"]])) {
                fit$value[["receipt"]][["genome"]]
              }
          }
        })))
        if (length(builds) == 1L) dots$genome <- builds
      }
      field <- previous$artifacts$label_field
      if (
        !is.null(previous$artifacts$evaluation_labels) &&
          (is.null(gold_standard) ||
            (!is.null(field) &&
              identical(field, gold_standard) &&
              is.null(source)))
      ) {
        gold_standard <- previous$artifacts$evaluation_labels
        if (
          !identical(
            rlang::hash(gold_standard),
            previous$provenance$evaluation_policy$label_hash
          )
        ) {
          stop("The retained evaluation labels have changed.", call. = FALSE)
        }
        context$label_field <- field
      }
      if (is.list(gold_standard)) {
        if (!is.null(gold_standard[["batch"]])) {
          defaults$batch <- NULL
        }
        if (!is.null(gold_standard[["original"]])) defaults$original <- NULL
      }
      evaluate(
        benchmark_atac_evaluate,
        list(
          fits = fits,
          gold_standard = gold_standard,
          context = context,
          skip_failed = skip_failed
        ),
        defaults
      )
    },
    metabolism = {
      new_scenario <- benchmark_metabolism_scenario(
        dots$scenario %||% previous$parameters$scenario %||% "activity"
      )
      if (
        !is.null(held) &&
          !setequal(
            colnames(benchmark_metabolism_matrix(gold_standard, new_scenario)),
            scored
          )
      ) {
        stop("Re-evaluate the original held-out profiles only.", call. = FALSE)
      }
      changed_scenario <- !is.null(previous) &&
        new_scenario != previous$parameters$scenario
      if (changed_scenario && restored) {
        stop(
          "Supply gold_standard for the new metabolic scenario.",
          call. = FALSE
        )
      }
      if (
        changed_scenario &&
          any(vapply(
            fits,
            function(fit) {
              x <- fit$value
              !is.null(x) &&
                (!is.list(x) || is.data.frame(x) || is.null(x[[new_scenario]]))
            },
            logical(1)
          ))
      ) {
        stop(
          "The stored predictions cannot be reinterpreted as another metabolic scenario.",
          call. = FALSE
        )
      }
      defaults <- previous$parameters[intersect(
        names(previous$parameters),
        c(
          "scenario",
          "top_k",
          "sample_map",
          "strata",
          "replicate_pairs",
          "contrasts",
          "feature_map",
          "changed",
          "baseline"
        )
      )]
      if (changed_scenario) {
        defaults <- defaults[intersect(
          names(defaults),
          c(
            "top_k",
            "sample_map",
            "strata",
            "replicate_pairs",
            "contrasts",
            "baseline"
          )
        )]
      }
      if (
        identical(
          previous$provenance$evaluation_policy$changed_source,
          "reference"
        ) ||
          (is.list(gold_standard) && "changed" %in% names(gold_standard))
      ) {
        defaults$changed <- NULL
      }
      if (!is.null(source)) {
        if (!is.null(dots$sample_map)) {
          dots$sample_map <- benchmark_unit_vector(
            dots$sample_map,
            colnames(source),
            "sample_map",
            source
          )
        }
        if (!is.null(dots$strata)) {
          dots$strata <- benchmark_unit_vector(
            dots$strata,
            colnames(benchmark_metabolism_matrix(gold_standard, new_scenario)),
            "strata",
            source
          )
        }
      }
      evaluate(
        benchmark_evaluate_metabolism,
        list(
          fits = fits,
          gold_standard = gold_standard,
          context = context,
          skip_failed = skip_failed
        ),
        defaults
      )
    },
    cnv = {
      context$excluded_reference_cells <- previous$artifacts$excluded_reference_cells
      if (
        !is.null(previous) &&
          !identical(
            rlang::hash(context$excluded_reference_cells),
            previous$provenance$evaluation_policy$excluded_reference_hash
          )
      ) {
        stop("The saved CNV reference selection has changed.", call. = FALSE)
      }
      defaults <- previous$parameters[intersect(
        names(previous$parameters),
        c(
          "genome",
          "coordinate_system",
          "thresholds",
          "positive",
          "class_map",
          "breakpoint_tolerance"
        )
      )]
      truth <- if (restored) {
        gold_standard
      } else {
        benchmark_cnv_truth(
          gold_standard,
          source,
          dots$genome %||% defaults$genome,
          dots$coordinate_system %||% defaults$coordinate_system
        )
      }
      if (!is.null(held)) {
        benchmark_check_cnv_truth(truth, held)
      }
      if (!is.null(dataset)) {
        split <- dataset$proof$split
        benchmark_check_cnv_truth(truth, split$unit_id[split$role == "test"])
        if (
          !setequal(
            context$excluded_reference_cells,
            split$unit_id[split$role == "train"]
          )
        ) {
          stop("CNV training split has changed.", call. = FALSE)
        }
      }
      evaluate(
        benchmark_evaluate_cnv,
        list(
          fits = fits,
          truth = truth,
          context = context,
          skip_failed = skip_failed
        ),
        defaults
      )
    },
    annotation = {
      truth <- benchmark_evaluation_truth(source, gold_standard)
      truth$source <- saved_truth %||% truth$source
      context$solution <- benchmark_solution(truth$labels)
      evaluate(
        benchmark_evaluate_annotation,
        list(
          fits = fits,
          truth = truth,
          context = context,
          skip_failed = skip_failed
        ),
        previous$parameters[intersect(
          names(previous$parameters),
          c(
            "rare_threshold",
            "reference_label",
            "calibration_bins",
            "known_classes"
          )
        )]
      )
    },
    deconvolution = {
      if (
        !is.null(held) &&
          !is.character(gold_standard) &&
          !setequal(rownames(gold_standard), scored)
      ) {
        stop("Re-evaluate the original held-out mixtures only.", call. = FALSE)
      }
      if (is.null(source) && is.null(rownames(gold_standard))) {
        stop("Composition truth must have named rows.", call. = FALSE)
      }
      resolved <- benchmark_resolve_deconv_truth(
        source %||% t(as.matrix(gold_standard)),
        gold_standard,
        dots$truth_scale %||% previous$parameters$truth_scale %||% "auto",
        include_raw = TRUE
      )
      context$evaluation_reference <- resolved$raw
      truth <- resolved$truth
      dots$truth_scale <- NULL
      context$solution <- benchmark_solution(truth)
      evaluate(
        benchmark_evaluate_deconvolution,
        list(
          fits = fits,
          truth = truth,
          context = context,
          skip_failed = skip_failed
        ),
        c(
          list(
            mode = previous$artifacts$mode %||%
              if (inherits(source, "Seurat")) "spatial" else "bulk"
          ),
          previous$parameters[intersect(
            names(previous$parameters),
            c(
              "reference_label",
              "prediction_scale",
              "celltype_map",
              "sample_map",
              "rare_threshold"
            )
          )]
        )
      )
    },
    grn = {
      if (!is.data.frame(gold_standard)) {
        stop("Provide a reference edge table.", call. = FALSE)
      }
      if (
        !"negative_edges" %in% names(dots) &&
          !is.null(previous$artifacts$negative_edges)
      ) {
        dots$negative_edges <- previous$artifacts$negative_edges
      }
      if (
        !"candidate_edges" %in% names(dots) &&
          !is.null(previous$artifacts$candidate_edges)
      ) {
        candidates <- previous$artifacts$candidate_edges
        if (
          !identical(
            rlang::hash(candidates),
            previous$parameters$candidate_hash
          )
        ) {
          stop("Saved GRN candidate space has changed.", call. = FALSE)
        }
        if (
          !is.null(dots$directed) &&
            !identical(dots$directed, previous$parameters$directed) &&
            is.character(candidates)
        ) {
          stop(
            "Supply candidate_edges for a change in edge direction.",
            call. = FALSE
          )
        }
        original <- previous$artifacts$original_candidates
        if (
          !is.null(previous$parameters$original_candidate_hash) &&
            !identical(
              rlang::hash(original),
              previous$parameters$original_candidate_hash
            )
        ) {
          stop("Saved GRN original candidates have changed.", call. = FALSE)
        }
        if (
          identical(
            previous$artifacts$candidate_space_source,
            "verified_labels"
          )
        ) {
          dots$candidate_edges <- original
        } else {
          dots$candidate_edges <- candidates
          if (is.null(dots$negative_edges)) {
            context$candidate_source <- previous$artifacts$candidate_space_source
          }
        }
      }
      dots <- benchmark_replay_evidence(previous, fits, dots)
      benchmark_check_regulator_fold(held, gold_standard, dots)
      evaluate(
        benchmark_evaluate_grn,
        list(
          fits = fits,
          gold_standard = gold_standard,
          context = context,
          skip_failed = skip_failed,
          verbose = verbose
        ),
        previous$parameters[intersect(
          names(previous$parameters),
          c("top_k", "directed")
        )]
      )
    },
    ccc = {
      context$source_object <- source
      dots <- benchmark_replay_evidence(previous, fits, dots)
      defaults <- previous$parameters[intersect(
        names(previous$parameters),
        c(
          "group.by",
          "thresh",
          "granularity",
          "score_threshold",
          "distance_breaks",
          "permutations",
          "permutation_seed",
          "signal_mode"
        )
      )]
      if (!is.null(names(defaults$score_threshold))) {
        cut <- defaults$score_threshold[intersect(
          names(fits),
          names(defaults$score_threshold)
        )]
        defaults$score_threshold <- if (length(cut)) cut
      }
      evaluate(
        benchmark_evaluate_ccc,
        list(
          fits = fits,
          gold_standard = gold_standard,
          context = context,
          skip_failed = skip_failed
        ),
        defaults
      )
    },
    spatial_domain = {
      truth <- benchmark_evaluation_truth(
        source,
        gold_standard,
        spatial = is.null(held)
      )
      truth$source <- saved_truth %||% truth$source
      context$solution <- benchmark_solution(truth$labels)
      if (!"spatial" %in% names(dots)) {
        context$geometry <- benchmark_saved_geometry(
          previous,
          names(truth$labels)
        )
      }
      if (
        !"replicates" %in% names(dots) &&
          !is.null(previous$provenance$evaluation_policy$partition_hash) &&
          !isFALSE(dots$spatial)
      ) {
        if (
          !identical(
            previous$provenance$evaluation_policy$partition_hash,
            rlang::hash(previous$artifacts$partitions)
          )
        ) {
          stop("Saved replicate partitions have changed.", call. = FALSE)
        }
        selected <- intersect(names(previous$artifacts$partitions), names(fits))
        if (length(selected)) {
          dots$replicates <- previous$artifacts$partitions[selected]
        }
      }
      evaluate(
        benchmark_evaluate_spatial,
        list(
          fits = fits,
          truth = truth,
          context = context,
          object = source,
          skip_failed = skip_failed
        ),
        previous$parameters[intersect(names(previous$parameters), "metrics")]
      )
    },
    integration = {
      if (
        !is.null(gold_standard) &&
          !is.null(dots$celltype) &&
          !identical(gold_standard, dots$celltype)
      ) {
        stop(
          "Conflicting integration labels. Supply only one of celltype and gold_standard.",
          call. = FALSE
        )
      }
      for (field in c("original", "trajectory")) {
        if (field %in% names(dots)) {
          next
        }
        key <- if (field == "original") "reference_hash" else "trajectory_hash"
        expected <- previous$provenance$evaluation_policy[[key]]
        saved <- previous$artifacts[[field]]
        if (
          !is.null(expected) &&
            !identical(expected, benchmark_solution(saved)$fingerprint)
        ) {
          stop(
            "Please supply ",
            field,
            " for integration re-evaluation.",
            call. = FALSE
          )
        }
        dots[[field]] <- saved
      }
      input <- benchmark_integrated_input(
        fits,
        source,
        dots$batch %||% previous$artifacts$batch,
        dots$celltype %||% gold_standard %||% previous$artifacts$celltype,
        dots$metadata %||% previous$artifacts$evaluation_data,
        match.arg(
          dots$representation %||% "embedding",
          c("embedding", "graph", "feature")
        ),
        skip_failed
      )
      dots[c("batch", "celltype", "metadata", "representation")] <- NULL
      evaluate(
        benchmark_evaluate_integration,
        list(
          srt = input$object,
          fits = input$fits,
          context = context,
          batch = input$batch,
          celltype = input$celltype,
          skip_failed = skip_failed,
          verbose = verbose
        ),
        previous$parameters[intersect(
          names(previous$parameters),
          c(
            "perplexity",
            "k_graph",
            "bio_weight",
            "batch_weight",
            "hvg_n",
            "trajectory_root"
          )
        )]
      )$result
    },
    stop("Unsupported evaluation task: ", task, ".", call. = FALSE)
  )
  if (!is.null(dataset)) {
    if (!retain_predictions) {
      dataset$proof$gold_standard <- NULL
    }
    result <- benchmark_attach_dataset(result, dataset$metadata, dataset$proof)
  }
  if (!is.null(held)) {
    if (
      task %in%
        c("annotation", "spatial_domain") &&
        !setequal(names(truth$labels), held)
    ) {
      stop("Re-evaluate the original held-out units only.", call. = FALSE)
    }
    if (
      task %in%
        c("atac", "integration", "multiome", "metabolism", "deconvolution")
    ) {
      old <- previous$summary$n_expected[match(
        result$summary$method,
        previous$summary$method
      )]
      if (any(result$summary$n_expected > old, na.rm = TRUE)) {
        stop(
          "Scoring extends beyond the original held-out scope.",
          call. = FALSE
        )
      }
    }
    result$provenance$resampling <- previous$provenance$resampling
    result$provenance$resampling_hash <- previous$provenance$resampling_hash
    result$artifacts$resampling <- previous$artifacts$resampling
  }
  if (!is.null(previous)) {
    for (field in c("parameter_set", "tuning")) {
      result$provenance[[field]] <- previous$provenance[[field]]
    }
  }
  result$provenance$producer <- "EvaluateBenchmark"
  result$provenance$timing_scope <- "rescore_only"
  result$provenance$evaluation_wall_time_s <- unname(
    proc.time()[["elapsed"]] - start
  )
  result$provenance$original_execution <- context$original_execution
  result$provenance$fitted_by <- context$fitted_by
  result$provenance$withheld <- context$withheld
  result$provenance$fit_environment <- previous$provenance$fit_environment %||%
    previous$provenance[intersect(
      names(previous$provenance),
      c(
        "scop_version",
        "r_version",
        "platform",
        "hardware",
        "dependency_versions",
        "threads",
        "timestamp"
      )
    )]
  if (task == "spatial_domain") {
    result$provenance$input <- context$input
    result$provenance$solution <- context$solution
  }
  validate_benchmark_result(result)
}

benchmark_observations <- function(
  values,
  n,
  direction = "higher",
  category = "accuracy",
  comparable = TRUE,
  ranking = TRUE,
  target = NA_real_
) {
  if (
    !is.numeric(values) ||
      is.null(names(values)) ||
      anyDuplicated(names(values)) ||
      any(!nzchar(names(values)))
  ) {
    stop("Metrics require named numeric observations.", call. = FALSE)
  }
  result <- benchmark_measure(
    names(values),
    direction,
    category,
    target,
    comparable,
    ranking
  )
  result$value <- as.numeric(values)
  result$n_evaluated <- as.numeric(n)
  result
}

benchmark_collect_observations <- function(
  task,
  fits,
  scores,
  context,
  policy,
  artifacts,
  parameters = list(),
  predictions = NULL
) {
  all <- dplyr::bind_rows(lapply(scores, function(x) x$observations))
  measures <- if (nrow(all)) {
    unique(all[, setdiff(names(all), c("value", "n_evaluated")), drop = FALSE])
  } else {
    benchmark_measure("coverage", category = "completeness", ranking = FALSE)
  }
  scores <- lapply(scores, function(x) {
    obs <- x$observations
    if (!is.null(obs) && nrow(obs)) {
      if (anyDuplicated(obs$metric)) {
        stop("A dimension was scored more than once.", call. = FALSE)
      }
      x$summary <- stats::setNames(obs$value, obs$metric)
      x$metric_support <- stats::setNames(
        numeric(nrow(measures)),
        measures$metric
      )
      x$metric_support[obs$metric] <- obs$n_evaluated
      if (
        !any(obs$ranking & is.finite(obs$value)) && is.null(x$evaluation_status)
      ) {
        x$evaluation_status <- "unscorable"
        x$reason <- "no_supported_reference_dimension"
      }
    } else if (is.null(x$evaluation_status)) {
      x$evaluation_status <- "unscorable"
      x$reason <- "no_supported_reference_dimension"
    }
    x
  })
  benchmark_collect_scores(
    task,
    fits,
    scores,
    measures,
    context,
    policy,
    artifacts,
    parameters,
    predictions
  )
}

benchmark_binary_ranking <- function(scores, positive) {
  if (
    !is.numeric(scores) ||
      !is.logical(positive) ||
      length(scores) != length(positive)
  ) {
    stop(
      "Binary ranking requires a numeric score and a logical reference per unit.",
      call. = FALSE
    )
  }
  keep <- is.finite(scores) & !is.na(positive)
  y <- positive[keep]
  s <- scores[keep]
  np <- sum(y)
  nn <- sum(!y)
  if (!np || !nn) {
    return(c(AUROC = NA_real_, AUPRC = NA_real_))
  }
  auc <- (sum(rank(s, ties.method = "average")[y]) - np * (np + 1) / 2) /
    (as.numeric(np) * nn)
  idx <- order(-s, method = "radix")
  ends <- cumsum(rle(s[idx])$lengths)
  tp <- cumsum(y[idx])[ends]
  ap <- sum(diff(c(0, tp)) * (tp / ends)) / np
  c(AUROC = auc, AUPRC = ap)
}

benchmark_pair_correlation <- function(x, y, method = "pearson") {
  valid <- is.finite(x) & is.finite(y)
  if (sum(valid) < 2L || stats::sd(x[valid]) == 0 || stats::sd(y[valid]) == 0) {
    return(NA_real_)
  }
  unname(stats::cor(x[valid], y[valid], method = method))
}

benchmark_confusion_rates <- function(tp, predicted, positive) {
  precision <- if (predicted) {
    tp / predicted
  } else if (positive) {
    0
  } else {
    NA_real_
  }
  recall <- if (positive) tp / positive else NA_real_
  f1 <- if (predicted + positive) 2 * tp / (predicted + positive) else NA_real_
  c(precision = precision, recall = recall, F1 = f1)
}
