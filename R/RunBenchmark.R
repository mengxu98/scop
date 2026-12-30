#' @title Run a unified multi-method benchmark
#'
#' @description
#' Execute a cross-method benchmark for a supported analysis task and return a
#' standardized `benchmark_result` S3 object suitable for [BenchmarkPlot()].
#' Fit methods on a shared input and score their predictions against a common
#' evaluation design. Use [EvaluateBenchmark()] to reuse existing predictions,
#' [TuneBenchmark()] to select parameters on validation data, and
#' `c(first, second)` to pool compatible results. Use [ListMethods()] with
#' `benchmark_only = TRUE` to inspect input constraints.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param object A Seurat object, a SummarizedExperiment for bulk deconvolution,
#'   a prepared input from [PrepareDB()] or a named list of these datasets.
#'   A list runs each dataset separately except when holding out whole datasets.
#' @param task Benchmark task to execute. One of `"spatial_domain"` (alias
#'   `"spatial"`), `"integration"`, `"annotation"`, `"deconvolution"`, `"grn"`,
#'   `"ccc"`, `"cnv"`, `"metabolism"`, `"atac"` or `"multiome"`. A prepared
#'   dataset supplies its own task.
#' @param methods Character vector of methods to benchmark. `NULL` uses the
#'   selected task's default method set.
#' @param keep_object Whether to attach the benchmarked input/updated object to
#'   `result$object`. `NULL` uses the task default (`TRUE` for `"integration"`,
#'   `FALSE` for other tasks). The copy stored inside `object@tools` (or
#'   `S4Vectors::metadata(object)` for `SummarizedExperiment`) always clears
#'   `object = NULL` to prevent circular nesting.
#' @param tool_name Optional storage key used when writing the stripped
#'   `benchmark_result` onto `result$object`.
#' @param execution Execution mode for each benchmarked method: `"auto"`
#'   (default; uses `"isolated"` for `"spatial_domain"` and `"in_process"` for
#'   other tasks), `"in_process"` (fast interactive evaluation), or `"isolated"`
#'   (runs each method in a clean background R subprocess from the identical
#'   immutable input with process-tree peak RSS sampling and `timeout`
#'   enforcement). An explicitly supplied finite `timeout` or `memory_limit_mb`
#'   selects isolation in automatic mode and conflicts with `"in_process"`.
#' @param seed Integer seed or distinct seeds. Each seed is applied before each
#'   method run for reproducibility. Per-method entries inside `method_params`
#'   may override `seed`, in which case `runs$requested_seed`,
#'   `runs$effective_seed`, and `runs$seed_source` record both values explicitly.
#' @param memory_limit_mb Maximum sampled resident size in MiB for the method
#'   process and its descendants, including startup. A finite limit selects
#'   isolated execution in automatic mode. Peaks between polls may be missed.
#' @param timeout Maximum wall time in seconds per method when
#'   `execution = "isolated"`. `Inf` disables timeouts.
#' @param poll_interval Sampling interval in seconds for process-tree RSS
#'   measurement when `execution = "isolated"`.
#' @param save_dir Optional private directory for one checkpoint per dataset,
#'   seed and set of methods. Successful method fits are saved separately
#'   until the group finishes. By default nothing is written.
#' @param resume Reuse verified successful checkpoints in `save_dir`.
#'   Use a trusted directory. Installed R packages and detected Python
#'   distributions in active and configured environments are checked. Disable reuse after local backend changes.
#' @param split Optional split strategy, named list of options, or a previous
#'   assignment table. Resampling returns a `benchmark_collection` with
#'   `split`, `folds`, `results` and per-fold predictions. Strategies include
#'   `random`, `stratified`, `kfold`, `repeated_kfold`, `leave_one_donor_out`,
#'   `leave_one_batch_out`, `leave_one_sample_out`, `leave_one_dataset_out`,
#'   `spatial_block`, `held_out_modality`, `held_out_tf` and `custom`.
#'   Use a list with `strategy`, `group.by`, `strata`, `k`, `repeats`,
#'   `test_fraction`, `block_size` or `buffer` where applicable. An assignment
#'   table has one row per unit and fold, with `unit_id`, `role`, `fold` and
#'   `replicate_id`. Supply `fold` or `replicate_id` in the list to run just
#'   those partitions, retaining the full design's assignments and seeds.
#'   Grouped splits keep whole groups together. Annotation
#'   uses the training reference, multiome prediction hides the target assay
#'   of query cells and unsupervised methods refit within each held-out block.
#'   Prepared annotation datasets use only the reference pool in resampling.
#' @param ... Task-specific arguments forwarded to the underlying benchmark
#'   engine (for example `gold_standard`, `n_clusters`, `method_params`,
#'   `timeout` for `"spatial_domain"`; `batch`, `celltype`, `perplexity` for
#'   `"integration"`; `gold_standard`, `reference`, `reference_label` for
#'   `"annotation"` and `"deconvolution"`; `gold_standard`, `candidate_edges`,
#'   `top_k`, `directed` for `"grn"`; `group.by`, `gold_standard`, `thresh`,
#'   `granularity` and optional `candidate_edges` for `"ccc"`). A CCC candidate
#'   table limits all comparisons to measured interactions at the selected
#'   granularity. Retained predictions still contain off-panel rows.
#'   A nonempty table with no candidates in the measured panel is unscorable.
#'   A table with measured candidates can score zero when none of the
#'   positive predictions match the reference.
#'   When both subunit and complex identifiers are available, matching
#'   uses the complete ligand and receptor complexes. The raw rows are
#'   unchanged. The matching artifact counts missing and duplicated keys at
#'   each resolution. With retained predictions, excluded_rows gives
#'   one-based row indices for filtering, missing keys, duplicates and
#'   interactions outside the selected panel.
#'   LIANA uses its consensus table when present. The cutoff in `thresh`
#'   applies to specificity or aggregate ranks when supplied in place of
#'   probabilities. For untested scores without native selection, provide
#'   `score_threshold` as a scalar or a named value per method.
#'
#' @details
#' For `"cnv"`, specify the positive class and supply genome and coordinate
#' conventions for region or breakpoint evidence. For `"metabolism"`, select a
#' `scenario` appropriate to the reference activity, flux or metabolite data.
#' For `"atac"`, match the scenario, assay, sample design and reference
#' coordinates to the requested peak, matrix, reduction or link measurements.
#' For `"multiome"`, declare pairing, direction and any held-out modalities.
#' Same-nucleus matching requires known pairs. See [EvaluateBenchmark()] for
#' task-specific evaluation inputs and [PrepareDB()] for examples.
#'
#' Check `runs$execution_status` and `runs$evaluation_status` separately.
#' A successful fit may lack comparable evidence. With `retain_predictions = TRUE`,
#' saved predictions and scoring evidence can be large and may contain private
#' identifiers. Use [BenchmarkReport()] to export aggregate results.
#' Explicit method parameters take precedence over common arguments.
#' Both override prepared method presets. KNNPredict records the actual
#' neighborhood size and any explicitly requested size separately.
#' Declared GRN prior edges are excluded from recovery metrics.
#'
#' @return A `benchmark_result` with a task-specific subclass, `summary`,
#'   `metrics`, `runs`, `artifacts` and `provenance`. When `keep_object = TRUE`,
#'   the returned object also carries the stored result. A resampling design
#'   returns a `benchmark_collection` with individual fold results. A dataset list
#'   or multiple seeds also return a collection. Repeated seeds share a dataset.
#'
#' @seealso [BenchmarkPlot()], [benchmark_collection], [GetResult()], [EvaluateBenchmark()]
#' @export
#'
#' @examples
#' study <- PrepareDB(db = "Benchmark", dataset = "panc8_sub", task = "annotation", offline = TRUE)$Benchmark
#' comparison <- RunBenchmark(study, methods = c("Majority", "KNNPredict"),
#'   seed = 42, verbose = FALSE)
#' comparison$summary[, c("method", "accuracy", "coverage")]
#' comparison$runs[, c("method", "execution_status", "evaluation_status")]
#' EvaluateBenchmark(comparison)$summary
#'
#' \dontrun{
#' data(panc8_sub)
#' res <- RunBenchmark(
#'   object = panc8_sub,
#'   task = "integration",
#'   batch = "tech",
#'   celltype = "celltype",
#'   methods = c("Uncorrected", "Harmony"),
#'   nHVF = 500,
#'   linear_reduction_dims = 20,
#'   linear_reduction_dims_use = 1:10,
#'   perplexity = 10
#' )
#' BenchmarkPlot(res, plot_type = c("overview", "box"))
#' srt_bench <- res$object
#' }
RunBenchmark <- function(
  object,
  task = c(
    "spatial_domain",
    "integration",
    "annotation",
    "deconvolution",
    "grn",
    "ccc",
    "cnv",
    "metabolism",
    "atac",
    "multiome"
  ),
  methods = NULL,
  ...,
  keep_object = NULL,
  tool_name = NULL,
  execution = c("auto", "in_process", "isolated"),
  seed = NULL,
  timeout = 3600,
  poll_interval = 0.05,
  verbose = TRUE,
  memory_limit_mb = Inf,
  split = NULL,
  save_dir = NULL,
  resume = TRUE
) {
  check_removed_arguments(...names())
  start <- proc.time()[["elapsed"]]
  dots <- list(...)
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots))))) {
    positions <- which(!nzchar(names(dots) %||% rep("", length(dots))))
    supplied <- names(match.call(expand.dots = FALSE))[-1L]
    available <- setdiff(
      c(
        "keep_object",
        "tool_name",
        "execution",
        "seed",
        "timeout",
        "poll_interval",
        "verbose"
      ),
      supplied
    )
    if (length(positions) > length(available)) {
      stop("Name all task-specific arguments.", call. = FALSE)
    }
    if (is.null(names(dots))) {
      names(dots) <- rep("", length(dots))
    }
    names(dots)[positions] <- available[seq_along(positions)]
    explicit <- mget(
      setdiff(supplied, "..."),
      envir = environment(),
      inherits = FALSE
    )
    return(do.call(RunBenchmark, c(explicit, dots)))
  }
  validate_method_arguments(dots)
  if (".method_defaults" %in% names(dots)) {
    stop("Reserved dataset arguments.", call. = FALSE)
  }
  validate_scalar_flag(resume, "resume")
  if (!is.null(save_dir)) {
    validate_scalar_string(save_dir, "save_dir")
  }
  inputs <- is.list(object) &&
    !is.object(object) &&
    (is.null(split) ||
      benchmark_split_options(split)$strategy != "leave_one_dataset_out")
  if (inputs || length(seed) > 1L || !is.null(save_dir)) {
    objects <- if (inputs) object else list(object)
    if (
      inputs &&
        (!length(objects) ||
          is.null(names(objects)) ||
          anyNA(names(objects)) ||
          any(!nzchar(trimws(names(objects)))) ||
          anyDuplicated(names(objects)) ||
          !all(vapply(
            objects,
            function(x) {
              inherits(x, c("Seurat", "SummarizedExperiment", "benchmark_data"))
            },
            logical(1)
          )))
    ) {
      stop(
        "Supply a named list of Seurat, SummarizedExperiment or prepared datasets with unique non-empty names.",
        call. = FALSE
      )
    }
    if (!is.null(seed) && (!is.numeric(seed) || !is.null(dim(seed)))) {
      stop("Supply a numeric vector of seeds.", call. = FALSE)
    }
    seeds <- if (is.null(seed)) list(NULL) else as.list(seed)
    if (!length(seeds) || anyDuplicated(seed)) {
      stop("Supply distinct seeds.", call. = FALSE)
    }
    if (!is.null(seed)) {
      for (s in seeds) {
        benchmark_assert_number(
          s,
          "seed",
          lower = 0,
          upper = .Machine$integer.max,
          integer = TRUE
        )
      }
    }
    args <- c(
      list(
        methods = methods,
        keep_object = keep_object,
        tool_name = tool_name,
        execution = match.arg(execution),
        poll_interval = poll_interval,
        verbose = verbose,
        memory_limit_mb = memory_limit_mb,
        split = split
      ),
      dots
    )
    if (!missing(task)) {
      args$task <- task
    }
    if (!missing(timeout)) {
      args$timeout <- timeout
    }
    results <- list()
    for (i in seq_along(objects)) {
      args$split <- split
      if (
        inputs && !is.null(split) && !inherits(objects[[i]], "benchmark_data")
      ) {
        args$split <- benchmark_split_options(split)
        args$split$dataset <- names(objects)[i]
      }
      for (s in seeds) {
        args$seed <- s
        run <- function() {
          do.call(RunBenchmark, c(list(object = objects[[i]]), args))
        }
        results[[length(results) + 1L]] <- if (is.null(save_dir)) {
          run()
        } else {
          benchmark_saved_run(objects[[i]], args, save_dir, resume, run)
        }
      }
    }
    if (!inputs && length(results) == 1L) {
      return(results[[1L]])
    }
    if (inputs) {
      names(results) <- rep(names(objects), each = length(seeds))
    }
    return(benchmark_pool(results))
  }
  srt <- object
  if (!is.null(split)) {
    controls <- list(
      keep_object = keep_object,
      tool_name = tool_name,
      execution = match.arg(execution),
      poll_interval = poll_interval,
      verbose = verbose,
      memory_limit_mb = memory_limit_mb
    )
    if (!missing(timeout)) {
      controls$timeout <- timeout
    }
    return(benchmark_cross_validate(
      srt,
      if (!missing(task)) task,
      methods,
      dots,
      split,
      seed,
      controls
    ))
  }
  dataset <- NULL
  if (inherits(srt, "benchmark_data")) {
    prepared <- benchmark_unpack_data(
      srt,
      if (!missing(task)) task,
      methods,
      dots
    )
    dataset <- prepared$evidence
    specified <- length(setdiff(
      names(dots),
      c("skip_failed", "retain_predictions", "cores", "seed")
    )) >
      0L
    task <- prepared$task
    srt <- prepared$object
    methods <- prepared$methods
    dots <- prepared$arguments
    seed <- seed %||% dataset$metadata$seed
  }
  execution <- match.arg(execution)
  if (!is.null(seed)) {
    benchmark_assert_number(
      seed,
      "seed",
      lower = 0,
      upper = .Machine$integer.max,
      integer = TRUE
    )
    seed <- as.integer(seed)
  }
  benchmark_assert_number(timeout, "timeout", lower = 0, allow_infinite = TRUE)
  benchmark_assert_number(
    memory_limit_mb,
    "memory_limit_mb",
    lower = 0,
    strict = TRUE,
    allow_infinite = TRUE
  )
  if (is.finite(memory_limit_mb) || (!missing(timeout) && is.finite(timeout))) {
    if (execution == "in_process") {
      stop(
        "Explicit resource limits require isolated execution.",
        call. = FALSE
      )
    }
    execution <- "isolated"
  }
  old <- options(scop.benchmark.memory_limit_mb = memory_limit_mb)
  on.exit(options(old), add = TRUE)
  benchmark_assert_number(
    poll_interval,
    "poll_interval",
    lower = 0,
    strict = TRUE
  )
  if (
    !inherits(srt, "Seurat") &&
      !methods::is(srt, "SummarizedExperiment")
  ) {
    log_message(
      "{.arg object} must be a {.cls Seurat} or {.cls SummarizedExperiment} object",
      message_type = "error"
    )
  }
  if (
    !missing(task) &&
      (!is.character(task) ||
        length(task) != 1L ||
        is.na(task) ||
        !nzchar(trimws(task)))
  ) {
    log_message(
      "{.arg task} must be a single supported benchmark task name",
      message_type = "error"
    )
  }
  if (
    !is.character(task) ||
      (!missing(task) && length(task) != 1L) ||
      !length(task) ||
      is.na(task[[1L]])
  ) {
    log_message(
      "{.arg task} must be a single supported benchmark task name",
      message_type = "error"
    )
  }
  task_key <- benchmark_normalize_task(task[[1L]])
  if (
    !is.null(methods) &&
      (!is.character(methods) ||
        !length(methods) ||
        anyNA(methods) ||
        any(!nzchar(trimws(methods))))
  ) {
    stop(
      "methods must contain at least one non-empty method name.",
      call. = FALSE
    )
  }
  keep_object <- keep_object %||% identical(task_key, "integration")
  validate_scalar_flag(keep_object, "keep_object")
  tool_name <- tool_name %||%
    switch(
      task_key,
      spatial_domain = "SpatialBenchmark",
      integration = "IntegrationBenchmark",
      annotation = "AnnotationBenchmark",
      deconvolution = "DeconvolutionBenchmark",
      grn = "GRNBenchmark",
      ccc = "CCCBenchmark",
      cnv = "CNVBenchmark",
      atac = "ATACBenchmark",
      paste0(tools::toTitleCase(task_key), "Benchmark")
    )
  validate_scalar_string(tool_name, "tool_name")
  if (keep_object) {
    existing <- if (inherits(srt, "Seurat")) {
      srt@tools[[tool_name]]
    } else {
      S4Vectors::metadata(srt)[[tool_name]]
    }
    if (
      !is.null(existing) &&
        (!inherits(existing, "benchmark_result") ||
          !identical(existing$task, task_key))
    ) {
      stop(
        "The requested tool_name is already used by another result.",
        call. = FALSE
      )
    }
  }
  execution <- benchmark_resolve_execution(
    execution,
    default = if (task_key == "spatial_domain") "isolated" else "in_process"
  )
  args <- c(
    list(
      srt = srt,
      execution = execution,
      seed = seed,
      timeout = timeout,
      poll_interval = poll_interval,
      verbose = verbose
    ),
    if (!is.null(methods)) list(methods = methods),
    dots
  )
  validate_method_arguments(args)
  out <- srt
  res <- switch(
    task_key,
    spatial_domain = {
      args$seed <- seed %||% 1L
      do.call(benchmark_run_spatial_core, args)
    },
    integration = {
      args$tool_name <- tool_name
      args$keep_object <- keep_object
      fit <- do.call(benchmark_run_integration_core, args)
      out <- fit$object
      fit$result
    },
    annotation = do.call(benchmark_run_annotation_core, args),
    deconvolution = {
      names(args)[1L] <- "object"
      do.call(benchmark_run_deconvolution_core, args)
    },
    grn = do.call(benchmark_run_grn_core, args),
    ccc = do.call(benchmark_run_ccc_core, args),
    cnv = do.call(benchmark_run_cnv_core, args),
    metabolism = do.call(benchmark_run_metabolism_core, args),
    atac = do.call(benchmark_run_atac_core, args),
    multiome = do.call(benchmark_run_multiome_core, args),
    stop(
      "Unsupported benchmark task ",
      task_key,
      ". Supported tasks are ",
      paste(
        eval(formals(RunBenchmark)$task, envir = baseenv()),
        collapse = ", "
      ),
      call. = FALSE
    )
  )
  res$provenance$producer <- "RunBenchmark"
  if (!is.null(dataset)) {
    res$provenance$parameter_set <- if (length(dataset$metadata$overrides)) {
      "custom"
    } else if (specified) {
      "specified"
    } else {
      "default"
    }
  }
  res$provenance$wall_time_s <- unname(proc.time()[["elapsed"]] - start)
  res$parameters$memory_limit_mb <- memory_limit_mb
  res$provenance$timeout_s <- if (execution == "isolated") timeout else NA_real_
  if (!is.null(dataset)) {
    res <- benchmark_attach_dataset(res, dataset$metadata, dataset$proof)
  }
  res$artifacts$tool_name <- tool_name
  res["object"] <- list(NULL)
  res <- validate_benchmark_result(res)
  if (keep_object) {
    if (inherits(out, "Seurat")) {
      out@tools[[tool_name]] <- benchmark_strip_object(res)
    } else {
      S4Vectors::metadata(out)[[tool_name]] <- benchmark_strip_object(res)
    }
    res[["object"]] <- out
  }
  res
}
