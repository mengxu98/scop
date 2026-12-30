benchmark_run_spatial_core <- function(
  srt,
  gold_standard,
  methods = NULL,
  method_params = list(),
  n_clusters = NULL,
  metrics = c("ARI", "NMI"),
  keep_objects = FALSE,
  install_missing = FALSE,
  seed = 1,
  timeout = Inf,
  poll_interval = 0.1,
  execution = c("isolated", "in_process"),
  k_mode = NULL,
  spatial = NULL,
  replicates = NULL,
  skip_failed = TRUE,
  verbose = TRUE,
  retain_predictions = TRUE,
  .method_defaults = list()
) {
  execution <- match.arg(execution)
  if (missing(gold_standard)) {
    log_message(
      "{.arg gold_standard} is required for {.val spatial_domain} benchmarking",
      message_type = "error"
    )
  }
  benchmark_validate_input(srt)
  validate_scalar_flag(keep_objects, "keep_objects")
  validate_scalar_flag(retain_predictions, "retain_predictions")
  validate_scalar_flag(skip_failed, "skip_failed")
  validate_scalar_flag(install_missing, "install_missing")
  old_options <- options(scop.benchmark = !install_missing)
  on.exit(options(old_options), add = TRUE)
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  benchmark_assert_number(
    seed,
    "seed",
    lower = 0,
    upper = .Machine$integer.max,
    integer = TRUE
  )
  benchmark_assert_number(timeout, "timeout", lower = 0, allow_infinite = TRUE)
  benchmark_assert_number(
    poll_interval,
    "poll_interval",
    lower = 0,
    strict = TRUE
  )

  truth <- benchmark_resolve_truth(srt, gold_standard, min_classes = 1L)
  geometry <- benchmark_spatial_geometry(spatial, colnames(srt), srt)
  prepared <- benchmark_model_input(
    srt,
    truth$labels,
    truth$source$column,
    task = "spatial_domain"
  )
  n_truth_clusters <- length(unique(truth$labels[!is.na(truth$labels)]))
  if (!is.null(k_mode)) {
    k_mode <- match.arg(k_mode, c("known_k", "fixed_k", "inferred_k"))
  }
  fixed <- !is.null(n_clusters)
  if (!fixed) {
    n_clusters <- n_truth_clusters
  } else {
    benchmark_assert_number(
      n_clusters,
      "n_clusters",
      lower = 2,
      upper = .Machine$integer.max,
      integer = TRUE
    )
    n_clusters <- as.integer(n_clusters)
  }
  metrics <- benchmark_resolve_metrics(metrics)
  methods <- benchmark_resolve_methods(methods)
  method_params <- normalize_method_params(
    method_params,
    methods,
    benchmark_spatial_method,
    defaults = .method_defaults
  )
  modes <- stats::setNames(
    vapply(
      methods,
      function(method) {
        supplied <- any(
          c("q", "n_clusters") %in% names(method_params[[method]])
        )
        if (method == "BANKSY") {
          "inferred_k"
        } else if (fixed || supplied) {
          "fixed_k"
        } else {
          "known_k"
        }
      },
      character(1)
    ),
    methods
  )
  if (n_truth_clusters < 2L && any(modes == "known_k")) {
    stop("Provide a fixed K for a single reference class.", call. = FALSE)
  }
  if (!is.null(k_mode) && any(modes != k_mode)) {
    stop(
      "The requested k_mode conflicts with the selected methods or cluster-count parameters.",
      call. = FALSE
    )
  }
  if (all(modes == "inferred_k")) {
    if (fixed) {
      stop(
        "Selected methods infer the cluster count and cannot use n_clusters.",
        call. = FALSE
      )
    }
    n_clusters <- NA_integer_
  }
  prepared_params <- lapply(methods, function(method) {
    benchmark_complete_method_params(
      method = method,
      params = method_params[[method]] %||% list(),
      n_clusters = n_clusters,
      seed = seed
    )
  })
  names(prepared_params) <- methods
  availability_results <- lapply(methods, benchmark_method_availability_safe)
  names(availability_results) <- methods
  will_execute <- isTRUE(install_missing) |
    vapply(
      availability_results,
      function(availability) identical(availability$status, "available"),
      logical(1)
    )

  work_dir <- NULL
  input_path <- NULL
  package_context <- NULL
  if (any(will_execute) && identical(execution, "isolated")) {
    benchmark_require_runtime()
    work_dir <- tempfile("scop-benchmark-")
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(work_dir, recursive = TRUE, force = TRUE), add = TRUE)
    input_path <- file.path(work_dir, "input.rds")
    saveRDS(prepared$object, input_path, compress = FALSE)
    package_context <- benchmark_package_context()
    package_context$install_missing <- install_missing
  }

  run_results <- vector("list", length(methods))
  names(run_results) <- methods

  for (method in methods) {
    params <- prepared_params[[method]]
    user_mp <- method_params[[method]] %||% list()
    has_user_seed <- "seed" %in%
      names(user_mp) &&
      is.numeric(user_mp$seed) &&
      length(user_mp$seed) == 1L &&
      is.finite(user_mp$seed)
    eff_seed <- if (has_user_seed) {
      as.integer(user_mp$seed)
    } else {
      as.integer(seed)
    }
    seed_src <- if (has_user_seed) "method_params" else "benchmark"
    availability <- availability_results[[method]]
    if (!will_execute[[method]]) {
      unavail <- benchmark_unavailable_result(
        method = method,
        params = params,
        availability = availability,
        poll_interval = poll_interval
      )
      unavail$requested_seed <- as.integer(seed)
      unavail$effective_seed <- eff_seed
      unavail$seed_source <- seed_src
      run_results[[method]] <- unavail
      log_message(
        "Skip {.pkg {method}} because its backend is {.val {availability$status}}",
        message_type = "warning",
        verbose = verbose
      )
      next
    }

    if (identical(execution, "in_process")) {
      log_message(
        "Benchmark {.pkg {method}} in-process",
        message_type = "running",
        verbose = verbose
      )
      started_at <- Sys.time()
      set.seed(eff_seed)
      wall_t0 <- proc.time()[["elapsed"]]
      in_proc <- tryCatch(
        {
          value <- benchmark_saved_method(
            list(method, params, eff_seed, prepared$object),
            c(
              list(status = "success"),
              benchmark_execute_method(
                srt = prepared$object,
                method = method,
                params = params
              )
            )
          )
          list(
            status = "success",
            error = "",
            prediction = value$prediction,
            object = if (isTRUE(keep_objects)) value$object else NULL,
            cluster_colname = value$cluster_colname,
            fit_time_s = value$fit_time_s,
            extraction_time_s = value$extraction_time_s
          )
        },
        error = function(error) {
          fit_err <- attr(error, "fit_time_s")
          ext_err <- attr(error, "extraction_time_s")
          list(
            status = "failed",
            error = conditionMessage(error),
            prediction = NULL,
            object = NULL,
            cluster_colname = benchmark_param_string(
              params,
              "cluster_colname",
              paste0(method, "_cluster")
            ),
            fit_time_s = if (!is.null(fit_err)) {
              as.numeric(fit_err)
            } else {
              unname(proc.time()[["elapsed"]] - wall_t0)
            },
            extraction_time_s = if (!is.null(ext_err)) {
              as.numeric(ext_err)
            } else {
              NA_real_
            }
          )
        }
      )
      in_proc$wall_time_s <- unname(proc.time()[["elapsed"]] - wall_t0)
      in_proc$runtime_s <- in_proc$fit_time_s
      in_proc$baseline_memory_mb <- NA_real_
      in_proc$peak_memory_mb <- NA_real_
      in_proc$memory_delta_mb <- NA_real_
      in_proc$started_at <- started_at
      in_proc$finished_at <- Sys.time()
      in_proc$parameters <- params
      in_proc$requested_seed <- as.integer(seed)
      in_proc$effective_seed <- eff_seed
      in_proc$seed_source <- seed_src
      in_proc$backend_versions <- benchmark_package_versions(
        benchmark_method_package(method)
      )
      in_proc$memory_method <- "none"
      in_proc$poll_interval <- NA_real_
      run_results[[method]] <- in_proc
    } else {
      log_message(
        "Benchmark {.pkg {method}} in an isolated R process",
        message_type = "running",
        verbose = verbose
      )
      run_dir <- file.path(work_dir, make.names(method))
      dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
      iso_res <- benchmark_saved_method(
        list(method, params, eff_seed, prepared$object),
        benchmark_run_isolated(
          input_path = input_path,
          run_dir = run_dir,
          method = method,
          params = params,
          seed = eff_seed,
          keep_object = keep_objects,
          timeout = timeout,
          poll_interval = poll_interval,
          package_context = package_context
        )
      )
      iso_res$requested_seed <- as.integer(seed)
      iso_res$effective_seed <- eff_seed
      iso_res$seed_source <- seed_src
      run_results[[method]] <- iso_res
    }
    run_results[[method]] <- benchmark_classify_backend_failure(
      run_results[[method]]
    )
    if (identical(run_results[[method]]$status, "success")) {
      log_message(
        "Benchmark {.pkg {method}} completed",
        message_type = "success",
        verbose = verbose
      )
    } else {
      log_message(
        "Benchmark {.pkg {method}} ended with {.val {run_results[[method]]$status}}: {.val {run_results[[method]]$error}}",
        message_type = "warning",
        verbose = verbose
      )
    }
  }

  for (method in methods) {
    run_results[[method]]$k_mode <- modes[[method]]
    params <- prepared_params[[method]]
    run_results[[method]]$k_supplied <- params[["q"]] %||%
      params[["n_clusters"]] %||%
      NA_integer_
    if (
      isTRUE(keep_objects) && inherits(run_results[[method]]$object, "Seurat")
    ) {
      key <- params[["tool_name"]] %||% method
      if (
        is.list(run_results[[method]]$object@tools[[key]]) &&
          !is.null(run_results[[method]]$object@tools[[key]])
      ) {
        run_results[[method]]$object@tools[[key]]$provenance$k_mode <- modes[[
          method
        ]]
        run_results[[method]]$object@tools[[
          key
        ]]$provenance$k_supplied <- run_results[[method]]$k_supplied
      }
    }
  }
  result <- benchmark_build_result(
    srt = srt,
    truth = truth,
    methods = methods,
    run_results = run_results,
    geometry = geometry,
    replicates = replicates,
    metrics = metrics,
    n_clusters = n_clusters,
    keep_objects = keep_objects,
    install_missing = install_missing,
    seed = seed,
    timeout = timeout,
    poll_interval = poll_interval,
    execution = execution
  )
  if (!skip_failed && any(result$runs$status != "success")) {
    stop(
      result$runs$error[which(result$runs$status != "success")[1L]],
      call. = FALSE
    )
  }
  result$provenance$withheld <- prepared$removed
  result$provenance$solution <- benchmark_solution(truth$labels)
  result$provenance$input <- benchmark_input_info(srt)
  benchmark_spatial_retention(result, retain_predictions)
}

benchmark_spatial_retention <- function(result, retain_predictions) {
  if (!retain_predictions) {
    result$predictions <- result$predictions[0, , drop = FALSE]
    result$artifacts$table_hash <- rlang::hash(result$predictions)
    result$artifacts$prediction_scope <- "summary"
  }
  result
}


benchmark_method_runner <- function(method) {
  switch(
    method,
    BayesSpace = RunBayesSpace,
    BANKSY = RunBANKSY,
    SmoothClust = RunSmoothClust,
    KMeans = benchmark_kmeans,
    log_message(
      "Unknown benchmark method {.val {method}}",
      message_type = "error"
    )
  )
}

benchmark_method_package <- function(method) {
  switch(
    method,
    BayesSpace = "BayesSpace",
    BANKSY = "Banksy",
    SmoothClust = "smoothclust",
    KMeans = "stats",
    log_message(
      "Unknown benchmark method {.val {method}}",
      message_type = "error"
    )
  )
}

benchmark_spatial_method <- function(x) {
  if (tolower(x) == "kmeans") "KMeans" else spatial_domain_resolve_method(x)
}

benchmark_resolve_methods <- function(methods = NULL) {
  defaults <- eval(formals(RunSpatialDomain)$method, envir = baseenv())
  if (is.null(methods)) {
    return(defaults)
  }
  if (!is.character(methods) || length(methods) == 0L || anyNA(methods)) {
    log_message(
      "{.arg methods} must contain one or more method names",
      message_type = "error"
    )
  }
  unique(vapply(
    methods,
    function(x) {
      tryCatch(benchmark_spatial_method(x), error = function(e) {
        stop(
          "Unknown benchmark methods: ",
          x,
          ". ",
          conditionMessage(e),
          call. = FALSE
        )
      })
    },
    character(1),
    USE.NAMES = FALSE
  ))
}

benchmark_complete_method_params <- function(method, params, n_clusters, seed) {
  if (method == "BayesSpace" && "n_clusters" %in% names(params)) {
    if ("q" %in% names(params)) {
      stop(
        "Supply either n_clusters or q for BayesSpace, not both.",
        call. = FALSE
      )
    }
    names(params)[names(params) == "n_clusters"] <- "q"
  }
  if (method == "BANKSY" && "n_clusters" %in% names(params)) {
    stop("BANKSY uses resolution instead of n_clusters.", call. = FALSE)
  }
  cluster_arg <- switch(
    method,
    BayesSpace = "q",
    BANKSY = NA_character_,
    KMeans = ,
    SmoothClust = "n_clusters",
    log_message(
      "Unknown benchmark method {.val {method}}",
      message_type = "error"
    )
  )
  if (!is.na(cluster_arg) && !cluster_arg %in% names(params)) {
    params[[cluster_arg]] <- as.integer(n_clusters)
  }
  seed_arg <- if (identical(method, "BayesSpace")) NA_character_ else "seed"
  if (identical(method, "BayesSpace") && "seed" %in% names(params)) {
    params$seed <- NULL
  }
  if (!is.na(seed_arg) && !seed_arg %in% names(params)) {
    params[[seed_arg]] <- as.integer(seed)
  }
  if (!"verbose" %in% names(params)) {
    params$verbose <- FALSE
  }
  params
}

benchmark_validate_input <- function(srt) {
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  cells <- colnames(srt)
  if (
    length(cells) < 3L ||
      anyNA(cells) ||
      any(!nzchar(cells)) ||
      anyDuplicated(cells)
  ) {
    log_message(
      "{.arg object} must contain at least three uniquely named spots",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

benchmark_resolve_truth <- function(srt, gold_standard, min_classes = 2L) {
  cells <- colnames(srt)
  source <- NULL
  if (
    is.character(gold_standard) &&
      is.null(names(gold_standard)) &&
      length(gold_standard) == 1L &&
      !is.na(gold_standard) &&
      gold_standard %in% colnames(srt@meta.data)
  ) {
    labels <- srt@meta.data[cells, gold_standard, drop = TRUE]
    source <- list(type = "metadata", column = gold_standard)
  } else {
    if (is.list(gold_standard) || length(gold_standard) == 0L) {
      log_message(
        "{.arg gold_standard} must be a metadata column or named label vector",
        message_type = "error"
      )
    }
    label_names <- names(gold_standard)
    if (
      is.null(label_names) ||
        anyNA(label_names) ||
        any(!nzchar(label_names)) ||
        anyDuplicated(label_names)
    ) {
      log_message(
        "A vector {.arg gold_standard} must have unique non-empty spot names",
        message_type = "error"
      )
    }
    missing <- setdiff(cells, label_names)
    extra <- setdiff(label_names, cells)
    if (length(missing) > 0L || length(extra) > 0L) {
      log_message(
        "{.arg gold_standard} names must exactly match {.arg object} spots; missing {.val {missing}}, extra {.val {extra}}",
        message_type = "error"
      )
    }
    labels <- gold_standard[cells]
    source <- list(type = "vector", column = NA_character_)
  }
  labels <- as.character(labels)
  labels[is.na(labels) | !nzchar(labels)] <- NA_character_
  comparable <- labels[!is.na(labels)]
  if (
    length(comparable) < min_classes || length(unique(comparable)) < min_classes
  ) {
    if (min_classes == 1L) {
      stop("No non-missing reference labels.", call. = FALSE)
    }
    log_message(
      "{.arg gold_standard} must contain at least two non-missing classes",
      message_type = "error"
    )
  }
  list(labels = stats::setNames(labels, cells), source = source)
}

benchmark_resolve_metrics <- function(metrics) {
  allowed <- c(
    ari = "ARI",
    nmi = "NMI",
    purity = "purity",
    matched_accuracy = "matched_accuracy",
    matched_macro_f1 = "matched_macro_f1",
    spot_coverage = "spot_coverage"
  )
  if (!is.character(metrics) || length(metrics) == 0L || anyNA(metrics)) {
    log_message(
      "{.arg metrics} must select ARI, NMI, or purity",
      message_type = "error"
    )
  }
  keys <- tolower(metrics)
  if (any(!keys %in% names(allowed))) {
    log_message(
      "Unsupported {.arg metrics}: {.val {metrics[!keys %in% names(allowed)]}}",
      message_type = "error"
    )
  }
  unique(unname(allowed[keys]))
}


benchmark_assert_number <- function(
  x,
  arg,
  lower = -Inf,
  upper = Inf,
  integer = FALSE,
  strict = FALSE,
  allow_infinite = FALSE
) {
  valid <- is.numeric(x) && length(x) == 1L && !is.na(x)
  if (!allow_infinite) {
    valid <- valid && is.finite(x)
  }
  if (strict) {
    valid <- valid && x > lower
  } else {
    valid <- valid && x >= lower
  }
  valid <- valid && x <= upper
  if (integer) {
    valid <- valid && isTRUE(x == trunc(x))
  }
  if (!valid) {
    log_message("{.arg {arg}} has an invalid value", message_type = "error")
  }
  invisible(TRUE)
}

benchmark_require_runtime <- function() {
  pkgs <- c("callr", "ps")
  installed <- check_r(pkgs, install = FALSE, verbose = FALSE)
  missing <- pkgs[!vapply(installed[pkgs], isTRUE, logical(1))]
  if (length(missing) > 0L) {
    log_message(
      "{.pkg {missing}} {?is/are} required for isolated benchmark execution and memory measurement",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

benchmark_method_availability <- function(method) {
  package <- benchmark_method_package(method)
  installed <- all(vapply(
    check_r(package, install = FALSE, verbose = FALSE),
    isTRUE,
    logical(1)
  ))
  list(
    status = if (installed) "available" else "missing",
    detail = paste0(package, "=", if (installed) "available" else "missing"),
    versions = benchmark_package_versions(package)
  )
}

benchmark_method_availability_safe <- function(method) {
  tryCatch(
    {
      availability <- benchmark_method_availability(method)
      if (
        !is.list(availability) ||
          !is.character(availability$status) ||
          length(availability$status) != 1L ||
          is.na(availability$status) ||
          !nzchar(availability$status) ||
          !is.character(availability$detail) ||
          length(availability$detail) != 1L ||
          is.na(availability$detail)
      ) {
        log_message(
          "backend availability diagnostic returned an invalid result",
          message_type = "error"
        )
      }
      if (is.null(availability$versions)) {
        availability$versions <- character()
      }
      availability
    },
    error = function(error) {
      list(
        status = "diagnostic_error",
        detail = paste(
          "Backend availability check failed:",
          conditionMessage(error)
        ),
        versions = character()
      )
    }
  )
}

benchmark_package_versions <- function(package) {
  version <- tryCatch(
    as.character(utils::packageVersion(package)),
    error = function(e) NA_character_
  )
  if (is.na(version)) {
    return(character())
  }
  stats::setNames(version, package)
}

benchmark_param_string <- function(params, name, default) {
  value <- params[[name]]
  if (
    is.character(value) && length(value) == 1L && !is.na(value) && nzchar(value)
  ) {
    value
  } else {
    default
  }
}

benchmark_unavailable_result <- function(
  method,
  params,
  availability,
  poll_interval
) {
  now <- Sys.time()
  list(
    status = "unavailable",
    error = availability$detail,
    prediction = NULL,
    object = NULL,
    fit_time_s = NA_real_,
    extraction_time_s = NA_real_,
    wall_time_s = NA_real_,
    runtime_s = NA_real_,
    baseline_memory_mb = NA_real_,
    peak_memory_mb = NA_real_,
    memory_delta_mb = NA_real_,
    started_at = now,
    finished_at = now,
    parameters = params,
    cluster_colname = benchmark_param_string(
      params,
      "cluster_colname",
      paste0(method, "_cluster")
    ),
    backend_versions = availability$versions,
    memory_method = "sampled process-tree RSS",
    poll_interval = poll_interval
  )
}

benchmark_package_context <- function() {
  namespace <- asNamespace("scop")
  path <- tryCatch(getNamespaceInfo(namespace, "path"), error = function(e) "")
  is_source <- nzchar(path) &&
    file.exists(file.path(path, "DESCRIPTION")) &&
    file.exists(file.path(path, ".Rbuildignore")) &&
    dir.exists(file.path(path, "R"))
  list(
    source_path = if (is_source) {
      normalizePath(path, winslash = "/", mustWork = TRUE)
    } else {
      NULL
    },
    libpath = .libPaths()
  )
}

benchmark_run_isolated <- function(
  input_path,
  run_dir,
  method,
  params,
  seed,
  keep_object,
  timeout,
  poll_interval,
  package_context,
  child_entry = benchmark_child_entry
) {
  ready_path <- file.path(run_dir, "ready")
  go_path <- file.path(run_dir, "go")
  done_path <- file.path(run_dir, "done")
  result_path <- file.path(run_dir, "result.rds")
  stdout_path <- file.path(run_dir, "stdout.log")
  stderr_path <- file.path(run_dir, "stderr.log")
  started_at <- Sys.time()
  wall_t0 <- proc.time()[["elapsed"]]

  process <- tryCatch(
    callr::r_bg(
      func = child_entry,
      args = c(
        list(
          input_path = input_path,
          result_path = result_path,
          ready_path = ready_path,
          go_path = go_path,
          done_path = done_path,
          method = method,
          params = params,
          seed = seed,
          keep_object = keep_object,
          source_path = package_context$source_path
        ),
        if ("install_missing" %in% names(formals(child_entry))) {
          list(install_missing = isTRUE(package_context$install_missing))
        }
      ),
      libpath = package_context$libpath,
      stdout = stdout_path,
      stderr = stderr_path,
      supervise = TRUE,
      user_profile = FALSE,
      system_profile = FALSE
    ),
    error = function(error) error
  )
  if (inherits(process, "error")) {
    return(benchmark_failed_isolated_result(
      status = "failed",
      error = conditionMessage(process),
      method = method,
      params = params,
      started_at = started_at,
      poll_interval = poll_interval
    ))
  }

  monitor <- benchmark_monitor_child(
    process,
    ready_path,
    go_path,
    done_path,
    result_path,
    stderr_path,
    stdout_path,
    timeout,
    poll_interval
  )
  baseline_bytes <- monitor$baseline
  peak_bytes <- monitor$peak
  if (monitor$status != "success") {
    failure <- benchmark_failed_isolated_result(
      monitor$status,
      monitor$error,
      method,
      params,
      started_at,
      baseline_bytes = baseline_bytes,
      peak_bytes = peak_bytes,
      poll_interval = poll_interval
    )
    failure$reason <- monitor$reason
    failure$startup_time_s <- monitor$startup
    return(failure)
  }
  child <- tryCatch(readRDS(result_path), error = function(error) error)
  if (inherits(child, "error")) {
    return(benchmark_failed_isolated_result(
      status = "failed",
      error = paste(
        "Failed to read isolated benchmark result:",
        conditionMessage(child)
      ),
      method = method,
      params = params,
      started_at = started_at,
      baseline_bytes = baseline_bytes,
      peak_bytes = peak_bytes,
      poll_interval = poll_interval
    ))
  }
  child_error <- benchmark_child_result_error(child)
  if (!is.null(child_error)) {
    return(benchmark_failed_isolated_result(
      status = "failed",
      error = child_error,
      method = method,
      params = params,
      started_at = started_at,
      baseline_bytes = baseline_bytes,
      peak_bytes = peak_bytes,
      poll_interval = poll_interval
    ))
  }
  mb <- 1024^2
  child$status <- if (isTRUE(child$ok)) "success" else "failed"
  child$ok <- NULL
  child$fit_time_s <- as.numeric(child$fit_time_s %||% child$runtime_s)
  child$extraction_time_s <- as.numeric(child$extraction_time_s %||% NA_real_)
  child$startup_time_s <- monitor$startup
  child$wall_time_s <- unname(proc.time()[["elapsed"]] - wall_t0)
  child$runtime_s <- child$fit_time_s
  child$baseline_memory_mb <- baseline_bytes / mb
  child$peak_memory_mb <- peak_bytes / mb
  child$memory_delta_mb <- max(0, peak_bytes - baseline_bytes) / mb
  child$started_at <- started_at
  child$finished_at <- Sys.time()
  child$parameters <- params
  child$backend_versions <- benchmark_package_versions(benchmark_method_package(
    method
  ))
  child$memory_method <- "sampled process-tree RSS"
  child$poll_interval <- poll_interval
  child
}

benchmark_child_result_error <- function(child) {
  if (!is.list(child)) {
    return("Isolated benchmark returned a non-list result")
  }
  if (!is.logical(child$ok) || length(child$ok) != 1L || is.na(child$ok)) {
    return("Isolated benchmark result has an invalid success flag")
  }
  if (
    !is.character(child$error) ||
      length(child$error) != 1L ||
      is.na(child$error)
  ) {
    return("Isolated benchmark result has an invalid error field")
  }
  if (
    !is.numeric(child$runtime_s) ||
      length(child$runtime_s) != 1L ||
      is.na(child$runtime_s) ||
      !is.finite(child$runtime_s) ||
      child$runtime_s < 0
  ) {
    return("Isolated benchmark result has an invalid runtime")
  }
  if (
    !is.character(child$cluster_colname) ||
      length(child$cluster_colname) != 1L ||
      is.na(child$cluster_colname) ||
      !nzchar(child$cluster_colname)
  ) {
    return("Isolated benchmark result has an invalid cluster column")
  }
  if (isTRUE(child$ok) && is.null(child$prediction)) {
    return("Isolated benchmark reported success without predictions")
  }
  NULL
}

benchmark_child_entry <- function(
  input_path,
  result_path,
  ready_path,
  go_path,
  done_path,
  method,
  params,
  seed,
  keep_object,
  source_path,
  install_missing = FALSE
) {
  options(scop.benchmark = !install_missing)
  if (!is.null(source_path)) {
    pkgload::load_all(
      source_path,
      quiet = TRUE,
      compile = FALSE,
      helpers = FALSE,
      export_all = FALSE,
      attach_testthat = FALSE
    )
  } else {
    loadNamespace("scop")
  }
  srt <- readRDS(input_path)
  file.create(ready_path)
  go_deadline <- proc.time()[["elapsed"]] +
    getOption("scop_benchmark_go_timeout", 600)
  while (!file.exists(go_path)) {
    if (proc.time()[["elapsed"]] > go_deadline) {
      thisutils::log_message(
        "Timed out waiting for the benchmark start signal",
        message_type = "error"
      )
    }
    Sys.sleep(0.05)
  }
  set.seed(seed)
  start <- proc.time()[["elapsed"]]
  param_string <- get(
    "benchmark_param_string",
    envir = asNamespace("scop"),
    inherits = FALSE
  )
  result <- tryCatch(
    {
      execute <- get(
        "benchmark_execute_method",
        envir = asNamespace("scop"),
        inherits = FALSE
      )
      value <- execute(srt = srt, method = method, params = params)
      list(
        ok = TRUE,
        error = "",
        prediction = value$prediction,
        object = if (isTRUE(keep_object)) value$object else NULL,
        cluster_colname = value$cluster_colname,
        fit_time_s = value$fit_time_s,
        extraction_time_s = value$extraction_time_s
      )
    },
    error = function(error) {
      fit_err <- attr(error, "fit_time_s")
      ext_err <- attr(error, "extraction_time_s")
      list(
        ok = FALSE,
        error = conditionMessage(error),
        prediction = NULL,
        object = NULL,
        cluster_colname = param_string(
          params,
          "cluster_colname",
          paste0(method, "_cluster")
        ),
        fit_time_s = if (!is.null(fit_err)) {
          as.numeric(fit_err)
        } else {
          unname(proc.time()[["elapsed"]] - start)
        },
        extraction_time_s = if (!is.null(ext_err)) {
          as.numeric(ext_err)
        } else {
          NA_real_
        }
      )
    }
  )
  result$runtime_s <- if (is.null(result$fit_time_s)) {
    unname(proc.time()[["elapsed"]] - start)
  } else {
    as.numeric(result$fit_time_s)
  }
  get("benchmark_save_child_result", envir = asNamespace("scop"))(
    result,
    done_path,
    result_path
  )
}

benchmark_execute_method <- function(srt, method, params) {
  function_name <- if (method == "KMeans") {
    "benchmark_kmeans"
  } else {
    paste0("Run", method)
  }
  fun <- benchmark_method_runner(method)
  args <- c(list(object = srt), params)
  fit_t0 <- proc.time()[["elapsed"]]
  output <- do.call(fun, args)
  fit_time_s <- unname(proc.time()[["elapsed"]] - fit_t0)
  ext_t0 <- proc.time()[["elapsed"]]
  fail_extract <- function(msg) {
    cond <- simpleError(msg)
    attr(cond, "fit_time_s") <- fit_time_s
    attr(cond, "extraction_time_s") <- unname(proc.time()[["elapsed"]] - ext_t0)
    stop(cond)
  }
  if (!inherits(output, "Seurat")) {
    fail_extract(paste0(function_name, " did not return a Seurat object"))
  }
  cluster_colname <- benchmark_param_string(
    params,
    "cluster_colname",
    paste0(method, "_cluster")
  )
  if (!cluster_colname %in% colnames(output@meta.data)) {
    fail_extract(paste0(
      function_name,
      " did not create cluster column ",
      cluster_colname
    ))
  }
  cells <- colnames(srt)
  output_cells <- rownames(output@meta.data)
  if (
    length(output_cells) != length(cells) ||
      anyDuplicated(output_cells) ||
      !setequal(cells, output_cells)
  ) {
    fail_extract(paste0(
      function_name,
      " returned a non-identical set of spot identifiers"
    ))
  }
  prediction <- output@meta.data[cells, cluster_colname, drop = TRUE]
  prediction <- stats::setNames(as.character(prediction), cells)
  prediction[is.na(prediction) | !nzchar(prediction)] <- NA_character_
  if (all(is.na(prediction))) {
    fail_extract(paste0(
      function_name,
      " returned no usable cluster assignments"
    ))
  }
  extraction_time_s <- unname(proc.time()[["elapsed"]] - ext_t0)
  list(
    object = output,
    prediction = prediction,
    cluster_colname = cluster_colname,
    fit_time_s = fit_time_s,
    extraction_time_s = extraction_time_s
  )
}

benchmark_process_tree_rss <- function(pid) {
  tryCatch(
    {
      root <- ps::ps_handle(pid)
      children <- ps::ps_children(root, recursive = TRUE)
      current <- as.numeric(ps::ps_memory_info(root)[["rss"]])
      if (!is.finite(current) || current <= 0) {
        return(NA_real_)
      }
      values <- vapply(
        children,
        function(handle) {
          value <- tryCatch(
            as.numeric(ps::ps_memory_info(handle)[["rss"]]),
            error = function(e) NA_real_
          )
          if (is.finite(value) && value > 0) {
            return(value)
          }
          if (
            !ps::ps_is_running(handle) ||
              identical(ps::ps_status(handle), "zombie")
          ) {
            return(0)
          }
          NA_real_
        },
        numeric(1)
      )
      current + sum(values)
    },
    error = function(e) NA_real_
  )
}

benchmark_kill_process_tree <- function(process) {
  pid <- tryCatch(process$get_pid(), error = function(e) NA_integer_)
  has_ps <- !is.na(pid) && requireNamespace("ps", quietly = TRUE)
  check_failed <- FALSE
  descendants <- if (has_ps) {
    tryCatch(
      ps::ps_children(ps::ps_handle(pid), recursive = TRUE),
      error = function(e) {
        check_failed <<- TRUE
        list()
      }
    )
  } else {
    list()
  }
  try(process$kill_tree(), silent = TRUE)
  if (length(descendants) > 0L) {
    for (ch in descendants) {
      try(ps::ps_kill(ch), silent = TRUE)
    }
  }
  try(process$wait(timeout = 5000), silent = TRUE)
  alive <- tryCatch(
    isTRUE(process$is_alive()),
    error = function(e) {
      check_failed <<- TRUE
      TRUE
    }
  )
  if (alive) {
    try(process$kill(), silent = TRUE)
    try(process$wait(timeout = 1000), silent = TRUE)
    alive <- tryCatch(
      isTRUE(process$is_alive()),
      error = function(e) {
        check_failed <<- TRUE
        TRUE
      }
    )
  }
  desc_alive <- FALSE
  if (has_ps && length(descendants) > 0L) {
    deadline <- proc.time()[["elapsed"]] + 1.0
    repeat {
      running <- vapply(
        descendants,
        function(ch) {
          tryCatch(
            isTRUE(ps::ps_is_running(ch)),
            error = function(e) {
              check_failed <<- TRUE
              TRUE
            }
          )
        },
        logical(1)
      )
      desc_alive <- any(running)
      if (!desc_alive || proc.time()[["elapsed"]] >= deadline) {
        break
      }
      for (ch in descendants[running]) {
        try(ps::ps_kill(ch), silent = TRUE)
      }
      Sys.sleep(0.05)
    }
  }
  still_alive <- isTRUE(alive) || isTRUE(desc_alive) || isTRUE(check_failed)
  if (still_alive) {
    log_message(
      "Isolated benchmark worker process tree (PID {.val {pid}}) could not be verified as exited after termination",
      message_type = "warning"
    )
  }
  invisible(!still_alive)
}

benchmark_process_error <- function(stderr_path, stdout_path) {
  lines <- c(
    if (file.exists(stderr_path)) {
      readLines(stderr_path, warn = FALSE)
    } else {
      character()
    },
    if (file.exists(stdout_path)) {
      readLines(stdout_path, warn = FALSE)
    } else {
      character()
    }
  )
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0L) {
    "Isolated R process exited without a result"
  } else {
    utils::tail(lines, 1L)
  }
}

benchmark_failed_isolated_result <- function(
  status,
  error,
  method,
  params,
  started_at,
  baseline_bytes = NA_real_,
  peak_bytes = NA_real_,
  poll_interval
) {
  mb <- 1024^2
  now_time <- Sys.time()
  wall_s <- suppressWarnings(as.numeric(difftime(
    now_time,
    started_at,
    units = "secs"
  )))
  list(
    status = status,
    error = error,
    prediction = NULL,
    object = NULL,
    fit_time_s = NA_real_,
    extraction_time_s = NA_real_,
    wall_time_s = if (is.finite(wall_s) && wall_s >= 0) wall_s else NA_real_,
    runtime_s = NA_real_,
    baseline_memory_mb = baseline_bytes / mb,
    peak_memory_mb = peak_bytes / mb,
    memory_delta_mb = if (is.finite(baseline_bytes) && is.finite(peak_bytes)) {
      max(0, peak_bytes - baseline_bytes) / mb
    } else {
      NA_real_
    },
    started_at = started_at,
    finished_at = now_time,
    parameters = params,
    cluster_colname = benchmark_param_string(
      params,
      "cluster_colname",
      paste0(method, "_cluster")
    ),
    backend_versions = benchmark_package_versions(benchmark_method_package(
      method
    )),
    memory_method = "sampled process-tree RSS",
    poll_interval = poll_interval
  )
}

benchmark_match_domains <- function(prediction, truth) {
  p <- factor(prediction)
  y <- factor(truth)
  counts <- Matrix::sparseMatrix(
    i = as.integer(p),
    j = as.integer(y),
    x = 1,
    dims = c(nlevels(p), nlevels(y))
  )
  pairs <- Matrix::summary(counts)
  f1 <- 2 *
    pairs$x /
    (Matrix::rowSums(counts)[pairs$i] + Matrix::colSums(counts)[pairs$j])
  weights <- Matrix::sparseMatrix(
    i = pairs$i,
    j = pairs$j,
    x = pairs$x * (nlevels(y) + 1) + f1,
    dims = dim(counts)
  )
  graph <- igraph::graph_from_biadjacency_matrix(weights, weighted = TRUE)
  match <- igraph::max_bipartite_match(
    graph,
    eps = 1e-10
  )$matching[seq_len(nlevels(p))] -
    nlevels(p)
  mapped <- levels(y)[match[as.integer(p)]]
  score <- benchmark_compute_annotation_metrics(mapped, truth)
  list(
    accuracy = score$summary[["accuracy"]],
    macro_f1 = score$summary[["macro_f1"]],
    per_class = score$per_class,
    labels = stats::setNames(levels(y)[match], levels(p))
  )
}

benchmark_build_result <- function(
  srt,
  truth,
  methods,
  run_results,
  metrics,
  n_clusters,
  keep_objects,
  install_missing,
  seed,
  timeout,
  poll_interval,
  execution = "isolated",
  geometry = NULL,
  replicates = NULL
) {
  summary_rows <- vector("list", length(run_results))
  if (
    !is.null(replicates) &&
      (is.null(geometry) ||
        !is.list(replicates) ||
        is.null(names(replicates)) ||
        anyDuplicated(names(replicates)) ||
        !all(names(replicates) %in% methods))
  ) {
    stop(
      "Supply spatial coordinates and replicate partitions keyed by selected method.",
      call. = FALSE
    )
  }
  prediction_rows <- matches <- structure_scores <- list()
  n_expected <- sum(!is.na(truth$labels))
  run_rows <- vector("list", length(run_results))
  objects <- list()
  names(summary_rows) <- names(run_results)
  names(run_rows) <- names(run_results)

  for (method in names(run_results)) {
    run <- run_results[[method]]
    execution_status <- run$status
    unscorable <- FALSE
    values <- c(ARI = NA_real_, NMI = NA_real_, purity = NA_real_)
    n_evaluated <- 0L
    n_predicted_clusters <- NA_integer_
    match_info <- list()
    eval_t0 <- proc.time()[["elapsed"]]
    if (identical(run$status, "success")) {
      prediction <- tryCatch(
        if (!is.null(run$evaluation_error)) {
          stop(run$evaluation_error, call. = FALSE)
        } else {
          benchmark_align_prediction(run$prediction, colnames(srt))
        },
        error = function(error) error
      )
      if (inherits(prediction, "error")) {
        run$status <- "failed"
        run$error <- paste(
          "Prediction validation failed:",
          conditionMessage(prediction)
        )
      } else {
        prediction_rows[[method]] <- data.frame(
          spot_id = colnames(srt),
          gold_standard = unname(truth$labels[colnames(srt)]),
          method = method,
          prediction = unname(prediction),
          stringsAsFactors = FALSE
        )
        if (isTRUE(keep_objects)) {
          objects[[method]] <- run$object
        }
        n_predicted_clusters <- length(unique(prediction[!is.na(prediction)]))
        structure_result <- if (!is.null(geometry)) {
          tryCatch(
            benchmark_domain_structure(
              prediction,
              truth$labels,
              geometry,
              replicates[[method]]
            ),
            error = identity
          )
        }
        if (!inherits(structure_result, "error")) {
          structure_scores[[method]] <- structure_result
        }
        keep <- !is.na(truth$labels) & !is.na(prediction)
        n_evaluated <- sum(keep)
        if (inherits(structure_result, "error")) {
          run$status <- "failed"
          run$error <- conditionMessage(structure_result)
          run$reason <- "invalid_spatial_evidence"
          n_predicted_clusters <- NA_integer_
        } else if (n_evaluated < 2L || length(unique(prediction[keep])) < 1L) {
          unscorable <- TRUE
          run$error <- "Too few aligned non-missing predictions for benchmark metrics"
        } else {
          computed <- tryCatch(
            benchmark_compute_metrics(
              prediction = prediction[keep],
              truth = truth$labels[keep]
            ),
            error = function(error) error
          )
          if (inherits(computed, "error")) {
            run$status <- "failed"
            run$error <- paste(
              "Metric computation failed:",
              conditionMessage(computed)
            )
          } else {
            values <- computed
            match_info <- benchmark_match_domains(
              prediction[keep],
              truth$labels[keep]
            )
            matches[[method]] <- match_info
          }
        }
      }
    }
    summary_rows[[method]] <- data.frame(
      method = method,
      workflow = "SpatialDomain",
      ARI = values[["ARI"]],
      NMI = values[["NMI"]],
      purity = values[["purity"]],
      matched_accuracy = match_info$accuracy %||% NA_real_,
      matched_macro_f1 = match_info$macro_f1 %||% NA_real_,
      spot_coverage = if (n_expected && identical(run$status, "success")) {
        n_evaluated / n_expected
      } else {
        NA_real_
      },
      n_expected = n_expected,
      k_mode = run$k_mode %||% "unknown",
      runtime_s = run$runtime_s,
      baseline_memory_mb = run$baseline_memory_mb,
      peak_memory_mb = run$peak_memory_mb,
      memory_delta_mb = run$memory_delta_mb,
      n_evaluated = as.integer(n_evaluated),
      n_clusters = as.integer(n_predicted_clusters),
      status = run$status,
      error = run$error %||% "",
      stringsAsFactors = FALSE
    )
    eff_seed_row <- as.integer(run$effective_seed %||% seed)
    req_seed_row <- as.integer(run$requested_seed %||% seed)
    seed_src_row <- as.character(run$seed_source %||% "benchmark")
    fit_s_row <- as.numeric(run$fit_time_s %||% run$runtime_s)
    ext_s_row <- as.numeric(run$extraction_time_s %||% NA_real_)
    wall_s_row <- as.numeric(
      run$execution_wall_time_s %||% run$wall_time_s %||% run$runtime_s
    )
    eval_s_row <- if (execution_status == "success") {
      unname(proc.time()[["elapsed"]] - eval_t0)
    } else {
      NA_real_
    }
    run_rows[[method]] <- data.frame(
      method = method,
      function_name = if (method == "KMeans") {
        "benchmark_kmeans"
      } else {
        paste0("Run", method)
      },
      backend_id = tolower(method),
      workflow = "SpatialDomain",
      tool_key = benchmark_param_string(run$parameters, "tool_name", method),
      cluster_colname = run$cluster_colname,
      status = run$status,
      error = run$error %||% "",
      seed = eff_seed_row,
      requested_seed = req_seed_row,
      effective_seed = eff_seed_row,
      seed_source = seed_src_row,
      fit_time_s = fit_s_row,
      extraction_time_s = ext_s_row,
      evaluation_time_s = eval_s_row,
      execution_wall_time_s = wall_s_row,
      wall_time_s = wall_s_row + if (is.finite(eval_s_row)) eval_s_row else 0,
      startup_time_s = run$startup_time_s %||% NA_real_,
      output_size_mb = benchmark_measure_size(run$prediction),
      gpu_memory_mb = NA_real_,
      tuning_time_s = NA_real_,
      runtime_s = fit_s_row,
      baseline_memory_mb = run$baseline_memory_mb,
      peak_memory_mb = run$peak_memory_mb,
      memory_delta_mb = run$memory_delta_mb,
      started_at = as.character(run$started_at),
      finished_at = as.character(run$finished_at),
      backend_versions = paste(
        paste(names(run$backend_versions), run$backend_versions, sep = "="),
        collapse = ";"
      ),
      memory_method = run$memory_method,
      poll_interval = run$poll_interval,
      stringsAsFactors = FALSE
    )
    run_rows[[method]]$k_mode <- run$k_mode %||% "unknown"
    run_rows[[method]]$k_supplied <- run$k_supplied %||% NA_integer_
    run_rows[[method]]$execution_status <- execution_status
    run_rows[[method]]$evaluation_status <- if (execution_status != "success") {
      "not_run"
    } else if (unscorable) {
      "unscorable"
    } else if (run$status == "success") {
      "success"
    } else {
      "failed"
    }
    run_rows[[method]]$reason <- if (unscorable) {
      "no_evaluable_units"
    } else {
      run$reason %||% ""
    }
    run_rows[[method]]$backend_seed <- eff_seed_row
    run_rows[[method]]$parameters <- I(list(result_parameters(run$parameters)))
  }

  summary <- do.call(rbind, summary_rows)
  rownames(summary) <- NULL
  predictions <- if (length(prediction_rows) == 0L) {
    data.frame(
      spot_id = character(),
      gold_standard = character(),
      method = character(),
      prediction = character(),
      stringsAsFactors = FALSE
    )
  } else {
    out <- do.call(rbind, prediction_rows)
    rownames(out) <- NULL
    out
  }
  runs <- do.call(rbind, run_rows)
  rownames(runs) <- NULL
  n_truth <- length(unique(truth$labels[!is.na(truth$labels)]))
  runs$k_matches_truth <- ifelse(
    is.na(runs$k_supplied),
    NA,
    runs$k_supplied == n_truth
  )
  groups <- ifelse(
    runs$k_mode == "fixed_k",
    paste0("fixed_k/", runs$k_supplied),
    runs$k_mode
  )
  mismatch <- runs$k_mode == "known_k" & !(runs$k_matches_truth %in% TRUE)
  groups[mismatch] <- "known_k_mismatch"
  rankable <- length(unique(groups)) == 1L && !any(mismatch)
  n_clusters <- if (length(unique(runs$k_supplied)) == 1L) {
    runs$k_supplied[[1L]]
  } else {
    NA_integer_
  }
  metric_specs <- rbind(
    benchmark_measure(c(
      "ARI",
      "NMI",
      "purity",
      "matched_accuracy",
      "matched_macro_f1"
    )),
    benchmark_measure(
      "spot_coverage",
      category = "completeness",
      ranking = FALSE
    ),
    benchmark_measure(
      "n_clusters",
      category = "diagnostic",
      comparable = FALSE,
      ranking = FALSE
    ),
    benchmark_measure(
      c("runtime_s", "peak_memory_mb"),
      "lower",
      "efficiency",
      ranking = FALSE
    )
  )
  if (!is.null(geometry)) {
    extra <- rbind(
      benchmark_measure(
        c("continuity", "same_domain_fraction"),
        category = "continuity",
        ranking = FALSE
      ),
      benchmark_measure(
        "fragmentation",
        "lower",
        "continuity",
        ranking = FALSE
      ),
      benchmark_measure(
        "n_components",
        category = "diagnostic",
        comparable = FALSE,
        ranking = FALSE
      ),
      benchmark_measure(
        "spatial_edge_coverage",
        category = "completeness",
        ranking = FALSE
      ),
      benchmark_measure(
        c(
          "boundary_accuracy",
          "boundary_precision",
          "boundary_recall",
          "boundary_F1"
        ),
        category = "boundary"
      ),
      if (geometry$boundary_tolerance > 0) {
        benchmark_measure(
          c(
            "tolerant_boundary_precision",
            "tolerant_boundary_recall",
            "tolerant_boundary_F1"
          ),
          category = "boundary"
        )
      },
      if (!is.null(geometry$alignment)) {
        benchmark_measure(
          "slice_consistency",
          category = "stability",
          ranking = FALSE
        )
      },
      if (!is.null(replicates)) {
        benchmark_measure(
          "replicate_stability",
          category = "stability",
          ranking = FALSE
        )
      }
    )
    metric_specs <- rbind(metric_specs, extra)
    for (key in extra$metric) {
      summary[[key]] <- vapply(
        summary$method,
        function(m) {
          score <- structure_scores[[m]]$summary
          if (key %in% names(score)) unname(score[[key]]) else NA_real_
        },
        numeric(1),
        USE.NAMES = FALSE
      )
    }
  }
  metric_rows <- lapply(seq_len(nrow(summary)), function(i) {
    support <- ifelse(
      metric_specs$category == "efficiency",
      NA_integer_,
      ifelse(
        metric_specs$metric == "spot_coverage",
        n_expected,
        summary$n_evaluated[[i]]
      )
    )
    if (!is.null(geometry)) {
      extra_counts <- structure_scores[[summary$method[[i]]]]$support
      support[metric_specs$metric %in% extra$metric] <- 0L
      support[match(names(extra_counts), metric_specs$metric)] <- extra_counts
    }
    data.frame(
      method = summary$method[[i]],
      metric = metric_specs$metric,
      value = as.numeric(unlist(
        summary[i, metric_specs$metric, drop = FALSE],
        use.names = FALSE
      )),
      workflow = "SpatialDomain",
      category = metric_specs$category,
      direction = metric_specs$direction,
      target = metric_specs$target,
      comparable = metric_specs$comparable & (!metric_specs$ranking | rankable),
      ranking = metric_specs$ranking & rankable,
      group_ranking = metric_specs$ranking & !mismatch[[i]],
      group_comparable = metric_specs$comparable &
        (!metric_specs$ranking | !mismatch[[i]]),
      comparison_group = groups[[i]],
      n_evaluated = support,
      status = summary$status[[i]],
      stringsAsFactors = FALSE
    )
  })
  metric_table <- do.call(rbind, metric_rows)
  rownames(metric_table) <- NULL

  source_info <- list(
    gold_standard = truth$source,
    cells = colnames(srt),
    n_cells = ncol(srt)
  )
  new_benchmark_result(
    task = "spatial_domain",
    summary = summary,
    metrics = metric_table,
    predictions = predictions,
    artifacts = list(
      domain_matches = matches,
      spatial_graph = geometry,
      partitions = replicates,
      boundaries = benchmark_bind_table(structure_scores, "boundaries"),
      components = benchmark_bind_table(structure_scores, "components"),
      slice_pairs = benchmark_bind_table(structure_scores, "slice_pairs"),
      stability = benchmark_bind_table(structure_scores, "stability"),
      table_hash = rlang::hash(predictions),
      prediction_scope = "aligned_labels",
      evaluation_labels = truth$labels,
      gold_standard = truth$source,
      cells = colnames(srt),
      n_cells = ncol(srt)
    ),
    runs = runs,
    object = NULL,
    provenance = benchmark_collect_provenance(
      producer = "RunBenchmark",
      execution = execution,
      memory_method = if (identical(execution, "isolated")) {
        "sampled process-tree RSS"
      } else {
        "none"
      },
      poll_interval = poll_interval,
      timing_scope = "fit_only",
      input_dimensions = list(
        n_features = nrow(srt),
        n_spots = ncol(srt)
      ),
      evaluation_policy = list(
        metrics = metrics,
        metric_version = "1.0",
        k_mode = stats::setNames(runs$k_mode, runs$method),
        k_supplied = stats::setNames(runs$k_supplied, runs$method),
        matching = "maximum_correct_then_maximum_macro_f1",
        spatial = geometry[intersect(
          names(geometry),
          c("k", "radius", "boundary_tolerance", "unit", "resolution", "hash")
        )],
        partition_hash = if (!is.null(replicates)) rlang::hash(replicates),
        boundary_matching = "shared_edges_or_within_slice_midpoint_distance",
        n_truth_clusters = n_truth,
        comparison_groups = stats::setNames(groups, runs$method),
        n_clusters = n_clusters
      ),
      extra = list(
        backend_id = paste(tolower(methods), collapse = ";")
      )
    ),
    parameters = list(
      methods = methods,
      metrics = metrics,
      n_clusters = n_clusters,
      k_mode = stats::setNames(runs$k_mode, runs$method),
      keep_objects = keep_objects,
      install_missing = install_missing,
      execution = execution,
      seed = seed,
      timeout = timeout,
      poll_interval = poll_interval
    ),
    extra = list(
      method = "Benchmark",
      result_type = "benchmark",
      objects = objects,
      source = source_info
    )
  )
}

benchmark_align_prediction <- function(prediction, cells) {
  if (
    is.null(prediction) ||
      is.list(prediction) ||
      is.matrix(prediction) ||
      is.data.frame(prediction) ||
      length(prediction) == 0L
  ) {
    log_message(
      "predictions must be a named atomic vector",
      message_type = "error"
    )
  }
  ids <- names(prediction)
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    log_message(
      "prediction spot identifiers must be unique and non-empty",
      message_type = "error"
    )
  }
  missing <- setdiff(cells, ids)
  extra <- setdiff(ids, cells)
  if (length(missing) > 0L || length(extra) > 0L) {
    log_message(
      "prediction spot identifiers must exactly match the benchmark input",
      message_type = "error"
    )
  }
  aligned <- as.character(prediction[cells])
  aligned[is.na(aligned) | !nzchar(aligned)] <- NA_character_
  stats::setNames(aligned, cells)
}

benchmark_compute_metrics <- function(prediction, truth) {
  n <- length(truth)
  if (
    n >= 2L &&
      (length(unique(prediction)) %in%
        c(1L, n) ||
        length(unique(truth)) %in% c(1L, n))
  ) {
    scores <- benchmark_sparse_ari_nmi(prediction, truth)
    purity <- sum(vapply(
      split(truth, as.character(prediction)),
      function(x) max(tabulate(match(x, unique(x)))),
      integer(1)
    )) /
      n
    return(c(ARI = scores[["ari"]], NMI = scores[["nmi"]], purity = purity))
  }
  computed <- classification_metrics_compute(
    predicted = prediction,
    truth = truth
  )
  required <- c("ari", "nmi", "purity")
  if (!is.list(computed) && !is.atomic(computed)) {
    log_message(
      "classification metric output must be a named vector or list",
      message_type = "error"
    )
  }
  if (is.null(names(computed)) || !all(required %in% names(computed))) {
    log_message(
      "classification metric output is missing ARI, NMI, or purity",
      message_type = "error"
    )
  }
  values <- vapply(
    required,
    function(metric) {
      value <- computed[[metric]]
      if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
        log_message(
          "classification metric output contains a non-finite scalar",
          message_type = "error"
        )
      }
      as.numeric(value)
    },
    numeric(1)
  )
  if (values[["ari"]] < -1 - 1e-8 || values[["ari"]] > 1 + 1e-8) {
    log_message("ARI is outside [-1, 1]", message_type = "error")
  }
  if (
    any(
      values[c("nmi", "purity")] < -1e-8 | values[c("nmi", "purity")] > 1 + 1e-8
    )
  ) {
    log_message("NMI or purity is outside [0, 1]", message_type = "error")
  }
  c(ARI = values[["ari"]], NMI = values[["nmi"]], purity = values[["purity"]])
}
