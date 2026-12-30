make_benchmark_seurat <- function() {
  counts <- Matrix::Matrix(
    matrix(
      seq_len(24),
      nrow = 4,
      dimnames = list(paste0("gene", 1:4), paste0("spot", 1:6))
    ),
    sparse = TRUE
  )
  object <- SeuratObject::CreateSeuratObject(counts = counts)
  object$gold <- c("A", "A", "B", "B", "C", "C")
  object
}

mock_benchmark_runs <- function(code) {
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) {
      list(
        status = "available",
        detail = "available",
        versions = c(mock = "1.0")
      )
    },
    benchmark_package_context = function() {
      list(source_path = NULL, libpath = .libPaths())
    },
    benchmark_run_isolated = function(
      input_path,
      run_dir,
      method,
      params,
      seed,
      keep_object,
      timeout,
      poll_interval,
      package_context
    ) {
      object <- readRDS(input_path)
      expect_false("gold" %in% colnames(object[[]]))
      prediction <- switch(
        method,
        BayesSpace = c("1", "1", "2", "2", "3", "3"),
        BANKSY = c("x", "x", "y", "y", "z", NA_character_),
        SmoothClust = c("1", "2", "1", "2", "1", "2")
      )
      prediction <- stats::setNames(prediction, colnames(object))
      list(
        status = "success",
        error = "",
        prediction = prediction,
        object = if (keep_object) object else NULL,
        runtime_s = switch(method, BayesSpace = 2, BANKSY = 1, SmoothClust = 4),
        baseline_memory_mb = 100,
        peak_memory_mb = switch(
          method,
          BayesSpace = 250,
          BANKSY = 150,
          SmoothClust = 500
        ),
        memory_delta_mb = switch(
          method,
          BayesSpace = 150,
          BANKSY = 50,
          SmoothClust = 400
        ),
        started_at = Sys.time(),
        finished_at = Sys.time(),
        parameters = params,
        cluster_colname = params$cluster_colname %||%
          paste0(method, "_cluster"),
        backend_versions = c(mock = "1.0"),
        memory_method = "sampled process-tree RSS",
        poll_interval = poll_interval
      )
    }
  )
  force(code)
}

skip_without_benchmark_runtime <- function() {
  testthat::skip_if_not_installed("callr")
  testthat::skip_if_not_installed("ps")
}

test_that("benchmark methods resolve by alias and stable defaults", {
  expect_identical(
    benchmark_resolve_methods(),
    c("BayesSpace", "BANKSY", "SmoothClust")
  )
  expect_identical(
    benchmark_resolve_methods(c("runbayesspace", "Banksy", "smoothclust")),
    c("BayesSpace", "BANKSY", "SmoothClust")
  )
  expect_error(
    benchmark_resolve_methods("unknown"),
    "Unknown benchmark methods"
  )
})

test_that("method aliases and cluster-count parameters resolve deterministically", {
  methods <- c("BayesSpace", "BANKSY", "SmoothClust")
  params <- normalize_method_params(
    list(runbayesspace = list(q = 4), banksy = list(resolution = 0.4)),
    methods
  )
  expect_identical(params$BayesSpace$q, 4)
  expect_identical(params$BANKSY$resolution, 0.4)
  expect_identical(
    benchmark_complete_method_params("BayesSpace", list(), 3, 17)$q,
    3L
  )
  expect_identical(
    benchmark_complete_method_params("SmoothClust", list(), 3, 17)$n_clusters,
    3L
  )
  expect_identical(
    benchmark_complete_method_params("SmoothClust", list(), 3, 17)$seed,
    17L
  )
  expect_identical(
    benchmark_complete_method_params("BANKSY", list(), 3, 17)$seed,
    17L
  )
  expect_identical(
    benchmark_complete_method_params("BANKSY", list(seed = 9), 3, 17)$seed,
    9
  )
  expect_false(
    "n_clusters" %in%
      names(benchmark_complete_method_params("BANKSY", list(), 3, 17))
  )

  expect_error(
    normalize_method_params(
      list(BayesSpace = list(), RunBayesSpace = list()),
      methods
    ),
    "duplicated method aliases"
  )
  duplicated_params <- list(1, 2)
  names(duplicated_params) <- c("q", "q")
  expect_error(
    normalize_method_params(
      list(BayesSpace = duplicated_params),
      methods
    ),
    "uniquely named list"
  )
})

test_that("all-unavailable dry runs do not require subprocess dependencies", {
  object <- make_benchmark_seurat()
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) {
      list(
        status = "missing",
        detail = paste0(tolower(method), "=missing"),
        versions = character()
      )
    },
    benchmark_require_runtime = function() stop("runtime must not be checked"),
    benchmark_package_context = function() {
      stop("package context must not be resolved")
    }
  )
  expect_diagnostics(
    result <- RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      verbose = FALSE
    ),
    c(
      "Skip BANKSY because its backend is \"missing\"",
      "Skip BayesSpace because its backend is \"missing\"",
      "Skip SmoothClust because its backend is \"missing\""
    )
  )
  expect_identical(result$summary$status, rep("unavailable", 3))
  expect_true(all(is.na(result$summary$ARI)))
  expect_true(all(is.na(result$summary$runtime_s)))
  expect_equal(nrow(result$predictions), 0L)
  expect_equal(length(result$objects), 0L)
  expect_s3_class(
    BenchmarkPlot(data = result, plot_type = "overview"),
    "patchwork"
  )
  expect_true(is.data.frame(result$summary))
})

test_that("availability diagnostic errors remain method-local and truthful", {
  object <- make_benchmark_seurat()
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) {
      stop("availability diagnostic broke")
    },
    benchmark_require_runtime = function() stop("runtime must not be checked")
  )
  expect_diagnostics(
    result <- RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      methods = c("BayesSpace", "BANKSY"),
      verbose = FALSE
    ),
    c(
      "Skip BANKSY because its backend is \"diagnostic_error\"",
      "Skip BayesSpace because its backend is \"diagnostic_error\""
    )
  )
  expect_identical(result$summary$status, c("unavailable", "unavailable"))
  expect_true(all(grepl("availability check failed", result$summary$error)))
})

test_that("malformed availability diagnostics are treated as unavailable", {
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) list(status = NULL)
  )
  availability <- benchmark_method_availability_safe("BayesSpace")
  expect_identical(availability$status, "diagnostic_error")
  expect_match(availability$detail, "invalid result")
})

test_that("a backend with missing runtime libraries is unavailable across executors", {
  missing <- paste0(
    "unable to load shared object 'magick.so':\n",
    "libMagick++.so: cannot open shared object file: No such file or directory"
  )
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) {
      list(status = "available", detail = "installed", versions = character())
    },
    benchmark_require_runtime = function() invisible(TRUE),
    benchmark_execute_method = function(...) stop(missing, call. = FALSE),
    benchmark_run_isolated = function(method, params, poll_interval, ...) {
      benchmark_failed_isolated_result(
        status = "failed",
        error = missing,
        method = method,
        params = params,
        started_at = Sys.time(),
        poll_interval = poll_interval
      )
    }
  )
  for (mode in c("in_process", "isolated")) {
    result <- suppressWarnings(RunBenchmark(
      make_benchmark_seurat(),
      task = "spatial_domain",
      gold_standard = "gold",
      methods = "SmoothClust",
      execution = mode,
      verbose = FALSE
    ))
    expect_identical(result$runs$status, "unavailable")
    expect_identical(result$runs$execution_status, "unavailable")
    expect_identical(result$runs$evaluation_status, "not_run")
    expect_identical(result$runs$error, missing)
    expect_true(is.na(result$summary$ARI))
  }
  classify <- function(message, status = "failed") {
    benchmark_classify_backend_failure(list(
      error = message,
      status = status
    ))$status
  }
  expect_identical(classify("DLL load failed while importing x"), "unavailable")
  expect_identical(classify("Library not loaded: libx.dylib"), "unavailable")
  expect_identical(classify("No module named 'numpy'"), "unavailable")
  expect_identical(classify("model failed to converge"), "failed")
  expect_identical(classify("data file not found"), "failed")
  expect_identical(classify(missing, "timeout"), "timeout")
  expect_identical(classify(NULL), "failed")
})

test_that("install_missing enters the producer path instead of pretending unavailable", {
  object <- make_benchmark_seurat()
  runtime_checks <- 0L
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) {
      list(
        status = "missing",
        detail = "backend missing",
        versions = character()
      )
    },
    benchmark_require_runtime = function() {
      runtime_checks <<- runtime_checks + 1L
      invisible(TRUE)
    },
    benchmark_run_isolated = function(
      input_path,
      run_dir,
      method,
      params,
      seed,
      keep_object,
      timeout,
      poll_interval,
      package_context
    ) {
      benchmark_failed_isolated_result(
        status = "failed",
        error = "producer installation failed",
        method = method,
        params = params,
        started_at = Sys.time(),
        poll_interval = poll_interval
      )
    }
  )
  expect_diagnostics(
    result <- RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      methods = c("BayesSpace", "BANKSY"),
      install_missing = TRUE,
      verbose = FALSE
    ),
    c(
      "Benchmark BANKSY ended with \"failed\": \"producer installation failed\"",
      "Benchmark BayesSpace ended with \"failed\": \"producer installation failed\""
    )
  )
  expect_identical(runtime_checks, 1L)
  expect_identical(result$summary$status, c("failed", "failed"))
  expect_true(all(grepl("installation failed", result$summary$error)))
})

test_that("malformed predictions fail one method without aborting the batch", {
  object <- make_benchmark_seurat()
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) {
      list(status = "available", detail = "available", versions = character())
    },
    benchmark_package_context = function() {
      list(source_path = NULL, libpath = .libPaths())
    },
    benchmark_run_isolated = function(
      input_path,
      run_dir,
      method,
      params,
      seed,
      keep_object,
      timeout,
      poll_interval,
      package_context
    ) {
      object <- readRDS(input_path)
      expect_false("gold" %in% colnames(object[[]]))
      predicted <- rep(c("one", "two", "three"), each = 2)
      prediction <- if (method == "BayesSpace") {
        unname(predicted)
      } else {
        stats::setNames(predicted, colnames(object))
      }
      list(
        status = "success",
        error = "",
        prediction = prediction,
        object = NULL,
        runtime_s = 0.1,
        baseline_memory_mb = 50,
        peak_memory_mb = 60,
        memory_delta_mb = 10,
        started_at = Sys.time(),
        finished_at = Sys.time(),
        parameters = params,
        cluster_colname = paste0(method, "_cluster"),
        backend_versions = character(),
        memory_method = "sampled process-tree RSS",
        poll_interval = poll_interval
      )
    }
  )
  result <- RunBenchmark(
    object,
    task = "spatial_domain",
    gold_standard = "gold",
    methods = c("BayesSpace", "BANKSY"),
    verbose = FALSE
  )
  expect_identical(result$summary$status, c("failed", "success"))
  expect_match(result$summary$error[[1]], "Prediction validation failed")
  expect_true(all(is.na(result$summary[1, c("ARI", "NMI", "purity")])))
  expect_equal(result$summary$ARI[[2]], 1)
  expect_identical(unique(result$predictions$method), "BANKSY")
})

test_that("prediction alignment rejects missing extra and duplicated spot IDs", {
  object <- make_benchmark_seurat()
  cells <- colnames(object)
  prediction <- stats::setNames(as.character(object$gold), cells)
  expect_identical(
    benchmark_align_prediction(prediction[rev(cells)], cells),
    prediction
  )
  expect_error(
    benchmark_align_prediction(unname(prediction), cells),
    "unique and non-empty"
  )
  expect_error(
    benchmark_align_prediction(prediction[-1], cells),
    "exactly match"
  )
  extra <- c(prediction, extra = "A")
  expect_error(benchmark_align_prediction(extra, cells), "exactly match")
  duplicated <- prediction
  names(duplicated)[[2]] <- names(duplicated)[[1]]
  expect_error(
    benchmark_align_prediction(duplicated, cells),
    "unique and non-empty"
  )
})

test_that("metric computation handles permutation partial labels and unequal class counts", {
  perfect <- benchmark_compute_metrics(
    prediction = c("x", "x", "y", "y"),
    truth = c("A", "A", "B", "B")
  )
  expect_equal(perfect, c(ARI = 1, NMI = 1, purity = 1))
  unequal <- benchmark_compute_metrics(
    prediction = c("x", "x", "x", "y", "y", "y"),
    truth = c("A", "A", "B", "B", "C", "C")
  )
  expect_true(all(is.finite(unequal)))
  expect_true(unequal[["ARI"]] < 1)
  partial <- benchmark_align_prediction(
    stats::setNames(c("x", "x", NA, "y", "z", "z"), paste0("spot", 1:6)),
    paste0("spot", 1:6)
  )
  keep <- !is.na(partial)
  partial_metrics <- benchmark_compute_metrics(
    partial[keep],
    c("A", "A", "B", "C", "C")
  )
  expect_true(all(is.finite(partial_metrics)))
})

test_that("numeric controls reject overflow and non-finite values", {
  object <- make_benchmark_seurat()
  expect_error(
    RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      seed = .Machine$integer.max + 1
    ),
    "invalid value"
  )
  expect_error(
    RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      n_clusters = Inf
    ),
    "invalid value"
  )
  expect_error(
    RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      timeout = -1
    ),
    "invalid value"
  )
  expect_error(
    RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      poll_interval = 0
    ),
    "invalid value"
  )
})

test_that("RunBenchmark aligns spots and retains metrics and resource measurements", {
  skip_without_benchmark_runtime()
  object <- make_benchmark_seurat()
  mock_benchmark_runs({
    result <- RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      methods = c("BayesSpace", "BANKSY"),
      keep_objects = TRUE,
      verbose = FALSE
    )
  })

  expect_s3_class(result, "spatial_benchmark_result")
  expect_s3_class(result, "benchmark_result")
  expect_identical(result$summary$method, c("BayesSpace", "BANKSY"))
  expect_equal(result$summary$ARI[[1]], 1)
  expect_equal(result$summary$NMI[[1]], 1)
  expect_equal(result$summary$purity[[1]], 1)
  expect_equal(result$summary$n_evaluated, c(6L, 5L))
  expect_equal(result$summary$runtime_s, c(2, 1))
  expect_equal(result$summary$peak_memory_mb, c(250, 150))
  expect_identical(result$predictions$spot_id[1:6], colnames(object))
  expect_named(result$objects, c("BayesSpace", "BANKSY"))
  expect_true(is.data.frame(result$summary))
  expect_setequal(unique(result$metrics$direction), c("higher", "lower"))
  expect_true(all(
    c("parameters", "backend_versions", "cluster_colname") %in%
      names(result$runs)
  ))
  expect_identical(result$runs$parameters[[2]]$seed, 1L)
})

test_that("benchmark execution never mutates the caller's Seurat object", {
  skip_without_benchmark_runtime()
  object <- make_benchmark_seurat()
  original <- object
  mock_benchmark_runs({
    invisible(RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      methods = c("BayesSpace", "BANKSY"),
      verbose = FALSE
    ))
  })
  expect_identical(object, original)
})

test_that("custom producer result keys are recorded truthfully", {
  skip_without_benchmark_runtime()
  object <- make_benchmark_seurat()
  mock_benchmark_runs({
    result <- RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      methods = "BANKSY",
      method_params = list(
        BANKSY = list(
          tool_name = "BANKSY_custom",
          cluster_colname = "BANKSY_custom_cluster"
        )
      ),
      verbose = FALSE
    )
  })
  expect_identical(result$runs$tool_key, "BANKSY_custom")
  expect_identical(result$runs$cluster_colname, "BANKSY_custom_cluster")
  expect_identical(result$runs$parameters[[1]]$tool_name, "BANKSY_custom")
})

test_that("invalid backend-specific names cannot corrupt benchmark bookkeeping", {
  failed <- benchmark_failed_isolated_result(
    status = "failed",
    error = "producer rejected arguments",
    method = "BANKSY",
    params = list(cluster_colname = c("a", "b"), tool_name = c("x", "y")),
    started_at = Sys.time(),
    poll_interval = 0.1
  )
  expect_identical(
    failed$cluster_colname,
    "BANKSY_cluster"
  )
  expect_identical(
    benchmark_param_string(
      failed$parameters,
      "tool_name",
      "BANKSY"
    ),
    "BANKSY"
  )
})

test_that("gold-standard vectors require exact unique spot identifiers", {
  object <- make_benchmark_seurat()
  truth <- stats::setNames(object$gold, colnames(object))
  expect_identical(benchmark_resolve_truth(object, truth)$labels, truth)
  expect_error(
    benchmark_resolve_truth(object, unname(truth)),
    "unique non-empty spot names"
  )
  names(truth)[[1]] <- names(truth)[[2]]
  expect_error(
    benchmark_resolve_truth(object, truth),
    "unique non-empty spot names"
  )
  expect_error(
    benchmark_resolve_truth(
      object,
      stats::setNames(rep("A", 6), colnames(object))
    ),
    "two non-missing classes"
  )
})

test_that("failed and unavailable methods do not receive pseudo metrics", {
  skip_without_benchmark_runtime()
  object <- make_benchmark_seurat()
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) {
      if (method == "BANKSY") {
        list(
          status = "missing",
          detail = "banksy=missing",
          versions = character()
        )
      } else {
        list(status = "available", detail = "available", versions = character())
      }
    },
    benchmark_package_context = function() {
      list(source_path = NULL, libpath = .libPaths())
    },
    benchmark_run_isolated = function(
      input_path,
      run_dir,
      method,
      params,
      seed,
      keep_object,
      timeout,
      poll_interval,
      package_context
    ) {
      list(
        status = "failed",
        error = "backend error",
        prediction = NULL,
        object = NULL,
        runtime_s = NA_real_,
        baseline_memory_mb = 80,
        peak_memory_mb = 90,
        memory_delta_mb = 10,
        started_at = Sys.time(),
        finished_at = Sys.time(),
        parameters = params,
        cluster_colname = paste0(method, "_cluster"),
        backend_versions = character(),
        memory_method = "sampled process-tree RSS",
        poll_interval = poll_interval
      )
    }
  )
  expect_diagnostics(
    result <- RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      methods = c("BayesSpace", "BANKSY"),
      verbose = FALSE
    ),
    c(
      "Benchmark BayesSpace ended with \"failed\": \"backend error\"",
      "Skip BANKSY because its backend is \"missing\""
    )
  )
  expect_identical(result$summary$status, c("failed", "unavailable"))
  expect_true(all(is.na(result$summary$ARI)))
  expect_true(all(is.na(result$summary$NMI)))
  expect_equal(nrow(result$predictions), 0L)
})

test_that("timeout status remains method-local in a mixed batch", {
  skip_without_benchmark_runtime()
  object <- make_benchmark_seurat()
  testthat::local_mocked_bindings(
    benchmark_method_availability = function(method) {
      list(status = "available", detail = "available", versions = character())
    },
    benchmark_package_context = function() {
      list(source_path = NULL, libpath = .libPaths())
    },
    benchmark_run_isolated = function(
      input_path,
      run_dir,
      method,
      params,
      seed,
      keep_object,
      timeout,
      poll_interval,
      package_context
    ) {
      if (method == "BayesSpace") {
        return(benchmark_failed_isolated_result(
          status = "timeout",
          error = "method exceeded timeout",
          method = method,
          params = params,
          started_at = Sys.time(),
          poll_interval = poll_interval
        ))
      }
      object <- readRDS(input_path)
      list(
        status = "success",
        error = "",
        prediction = stats::setNames(
          rep(c("one", "two", "three"), each = 2),
          colnames(object)
        ),
        object = NULL,
        runtime_s = 0.1,
        baseline_memory_mb = 50,
        peak_memory_mb = 60,
        memory_delta_mb = 10,
        started_at = Sys.time(),
        finished_at = Sys.time(),
        parameters = params,
        cluster_colname = paste0(method, "_cluster"),
        backend_versions = character(),
        memory_method = "sampled process-tree RSS",
        poll_interval = poll_interval
      )
    }
  )
  expect_warning(
    result <- RunBenchmark(
      object,
      task = "spatial_domain",
      gold_standard = "gold",
      methods = c("BayesSpace", "BANKSY"),
      verbose = FALSE
    ),
    "Benchmark BayesSpace ended with \"timeout\""
  )
  expect_identical(result$summary$status, c("timeout", "success"))
  expect_true(is.na(result$summary$ARI[[1]]))
  expect_equal(result$summary$ARI[[2]], 1)
  expect_identical(unique(result$predictions$method), "BANKSY")
})

test_that("method execution requires exact spot identity and expected output", {
  object <- make_benchmark_seurat()
  valid <- object[, rev(colnames(object))]
  valid$SmoothClust_cluster <- rev(c("1", "1", "2", "2", "3", "3"))
  testthat::local_mocked_bindings(
    RunSmoothClust = function(object, ...) valid
  )
  aligned <- benchmark_execute_method(object, "SmoothClust", list())
  expect_identical(names(aligned$prediction), colnames(object))

  testthat::local_mocked_bindings(
    RunSmoothClust = function(object, ...) "not Seurat"
  )
  expect_error(
    benchmark_execute_method(object, "SmoothClust", list()),
    "did not return a Seurat"
  )

  missing_column <- object
  testthat::local_mocked_bindings(
    RunSmoothClust = function(object, ...) missing_column
  )
  expect_error(
    benchmark_execute_method(object, "SmoothClust", list()),
    "did not create cluster column"
  )

  missing_spot <- object[, -1]
  missing_spot$SmoothClust_cluster <- "1"
  testthat::local_mocked_bindings(
    RunSmoothClust = function(object, ...) missing_spot
  )
  expect_error(
    benchmark_execute_method(object, "SmoothClust", list()),
    "non-identical set"
  )
})

test_that("process-tree RSS is measured and supervised children are terminated", {
  if (isTRUE(ps::ps_memory_info()[["rss"]] > 0)) {
    expect_gt(benchmark_process_tree_rss(Sys.getpid()), 0)
  } else {
    expect_true(is.na(benchmark_process_tree_rss(Sys.getpid())))
  }
  process <- callr::r_bg(function() Sys.sleep(30), supervise = TRUE)
  pid <- process$get_pid()
  expect_true(ps::ps_is_running(ps::ps_handle(pid)))
  benchmark_kill_process_tree(process)
  expect_false(process$is_alive())
})

benchmark_test_child <- function(
  input_path,
  result_path,
  ready_path,
  go_path,
  done_path,
  method,
  params,
  seed,
  keep_object,
  source_path
) {
  object <- readRDS(input_path)
  file.create(ready_path)
  while (!file.exists(go_path)) {
    Sys.sleep(0.01)
  }
  payload <- numeric(params$allocate)
  payload[[1]] <- 1
  Sys.sleep(params$sleep)
  result <- list(
    ok = TRUE,
    error = "",
    prediction = stats::setNames(as.character(object$gold), colnames(object)),
    object = NULL,
    runtime_s = params$sleep,
    cluster_colname = "SmoothClust_cluster"
  )
  file.create(done_path)
  saveRDS(result, result_path, compress = FALSE)
}

benchmark_invalid_child <- function(
  input_path,
  result_path,
  ready_path,
  go_path,
  done_path,
  method,
  params,
  seed,
  keep_object,
  source_path
) {
  file.create(ready_path)
  while (!file.exists(go_path)) {
    Sys.sleep(0.01)
  }
  saveRDS("not a benchmark result", result_path)
  file.create(done_path)
}

benchmark_corrupt_child <- function(
  input_path,
  result_path,
  ready_path,
  go_path,
  done_path,
  method,
  params,
  seed,
  keep_object,
  source_path
) {
  file.create(ready_path)
  while (!file.exists(go_path)) {
    Sys.sleep(0.01)
  }
  writeBin(charToRaw("not-an-rds"), result_path)
  file.create(done_path)
}

benchmark_crash_child <- function(
  input_path,
  result_path,
  ready_path,
  go_path,
  done_path,
  method,
  params,
  seed,
  keep_object,
  source_path
) {
  stop("child crashed before ready")
}

test_that("isolated monitor records runtime memory and timeout status", {
  object <- make_benchmark_seurat()
  input_path <- tempfile(fileext = ".rds")
  saveRDS(object, input_path)
  context <- list(source_path = NULL, libpath = .libPaths())
  success_dir <- tempfile("benchmark-success-")
  dir.create(success_dir)
  success <- benchmark_run_isolated(
    input_path,
    success_dir,
    "SmoothClust",
    params = list(allocate = 3e6, sleep = 0.25),
    seed = 1,
    keep_object = FALSE,
    timeout = 30,
    poll_interval = 0.02,
    package_context = context,
    child_entry = benchmark_test_child
  )
  expect_identical(success$status, "success")
  if (isTRUE(ps::ps_memory_info()[["rss"]] > 0)) {
    expect_gte(success$peak_memory_mb, success$baseline_memory_mb)
    expect_gte(success$memory_delta_mb, 0)
  } else {
    expect_true(is.na(success$peak_memory_mb))
    expect_true(is.na(success$baseline_memory_mb))
    expect_true(is.na(success$memory_delta_mb))
  }
  expect_equal(success$runtime_s, 0.25)

  timeout_dir <- tempfile("benchmark-timeout-")
  dir.create(timeout_dir)
  timed <- benchmark_run_isolated(
    input_path,
    timeout_dir,
    "SmoothClust",
    params = list(allocate = 1, sleep = 30),
    seed = 1,
    keep_object = FALSE,
    timeout = 0.2,
    poll_interval = 0.02,
    package_context = context,
    child_entry = benchmark_test_child
  )
  expect_identical(timed$status, "timeout")
})

test_that("invalid corrupt and crashed child results become failed runs", {
  object <- make_benchmark_seurat()
  input_path <- tempfile(fileext = ".rds")
  saveRDS(object, input_path)
  context <- list(source_path = NULL, libpath = .libPaths())
  children <- list(
    invalid = benchmark_invalid_child,
    corrupt = benchmark_corrupt_child,
    crashed = benchmark_crash_child
  )
  results <- lapply(names(children), function(name) {
    run_dir <- tempfile(paste0("benchmark-", name, "-"))
    dir.create(run_dir)
    benchmark_run_isolated(
      input_path,
      run_dir,
      "SmoothClust",
      params = list(),
      seed = 1,
      keep_object = FALSE,
      timeout = 60,
      poll_interval = 0.02,
      package_context = context,
      child_entry = children[[name]]
    )
  })
  expect_identical(
    vapply(results, `[[`, character(1), "status"),
    rep("failed", 3)
  )
  expect_match(results[[1]]$error, "non-list result")
  expect_match(results[[2]]$error, "Failed to read isolated benchmark result")
  expect_match(results[[3]]$error, "child crashed before ready")
})

test_that("child error paths keep messages clean and defaults intact", {
  object <- make_benchmark_seurat()
  input_path <- tempfile(fileext = ".rds")
  saveRDS(object, input_path)
  run_dir <- tempfile("benchmark-child-error-")
  dir.create(run_dir)
  result <- benchmark_run_isolated(
    input_path,
    run_dir,
    "SmoothClust",
    params = list(cluster_colname = "bad"),
    seed = 1,
    keep_object = FALSE,
    timeout = 120,
    poll_interval = 0.05,
    package_context = list(source_path = NULL, libpath = .libPaths()),
    child_entry = function(
      input_path,
      result_path,
      ready_path,
      go_path,
      done_path,
      method,
      params,
      seed,
      keep_object,
      source_path
    ) {
      file.create(ready_path)
      while (!file.exists(go_path)) {
        Sys.sleep(0.01)
      }
      result <- list(
        ok = FALSE,
        error = "backend rejected arguments",
        prediction = NULL,
        object = NULL,
        runtime_s = 0.1,
        cluster_colname = get(
          "benchmark_param_string",
          envir = asNamespace("scop")
        )(
          params,
          "cluster_colname",
          "SmoothClust_cluster"
        )
      )
      file.create(done_path)
      saveRDS(result, result_path, compress = FALSE)
      invisible(TRUE)
    }
  )
  expect_identical(result$status, "failed")
  expect_match(result$error, "backend rejected arguments")
  expect_false(grepl("benchmark_param_string", result$error, fixed = TRUE))
  expect_identical(result$cluster_colname, "bad")
})

test_that("repeated timeouts leave no new R subprocesses", {
  object <- make_benchmark_seurat()
  input_path <- tempfile(fileext = ".rds")
  saveRDS(object, input_path)
  context <- list(source_path = NULL, libpath = .libPaths())
  marker <- ps::ps_mark_tree()
  withr::defer(Sys.unsetenv(marker))
  r_processes <- function() {
    children <- c(ps::ps_children(recursive = TRUE), ps::ps_find_tree(marker))
    pids <- vapply(children, ps::ps_pid, integer(1L))
    processes <- ps::ps()
    processes <- processes[processes$pid %in% pids, , drop = FALSE]
    unique(processes$pid[grepl(
      "^(r|rterm|rscript)(\\.exe)?$",
      processes$name,
      ignore.case = TRUE
    )])
  }
  before <- r_processes()
  results <- lapply(seq_len(3), function(i) {
    run_dir <- tempfile("benchmark-repeat-timeout-")
    dir.create(run_dir)
    benchmark_run_isolated(
      input_path,
      run_dir,
      "SmoothClust",
      params = list(allocate = 1, sleep = 30),
      seed = i,
      keep_object = FALSE,
      timeout = 0.15,
      poll_interval = 0.02,
      package_context = context,
      child_entry = benchmark_test_child
    )
  })
  Sys.sleep(0.2)
  after <- r_processes()
  expect_identical(
    vapply(results, `[[`, character(1), "status"),
    rep("timeout", 3)
  )
  expect_length(setdiff(after, before), 0L)
})
