make_mock_integration_srt <- function(
  as_s3 = TRUE,
  tool_name = "IntegrationBenchmark"
) {
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(
      matrix(1:20, nrow = 2, dimnames = list(c("g1", "g2"), paste0("c", 1:10))),
      sparse = TRUE
    )
  )
  set.seed(7)
  srt$tech <- rep(c("A", "B"), each = 5)
  srt$celltype <- rep(c("alpha", "beta"), times = 5)
  srt$Uncorrected_tech_LISI <- stats::runif(10, 1.0, 1.4)
  srt$Harmony_tech_LISI <- stats::runif(10, 1.8, 2.0)
  srt$Uncorrected_celltype_LISI <- stats::runif(10, 1.0, 1.2)
  srt$Harmony_celltype_LISI <- stats::runif(10, 1.0, 1.3)

  summary_df <- data.frame(
    method = c("Uncorrected", "Harmony"),
    status = c("success", "success"),
    overall = c(0.56, 0.81),
    bio = c(0.80, 0.84),
    batch = c(0.20, 0.77),
    runtime_s = c(0.4, 2.6),
    peak_memory_mb = c(NA_real_, NA_real_),
    error = c("", ""),
    stringsAsFactors = FALSE
  )
  metrics_df <- data.frame(
    method = rep(c("Uncorrected", "Harmony"), each = 4),
    metric = rep(
      c("iLISI", "cLISI", "batch_ASW_mixing", "celltype_ASW"),
      2
    ),
    category = rep(c("batch", "bio", "batch", "bio"), 2),
    value = c(1.2, 1.1, 0.35, 0.60, 1.85, 1.15, 0.78, 0.68),
    scaled = c(0.20, 0.90, 0.35, 0.80, 0.85, 0.85, 0.78, 0.84),
    direction = "higher",
    stringsAsFactors = FALSE
  )
  runs_df <- data.frame(
    method = c("Uncorrected", "Harmony"),
    status = c("success", "success"),
    error = c("", ""),
    runtime_s = c(0.4, 2.6),
    latent = c("Uncorrectedpca", "Harmonypca"),
    umap = c(NA_character_, NA_character_),
    stringsAsFactors = FALSE
  )

  if (isTRUE(as_s3)) {
    res <- new_benchmark_result(
      task = "integration",
      summary = summary_df,
      metrics = metrics_df,
      artifacts = list(
        batch = "tech",
        celltype = "celltype",
        tool_name = tool_name
      ),
      runs = runs_df,
      object = NULL,
      provenance = list(producer = "RunIntegrationBenchmark", isolated = FALSE),
      extra = list(batch = "tech", celltype = "celltype")
    )
    srt@tools[[tool_name]] <- benchmark_strip_object(res)
  } else {
    srt@tools[[tool_name]] <- list(
      summary = summary_df[, c("method", "bio", "batch", "overall", "status")],
      metrics = metrics_df,
      runs = runs_df[, c("method", "status", "umap")],
      batch = "tech",
      celltype = "celltype"
    )
  }
  srt
}

test_that("new_benchmark_result enforces contract and normalizes directions", {
  res <- new_benchmark_result(
    task = "spatial",
    summary = data.frame(
      method = c("BayesSpace", "BANKSY"),
      ARI = c(0.81, 0.74),
      NMI = c(0.79, 0.70),
      purity = c(0.85, 0.76),
      stringsAsFactors = FALSE
    ),
    metrics = data.frame(
      method = c("BayesSpace", "BANKSY"),
      metric = c("ARI", "runtime_s"),
      value = c(0.81, 1.5),
      direction = c("maximize", "minimize"),
      stringsAsFactors = FALSE
    )
  )
  expect_s3_class(res, "spatial_benchmark_result")
  expect_s3_class(res, "benchmark_result")
  expect_identical(res$task, "spatial_domain")
  expect_identical(res$schema_version, "1.0")
  expect_identical(res$metrics$direction, c("higher", "lower"))
  expect_true(all(
    c("status", "error", "runtime_s", "peak_memory_mb") %in%
      colnames(res$summary)
  ))
  expect_output(print(res), "<benchmark_result> task: spatial_domain")

  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = c("A", "B")),
      metrics = data.frame(
        method = c("A", "B"),
        metric = c("ARI", "ARI"),
        value = c(0.5, 0.6),
        direction = c("higher", "lower")
      )
    ),
    "Conflicting directions"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A"),
      metrics = data.frame(
        method = c("A", "A"),
        metric = c("ARI", "ARI"),
        value = c(0.5, 0.6)
      )
    ),
    "unique \\(method, metric\\)"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A"),
      metrics = data.frame(
        method = "Ghost",
        metric = "ARI",
        value = 0.5
      )
    ),
    "absent from"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A", runtime_s = -1),
      metrics = data.frame(method = "A", metric = "ARI", value = 0.5)
    ),
    "negative"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A"),
      metrics = data.frame(
        method = "A",
        metric = "k_ratio",
        value = 1.1,
        direction = "target"
      )
    ),
    "target"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A", status = "failed"),
      metrics = data.frame(
        method = "A",
        metric = "ARI",
        value = 0.5,
        category = "accuracy",
        status = "failed"
      )
    ),
    "non-success"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A", status = "success"),
      metrics = data.frame(method = "A", metric = "ARI", value = 0.5),
      runs = data.frame(method = "A", status = "failed")
    ),
    "disagree"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A", status = "failed"),
      metrics = data.frame(
        method = "A",
        metric = "ARI",
        value = 0.99,
        category = "accuracy",
        status = "success"
      ),
      runs = data.frame(method = "A", status = "failed")
    ),
    "metrics\\$status"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(
        method = c("A", "B"),
        status = c("success", "success")
      ),
      metrics = data.frame(
        method = c("A", "B"),
        metric = "ARI",
        value = c(0.5, 0.6)
      ),
      runs = data.frame(method = "A", status = "success")
    ),
    "runs\\$method"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A", status = "success"),
      metrics = data.frame(method = "A", metric = "ARI", value = 0.5),
      runs = data.frame()
    ),
    "cannot be empty"
  )
  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A", status = "success"),
      metrics = data.frame(method = "A", metric = "ARI", value = 0.5),
      runs = data.frame(method = "A", status = NA_character_)
    ),
    "runs\\$status"
  )
  legacy_int <- make_mock_integration_srt(as_s3 = FALSE)
  legacy_int@tools$IntegrationBenchmark$runs <- rbind(
    legacy_int@tools$IntegrationBenchmark$runs,
    data.frame(
      method = "FailedMethod",
      status = "failed",
      umap = NA_character_,
      stringsAsFactors = FALSE
    )
  )
  norm_int <- benchmark_get_result(legacy_int, task = "integration")
  expect_true("FailedMethod" %in% norm_int$summary$method)
  expect_identical(
    norm_int$summary$status[norm_int$summary$method == "FailedMethod"],
    "failed"
  )
  clisi_rows <- norm_int$metrics[norm_int$metrics$metric == "cLISI", ]
  expect_true("raw_value" %in% colnames(norm_int$metrics))
  expect_equal(clisi_rows$value, clisi_rows$scaled)
  expect_true(all(clisi_rows$direction == "higher"))
  expect_true(all(c("overall", "bio", "batch") %in% norm_int$metrics$metric))
  unknown_spec <- new_benchmark_result(
    "grn",
    data.frame(method = "A"),
    data.frame(method = "A", metric = "mystery_score", value = 7)
  )$metrics
  expect_true(is.na(unknown_spec$direction))
  expect_identical(unknown_spec$category, "custom")
  expect_false(unknown_spec$comparable)
  expect_false(unknown_spec$ranking)

  expect_error(
    new_benchmark_result(
      task = "spatial_domain",
      summary = data.frame(method = "A"),
      metrics = data.frame(
        method = "A",
        metric = "ARI",
        value = 0.5,
        direction = "sideways"
      )
    ),
    "Unsupported benchmark metric direction"
  )
})

test_that("benchmark_get_result retrieves S3 and legacy bundles without circular nesting", {
  srt_s3 <- make_mock_integration_srt(as_s3 = TRUE)
  expect_null(srt_s3@tools$IntegrationBenchmark$object)

  res <- benchmark_get_result(srt_s3)
  expect_s3_class(res, "integration_benchmark_result")
  expect_s3_class(res, "benchmark_result")
  expect_identical(res$task, "integration")
  expect_s4_class(res$object, "Seurat")
  expect_null(res$object@tools$IntegrationBenchmark$object)

  srt_legacy <- make_mock_integration_srt(as_s3 = FALSE)
  res_legacy <- benchmark_get_result(srt_legacy)
  expect_s3_class(res_legacy, "integration_benchmark_result")
  expect_true(isTRUE(res_legacy$provenance$legacy_coerced))
  expect_identical(res_legacy$batch, "tech")
  expect_s4_class(res_legacy$object, "Seurat")

  srt_multi <- make_mock_integration_srt(as_s3 = TRUE, tool_name = "Bench1")
  srt_multi@tools$Bench2 <- srt_multi@tools$Bench1
  expect_error(benchmark_get_result(srt_multi), "Multiple benchmark results")
  res2 <- benchmark_get_result(srt_multi, tool_name = "Bench2")
  expect_identical(res2$task, "integration")
})

test_that("RunBenchmark validates inputs and task names", {
  srt <- make_mock_integration_srt()
  expect_error(RunBenchmark(list(), task = "integration"), "Seurat")
  expect_error(
    RunBenchmark(srt, task = "unknown_task"),
    "Unsupported benchmark task"
  )
  expect_error(
    RunBenchmark(srt, task = "spatial_domain"),
    "gold_standard"
  )
})

test_that("historical integration lists retain source values and never acquire current rankings", {
  object <- make_mock_integration_srt(as_s3 = FALSE, tool_name = "saved")
  entry <- object@tools$saved
  entry$experiment <- "original"
  entry$runs$runtime_s <- c(2, 5)
  entry$metrics$direction <- NULL
  entry$summary$cLISI <- entry$metrics$value[entry$metrics$metric == "cLISI"]
  object@tools$saved <- entry
  old <- benchmark_get_result(entry)
  expect_identical(old$experiment, "original")
  expect_identical(benchmark_get_result(old), old)
  expect_true(is.na(old$provenance$source_schema_version))
  expect_true(is.na(old$provenance$scop_version))
  expect_true(old$provenance[["legacy"]])
  expect_null(old$provenance[["metric_contract"]])
  expect_identical(old$artifacts$legacy_tables$summary, entry$summary)
  expect_identical(old$artifacts$legacy_tables$metrics, entry$metrics)
  expect_identical(old$summary$runtime_s, c(2, 5))
  lisi <- old$metrics[old$metrics$metric == "cLISI", ]
  expect_equal(lisi$raw_value, c(1.1, 1.15))
  expect_equal(lisi$value, c(.9, .85))
  expect_identical(old$summary$cLISI, lisi$value)
  expect_false(any(old$metrics$ranking | old$metrics$comparable))
  expect_identical(ListResults(entry)$key, "IntegrationBenchmark")
  expect_identical(GetResult(entry, "benchmark")$metrics, old$metrics)
  saved <- GetResult(object, "benchmark", tool_name = "saved")
  expect_identical(saved$artifacts$tool_name, "saved")
  expect_identical(saved$object@tools$saved, entry)
  expect_identical(saved$metrics, old$metrics)
  expect_identical(benchmark_get_result(saved, tool_name = "saved"), saved)
  expect_output(print(old), "Historical result")
  collection <- benchmark_combine(entry, n_bootstrap = 0L)
  expect_equal(nrow(collection$rankings$quality), 0L)
  expect_equal(nrow(collection$rankings$efficiency), 0L)
  expect_true(all(is.na(collection$metrics_long$utility)))
  expect_true(all(is.na(collection$rankings$availability$rank)))
  expect_false(anyNA(collection$metrics_long$usable))
  expect_error(
    benchmark_combine(list(
      old,
      benchmark_get_result(make_mock_integration_srt())
    )),
    "incompatible|Incompatible"
  )
})

test_that("historical values remain visible when their scale and direction are unknown", {
  entry <- make_mock_integration_srt(as_s3 = FALSE)@tools$IntegrationBenchmark
  entry$metrics$scaled <- NULL
  x <- benchmark_get_result(entry)
  rows <- which(x$metrics$metric == "cLISI")
  expect_true(all(is.na(x$metrics$direction[rows])))
  aggregate <- x$metrics$metric %in% c("overall", "bio", "batch")
  expect_identical(x$metrics$value[!aggregate], entry$metrics$value)
  expect_identical(
    x$metrics$value[x$metrics$metric == "overall"],
    entry$summary$overall
  )
  expect_identical(
    x$metrics$value[x$metrics$metric == "bio"],
    entry$summary$bio
  )
  expect_identical(
    x$metrics$value[x$metrics$metric == "batch"],
    entry$summary$batch
  )
  expect_identical(benchmark_get_result(x), x)
  expect_false(any(x$metrics$comparable))
  entry$metrics$direction <- NULL
  expect_identical(
    benchmark_get_result(entry)$metrics$value[!aggregate],
    entry$metrics$value
  )
  entry$metrics$metric[entry$metrics$metric == "cLISI"] <- "celltype_LISI_mean"
  expect_identical(
    benchmark_get_result(entry)$metrics$metric[!aggregate],
    entry$metrics$metric
  )
  expect_error(benchmark_get_result(entry, task = "annotation"), "task")
})

test_that("historical spatial subclasses and renamed storage keys round trip", {
  old <- structure(
    list(
      summary = data.frame(method = "M", ARI = 0.5, NMI = 0.8),
      metrics = data.frame(
        method = "M",
        metric = c("ARI", "NMI"),
        value = c(.5, .8)
      ),
      provenance = list(scop_version = "0.9.2"),
      artifacts = list(tool_name = "original"),
      objects = list(M = "model"),
      source = list(n_cells = 20)
    ),
    class = c("spatial_benchmark_result", "list")
  )
  x <- benchmark_get_result(old)
  expect_s3_class(x, "benchmark_result")
  expect_identical(x$task, "spatial_domain")
  expect_identical(x$objects, old$objects)
  expect_null(x[["object"]])
  expect_identical(x$provenance$scop_version, "0.9.2")
  expect_identical(benchmark_get_result(x), x)
  expect_false(any(x$metrics$comparable))
  expect_identical(ListResults(old)$method, "spatial_domain")
  object <- make_mock_integration_srt()
  object@tools$renamed <- old
  y <- GetResult(object, "benchmark", tool_name = "renamed")
  expect_identical(y$artifacts$tool_name, "renamed")
  expect_identical(y$artifacts$source_tool_name, "original")
  expect_identical(benchmark_get_result(y, tool_name = "renamed"), y)
  expect_identical(y$object@tools$renamed, old)
})

test_that("current results reject lost evidence instead of applying historical defaults", {
  x <- benchmark_get_result(make_mock_integration_srt())
  for (key in c(
    "raw_value",
    "scaled",
    "category",
    "execution_status",
    "n_evaluated"
  )) {
    broken <- x
    broken$metrics[[key]] <- NULL
    expect_error(benchmark_get_result(broken), "require")
  }
  for (rows in list(
    FALSE,
    x$metrics$metric != "cLISI",
    seq_len(nrow(x$metrics)) != 1L
  )) {
    broken <- x
    broken$metrics <- broken$metrics[rows, , drop = FALSE]
    expect_error(benchmark_get_result(broken), "set of method and metric pairs")
    expect_error(benchmark_combine(broken), "set of method and metric pairs")
  }
  reversed <- x
  reversed$metrics <- reversed$metrics[
    rev(seq_len(nrow(x$metrics))),
    ,
    drop = FALSE
  ]
  expect_identical(benchmark_get_result(reversed), reversed)
  filtered <- benchmark_filter_methods(x, "Harmony")
  expect_identical(benchmark_get_result(filtered), filtered)
  broken <- x
  broken$metrics$scaled[broken$metrics$metric == "cLISI"] <- .25
  expect_error(benchmark_get_result(broken), "scaled")
  broken <- x
  broken$runs <- NULL
  expect_error(benchmark_get_result(broken), "require")
  broken <- x
  broken$summary$status <- NULL
  expect_error(benchmark_get_result(broken), "require")
  broken <- x
  broken$metrics[c("scaled", "raw_value")] <- NULL
  expect_error(benchmark_get_result(broken), "require")
  broken <- x
  broken$summary <- x$summary[FALSE, ]
  expect_error(benchmark_get_result(broken), "require")
  for (field in c("execution_status", "evaluation_status")) {
    broken <- x
    broken$summary[[field]] <- "failed"
    expect_error(benchmark_get_result(broken), "disagrees")
    broken$summary[[field]] <- NA_character_
    expect_error(benchmark_get_result(broken), "disagrees")
  }
  broken <- x
  broken$metrics$execution_status <- NA_character_
  expect_error(benchmark_get_result(broken), "disagrees")
  broken <- x
  broken$metrics$evaluation_status[1] <- "unscorable"
  expect_error(benchmark_get_result(broken), "unscorable")
  broken <- x
  broken$provenance$metric_contract <- "unknown"
  expect_error(benchmark_get_result(broken), "Unknown metric contract")
})

test_that("old spatial summaries preserve non-tabular runs and do not infer fields from prefixes", {
  old <- structure(
    list(
      summary = data.frame(method = "M", ARI = .4, NMI = .5),
      metrics = data.frame(
        method = "M",
        metric = c("ARI", "NMI"),
        value = c(.4, .5)
      ),
      runs = "old log",
      objects = list(M = "payload")
    ),
    class = "spatial_benchmark_result"
  )
  x <- benchmark_get_result(old)
  expect_identical(x$artifacts$legacy_tables$runs, old$runs)
  expect_identical(x$runs$method, "M")
  expect_true(is.na(x$summary$runtime_s))
  expect_identical(benchmark_get_result(x), x)
  y <- make_mock_integration_srt(FALSE)@tools$IntegrationBenchmark
  y$celltype <- NULL
  y$celltype_notes <- "notes"
  expect_null(benchmark_get_result(y)$artifacts[["celltype"]])
})

test_that("historical integration categories use known score definitions only", {
  old <- make_mock_integration_srt(FALSE)@tools$IntegrationBenchmark
  old$metrics$category <- NULL
  old$metrics$direction <- NULL
  old$metrics$metric[1L] <- "custom_score"
  x <- benchmark_get_result(old)
  known <- x$metrics$metric %in%
    c("iLISI", "cLISI", "batch_ASW_mixing", "celltype_ASW")
  expect_equal(x$metrics$value[known], x$metrics$scaled[known])
  expect_equal(x$metrics$raw_value[known], old$metrics$value[-1L])
  expect_true(all(x$metrics$direction[known] == "higher"))
  expect_true(is.na(x$metrics$direction[x$metrics$metric == "custom_score"]))
  expect_identical(
    x$metrics$value[x$metrics$metric == "custom_score"],
    old$metrics$value[1L]
  )
  expect_identical(benchmark_get_result(x), x)
})

test_that("historical failures take precedence over missing measurements", {
  old <- structure(
    list(
      summary = data.frame(method = "M", status = "failed"),
      runs = data.frame(
        method = "M",
        status = "failed",
        execution_status = "success",
        evaluation_status = "failed",
        error = "evaluation failed"
      ),
      metrics = data.frame(
        method = "M",
        metric = c("ARI", "runtime_s"),
        value = c(NA_real_, 2)
      ),
      task_notes = "auxiliary",
      provenance_notes = "auxiliary",
      artifacts_notes = "auxiliary"
    ),
    class = "spatial_benchmark_result"
  )
  x <- benchmark_get_result(old)
  expect_identical(x$task, "spatial_domain")
  expect_identical(x$task_notes, "auxiliary")
  key <- ListResults(old)$key
  expect_identical(key, "Benchmark")
  expect_identical(benchmark_get_result(old, tool_name = key), x)
  expect_identical(GetResult(old, "benchmark", tool_name = key), x)
  expect_identical(x$artifacts$tool_name, key)
  expect_error(benchmark_get_result(old, tool_name = "different"), "conflicts")
  expect_identical(x$metrics$evaluation_status, c("failed", "success"))
  expect_identical(x$metrics$value, c(NA_real_, 2))
  expect_identical(benchmark_get_result(x), x)
  old$runs$execution_status <- "failed"
  old$runs$evaluation_status <- "not_run"
  expect_identical(
    benchmark_get_result(old)$metrics$evaluation_status,
    c("not_run", "success")
  )
})
