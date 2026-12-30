test_that("public downloads are pinned, local, verified and atomically cached", {
  tmp <- withr::local_tempdir()
  original <- file.path(tmp, "input.tsv")
  writeLines("A\tB", original)
  sha <- digest::digest(file = original, algo = "sha256")
  info <- data.frame(
    file = basename(original),
    url = paste0("file://", normalizePath(original, winslash = "/")),
    sha256 = sha
  )
  cache <- file.path(tmp, "cache")
  get <- function(local = NULL, offline = TRUE, refresh = FALSE) {
    benchmark_source_file(info, local, cache, offline, refresh, FALSE)
  }
  expect_error(get(), "Offline")
  expect_false(dir.exists(cache))
  expect_identical(get(tmp), normalizePath(original))
  expect_identical(get(list(input.tsv = original)), normalizePath(original))
  path <- get(offline = FALSE)
  expect_identical(path, get())
  writeLines("C\tD", original)
  expect_error(get(tmp), "SHA-256")
  expect_error(get(offline = FALSE, refresh = TRUE), "SHA-256")
  expect_identical(path, get())
  expect_identical(readLines(path), "A\tB")
  writeLines("broken", path)
  expect_error(get(), "SHA-256")
  expect_length(list.files(cache, recursive = TRUE, pattern = "part$"), 0L)
  expect_error(
    benchmark_prepare_data("GSE70630", offline = TRUE, data_dir = tmp),
    "Missing"
  )
  expect_error(
    benchmark_prepare_data("sc_mixology", dataset_version = "incorrect"),
    "pinned"
  )
  expect_error(
    benchmark_prepare_data("sc_mixology", db_update = TRUE, offline = TRUE),
    "online"
  )
  expect_error(
    PrepareDB(db = c("GO", "Benchmark"), dataset = "panc8_sub"),
    "separately"
  )
  for (id in c("GSE70630", "sc_mixology", "pbmc_facs", "panc8_sub")) {
    manifest <- benchmark_data_sources(
      id,
      if (id == "panc8_sub") "grn" else "annotation"
    )
    expect_true(all(startsWith(manifest$url, "https://")))
    expect_true(all(grepl("^[a-f0-9]{64}$", manifest$sha256)))
    expect_false(anyDuplicated(manifest$file) > 0L)
  }
})

test_that("mixture recipes preserve their seed, source pools, evidence and replay identity", {
  skip_if_not_installed("SummarizedExperiment")
  withr::local_seed(51)
  initial <- .Random.seed
  d <- benchmark_prepare_data(
    task = "deconvolution",
    n_samples = 4,
    cells_per_sample = 15,
    offline = TRUE,
    seed = 39
  )
  expect_identical(.Random.seed, initial)
  direct <- PrepareDB(
    db = "Benchmark",
    dataset = "pancreas_sub",
    n_samples = 4,
    cells_per_sample = 15,
    seed = 39,
    offline = TRUE
  )$Benchmark
  expect_identical(d$metadata$checksum, direct$metadata$checksum)
  expect_identical(d$metadata$split_checksum, direct$metadata$split_checksum)
  expect_length(
    intersect(d$simulation$source_cells, d$simulation$reference_cells),
    0L
  )
  expect_equal(unname(Matrix::colSums(d$simulation$allocation)), rep(15, 4))
  expect_equal(unname(rowSums(d$arguments$gold_standard)), rep(1, 4))
  expect_false(d$metadata$public_comparison)
  expect_error(RunBenchmark(d, "ccc", verbose = FALSE), "conflicts")
  fit <- RunBenchmark(
    unserialize(serialize(d, NULL)),
    methods = "Mean",
    verbose = FALSE,
    skip_failed = FALSE
  )
  expect_identical(fit$provenance$dataset$checksum, d$metadata$checksum)
  expect_equal(fit$metrics, EvaluateBenchmark(fit)$metrics)
  expect_equal(
    fit$metrics,
    EvaluateBenchmark(fit, gold_standard = d$arguments$gold_standard)$metrics
  )
  bad <- fit
  bad$artifacts$dataset$split$role <- "train"
  expect_error(EvaluateBenchmark(bad), "saved dataset")
  bad <- fit
  bad$provenance$dataset$dataset_id <- "sc_mixology"
  expect_error(EvaluateBenchmark(bad), "saved dataset")
  bad <- fit
  bad$provenance$dataset$public_comparison <- TRUE
  expect_error(EvaluateBenchmark(bad), "saved dataset")
  d$arguments$gold_standard[1, 1] <- .999
  expect_error(RunBenchmark(d, methods = "Mean", verbose = FALSE), "changed")
})

test_that("a clean split is required for prepared CNV and local datasets", {
  x <- matrix(1:48, nrow = 6, dimnames = list(LETTERS[1:6], letters[1:8]))
  s <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(x, sparse = TRUE)
  )
  s$group <- rep(c("normal", "query"), c(2, 6))
  ids <- colnames(s)
  truth <- stats::setNames(rep(c("diploid", "aneuploid"), c(2, 4)), ids[-(1:2)])
  samples <- benchmark_sample_table(
    ids,
    role = c("train", "train", rep("test", 6))
  )
  metadata <- list(
    dataset_id = "local",
    dataset_version = "1",
    species = "Homo_sapiens",
    tissue = "tumor",
    technology = "RNA",
    modality = "scRNA",
    reference_genome = "hg38",
    input_description = "integer counts",
    ground_truth = "known",
    split_definition = "two normals",
    evaluation_scope = "states",
    source = "local",
    license = "private",
    citation = "local",
    independence = "separate",
    limitations = "small"
  )
  local <- benchmark_dataset(
    s,
    "ReferenceState",
    list(gold_standard = truth, reference.by = "group", reference = "normal"),
    samples,
    metadata
  )
  local$task <- "cnv"
  d <- benchmark_prepare_data(local)
  expect_identical(
    d$metadata$checksum,
    benchmark_prepare_data(d)$metadata$checksum
  )
  expect_equal(anyDuplicated(names(d$qc)), 0L)
  expect_identical(d$metadata$evidence, "custom")
  expect_false(d$metadata$public_comparison)
  fit <- RunBenchmark(d, verbose = FALSE)
  expect_equal(fit$summary$n_evaluated, 6)
  expect_equal(fit$summary$accuracy, 1 / 3)
  donors <- stats::setNames(rep(c("D1", "D2"), 4), ids)
  cv <- RunBenchmark(
    d,
    split = list(strategy = "leave_one_donor_out", group.by = donors),
    verbose = FALSE
  )
  expect_equal(cv$folds$n_train, c(1L, 1L))
  expect_equal(cv$folds$n_test, c(3L, 3L))
  expect_identical(
    RunBenchmark(d, split = cv$split, verbose = FALSE)$split,
    cv$split
  )
  for (f in cv$results) {
    fold <- f$artifacts$resampling
    ref <- f$artifacts$excluded_reference_cells
    expect_setequal(ref, fold$unit_id[fold$role == "train"])
    expect_length(
      intersect(donors[ref], donors[fold$unit_id[fold$role == "test"]]),
      0L
    )
    expect_true(all(
      c("donor_id", "sample_id", "batch") %in%
        names(f$artifacts$dataset$samples)
    ))
  }
  expect_error(
    RunBenchmark(d, reference = NULL, reference.by = NULL, verbose = FALSE),
    "training split"
  )
  expect_error(
    RunBenchmark(
      d,
      method_params = list(ReferenceState = list(reference = "query")),
      verbose = FALSE
    ),
    "training split"
  )
  expect_error(
    EvaluateBenchmark(fit, gold_standard = c(truth, a = "diploid")),
    "test split"
  )
  expect_equal(
    EvaluateBenchmark(fit, gold_standard = truth)$metrics,
    fit$metrics
  )
  for (role in c("train", "validation", "evidence")) {
    bad <- local
    bad$split$role[3] <- role
    expect_error(benchmark_prepare_data(bad), "split")
  }
  bad <- local
  bad$arguments$.method_defaults <- list(
    ReferenceState = list(reference = NULL, reference.by = NULL)
  )
  expect_error(benchmark_prepare_data(bad), "task-specific")
  expect_error(RunBenchmark(d, .method_defaults = list()), "Reserved")
  local$validation <- list(object = s[, 3:8])
  expect_error(benchmark_prepare_data(local), "Validation")
})

test_that("task-specific method defaults survive overrides, aliases and empty lists", {
  d <- benchmark_prepare_data("panc8_sub", "ccc", offline = TRUE)
  first <- RunBenchmark(d, verbose = FALSE, skip_failed = FALSE)
  for (params in list(
    list(),
    list(ExpressionSupport = list(seed = 42L)),
    list(ExpressionSupport = list(min_fraction = .2))
  )) {
    obj <- RunBenchmark(
      d,
      method_params = params,
      verbose = FALSE,
      skip_failed = FALSE
    )
    expect_equal(obj$runs$evaluation_status, "success")
    expect_equal(EvaluateBenchmark(obj)$metrics, obj$metrics)
  }
  expect_true(d$qc$n_evidence > 0)
  expect_equal(nrow(d$arguments$candidate_edges), 300)
  expect_equal(first$parameters$n_candidates, 300)
  counts <- GetAssayData5(d$object, layer = "counts")
  normalized <- GetAssayData5(d$object, layer = "data")
  expect_identical(dimnames(normalized), dimnames(counts))
  expect_equal(
    as.numeric(normalized[, 1]),
    log1p(10000 * as.numeric(counts[, 1]) / sum(counts[, 1])),
    tolerance = 1e-12
  )
  expect_identical(
    colnames(normalized),
    d$split$unit_id[d$split$role == "test"]
  )
  expect_identical(ccc_expression_matrix(d$object, "RNA", "data"), normalized)
  only_counts <- SeuratObject::CreateSeuratObject(counts = counts[1:10, 1:12])
  expect_error(
    ccc_expression_matrix(only_counts, "RNA", "data"),
    "NormalizeData"
  )
  expect_false(any(
    colnames(d$object) %in% d$split$unit_id[d$split$role == "evidence"]
  ))
  expect_equal(EvaluateBenchmark(first)$metrics, first$metrics)
  defaults <- list(KNNPredict = list(feature_source = "ref"))
  merged <- normalize_method_params(
    list(knn = list(k = 3L)),
    "KNNPredict",
    cell_annotation_resolve_method,
    defaults
  )
  expect_identical(merged$KNNPredict, list(feature_source = "ref", k = 3L))
  mixed <- normalize_method_params(
    list(KNNPredict = list(k = 2L)),
    "KNNPredict",
    cell_annotation_resolve_method,
    list(RunKNNPredict = list(feature_source = "ref"))
  )
  expect_identical(mixed$KNNPredict, list(feature_source = "ref", k = 2L))
  expect_error(
    normalize_method_params(
      list(knn = list(), KNNPredict = list()),
      "KNNPredict",
      cell_annotation_resolve_method,
      defaults
    ),
    "duplicated"
  )
  x <- matrix(1:4, 2, dimnames = list(c("g1", "g2"), c("A", "B")))
  expect_identical(
    benchmark_input_overrides(list(sig_matrix = x), list()),
    "sig_matrix"
  )
  nested <- list(method_params = list(NNLS = list(sig_matrix = x)))
  expect_identical(benchmark_input_overrides(nested, list()), "NNLS.sig_matrix")
  expect_length(
    benchmark_input_overrides(
      list(gold_standard = x[2:1, ]),
      list(gold_standard = x)
    ),
    0
  )
  expect_identical(
    benchmark_input_overrides(
      list(gold_standard = x * 2),
      list(gold_standard = x)
    ),
    "gold_standard"
  )
})

test_that("held-out islet expression is absent from fitted panels", {
  skip_if_not_installed("SummarizedExperiment")
  d <- benchmark_prepare_data("islet_bulk", offline = TRUE)
  expect_length(intersect(rownames(d$object), unlist(d$qc$withheld_genes)), 0)
  expect_setequal(d$qc$renamed_features$original, c("C4B_2", "GTF2H2C_2"))
  expect_true(all(d$qc$renamed_features$model %in% rownames(d$object)))
  expect_true(all(unlist(d$arguments$gene_sets) %in% rownames(d$object)))
  pairs <- d$arguments$contrasts
  obs <- d$samples
  owner <- stats::setNames(obs$donor_id, obs$unit_id)
  expect_identical(unname(owner[pairs$case]), unname(owner[pairs$control]))
  expect_equal(length(unique(owner)), 4L)
  fit <- RunBenchmark(d, verbose = FALSE, skip_failed = FALSE)
  expect_equal(EvaluateBenchmark(fit)$metrics, fit$metrics)
})

test_that("NNLS aliases retain fixed signatures even when other references are available", {
  skip_if_not_installed("nnls")
  m <- rbind(G1 = c(12, 0), G2 = c(0, 12), G3 = c(3, 3))
  colnames(m) <- c("A", "B")
  truth <- matrix(
    c(1, 0, .25, .75, .5, .5, 0, 1),
    4,
    byrow = TRUE,
    dimnames = list(letters[1:4], c("A", "B"))
  )
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    m %*% t(truth),
    sparse = TRUE
  ))
  r <- m[, c(2, 1, 2, 1)]
  colnames(r) <- LETTERS[1:4]
  ref <- SeuratObject::CreateSeuratObject(Matrix::Matrix(r, sparse = TRUE))
  ref$label <- rep(c("A", "B"), 2)
  metadata <- list(
    dataset_id = "local",
    dataset_version = "1",
    species = "Homo_sapiens",
    tissue = "mixture",
    technology = "RNA",
    modality = "scRNA",
    reference_genome = "hg38",
    input_description = "integer counts",
    ground_truth = "known",
    split_definition = "reference",
    evaluation_scope = "composition",
    source = "local",
    license = "private",
    citation = "local",
    independence = "separate",
    limitations = "small"
  )
  samples <- benchmark_sample_table(
    c(colnames(object), colnames(ref)),
    role = rep(c("test", "train"), each = 4)
  )
  for (key in c("NNLS", "nnls")) {
    params <- stats::setNames(list(list(sig_matrix = m)), key)
    x <- benchmark_dataset(
      object,
      "NNLS",
      list(
        gold_standard = truth,
        reference = ref,
        reference_label = "label",
        method_params = params
      ),
      samples,
      metadata
    )
    x$task <- "deconvolution"
    d <- benchmark_prepare_data(x)
    for (method in c("NNLS", "nnls")) {
      fit <- RunBenchmark(
        d,
        methods = method,
        verbose = FALSE,
        skip_failed = FALSE
      )
      expect_equal(fit$summary$RMSE, 0, tolerance = 1e-12)
    }
  }
})

test_that("prepared input checksums preserve the original portable serialization", {
  values <- Matrix::sparseMatrix(
    i = c(1, 4),
    j = c(3, 1),
    x = c(.01, 1.25),
    dims = c(4, 3),
    dimnames = list(letters[1:4], LETTERS[1:3])
  )
  x <- structure(
    list(
      object = values,
      metadata = list(dataset = "example"),
      split = data.frame(id = 1:3, role = factor(c("train", "test", "train")))
    ),
    class = "benchmark_data"
  )
  expected <- digest::digest(unclass(x), algo = "sha256", serializeVersion = 2L)
  expect_identical(benchmark_data_checksum(x), expected)
  x$metadata$checksum <- expected
  expect_identical(benchmark_data_checksum(x), expected)
  x$object@x[1] <- 2
  expect_false(identical(benchmark_data_checksum(x), expected))
  expect_identical(x$metadata$checksum, expected)
})

test_that("held-out pancreas studies provide four independent paired comparisons", {
  ids <- paste0("panc8_", c("celseq", "celseq2", "fluidigmc1", "smartseq2"))
  inputs <- lapply(ids, benchmark_prepare_data, offline = TRUE, seed = 1L)
  expect_length(
    unique(vapply(inputs, function(x) x$metadata$source, character(1))),
    4L
  )
  runs <- lapply(inputs, function(x) {
    expect_length(unique(x$split$role), 3L)
    RunBenchmark(
      x,
      methods = c("Majority", "SciBet"),
      seed = 1L,
      verbose = FALSE,
      skip_failed = FALSE
    )
  })
  comparison <- benchmark_combine(runs, n_bootstrap = 0)
  expect_equal(summary(comparison, "pairwise", "accuracy")$n_paired, 4L)
})
