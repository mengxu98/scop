benchmark_dispatch_data <- function(a, b, prefix) {
  x <- cbind(
    matrix(rep(c(90, 3, 1, 1, 1, 1), a), 6),
    matrix(rep(c(2, 90, 1, 1, 1, 1), b), 6)
  )
  rownames(x) <- paste0("g", 1:6)
  colnames(x) <- paste0(prefix, seq_len(ncol(x)))
  obj <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  obj$lab <- rep(c("A", "B"), c(a, b))
  Seurat::NormalizeData(obj, verbose = FALSE)
}

test_that("annotation aliases and process seeds produce the same fitted labels", {
  query <- benchmark_dispatch_data(3, 1, "q")
  ref <- benchmark_dispatch_data(3, 3, "r")
  direct <- suppressMessages(RunCellAnnotation(
    query,
    "knn",
    ref,
    "lab",
    features = rownames(query),
    filter_lowfreq = 1,
    verbose = FALSE
  ))
  run <- function(m, execution = "in_process") {
    RunBenchmark(
      query,
      "annotation",
      methods = c(m, "knn"),
      reference = ref,
      reference_label = "lab",
      gold_standard = "lab",
      features = rownames(query),
      filter_lowfreq = 0,
      method_params = setNames(list(list(filter_lowfreq = 1, seed = 42L)), m),
      seed = 11L,
      execution = execution,
      verbose = FALSE
    )
  }
  for (m in c("KNNPredict", "knnpredict", "knn")) {
    b <- run(m)
    expect_identical(b$runs$method, "KNNPredict")
    expect_identical(b$runs$effective_seed, 42L)
    expect_identical(b$runs$requested_seed, 11L)
    expect_identical(b$runs$seed_source, "method_params")
    expect_identical(
      b$predictions$prediction,
      unname(as.character(direct$annotation_label))
    )
    expect_equal(b$summary$accuracy, 0.75)
  }
  skip_if_not_installed("callr")
  skip_if_not_installed("ps")
  child <- run("knn", "isolated")
  expect_identical(child$runs$effective_seed, 42L)
  expect_identical(
    child$predictions$prediction,
    unname(as.character(direct$annotation_label))
  )
})

test_that("Scmap receives its native selector and repeated keys fail early", {
  query <- benchmark_dispatch_data(3, 1, "q")
  ref <- benchmark_dispatch_data(3, 3, "r")
  observed <- NULL
  testthat::local_mocked_bindings(
    RunScmap = function(srt_query, method, ...) {
      observed <<- method
      srt_query$scmap_annotation <- c("A", "A", "A", "B")
      srt_query$scmap_score <- 0.8
      srt_query
    },
    .package = "scop"
  )
  run <- function(params) {
    RunBenchmark(
      query,
      "annotation",
      methods = "Scmap",
      gold_standard = "lab",
      reference = ref,
      reference_label = "lab",
      method_params = params,
      verbose = FALSE
    )
  }
  out <- run(list(scmap = list(method = "scmapCell")))
  expect_identical(observed, "scmapCell")
  expect_equal(out$summary$accuracy, 1)
  expect_error(
    run(list(scmap = list(), Scmap = list())),
    "duplicated method aliases"
  )
  expect_error(run(list(Scmap = list(k = 1, k = 2))), "uniquely named")
  expect_error(run(list(Scmap = list(seed = 1.1))), "invalid value")
  expect_error(
    run(list(
      Scmap = list(method = "scmapCell", scmap_method = "scmapCluster")
    )),
    "only one"
  )
  expect_error(run(list(Scmap = list(object = query))), "cannot replace")
})

test_that("CCC aliases set backend-specific seed arguments without partial matching", {
  query <- benchmark_dispatch_data(3, 1, "q")
  query$row <- c(1, 1, 2, 2)
  query$col <- c(1, 2, 1, 2)
  testthat::local_mocked_bindings(
    RunCellphoneDB = function(debug_seed = 42L, ...) {
      stop(paste("observed", debug_seed))
    },
    RunSpatialCellChat = function(seed.use = 1L, ...) {
      stop(paste("observed", seed.use))
    },
    RunCellChat = function(seed.use = 1L, ...) {
      stop(paste("observed", seed.use))
    },
    .package = "scop"
  )
  run <- function(m, params = list()) {
    RunBenchmark(
      query,
      "ccc",
      methods = m,
      group.by = "lab",
      method_params = setNames(list(params), m),
      seed = 11L,
      verbose = FALSE
    )
  }
  for (m in c("CellphoneDB", "cellphonedb", "SpatialCellChat", "CellChat")) {
    arg <- if (tolower(m) == "cellphonedb") "debug_seed" else "seed.use"
    global <- run(m)
    local <- run(m, setNames(list(42L), arg))
    expect_match(global$runs$error, "observed 11")
    expect_match(local$runs$error, "observed 42")
    expect_identical(local$runs$effective_seed, 42L)
    expect_identical(local$runs$seed_source, "method_params")
    expect_error(
      run(m, c(list(seed = 9), setNames(list(10L), arg))),
      "Conflicting"
    )
  }
})

test_that("single dispatch restores the RNG and refuses automatic installation", {
  old <- getOption("scop.benchmark")
  set.seed(103)
  rng <- .Random.seed
  testthat::local_mocked_bindings(
    RunCellAnnotation = function(...) {
      runif(1)
      if (!isTRUE(getOption("scop.benchmark"))) {
        stop("missing dependency guard")
      }
      check_r("scopPackageThatDoesNotExist", verbose = FALSE)
    },
    .package = "scop"
  )
  fit <- benchmark_execute_method_call("RunCellAnnotation", list(), seed = 42L)
  expect_match(fit$error, "scopPackageThatDoesNotExist")
  expect_identical(.Random.seed, rng)
  expect_identical(getOption("scop.benchmark"), old)
})

test_that("RunIntegration evaluates its object once and collapses case aliases", {
  called <- 0L
  input <- function() {
    called <<- called + 1L
    list()
  }
  testthat::local_mocked_bindings(
    run_integration_methods = function(args, integration_methods) {
      integration_methods
    },
    .package = "scop"
  )
  actual <- RunIntegration(
    object = input(),
    methods = c("Harmony", "harmony", "css"),
    batch = "batch",
    verbose = FALSE
  )
  expect_equal(called, 1L)
  expect_identical(actual, c("Harmony", "CSS"))
})

test_that("GRN alias deduplication does not depend on method discovery", {
  query <- benchmark_dispatch_data(6, 6, "q")
  calls <- 0L
  testthat::local_mocked_bindings(
    ListMethods = function(...) stop("query should not run"),
    RunGRN = function(object, methods, ...) {
      calls <<- calls + 1L
      data.frame(
        source = c("g1", "g2"),
        target = c("g2", "g3"),
        score = c(1, 0.5)
      )
    },
    .package = "scop"
  )
  b <- RunBenchmark(
    query,
    "grn",
    methods = c("PPCOR", "ppcor"),
    gold_standard = data.frame(source = "g1", target = "g2"),
    directed = FALSE,
    verbose = FALSE
  )
  expect_identical(calls, 1L)
  expect_identical(b$runs$method, "PPCOR")
})

test_that("short method arguments are not captured by the public task selector", {
  q <- benchmark_dispatch_data(3, 1, "q")
  ref <- benchmark_dispatch_data(3, 3, "r")
  args <- list(
    object = q,
    task = "annotation",
    methods = "knn",
    reference = ref,
    reference_label = "lab",
    gold_standard = "lab",
    features = rownames(q),
    verbose = FALSE
  )
  k <- do.call(RunBenchmark, c(args, list(k = 1L)))
  par <- do.call(
    RunBenchmark,
    c(args, list(method_params = list(knn = list(k = 1L))))
  )
  expect_equal(k$predictions, par$predictions)
  expect_identical(k$runs$status, "success")
  expect_error(
    do.call(
      RunBenchmark,
      c(args, list(filter_lowfreq = 1, filter_lowfreq = 0))
    ),
    "uniquely named"
  )
  positional <- do.call(
    RunBenchmark,
    c(unname(args[1:3]), list(TRUE, "custom"), args[-(1:3)])
  )
  expect_identical(
    benchmark_get_result(positional$object, tool_name = "custom")$metrics,
    positional$metrics
  )
})

test_that("method overrides reach the actual integration representation", {
  withr::local_seed(7)
  counts <- matrix(
    rpois(1200, 8),
    40,
    dimnames = list(paste0("G", 1:40), paste0("C", 1:30))
  )
  counts[1:15, 1:15] <- counts[1:15, 1:15] + 10L
  counts[16:30, 16:30] <- counts[16:30, 16:30] + 10L
  srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  srt$batch <- rep(c("b1", "b2"), 15)
  srt$celltype <- rep(c("A", "B"), each = 15)
  fit <- function(...) {
    suppressMessages(RunBenchmark(
      srt,
      "integration",
      batch = "batch",
      celltype = "celltype",
      methods = "Uncorrected",
      seed = 11L,
      nHVF = 25,
      linear_reduction_dims = 6,
      linear_reduction_dims_use = 1:5,
      nonlinear_reduction_dims = 2,
      neighbor_k = 5,
      perplexity = 5,
      k_graph = 5,
      verbose = FALSE,
      ...
    ))
  }
  local <- fit(
    method_params = list(
      uncorrected = list(linear_reduction = "mds", seed = 42L)
    )
  )
  common <- fit(
    linear_reduction = "mds",
    method_params = list(uncorrected = list(seed = 42L))
  )
  expect_identical(local$runs$latent, "Uncorrectedmds")
  expect_identical(local$runs$representation_type, "embedding")
  expect_identical(local$parameters$linear_reduction, "mds")
  expect_identical(local$runs$effective_seed, 42L)
  expect_equal(local$summary$overall, common$summary$overall, tolerance = 1e-12)
  expect_equal(
    SeuratObject::Embeddings(local$object[["Uncorrectedmds"]]),
    SeuratObject::Embeddings(common$object[["Uncorrectedmds"]])
  )
})

test_that("CCC passes the effective seed into nested GRN inference", {
  withr::local_seed(9)
  counts <- matrix(
    rpois(240, 6L),
    8,
    dimnames = list(paste0("G", 1:8), paste0("C", 1:30))
  )
  x <- Seurat::NormalizeData(
    SeuratObject::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE)),
    verbose = FALSE
  )
  x$ct <- rep(c("a", "b", "c"), each = 10)
  params <- function(seed) {
    list(
      MDIC3 = list(
        grn_method = "grnboost2",
        seed = seed,
        n_rounds = 24L,
        cores = 1L
      )
    )
  }
  direct <- RunCCC(
    x,
    group.by = "ct",
    methods = "MDIC3",
    method_params = params(57L),
    backend = "cpp",
    verbose = FALSE
  )
  actual <- NULL
  extract <- benchmark_extract_task_output
  testthat::local_mocked_bindings(
    benchmark_extract_task_output = function(
      output,
      extract_mode,
      extract_opts
    ) {
      actual <<- output@tools$MDIC3$grn
      extract(output, extract_mode, extract_opts)
    },
    .package = "scop"
  )
  b <- RunBenchmark(
    x,
    "ccc",
    group.by = "ct",
    methods = "MDIC3",
    method_params = params(57L),
    seed = 21L,
    backend = "cpp",
    verbose = FALSE
  )
  expect_identical(b$runs$effective_seed, 57L)
  expect_equal(actual, direct@tools$MDIC3$grn, tolerance = 1e-12)
  expect_identical(
    ccc_method_seed("CellphoneDB", list(seed = 12L))$params,
    list(debug_seed = 12L)
  )
  expect_identical(
    benchmark_complete_method_params(
      "BayesSpace",
      list(n_clusters = 3),
      2,
      1
    )$q,
    3
  )
  expect_error(
    benchmark_complete_method_params(
      "BayesSpace",
      list(n_clusters = 3, q = 2),
      2,
      1
    ),
    "either"
  )
})

test_that("benchmark preflight neither installs an environment manager nor activates Python", {
  observed <- NULL
  testthat::local_mocked_bindings(
    resolve_conda_executable = function(
      conda,
      error_if_missing,
      install_if_missing
    ) {
      observed <<- install_if_missing
      stop("controlled resolver")
    },
    .package = "scop"
  )
  fit <- benchmark_execute_method_call(
    "PrepareEnv",
    list(modules = "scanpy", conda = "micromamba", verbose = FALSE)
  )
  expect_match(fit$error, "controlled resolver")
  expect_false(observed)
  withr::local_options(list(scop.benchmark = TRUE))
  opts <- getOption("scop_envname")
  remember_python_environment("unused_test_env", "test_manager")
  expect_identical(getOption("scop_envname"), opts)
  expect_error(install_micromamba(), "before benchmarking")
})

test_that("MDIC3 validates the named GRN input and normalizes backend method selections", {
  q <- benchmark_dispatch_data(3, 1, "q")
  expect_error(
    RunCCC(
      q,
      group.by = "lab",
      methods = "MDIC3",
      method_params = list(MDIC3 = list(grn_backend = "cpp", seed = 53L)),
      verbose = FALSE
    ),
    "grn.*grn_method"
  )
  resolved <- ccc_method_seed("MDIC3", list(grn_method = "grnb", seed = 53L))
  expect_identical(resolved$params$grn_method, "grnboost2")
  expect_identical(resolved$params$seed, 53L)
  expect_error(
    RunMDIC3(
      q,
      group.by = "lab",
      grn_method = "gniplr",
      backend = "cpp",
      grn_backend = "python",
      verbose = FALSE
    ),
    "cannot infer"
  )
})

test_that("a method cannot replace the input matrix of a bulk benchmark", {
  x <- matrix(1:20, 5, dimnames = list(paste0("g", 1:5), paste0("s", 1:4)))
  obj <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = x))
  truth <- matrix(0.5, 4, 2, dimnames = list(colnames(x), c("A", "B")))
  expect_error(
    RunDeconvolution(obj, method = "CIBERSORT", count_matrix = x),
    "Reserved deconvolution inputs"
  )
  expect_error(
    RunDeconvolution(obj, method = "CIBERSORT", reference_srt = "fake"),
    "Reserved deconvolution inputs"
  )
  testthat::local_mocked_bindings(
    RunCIBERSORT = function(...) stop("should not execute"),
    .package = "scop"
  )
  for (local in c(TRUE, FALSE)) {
    args <- list(count_matrix = x[, 4:1])
    if (local) {
      args <- list(method_params = list(cibersort = args))
    }
    b <- do.call(
      RunBenchmark,
      c(
        list(
          object = obj,
          task = "deconvolution",
          methods = "CIBERSORT",
          gold_standard = truth,
          verbose = FALSE
        ),
        args
      )
    )
    expect_identical(b$runs$status, "failed")
    expect_match(b$runs$error, "Reserved deconvolution inputs")
  }
})

test_that("BayesPrism nested seed precedence is explicit", {
  x <- matrix(1:20, 5, dimnames = list(paste0("g", 1:5), paste0("s", 1:4)))
  obj <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = x))
  truth <- matrix(0.5, 4, 2, dimnames = list(colnames(x), c("A", "B")))
  ref <- benchmark_dispatch_data(3, 3, "r")
  testthat::local_mocked_bindings(
    RunDeconvolution = function(object, gibbs.control, ...) {
      stop(paste("observed", gibbs.control$seed))
    },
    .package = "scop"
  )
  run <- function(params) {
    RunBenchmark(
      obj,
      "deconvolution",
      methods = "BayesPrism",
      gold_standard = truth,
      reference = ref,
      reference_label = "lab",
      seed = 123L,
      verbose = FALSE,
      method_params = list(bayesprism = params),
      gibbs.control = list(seed = 17L)
    )
  }
  b <- run(list(seed = 19L))
  expect_identical(b$runs$effective_seed, 19L)
  expect_identical(b$runs$seed_source, "method_params")
  expect_match(b$runs$error, "observed 19")
  expect_error(
    run(list(seed = 19L, gibbs.control = list(seed = 20L))),
    "Conflicting"
  )
  expect_error(run(list(gibbs.control = "invalid")), "gibbs.control")
})

test_that("unused nested method arguments cannot silently select default fits", {
  q <- benchmark_dispatch_data(3, 2, "q")
  for (params in list(
    list(grn_method = "grnboost2", n_roundz = 2L),
    list(grn_method = "gniplr", correlation_thresholdd = 0.8),
    list(grn_method = "correlation", n_rounds = 2L),
    list(grn = diag(6), n_rounds = 2L)
  )) {
    expect_error(
      RunCCC(
        q,
        group.by = "lab",
        methods = "MDIC3",
        method_params = list(MDIC3 = params),
        verbose = FALSE
      ),
      "empty|unused"
    )
    b <- RunBenchmark(
      q,
      "ccc",
      methods = "MDIC3",
      group.by = "lab",
      method_params = list(MDIC3 = params),
      verbose = FALSE
    )
    expect_identical(b$runs$status, "failed")
    expect_match(b$runs$error, "empty|unused")
  }
  expect_error(
    RunCellAnnotation(q, "knn", q, "lab", filter_lowfre = 1),
    "Unsupported method arguments"
  )
  expect_error(RunCellAnnotation(q, c("knn", "scmap"), q, "lab"), "method")
})

test_that("input fingerprints include off-panel values, row positions, identifiers and metadata", {
  counts <- Matrix::sparseMatrix(
    i = rep(seq_len(200L), 100L),
    j = rep(seq_len(100L), each = 200L),
    x = rep(c(1, 2), 10000L),
    dims = c(201L, 100L),
    dimnames = list(paste0("g", 1:201), paste0("c", 1:100))
  )
  content <- getFromNamespace("benchmark_input_content", "scop")
  build <- function(x) {
    suppressWarnings(SeuratObject::CreateSeuratObject(counts = x))
  }
  s <- build(counts)
  key <- content(s)
  expect_identical(key, content(unserialize(serialize(s, NULL))))
  altered <- counts
  altered@x[20000L] <- altered@x[20000L] + .Machine$double.eps * 2
  expect_false(identical(content(build(altered)), key))
  shifted <- counts
  shifted@i[20000L] <- 200L
  expect_false(identical(content(build(shifted)), key))
  expect_false(identical(content(build(counts[201:1, ])), key))
  s$batch <- "shared"
  expect_false(identical(content(s), key))
})

test_that("provenance uses loaded versions and follows the active thread limit", {
  record <- getFromNamespace("benchmark_collect_provenance", "scop")
  previous <- Sys.getenv("OMP_THREAD_LIMIT", unset = NA_character_)
  on.exit(
    if (is.na(previous)) {
      Sys.unsetenv("OMP_THREAD_LIMIT")
    } else {
      Sys.setenv(OMP_THREAD_LIMIT = previous)
    }
  )
  for (n in c(1, 2, 1)) {
    Sys.setenv(OMP_THREAD_LIMIT = n)
    p <- record()
    expect_identical(p$hardware$available_cores, thisutils::detect_cores())
    expect_equal(p$scop_version, as.character(getNamespaceVersion("scop")))
  }
})

test_that("disk input identities follow the visible sparse values across paths and views", {
  root <- withr::local_tempdir()
  store <- function(x, width = 64L, path = tempfile(tmpdir = root)) {
    thismatrix::write_disk_matrix(
      x,
      path,
      dtype = "float64",
      block_cols = width,
      overwrite = TRUE
    )
  }
  x <- Matrix::sparseMatrix(
    i = c(1L, 1200L, 4096L, 1L),
    j = c(1L, 513L, 1024L, 2050L),
    x = c(1, 2, 3, 4),
    dims = c(4096L, 2050L),
    dimnames = list(paste0("g", seq_len(4096)), paste0("c", seq_len(2050)))
  )
  location <- tempfile(tmpdir = root)
  d <- store(x, path = location)
  copy <- store(x, width = 17L)
  content <- getFromNamespace("benchmark_input_content", "scop")
  key <- content(d)
  expect_identical(key, content(copy))
  expect_identical(key, content(x))
  slice <- d[c(4096, 1, 1200), c(2050, 1024, 1), drop = FALSE]
  expect_identical(content(slice), content(methods::as(slice, "dgCMatrix")))
  norm <- thismatrix::normalize_disk_matrix(d)
  expect_identical(content(norm), content(methods::as(norm, "dgCMatrix")))
  expect_false(identical(key, content(norm)))
  expect_false(identical(key, content(d[, 2050:1, drop = FALSE])))
  dimnames(copy)[[1L]][1L] <- "changed"
  expect_false(identical(key, content(copy)))
  changed <- x
  changed@x[4L] <- 4 + .Machine$double.eps * 4
  invisible(store(changed, path = location))
  expect_false(identical(key, content(d)))
  expect_identical(content(d), content(changed))
})

test_that("bulk input identities distinguish assay provenance from physical storage", {
  root <- withr::local_tempdir()
  content <- getFromNamespace("benchmark_input_content", "scop")
  x <- Matrix::sparseMatrix(
    i = 1:3,
    j = 1:3,
    x = c(1, 2, 3),
    dimnames = list(letters[1:3], LETTERS[1:3])
  )
  d <- thismatrix::write_disk_matrix(x, tempfile(tmpdir = root))
  build <- function(x, cohort = "A", batch = 1L) {
    assays <- S4Vectors::SimpleList(counts = x)
    S4Vectors::metadata(assays) <- list(cohort = cohort)
    S4Vectors::mcols(assays) <- S4Vectors::DataFrame(batch = batch)
    SummarizedExperiment::SummarizedExperiment(assays = assays)
  }
  original <- build(x)
  key <- content(original)
  expect_identical(key, content(build(d)))
  expect_false(identical(key, content(build(d, cohort = "B"))))
  expect_false(identical(key, content(build(d, batch = 2L))))
  updated <- original
  SummarizedExperiment::colData(updated)$sample <- seq_len(ncol(updated))
  expect_false(identical(key, content(updated)))
  expect_identical(key, content(original))
})

test_that("prepared presets yield to common arguments and explicit method settings", {
  q <- benchmark_dispatch_data(3, 1, "q")
  ref <- benchmark_dispatch_data(3, 3, "r")
  ids <- c(colnames(ref), colnames(q))
  fields <- c(
    "dataset_id",
    "dataset_version",
    "species",
    "tissue",
    "technology",
    "modality",
    "reference_genome",
    "input_description",
    "ground_truth",
    "split_definition",
    "evaluation_scope",
    "source",
    "license",
    "citation",
    "evidence",
    "independence",
    "limitations"
  )
  data <- benchmark_prepare_data(list(
    task = "annotation",
    object = q,
    methods = "KNNPredict",
    metadata = setNames(as.list(rep("fixture", length(fields))), fields),
    samples = data.frame(
      unit_id = ids,
      batch = "b",
      sample_id = ids,
      donor_id = ids
    ),
    split = data.frame(unit_id = ids, role = rep(c("train", "test"), c(6, 4))),
    arguments = list(
      reference = ref,
      reference_label = "lab",
      gold_standard = "lab",
      method_params = list(
        KNNPredict = list(k = 5, feature_source = "ref", ref_collapsing = FALSE)
      )
    )
  ))
  fit <- function(...) {
    RunBenchmark(data, features = rownames(q), verbose = FALSE, ...)
  }
  expect_equal(fit()$parameters$method_params$KNNPredict$k, 5)
  specified <- RunBenchmark(
    benchmark_prepare_data("panc8_celseq", offline = TRUE, seed = 1L),
    methods = "KNNPredict",
    k = 1L,
    verbose = FALSE,
    skip_failed = FALSE
  )
  expect_identical(specified$provenance$parameter_set, "specified")
  expect_identical(
    EvaluateBenchmark(specified)$provenance$parameter_set,
    "specified"
  )
  z <- fit(k = 1, feature_source = "query")
  par <- z$parameters$method_params$KNNPredict
  expect_equal(par$k, 1)
  expect_identical(par$feature_source, "query")
  expect_identical(par$distance_metric, "cosine")
  expect_identical(
    EvaluateBenchmark(z)$parameters$method_params,
    z$parameters$method_params
  )
  changed <- fit(k = 1, method_params = list(knn = list(k = 20)))
  effective <- changed$parameters$method_params$KNNPredict
  expect_equal(effective$requested$k, 20)
  expect_equal(effective$k, 6)
  expect_identical(changed$provenance$parameter_set, "custom")
})
