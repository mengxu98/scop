test_that("CheckDataType preserves sparse implicit zeros and missing-value classification", {
  values <- list(
    c(0, 1, 2, 3),
    c(0, 0.5, 1, 2),
    c(0, 1000.5, 1, 2),
    c(0, -1, 1, 2),
    c(0, Inf, 1, 2),
    c(0, NA, 1, 2),
    c(0, NA, 0.5, 2),
    c(0, NA, 1000.5, 2),
    rep(0, 4),
    rep(1, 4)
  )
  expected <- c(
    "raw_counts",
    "log_normalized_counts",
    "raw_normalized_counts",
    "unknown",
    "unknown",
    "raw_counts",
    "log_normalized_counts",
    "unknown",
    "raw_counts",
    "raw_counts"
  )
  withr::local_seed(11)
  rng <- .Random.seed
  for (i in seq_along(values)) {
    x <- methods::as(
      methods::as(
        Matrix::Matrix(matrix(values[[i]], 2), sparse = TRUE),
        "generalMatrix"
      ),
      "CsparseMatrix"
    )
    diagnostic <- switch(
      as.character(i),
      "4" = "Negative values detected",
      "5" = "Infinite values detected",
      "8" = "Can not determine whether data type is log-normalized"
    )
    if (is.null(diagnostic)) {
      actual <- CheckDataType(x, verbose = FALSE)
    } else {
      expect_warning(actual <- CheckDataType(x, verbose = FALSE), diagnostic)
    }
    expect_identical(actual, expected[[i]])
    expect_identical(.Random.seed, rng)
  }
})

test_that("RunCellQC initializes count metrics from one counts-layer read", {
  counts <- methods::as(
    methods::as(
      Matrix::Matrix(
        matrix(c(1, 0, 2, 0, 3, 0, 0, 4, 1, 2, 0, 5), nrow = 3),
        sparse = TRUE
      ),
      "generalMatrix"
    ),
    "CsparseMatrix"
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt_missing <- srt
  srt_missing@meta.data[, c("nCount_RNA", "nFeature_RNA")] <- NULL

  calls <- 0L
  testthat::local_mocked_bindings(
    GetAssayData5 = function(...) {
      calls <<- calls + 1L
      counts
    },
    .package = "scop"
  )

  out <- cellqc_initialize_count_metrics(srt_missing, assay = "RNA")

  expect_equal(calls, 1L)
  expect_equal(unname(out$nCount_RNA), as.numeric(Matrix::colSums(counts)))
  expect_equal(
    unname(out$nFeature_RNA),
    as.numeric(Matrix::colSums(counts > 0))
  )
})

cellqc_feature_test_object <- function() {
  counts <- Matrix::Matrix(
    matrix(
      c(
        10,
        0,
        5,
        0,
        0,
        0,
        0,
        0,
        90,
        0,
        0,
        0,
        0,
        5,
        20,
        0,
        0,
        95,
        75,
        100
      ),
      nrow = 5,
      byrow = TRUE
    ),
    sparse = TRUE
  )
  rownames(counts) <- c("HBA1", "HBB", "HBP1", "CUSTOM1", "OTHER")
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  Seurat::CreateSeuratObject(counts = counts)
}

test_that("RunCellQC forwards doublet arguments and retains both methods' results", {
  object <- cellqc_feature_test_object()
  calls <- list()
  backend <- function(method) {
    function(object, db_rate, data_type, ...) {
      calls[[method]] <<- list(
        rate = db_rate,
        type = data_type,
        cells = colnames(object)
      )
      object[[paste0("db.", method, "_class")]] <- rep(
        c("doublet", "singlet"),
        length.out = ncol(object)
      )
      object
    }
  }
  testthat::local_mocked_bindings(
    RunscDblFinder = backend("scDblFinder"),
    RunScrublet = backend("Scrublet"),
    .package = "scop"
  )
  actual <- RunCellQC(
    object,
    qc_metrics = "doublets",
    db_method = c("scDblFinder", "Scrublet"),
    db_rate = 0.1,
    verbose = FALSE
  )
  expect_named(calls, c("scDblFinder", "Scrublet"))
  for (call in calls) {
    expect_identical(call$rate, 0.1)
    expect_identical(call$type, "raw_counts")
    expect_identical(call$cells, colnames(object))
  }
  expect_identical(
    as.character(actual$CellQC),
    c("Fail", "Pass", "Fail", "Pass")
  )
})

test_that("RunCellQC computes HB percentage without changing default filtering", {
  srt <- cellqc_feature_test_object()

  measured <- suppressWarnings(RunCellQC(
    srt,
    qc_metrics = character(),
    verbose = FALSE
  ))

  expect_equal(unname(measured$percent.hb), c(10, 0, 5, 0))
  expect_false("hb_qc" %in% colnames(measured[[]]))
  expect_true(all(measured$CellQC == "Pass"))

  filtered <- suppressWarnings(RunCellQC(
    srt,
    qc_metrics = "hb",
    verbose = FALSE
  ))

  expect_identical(
    as.character(filtered$hb_qc),
    c("Fail", "Pass", "Pass", "Pass")
  )
  expect_identical(
    as.character(filtered$CellQC),
    c("Fail", "Pass", "Pass", "Pass")
  )

  no_hb <- srt[c("CUSTOM1", "OTHER"), ]
  no_hb_measured <- suppressWarnings(RunCellQC(
    no_hb,
    qc_metrics = character(),
    verbose = FALSE
  ))
  expect_equal(unname(no_hb_measured$percent.hb), rep(0, ncol(no_hb)))
  expect_error(
    suppressWarnings(RunCellQC(
      no_hb,
      qc_metrics = "hb",
      verbose = FALSE
    )),
    "did not match"
  )
})

test_that("RunCellQC supports HB feature overrides", {
  srt <- cellqc_feature_test_object()
  warnings_seen <- character(0)
  testthat::local_mocked_bindings(
    log_message = function(msg, message_type = "info", ...) {
      if (identical(message_type, "warning")) {
        warnings_seen <<- c(warnings_seen, as.character(msg))
      }
      invisible(TRUE)
    },
    .package = "scop"
  )

  out <- suppressMessages(RunCellQC(
    srt,
    qc_metrics = character(),
    hb_gene = c("HBP1", "MISSING"),
    hb_pattern = NULL,
    verbose = FALSE
  ))

  expect_true(any(grepl(
    "hb_gene ignored missing features",
    warnings_seen,
    ignore.case = TRUE
  )))
  expect_equal(unname(out$percent.hb), c(90, 0, 0, 0))
})

test_that("RunCellQC computes and filters named qc_features rules", {
  srt <- cellqc_feature_test_object()
  rules <- list(
    ambient = list(features = "CUSTOM1", range = c(0, 10)),
    hb_like = list(pattern = "^HB[AB]", range = c(0, 5))
  )

  measured <- suppressWarnings(RunCellQC(
    srt,
    qc_metrics = character(),
    qc_features = rules,
    verbose = FALSE
  ))
  expect_equal(unname(measured$percent.ambient), c(0, 5, 20, 0))
  expect_equal(unname(measured$percent.hb_like), c(10, 0, 5, 0))
  expect_false(any(c("ambient_qc", "hb_like_qc") %in% colnames(measured[[]])))

  filtered <- suppressWarnings(RunCellQC(
    srt,
    qc_metrics = c("ambient", "hb_like"),
    qc_features = rules,
    verbose = FALSE
  ))
  expect_identical(
    as.character(filtered$ambient_qc),
    c("Pass", "Pass", "Fail", "Pass")
  )
  expect_identical(
    as.character(filtered$hb_like_qc),
    c("Fail", "Pass", "Pass", "Pass")
  )
  expect_identical(
    as.character(filtered$CellQC),
    c("Fail", "Pass", "Fail", "Pass")
  )
})

test_that("RunCellQC preserves feature QC across splits and filtered returns", {
  srt <- cellqc_feature_test_object()
  srt$batch <- rep(c("a", "b"), each = 2)
  rules <- list(
    ambient = list(features = "CUSTOM1", range = c(0, 10))
  )

  out <- suppressWarnings(RunCellQC(
    srt,
    split.by = "batch",
    return_filtered = TRUE,
    qc_metrics = c("hb", "ambient"),
    qc_features = rules,
    verbose = FALSE
  ))

  expect_identical(colnames(out), c("c2", "c4"))
  expect_true(all(c("percent.hb", "percent.ambient") %in% colnames(out[[]])))
  expect_false(any(c("hb_qc", "ambient_qc", "CellQC") %in% colnames(out[[]])))
})

test_that("RunCellQC applies HB patterns per species", {
  counts <- Matrix::Matrix(
    matrix(
      c(
        10,
        0,
        0,
        10,
        90,
        90,
        0,
        0
      ),
      nrow = 4,
      byrow = TRUE
    ),
    sparse = TRUE
  )
  rownames(counts) <- c(
    "human-HBA1",
    "mouse-Hba-a1",
    "human-OTHER",
    "mouse-Other"
  )
  colnames(counts) <- c("c1", "c2")
  srt <- Seurat::CreateSeuratObject(counts = counts)

  out <- suppressWarnings(RunCellQC(
    srt,
    qc_metrics = character(),
    species = c("human", "mouse"),
    species_gene_prefix = c("human", "mouse"),
    verbose = FALSE
  ))

  expect_equal(unname(out$percent.hb.human), c(10, 0))
  expect_equal(unname(out$percent.hb.mouse), c(0, 10))
})

test_that("qc_features validates generated columns, definitions, and matches", {
  srt <- cellqc_feature_test_object()

  expect_error(
    RunCellQC(
      srt,
      qc_metrics = character(),
      qc_features = list(hb = list(features = "HBA1", range = c(0, 5))),
      verbose = FALSE
    ),
    "generate columns that conflict"
  )
  expect_error(
    RunCellQC(
      srt,
      qc_metrics = character(),
      qc_features = list(genome = list(features = "HBA1", range = c(0, 5))),
      verbose = FALSE
    ),
    "percent.genome"
  )
  expect_error(
    RunCellQC(
      srt,
      qc_metrics = character(),
      qc_features = list(db = list(features = "HBA1", range = c(0, 5))),
      verbose = FALSE
    ),
    "db_qc"
  )
  expect_error(
    RunCellQC(
      srt,
      qc_metrics = character(),
      species = "human",
      species_gene_prefix = "human",
      qc_features = list(hb.human = list(features = "HBA1", range = c(0, 5))),
      verbose = FALSE
    ),
    "percent.hb.human"
  )
  expect_error(
    RunCellQC(
      srt,
      qc_metrics = character(),
      qc_features = list(
        bad = list(
          features = "HBA1",
          pattern = "^HB",
          range = c(0, 5)
        )
      ),
      verbose = FALSE
    ),
    "exactly one"
  )
  expect_error(
    RunCellQC(
      srt,
      qc_metrics = character(),
      qc_features = list(bad = list(pattern = "^NOT_PRESENT", range = c(0, 5))),
      verbose = FALSE
    ),
    "did not match"
  )
  expect_error(
    RunCellQC(
      srt,
      qc_metrics = character(),
      qc_features = list(bad = list(features = "HBA1", range = c(5, 0))),
      verbose = FALSE
    ),
    "lower <= upper"
  )
  warnings_seen <- character(0)
  testthat::local_mocked_bindings(
    log_message = function(msg, message_type = "info", ...) {
      if (identical(message_type, "warning")) {
        warnings_seen <<- c(warnings_seen, as.character(msg))
      }
      invisible(TRUE)
    },
    .package = "scop"
  )
  out <- RunCellQC(
    srt,
    qc_metrics = character(),
    qc_features = list(
      ok = list(
        features = c("HBA1", "NOT_PRESENT"),
        range = c(0, 5)
      )
    ),
    verbose = FALSE
  )
  expect_true(any(grepl("ignored missing features", warnings_seen)))
  expect_equal(unname(out$percent.ok), c(10, 0, 5, 0))
})

test_that("RunCellQC appends feature-QC arguments after legacy arguments", {
  arguments <- names(formals(RunCellQC))
  expect_lt(
    match("ribo_mito_ratio_range", arguments),
    match("hb_range", arguments)
  )
  expect_identical(
    tail(setdiff(arguments, "srt"), 4),
    c("hb_range", "hb_pattern", "hb_gene", "qc_features")
  )
})

test_that("Runscds cxds path does not run hybrid backend", {
  skip_if_not_installed("scds")
  skip_if_not_installed("SingleCellExperiment")

  counts <- Matrix::Matrix(
    c(
      1,
      0,
      2,
      0,
      0,
      3,
      0,
      4,
      5,
      0,
      0,
      6
    ),
    nrow = 3,
    byrow = TRUE,
    sparse = TRUE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)

  testthat::local_mocked_bindings(
    cxds = function(sce, ...) {
      sce[["cxds_score"]] <- seq_len(ncol(sce))
      sce
    },
    cxds_bcds_hybrid = function(...) {
      stop("hybrid backend should not be called")
    },
    .package = "scds"
  )

  out <- suppressWarnings(
    Runscds(
      srt,
      method = "cxds",
      db_rate = 0.5,
      data_type = "raw_counts",
      verbose = FALSE
    )
  )

  expect_true("db.scds_cxds_score" %in% colnames(out[[]]))
  expect_true("db.scds_cxds_class" %in% colnames(out[[]]))
  expect_false("db.scds_hybrid_score" %in% colnames(out[[]]))
})

test_that("Runscds bcds supports the current xgboost interface", {
  skip_if_not_installed("scds")
  skip_if_not_installed("xgboost")

  set.seed(42)
  counts <- Matrix::rsparsematrix(30, 20, density = 0.35)
  counts@x <- pmax(1, round(abs(counts@x) * 4))
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)

  out <- suppressWarnings(
    Runscds(
      srt,
      method = "bcds",
      db_rate = 0.1,
      data_type = "raw_counts",
      ntop = 20,
      nmax = 2,
      verbose = FALSE
    )
  )

  expect_true(all(is.finite(out$db.scds_bcds_score)))
  expect_setequal(unique(out$db.scds_bcds_class), c("singlet", "doublet"))
})

test_that("RunScrublet passes integer PCA component arguments", {
  counts <- Matrix::Matrix(
    c(
      1,
      0,
      2,
      0,
      0,
      3,
      0,
      4,
      5,
      0,
      0,
      6
    ),
    nrow = 3,
    byrow = TRUE,
    sparse = TRUE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)

  observed <- new.env(parent = emptyenv())
  scrub <- new.env(parent = emptyenv())
  scrub$threshold_ <- 0.5
  scrub$scrub_doublets <- function(...) {
    observed$args <- list(...)
    list(rep(0.1, ncol(srt)), rep(FALSE, ncol(srt)))
  }
  scrublet <- list(
    Scrublet = function(...) {
      observed$constructor_args <- list(...)
      scrub
    }
  )

  testthat::local_mocked_bindings(
    PrepareEnv = function(...) invisible(NULL),
    check_python = function(...) invisible(TRUE),
    CheckDataType = function(...) "raw_counts",
    .package = "scop"
  )
  testthat::local_mocked_bindings(
    import = function(name, ...) {
      expect_identical(name, "scrublet")
      scrublet
    },
    py_has_attr = function(x, name) TRUE,
    py_to_r = function(x) x,
    .package = "reticulate"
  )

  out <- RunScrublet(
    srt,
    db_rate = 0.01,
    n_prin_comps = 10,
    min_counts = 1,
    min_cells = 1,
    data_type = "raw_counts",
    verbose = FALSE
  )

  expect_type(observed$args$n_prin_comps, "integer")
  expect_type(observed$args$min_counts, "integer")
  expect_type(observed$args$min_cells, "integer")
  expect_s4_class(observed$constructor_args[[1]], "sparseMatrix")
  expect_equal(dim(observed$constructor_args[[1]]), c(ncol(srt), nrow(srt)))
  expect_true("db.Scrublet_score" %in% colnames(out[[]]))
})

test_that("RunDoubletCalling dispatches to Run-prefixed backends", {
  counts <- methods::as(
    Matrix::Matrix(
      matrix(c(1, 0, 2, 3), nrow = 2),
      sparse = TRUE
    ),
    "generalMatrix"
  )
  rownames(counts) <- c("g1", "g2")
  colnames(counts) <- c("c1", "c2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  observed <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    RunScrublet = function(object, db_rate, data_type, ...) {
      srt <- object
      observed$db_rate <- db_rate
      observed$data_type <- data_type
      srt$dispatch <- "RunScrublet"
      srt
    },
    .package = "scop"
  )

  out <- RunDoubletCalling(
    srt,
    db_method = "Scrublet",
    db_rate = 0.02,
    data_type = "raw_counts",
    verbose = FALSE
  )

  expect_identical(observed$db_rate, 0.02)
  expect_identical(observed$data_type, "raw_counts")
  expect_identical(unique(out$dispatch), "RunScrublet")
})

test_that("RunDoubletCalling forwards the data object under one name only", {
  counts <- methods::as(
    Matrix::Matrix(
      matrix(c(1, 0, 2, 3), nrow = 2),
      sparse = TRUE
    ),
    "generalMatrix"
  )
  rownames(counts) <- c("g1", "g2")
  colnames(counts) <- c("c1", "c2")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  observed <- new.env(parent = emptyenv())

  testthat::local_mocked_bindings(
    RunScrublet = function(...) {
      observed$args <- list(...)
      observed$args[["object"]]
    },
    Runscds = function(...) {
      observed$args <- list(...)
      observed$args[["object"]]
    },
    .package = "scop"
  )

  for (db_method in c("Scrublet", "scds_cxds")) {
    observed$args <- NULL
    out <- RunDoubletCalling(
      object = srt,
      db_method = db_method,
      db_rate = 0.02,
      data_type = "raw_counts",
      verbose = FALSE
    )

    expect_false("srt" %in% names(observed$args), info = db_method)
    expect_identical(observed$args[["object"]], srt, info = db_method)
    expect_identical(
      observed$args[["method"]],
      if (db_method == "scds_cxds") "cxds",
      info = db_method
    )
    expect_identical(out, srt, info = db_method)
  }

  observed$args <- NULL
  expect_warning(
    out <- RunDoubletCalling(
      srt = srt,
      db_method = "Scrublet",
      db_rate = 0.02,
      data_type = "raw_counts",
      verbose = FALSE
    ),
    "deprecated"
  )

  expect_false("srt" %in% names(observed$args))
  expect_identical(observed$args[["object"]], srt)
  expect_identical(out, srt)
})

test_that("deprecated doublet callers forward to Run-prefixed replacements", {
  testthat::local_mocked_bindings(
    RunscDblFinder = function(...) "RunscDblFinder",
    Runscds = function(...) "Runscds",
    RunScrublet = function(...) "RunScrublet",
    RunDoubletDetection = function(...) "RunDoubletDetection",
    .package = "scop"
  )

  expect_warning(
    expect_identical(db_scDblFinder(value = 1), "RunscDblFinder"),
    "removed in scop 1.0.0"
  )
  expect_warning(
    expect_identical(db_scds(value = 1), "Runscds"),
    "removed in scop 1.0.0"
  )
  expect_warning(
    expect_identical(db_Scrublet(value = 1), "RunScrublet"),
    "removed in scop 1.0.0"
  )
  expect_warning(
    expect_identical(db_DoubletDetection(value = 1), "RunDoubletDetection"),
    "removed in scop 1.0.0"
  )
})
