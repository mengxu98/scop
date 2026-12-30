test_that("FindAllMarkers probes Presto only after support checks and before marker context", {
  native_all_markers <- get("FindAllMarkers.Seurat", asNamespace("scop"))
  fallback <- data.frame(path = "Seurat", stringsAsFactors = FALSE)
  events <- character()

  testthat::local_mocked_bindings(
    marker_assay_is_chromatin = function(...) {
      events <<- c(events, "chromatin")
      FALSE
    },
    marker_all_supported = function(test.use, ...) {
      events <<- c(events, "supported")
      identical(test.use, "wilcox")
    },
    check_r = function(packages, install = TRUE, verbose = TRUE) {
      if (identical(packages, "presto")) {
        events <<- c(events, "presto")
        return(c(presto = FALSE))
      }
      TRUE
    },
    marker_context = function(...) {
      events <<- c(events, "context")
      stop("marker context should not be materialized without Presto")
    },
    get_namespace_fun = function(package, fun) {
      expect_identical(package, "Seurat")
      expect_identical(fun, "FindAllMarkers")
      function(...) fallback
    },
    .package = "scop"
  )

  supported <- native_all_markers(
    object = NULL,
    test.use = "wilcox",
    verbose = FALSE
  )
  expect_identical(supported, fallback)
  expect_identical(events, c("chromatin", "supported", "presto"))

  events <- character()
  unsupported <- native_all_markers(
    object = NULL,
    test.use = "roc",
    verbose = FALSE
  )
  expect_identical(unsupported, fallback)
  expect_identical(events, c("chromatin", "supported"))
})

mock_cellchat_presto <- function(identify) {
  installs <- logical()
  testthat::local_mocked_bindings(
    check_r = function(packages, install = TRUE, verbose = TRUE) {
      if (identical(packages, "immunogenomics/presto")) {
        installs <<- c(installs, install)
        return(c(presto = TRUE))
      }
      TRUE
    },
    get_namespace_fun = function(package, fun) {
      expect_identical(package, "CellChat")
      expect_identical(fun, "identifyOverExpressedGenes")
      identify
    },
    validate_cc_input = function(...) stop("input validation reached"),
    .package = "scop",
    .env = parent.frame()
  )
  function() installs
}

test_that("RunCellChat requests Presto only for a supported fast path", {
  installs <- mock_cellchat_presto(function(object, do.fast = FALSE) object)

  expect_error(
    RunCellChat(NULL, group.by = "group", do.fast = FALSE, verbose = FALSE),
    "input validation reached"
  )
  expect_length(installs(), 0L)
  expect_error(
    RunCellChat(NULL, group.by = "group", do.fast = TRUE, verbose = FALSE),
    "input validation reached"
  )
  expect_identical(installs(), TRUE)
})

test_that("RunCellChat fails before its fast path when Presto installation fails", {
  testthat::local_mocked_bindings(
    check_r = function(packages, install = TRUE, verbose = TRUE) {
      if (identical(packages, "immunogenomics/presto")) {
        expect_true(install)
        return(c(presto = FALSE))
      }
      TRUE
    },
    get_namespace_fun = function(package, fun) {
      expect_identical(package, "CellChat")
      function(object, do.fast = FALSE) object
    },
    validate_cc_input = function(...) stop("input validation reached"),
    .package = "scop"
  )

  expect_error(
    RunCellChat(NULL, group.by = "group", do.fast = TRUE, verbose = FALSE),
    "optional.*presto.*do.fast.*unavailable"
  )
})

test_that("RunCellChat skips the Presto request when the backend has no fast path", {
  installs <- mock_cellchat_presto(function(object) object)

  expect_error(
    RunCellChat(NULL, group.by = "group", do.fast = TRUE, verbose = FALSE),
    "input validation reached"
  )
  expect_length(installs(), 0L)
})

test_that("automatic marker fast paths fall back without installing Presto", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  set.seed(6)
  counts <- Matrix::rsparsematrix(
    30,
    16,
    density = 0.2,
    rand.x = function(n) stats::rpois(n, 2) + 1
  )
  dimnames(counts) <- list(paste0("g", 1:30), paste0("c", 1:16))
  srt <- Seurat::CreateSeuratObject(counts)
  srt <- get("NormalizeData.Seurat", asNamespace("Seurat"))(
    srt,
    verbose = FALSE
  )
  SeuratObject::Idents(srt) <- factor(rep(c("A", "B"), each = 8))

  pair_fallback <- data.frame(path = "pair")
  all_fallback <- data.frame(path = "all")
  requests <- list()
  testthat::local_mocked_bindings(
    check_r = function(packages, install = TRUE, verbose = TRUE) {
      if (identical(packages, "presto")) {
        requests[[length(requests) + 1L]] <<- list(
          packages = packages,
          install = install
        )
        return(c(presto = FALSE))
      }
      TRUE
    },
    get_namespace_fun = function(package, fun) {
      expect_identical(package, "Seurat")
      switch(
        fun,
        FindMarkers.Seurat = function(...) pair_fallback,
        FindAllMarkers = function(...) all_fallback,
        stop("unexpected Seurat fallback")
      )
    },
    .package = "scop"
  )

  pair <- scop::FindMarkers(
    srt,
    cells.1 = colnames(srt)[1:8],
    cells.2 = colnames(srt)[9:16],
    logfc.threshold = 0,
    min.pct = 0,
    verbose = FALSE
  )
  expect_length(requests, 1L)
  all_markers <- scop::FindAllMarkers(
    srt,
    logfc.threshold = 0,
    min.pct = 0,
    return.thresh = 1,
    verbose = FALSE
  )
  expect_length(requests, 2L)

  expect_identical(pair, pair_fallback)
  expect_identical(all_markers, all_fallback)
  expect_true(all(vapply(
    requests,
    function(x) identical(x$packages, "presto"),
    logical(1)
  )))
  expect_true(all(!vapply(requests, `[[`, logical(1), "install")))
})

test_that("the installed runtime Presto backend resolves and executes its current API", {
  skip_if_not_installed("Matrix")
  skip_if_not_installed("presto")

  presto_fun <- get_namespace_fun("presto", "wilcoxauc")
  skip_if(
    !is.function(presto_fun),
    "The runtime-optional Presto backend is unavailable"
  )

  expression <- Matrix::Matrix(
    matrix(
      c(
        8,
        7,
        9,
        1,
        0,
        2,
        0,
        1,
        0,
        7,
        8,
        9,
        2,
        2,
        3,
        2,
        3,
        2
      ),
      nrow = 3,
      byrow = TRUE,
      dimnames = list(paste0("g", 1:3), paste0("c", 1:6))
    ),
    sparse = TRUE
  )
  result <- presto_fun(
    X = expression,
    y = factor(rep(c("A", "B"), each = 3)),
    verbose = FALSE
  )

  expect_s3_class(result, "data.frame")
  expect_setequal(unique(as.character(result$group)), c("A", "B"))
  expect_true(all(c("feature", "group", "pval", "padj") %in% colnames(result)))
  expect_setequal(unique(result$feature), rownames(expression))
})

test_that("the installed runtime Presto backend drives SCOP marker entry points", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  skip_if_not_installed("presto")

  presto_fun <- get_namespace_fun("presto", "wilcoxauc")
  skip_if(
    !is.function(presto_fun),
    "The runtime-optional Presto backend is unavailable"
  )

  set.seed(16)
  counts <- Matrix::rsparsematrix(
    40,
    20,
    density = 0.25,
    rand.x = function(n) stats::rpois(n, 2) + 1
  )
  dimnames(counts) <- list(paste0("g", 1:40), paste0("c", 1:20))
  object <- Seurat::CreateSeuratObject(counts)
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  SeuratObject::Idents(object) <- factor(rep(c("A", "B"), each = 10))

  resolve_backend <- get_namespace_fun
  presto_calls <- 0L
  testthat::local_mocked_bindings(
    get_namespace_fun = function(pkg, fun) {
      if (identical(pkg, "presto") && identical(fun, "wilcoxauc")) {
        return(function(...) {
          presto_calls <<- presto_calls + 1L
          presto_fun(...)
        })
      }
      resolve_backend(pkg, fun)
    },
    .package = "scop"
  )

  pair <- scop::FindMarkers(
    object,
    cells.1 = colnames(object)[1:10],
    cells.2 = colnames(object)[11:20],
    logfc.threshold = 0,
    min.pct = 0,
    verbose = FALSE
  )
  expect_gt(presto_calls, 0L)
  all_markers <- scop::FindAllMarkers(
    object,
    logfc.threshold = 0,
    min.pct = 0,
    return.thresh = 1,
    verbose = FALSE
  )

  expect_s3_class(pair, "data.frame")
  expect_s3_class(all_markers, "data.frame")
  expect_true(all(c("p_val", "p_val_adj") %in% colnames(pair)))
  expect_true(all(
    c("gene", "cluster", "p_val", "p_val_adj") %in% colnames(all_markers)
  ))
  X_mat <- SeuratObject::LayerData(object, layer = "data")
  grp <- SeuratObject::Idents(object)
  ref_p <- vapply(
    seq_len(nrow(all_markers)),
    function(k) {
      v <- as.numeric(X_mat[all_markers$gene[k], ])
      in_g <- grp == all_markers$cluster[k]
      stats::wilcox.test(v[in_g], v[!in_g], exact = FALSE)$p.value
    },
    numeric(1)
  )
  native_base <- wilcox_rank_sum_filtered_csc_cpp(
    X_mat,
    as.integer(grp),
    nlevels(grp),
    seq_len(nrow(X_mat)),
    1L
  )
  pos <- cbind(
    match(all_markers$gene, rownames(X_mat)),
    match(all_markers$cluster, levels(grp))
  )
  expect_equal(native_base[pos], ref_p, tolerance = 1e-12)
  ref <- presto_fun(X_mat, grp)
  idx <- match(
    paste(all_markers$gene, all_markers$cluster),
    paste(ref$feature, ref$group)
  )
  expect_false(anyNA(idx))
  expect_equal(all_markers$p_val, ref$pval[idx], tolerance = 1e-12)
})

test_that("optional GitHub backends stay out of the package metadata", {
  description_path <- system.file("DESCRIPTION", package = "scop")
  expect_true(nzchar(description_path))
  description <- read.dcf(description_path)[1, ]
  dependency_fields <- intersect(
    c("Depends", "Imports", "Suggests"),
    names(description)
  )
  dependencies <- unlist(strsplit(
    paste(description[dependency_fields], collapse = ","),
    ",",
    fixed = TRUE
  ))
  dependencies <- trimws(sub("\\s*\\(.*$", "", dependencies))

  expect_false("presto" %in% dependencies)
  expect_false("Remotes" %in% names(description))
  imports <- trimws(strsplit(description[["Imports"]], ",", fixed = TRUE)[[1]])
  expect_true(all(
    c("thisplot", "thisutils") %in% sub("\\s*\\(.*$", "", imports)
  ))
})

test_that("marker p-values do not depend on Presto result grouping order", {
  x <- Matrix::Matrix(
    matrix(
      log1p(c(2, 0, 3, 0, 2, 5, 0, 3, 0, 2, 5, 3)),
      2L,
      dimnames = list(c("g1", "g2"), NULL)
    ),
    sparse = TRUE
  )
  group <- factor(rep(c("A", "B"), each = 3L), levels = c("B", "A"))
  ctx <- list(
    data = x,
    group = group,
    labels = levels(group),
    sizes = c(3L, 3L),
    cells = 6L,
    features = rownames(x),
    feature_count = 2L,
    fc_name = "fc"
  )
  result <- data.frame(
    group = c("A", "B", "A", "B"),
    feature = c("g2", "g1", "g1", "g2"),
    pval = c(0.05, 0.15, 0.25, 0.35)
  )
  run <- function(p) {
    marker_all_from_context(
      ctx,
      function(...) p,
      1L,
      0,
      0,
      0,
      FALSE,
      1,
      2
    )
  }
  got <- run(result)
  expect_identical(
    got,
    run(rbind(
      result,
      data.frame(
        group = NA_character_,
        feature = NA_character_,
        pval = NA_real_
      )
    ))
  )
  expect_identical(got$p_val, c(0.15, 0.35, 0.05, 0.25))
})

test_that("wilcox_rank_sum_filtered_csc_cpp validates NA/duplicate indices and negative values", {
  x <- Matrix::Matrix(matrix(c(0, 2, 0, 3, 1, 0, 4, 0), 2L), sparse = TRUE)
  expect_error(
    wilcox_rank_sum_filtered_csc_cpp(x, c(1L, 1L, 2L, 2L), 2L, c(1L, 1L), 3L),
    "unique"
  )
  expect_error(
    wilcox_rank_sum_filtered_csc_cpp(
      x,
      c(1L, 1L, 2L, 2L),
      2L,
      c(NA_integer_),
      3L
    ),
    "bounds"
  )
  x_neg <- x
  x_neg@x[1L] <- -1
  expect_error(
    wilcox_rank_sum_filtered_csc_cpp(x_neg, c(1L, 1L, 2L, 2L), 2L, 1:2, 3L),
    "non-negative"
  )
})

test_that("native and disk Wilcoxon follow the installed sparse Presto tie rules", {
  skip_if_not_installed("presto")
  wilcoxauc <- get_namespace_fun("presto", "wilcoxauc")
  for (n in c(24L, 384L)) {
    g <- factor(rep(1:3, each = n / 3L))
    x <- rbind(
      top = rep(c(0, 1, 2), each = n / 3L),
      near = rep(c(1, 1 + 2e-8, 3), each = n / 3L),
      ties = rep(c(0, 1, 1, 2, 2, 3), length.out = n),
      binary = as.numeric(g == 2),
      constant = rep(1, n)
    )
    colnames(x) <- paste0("c", seq_len(n))
    m <- methods::as(x, "dgCMatrix")
    m@x[1L] <- 0
    ref <- wilcoxauc(m, g)
    expected <- matrix(
      ref$pval[match(
        paste(rep(rownames(x), nlevels(g)), rep(levels(g), each = nrow(x))),
        paste(ref$feature, ref$group)
      )],
      nrow = nrow(x)
    )
    expect_false(anyNA(expected))
    code <- RunDEtestPrestoReference()
    native <- wilcox_rank_sum_filtered_csc_cpp(
      m,
      as.integer(g),
      nlevels(g),
      seq_len(nrow(m)),
      code
    )
    expect_equal(unname(native), expected, tolerance = 1e-12)
    d <- thismatrix::write_disk_matrix(
      m,
      withr::local_tempfile(),
      dtype = "float64",
      block_cols = 8L
    )
    disk <- thismatrix::disk_wilcox_markers(d, g, reference = code, cores = 4L)
    expect_equal(unname(disk), expected, tolerance = 1e-12)
  }
})
