test_that("FindAllMarkers respects the feature and cell maps of a partial RNA layer", {
  skip_if_not_installed("Seurat", "5.0.0")
  skip_if_not_installed("presto")

  set.seed(1234)
  counts <- Matrix::Matrix(matrix(rpois(80 * 40, 2), 80, 40), sparse = TRUE)
  dimnames(counts) <- list(paste0("g", seq_len(80)), paste0("c", seq_len(40)))
  object <- Seurat::CreateSeuratObject(counts)
  object <- NormalizeData(object, verbose = FALSE)
  object$group <- rep(c("A", "B"), each = 20)
  data <- SeuratObject::LayerData(object, assay = "RNA", layer = "data")
  data <- data[60:1, c(35:21, 15:1)]
  object <- suppressWarnings(SeuratObject::SetAssayData(
    object,
    assay = "RNA",
    layer = "data",
    new.data = data
  ))
  expect_true(methods::validObject(object))
  expect_equal(
    marker_get_data(object, object[["RNA"]], "data"),
    SeuratObject::LayerData(object, assay = "RNA", layer = "data")
  )
  args <- list(
    object = object,
    assay = "RNA",
    group.by = "group",
    features = rownames(data),
    min.pct = 0,
    logfc.threshold = 0,
    return.thresh = Inf,
    verbose = FALSE
  )
  actual <- do.call(scop::FindAllMarkers, args)
  expect_gt(nrow(actual), 0)
  args$object <- subset(object, cells = colnames(data))
  expect_equal(
    actual,
    do.call(seurat_reference_find_all_markers, args),
    tolerance = 1e-10
  )
})

test_that("RunDEtest uses scop FindMarkers-compatible sparse Wilcoxon path", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  set.seed(1)
  counts <- Matrix::Matrix(rpois(80 * 30, lambda = 1), nrow = 80, sparse = TRUE)
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  SeuratObject::Idents(srt) <- rep(c("A", "B"), each = 15)

  cells1 <- colnames(srt)[1:15]
  cells2 <- colnames(srt)[16:30]
  features <- rownames(srt)[1:50]

  seurat_fm <- get("FindMarkers.Seurat", asNamespace("Seurat"))(
    srt,
    ident.1 = "A",
    ident.2 = "B",
    features = features,
    logfc.threshold = 0,
    min.pct = 0,
    only.pos = FALSE,
    verbose = FALSE
  )
  scop_fm <- scop::FindMarkers(
    srt,
    ident.1 = "A",
    ident.2 = "B",
    features = features,
    logfc.threshold = 0,
    min.pct = 0,
    only.pos = FALSE,
    verbose = FALSE
  )
  cell_fm <- scop::FindMarkers(
    srt,
    cells.1 = cells1,
    cells.2 = cells2,
    features = features,
    logfc.threshold = 0,
    min.pct = 0,
    only.pos = FALSE
  )
  out <- RunDEtest(
    srt,
    cells1 = cells1,
    cells2 = cells2,
    features = features,
    fc.threshold = 1,
    min.pct = 0,
    only.pos = FALSE,
    verbose = FALSE
  )
  markers <- out@tools$DEtest_custom$AllMarkers_wilcox

  expect_equal(scop_fm, seurat_fm)
  expect_equal(cell_fm, scop_fm)
  expect_identical(rownames(cell_fm), markers$gene)
  expect_equal(cell_fm$p_val, markers$p_val, tolerance = 1e-12)
  expect_equal(cell_fm$avg_log2FC, markers$avg_log2FC, tolerance = 1e-12)
  expect_equal(cell_fm$pct.1, markers$pct.1, tolerance = 0)
  expect_equal(cell_fm$pct.2, markers$pct.2, tolerance = 0)
})

test_that("RunDEtest dispatches named and positional Seurat inputs consistently", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  set.seed(10)
  counts <- Matrix::Matrix(rpois(40 * 12, lambda = 2), nrow = 40, sparse = TRUE)
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  object <- Seurat::CreateSeuratObject(counts)
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  cells1 <- colnames(object)[1:6]
  cells2 <- colnames(object)[7:12]
  features <- rownames(object)[1:30]
  args <- list(
    cells1 = cells1,
    cells2 = cells2,
    features = features,
    fc.threshold = 1,
    min.pct = 0,
    only.pos = FALSE,
    verbose = FALSE
  )

  by_object <- do.call(RunDEtest, c(list(object = object), args))
  by_position <- do.call(RunDEtest, c(list(object), args))
  direct <- do.call(RunDEtest.Seurat, c(list(object = object), args))
  expect_error(do.call(RunDEtest, c(list(srt = object), args)), "srt.*object")

  expect_identical(
    by_object@tools$DEtest_custom$AllMarkers_wilcox,
    by_position@tools$DEtest_custom$AllMarkers_wilcox
  )
  expect_identical(
    by_object@tools$DEtest_custom$AllMarkers_wilcox,
    direct@tools$DEtest_custom$AllMarkers_wilcox
  )
  expect_error(
    RunDEtest(object = NULL, srt = object),
    "srt.*object"
  )
  expect_error(RunDEtest(), "no applicable method")
})

test_that("FindMarkers native branches exactly match the Seurat method", {
  set.seed(20260909)
  counts <- Matrix::rsparsematrix(
    300,
    150,
    density = 0.1,
    rand.x = function(n) stats::rpois(n, 2) + 1
  )
  dimnames(counts) <- list(paste0("g", 1:300), paste0("c", 1:150))
  object <- Seurat::CreateSeuratObject(counts)
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  SeuratObject::Idents(object) <- factor(rep(c("A", "B", "C"), each = 50))
  seurat_method <- get("FindMarkers.Seurat", asNamespace("Seurat"))
  cases <- list(
    list(ident.1 = "A"),
    list(ident.1 = "A", ident.2 = c("B", "C")),
    list(ident.1 = "A", min.diff.pct = 0.05),
    list(ident.1 = "A", max.cells.per.ident = 25, random.seed = 8),
    list(ident.1 = "A", min.cells.group = 5, min.cells.feature = 5),
    list(ident.1 = "A", only.pos = TRUE),
    list(ident.1 = "A", features = paste0("g", 1:80)),
    list(ident.1 = "A", slot = "counts")
  )
  for (case in cases) {
    args <- c(
      list(object = object, logfc.threshold = 0, min.pct = 0, verbose = FALSE),
      case
    )
    expect_equal(
      do.call(scop::FindMarkers, args),
      do.call(seurat_method, args),
      tolerance = 1e-12
    )
  }
})

test_that("RunDEtest exports internal marker workers to parallel processes", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  set.seed(2)
  counts <- Matrix::Matrix(rpois(50 * 30, lambda = 2), nrow = 50, sparse = TRUE)
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$group <- rep(c("A", "B", "C"), each = 10)

  out <- RunDEtest(
    srt,
    group.by = "group",
    markers_type = "paired",
    features = rownames(srt)[1:30],
    cores = 2,
    fc.threshold = 1,
    min.pct = 0,
    only.pos = FALSE,
    verbose = FALSE
  )

  markers <- out@tools$DEtest_group$PairedMarkers_wilcox
  expect_s3_class(markers, "data.frame")
  expect_true(all(c("gene", "group1", "group2") %in% colnames(markers)))
  reference <- get("FindMarkers.Seurat", asNamespace("Seurat"))(
    srt,
    ident.1 = colnames(srt)[srt$group == "A"],
    ident.2 = colnames(srt)[srt$group == "B"],
    features = rownames(srt)[1:30],
    logfc.threshold = 0,
    min.pct = 0,
    only.pos = FALSE,
    verbose = FALSE
  )
  reference$p_val_adj <- stats::p.adjust(reference$p_val, method = "bonferroni")
  actual <- markers[markers$group1 == "A" & markers$group2 == "B", ]
  expect_identical(actual$gene, rownames(reference))
  columns <- c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")
  actual <- actual[, columns]
  reference <- reference[, columns]
  rownames(actual) <- rownames(reference) <- NULL
  expect_equal(actual, reference, tolerance = 1e-12)
})

test_that("supported RunDEtest Wilcoxon branches stay on the scop backend", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  skip_if_not_installed("presto")

  set.seed(3)
  counts <- Matrix::rsparsematrix(
    100,
    48,
    density = 0.15,
    rand.x = function(n) stats::rpois(n, 2) + 1
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$group <- factor(rep(c("A", "B"), each = 24))
  srt$batch <- factor(rep(rep(c("x", "y"), each = 12), 2))
  SeuratObject::Idents(srt) <- srt$group
  cells1 <- colnames(srt)[srt$group == "A"]
  cells2 <- colnames(srt)[srt$group == "B"]
  features <- rownames(srt)[1:60]

  metap_fun <- get("metap", asNamespace("scop"))
  combine_pvalues_r <- function(pvalues, method) {
    apply(as.matrix(pvalues), 1, function(x) metap_fun(x, method = method)$p)
  }

  testthat::local_mocked_bindings(
    FindMarkers = function(...) stop("Seurat marker backend was reached"),
    .package = "Seurat"
  )
  testthat::local_mocked_bindings(
    combine_conserved_pvalues_cpp = combine_pvalues_r,
    .package = "scop"
  )

  expect_no_error(
    pair <- scop::FindMarkers(
      object = srt,
      assay = "RNA",
      layer = "data",
      cells.1 = cells1,
      cells.2 = cells2,
      features = features,
      test.use = "wilcox",
      logfc.threshold = 0,
      base = 2,
      min.pct = 0,
      min.diff.pct = -Inf,
      max.cells.per.ident = Inf,
      min.cells.feature = 3,
      min.cells.group = 3,
      latent.vars = NULL,
      only.pos = FALSE,
      norm.method = "LogNormalize",
      pseudocount.use = 1,
      mean.fxn = NULL,
      verbose = FALSE
    )
  )
  expect_s3_class(pair, "data.frame")

  expect_no_error(
    conserved <- get("FindConservedMarkers2", asNamespace("scop"))(
      object = srt,
      grouping.var = "batch",
      cells.1 = cells1,
      cells.2 = cells2,
      features = features,
      test.use = "wilcox",
      logfc.threshold = 0,
      min.pct = 0,
      only.pos = FALSE,
      verbose = FALSE
    )
  )
  expect_s3_class(conserved, "data.frame")

  for (markers_type in c("all", "paired", "conserved", "disturbed")) {
    args <- list(
      object = srt,
      group.by = "group",
      markers_type = markers_type,
      features = features,
      fc.threshold = 1,
      min.pct = 0,
      only.pos = FALSE,
      cores = 1,
      verbose = FALSE
    )
    if (markers_type %in% c("conserved", "disturbed")) {
      args[["grouping.var"]] <- "batch"
    }
    expect_no_error(do.call(
      get("RunDEtest.Seurat", asNamespace("scop")),
      args
    ))
  }
})

test_that("unsupported FindMarkers arguments still use the Seurat fallback", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  set.seed(4)
  counts <- Matrix::rsparsematrix(20, 12, density = 0.2)
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts)
  reached_seurat <- FALSE
  testthat::local_mocked_bindings(
    FindMarkers.Seurat = function(...) {
      reached_seurat <<- TRUE
      data.frame(row.names = rownames(srt)[1])
    },
    .package = "Seurat"
  )

  scop::FindMarkers(
    object = srt,
    assay = "RNA",
    layer = "counts",
    cells.1 = colnames(srt)[1:6],
    cells.2 = colnames(srt)[7:12],
    features = rownames(srt),
    test.use = "roc",
    logfc.threshold = 0,
    base = 2,
    min.pct = 0,
    min.diff.pct = -Inf,
    max.cells.per.ident = Inf,
    min.cells.feature = 3,
    min.cells.group = 3,
    latent.vars = NULL,
    only.pos = FALSE,
    norm.method = "LogNormalize",
    pseudocount.use = 1,
    mean.fxn = NULL,
    verbose = FALSE
  )

  expect_true(reached_seurat)
})

test_that("RunDEtest all-in-one fallback never installs missing Presto", {
  install_requested <- NULL
  context_materialized <- FALSE
  native_all_markers <- get("RunDEtestFindAllMarkers", asNamespace("scop"))

  testthat::local_mocked_bindings(
    marker_assay_is_chromatin = function(...) FALSE,
    marker_context = function(...) {
      context_materialized <<- TRUE
      stop("marker context should not be materialized without Presto")
    },
    check_r = function(packages, install = TRUE, verbose = TRUE) {
      if (identical(packages, "presto")) {
        install_requested <<- install
        return(c(presto = FALSE))
      }
      TRUE
    },
    .package = "scop"
  )

  expect_null(native_all_markers(
    srt = NULL,
    assay = "RNA",
    layer = "data",
    cell_group = factor(c("A", "B")),
    features = NULL,
    test.use = "roc",
    logfc.threshold = 0,
    base = 2,
    min.pct = 0,
    min.diff.pct = -Inf,
    min.cells.feature = 3,
    min.cells.group = 3,
    latent.vars = NULL,
    only.pos = FALSE,
    norm.method = "LogNormalize",
    pseudocount.use = 1,
    mean.fxn = NULL,
    p.adjust.method = "bonferroni"
  ))
  expect_null(install_requested)
  expect_false(context_materialized)

  expect_null(native_all_markers(
    srt = NULL,
    assay = "RNA",
    layer = "data",
    cell_group = factor(c("A", "B")),
    features = NULL,
    test.use = "wilcox",
    logfc.threshold = 0,
    base = 2,
    min.pct = 0,
    min.diff.pct = -Inf,
    min.cells.feature = 3,
    min.cells.group = 3,
    latent.vars = NULL,
    only.pos = FALSE,
    norm.method = "LogNormalize",
    pseudocount.use = 1,
    mean.fxn = NULL,
    p.adjust.method = "bonferroni"
  ))
  expect_false(install_requested)
  expect_false(context_materialized)
})

test_that("RunDEtest all-in-one markers match the pairwise scop backend", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  skip_if_not_installed("presto")

  set.seed(5)
  counts <- Matrix::rsparsematrix(
    120,
    60,
    density = 0.15,
    rand.x = function(n) stats::rpois(n, 2) + 1
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  cell_group <- factor(rep(c("A", "B", "C"), each = 20))
  names(cell_group) <- colnames(srt)
  features <- rownames(srt)[1:80]

  native_all_markers <- get("RunDEtestFindAllMarkers", asNamespace("scop"))
  native_args <- list(
    srt = srt,
    assay = "RNA",
    layer = "data",
    cell_group = cell_group,
    features = features,
    test.use = "wilcox",
    logfc.threshold = 0,
    base = 2,
    min.pct = 0,
    min.diff.pct = -Inf,
    min.cells.feature = 3,
    min.cells.group = 3,
    latent.vars = NULL,
    only.pos = FALSE,
    norm.method = "LogNormalize",
    pseudocount.use = 1,
    mean.fxn = NULL,
    p.adjust.method = "bonferroni"
  )
  all_in_one <- do.call(native_all_markers, native_args)
  pairwise <- lapply(levels(cell_group), function(group) {
    markers <- scop::FindMarkers(
      object = srt,
      assay = "RNA",
      layer = "data",
      cells.1 = names(cell_group)[cell_group == group],
      cells.2 = names(cell_group)[cell_group != group],
      features = features,
      test.use = "wilcox",
      logfc.threshold = 0,
      base = 2,
      min.pct = 0,
      min.diff.pct = -Inf,
      max.cells.per.ident = Inf,
      min.cells.feature = 3,
      min.cells.group = 3,
      latent.vars = NULL,
      only.pos = FALSE,
      norm.method = "LogNormalize",
      pseudocount.use = 1,
      mean.fxn = NULL,
      verbose = FALSE
    )
    markers$gene <- rownames(markers)
    markers$group1 <- factor(group, levels = levels(cell_group))
    markers$group2 <- "others"
    markers
  })
  pairwise <- do.call(rbind, pairwise)
  pairwise <- pairwise[, colnames(all_in_one), drop = FALSE]
  all_in_one <- all_in_one[order(all_in_one$group1, all_in_one$gene), ]
  pairwise <- pairwise[order(pairwise$group1, pairwise$gene), ]
  rownames(pairwise) <- NULL
  rownames(all_in_one) <- NULL

  expect_equal(all_in_one, pairwise, tolerance = 1e-12)
})

test_that("sparse rank sums preserve the asymptotic R Wilcoxon result", {
  set.seed(12)
  counts <- rbind(
    positive = c(rep(1, 64), rep(0, 64)),
    negative = c(rep(0, 64), rep(1, 64)),
    ties = sample(0:6, 128, replace = TRUE),
    imbalanced = log1p(rep(c(1e18, 1), each = 64L)),
    constant = rep(1, 128)
  )
  expected <- apply(counts, 1L, function(values) {
    left <- values[1:64]
    right <- values[65:128]
    if (sum(rank(values)[1:64]) > 64 * 129 / 2) {
      stats::wilcox.test(right, left)$p.value
    } else {
      stats::wilcox.test(left, right)$p.value
    }
  })
  reference <- if (stats::wilcox.test(65:128, 1:64)$p.value == 0) 2L else 1L
  expect_identical(
    run_sparse_wilcox(
      Matrix::Matrix(counts, sparse = TRUE),
      64L,
      cores = 1L,
      reference = reference
    ),
    expected
  )
  context <- list(
    data = Matrix::Matrix(counts, sparse = TRUE),
    group = factor(rep(c("A", "B"), each = 64L)),
    labels = c("A", "B"),
    sizes = c(64L, 64L),
    cells = 128L,
    features = rownames(counts),
    feature_count = nrow(counts),
    fc_name = "avg_log2FC"
  )
  markers <- marker_all_from_context(
    context,
    presto_fun = NULL,
    min.cells.group = 3L,
    min.pct = 0.1,
    min.diff.pct = -Inf,
    logfc.threshold = 0,
    only.pos = FALSE,
    return.thresh = Inf,
    base = 2,
    p.adjust.n = NULL
  )
  first_group <- markers[markers$cluster == "A", ]
  expect_identical(first_group$p_val, unname(expected[first_group$gene]))
  expect_equal(
    first_group$avg_log2FC[first_group$gene == "imbalanced"],
    log2((sum(expm1(counts["imbalanced", 1:64])) + 1) / 64) -
      log2((sum(expm1(counts["imbalanced", 65:128])) + 1) / 64),
    tolerance = 1e-12
  )
  expect_identical(
    first_group$p_val_adj,
    stats::p.adjust(first_group$p_val, method = "bonferroni")
  )
})

test_that("sparse Wilcoxon preserves marker results and small exact tests", {
  if (
    isTRUE(check_r("presto", install = FALSE, verbose = FALSE)[["presto"]]) ||
      isTRUE(check_r("limma", install = FALSE, verbose = FALSE)[["limma"]])
  ) {
    skip("Requires the base Wilcoxon backend")
  }
  batch <- rep(c("a", "b", "small"), c(120L, 120L, 18L))
  group <- rep(rep(c("A", "B", "C"), each = 40L), 2L)
  group <- c(group, rep(c("A", "B", "C"), each = 6L))
  counts <- outer(seq_len(15L), seq_along(group), function(i, j) (i * j) %% 7)
  counts[1:4, group == "A"] <- counts[1:4, group == "A"] + 25
  counts[5:8, group == "B"] <- counts[5:8, group == "B"] + 25
  counts[9:12, group == "C"] <- counts[9:12, group == "C"] + 25
  dimnames(counts) <- list(
    paste0("g", seq_len(nrow(counts))),
    paste0("c", seq_len(ncol(counts)))
  )
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  object$group <- group
  object$batch <- batch
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  run <- function(kind) {
    set.seed(29)
    out <- RunDEtest(
      object,
      group.by = "group",
      grouping.var = "batch",
      markers_type = kind,
      cores = 1L,
      verbose = FALSE
    )
    list(tools = out@tools, rng = .Random.seed)
  }
  reference <- local({
    testthat::local_mocked_bindings(
      RunDEtestBaseWilcoxData = function(...) NULL,
      .package = "scop"
    )
    list(conserved = run("conserved"), paired = run("paired"), all = run("all"))
  })
  visits <- pairs <- 0L
  grouped <- wilcox_rank_sum_by_group_sparse
  paired <- wilcox_rank_sum_by_pair_sparse
  testthat::local_mocked_bindings(
    wilcox_rank_sum_by_group_sparse = function(...) {
      visits <<- visits + 1L
      grouped(...)
    },
    wilcox_rank_sum_by_pair_sparse = function(...) {
      pairs <<- pairs + 1L
      paired(...)
    },
    .package = "scop"
  )
  expect_identical(run("conserved"), reference$conserved)
  expect_identical(visits, 2L)
  expect_identical(run("all"), reference$all)
  expect_identical(visits, 3L)
  expect_identical(run("paired"), reference$paired)
  expect_identical(pairs, 1L)
})

test_that("small sparse Wilcoxon comparisons preserve exact results and RNG", {
  skip_if(getRversion() < "4.6.0")
  set.seed(63)
  counts <- matrix(
    sample(0:6, 40L * 36L, replace = TRUE),
    40L,
    36L,
    dimnames = list(paste0("g", seq_len(40L)), paste0("c", seq_len(36L)))
  )
  counts[1:8, 1:13] <- counts[1:8, 1:13] + 20L
  counts[2, ] <- counts[1, ]
  counts[9:16, seq(1L, 18L, by = 2L)] <- counts[9:16, seq(1L, 18L, by = 2L)] +
    20L
  object <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  data <- GetAssayData5(object, assay = "RNA", layer = "data")
  left <- colnames(data)[1:13]
  right <- colnames(data)[14:36]
  actual <- RunDEtestSparseWilcoxMarkers(
    object,
    "RNA",
    "data",
    left,
    right,
    NULL,
    0.1,
    2,
    0.01,
    -Inf,
    Inf,
    3L,
    FALSE,
    1,
    1,
    FALSE,
    presto_fun = NULL,
    data.use = data
  )
  expected <- vapply(
    rownames(actual),
    function(id) {
      stats::wilcox.test(data[id, left], data[id, right])$p.value
    },
    numeric(1),
    USE.NAMES = FALSE
  )
  expect_true(all(c("g1", "g2") %in% rownames(actual)))
  expect_identical(actual$p_val, expected)
  columns <- c("avg_log2FC", "pct.1", "pct.2")
  reference <- Seurat::FoldChange(
    Seurat::GetAssay(object, "RNA"),
    cells.1 = left,
    cells.2 = right
  )
  expect_identical(actual[, columns], reference[rownames(actual), columns])
  expect_identical(RunDEtestBaseWilcoxData(object, "RNA", data = data), data)
  for (value in c(NA_real_, NaN, Inf, -Inf, -1, log(.Machine$double.xmax))) {
    data@x[[1L]] <- value
    expect_null(RunDEtestBaseWilcoxData(object, "RNA", data = data))
  }
  if (
    any(vapply(
      c("presto", "limma"),
      function(pkg) {
        isTRUE(check_r(pkg, install = FALSE, verbose = FALSE)[[pkg]])
      },
      logical(1)
    ))
  ) {
    return(invisible(NULL))
  }
  utils::data("panc8_sub", package = "scop", envir = environment())
  cells <- split(
    colnames(panc8_sub),
    list(panc8_sub$celltype, panc8_sub$tech),
    drop = TRUE
  )
  cells <- unlist(lapply(
    cells[grepl("^(alpha|beta)\\.", names(cells))],
    head,
    8L
  ))
  object <- Seurat::NormalizeData(
    panc8_sub[head(rownames(panc8_sub), 500L), cells],
    verbose = FALSE
  )
  object$tech[1L] <- NA
  a <- list(
    object = object,
    group.by = "celltype",
    grouping.var = "tech",
    markers_type = "disturbed",
    cores = 1L,
    verbose = FALSE
  )
  set.seed(991)
  reference <- local({
    testthat::local_mocked_bindings(
      RunDEtestBaseWilcoxData = function(...) NULL,
      .package = "scop"
    )
    do.call(RunDEtest, a)
  })
  expected_seed <- .Random.seed
  set.seed(991)
  result <- do.call(RunDEtest, a)
  expect_gt(nrow(result@tools$DEtest_celltype$DisturbedMarkers_wilcox), 0L)
  expect_identical(result@tools, reference@tools)
  expect_identical(result@meta.data, reference@meta.data)
  expect_identical(.Random.seed, expected_seed)
})

test_that("expressed marker summaries use the same cutoff for sums and detection", {
  expr <- matrix(
    rep(c(-2, 0, 0.5, 2, 0, 1, -1, 3), length.out = 35),
    5L,
    dimnames = list(paste0("g", 1:5), paste0("c", 1:7))
  )
  expr[5L, ] <- 0
  sparse <- methods::as(Matrix::Matrix(expr, sparse = TRUE), "dgCMatrix")
  sparse@x[c(1L, 9L)] <- 0
  expr <- as.matrix(sparse)
  genes <- rownames(expr)[5:1]
  cells <- colnames(expr)[c(7, 1, 6, 4)]
  for (layer in c("counts", "data")) {
    for (cutoff in c(0, 0.5, 1, 3)) {
      selected <- expr[genes, cells, drop = FALSE]
      detected <- selected > cutoff
      selected[!detected] <- NA_real_
      if (layer == "data") {
        selected <- expm1(selected)
      }
      expected <- list(
        mean = log2(rowMeans(selected, na.rm = TRUE) + 1),
        pct = round(rowMeans(detected), 3)
      )
      expect_equal(
        find_expressed_markers_sparse_group_stats(
          sparse,
          genes,
          cells,
          cutoff,
          layer,
          "LogNormalize",
          1,
          2
        ),
        expected,
        tolerance = 1e-15
      )
    }
  }
})

test_that("marker group summaries preserve order, duplicates, missing labels and counts", {
  markers <- data.frame(
    gene = c("HLA-A", "GENE;B", "HLA-A", "HLA-A", "GENE;B", "SOLO", "SOLO"),
    group1 = factor(
      c("A", "B", "A", "B", NA, NA, NA),
      levels = c("B", "C", "A")
    ),
    p_val = seq_len(7L) / 10
  )
  for (at in list(seq_len(7L), 7:1, c(2L, 4L, 5L, 1L, 6L, 7L, 3L))) {
    expected <- markers[at, , drop = FALSE]
    for (distinct in c(FALSE, TRUE)) {
      actual <- add_marker_group_summary(expected, distinct = distinct)
      counts <- if (distinct) {
        c(2L, 2L, 2L, 2L, 2L, 1L, 1L)
      } else {
        c(3L, 2L, 3L, 3L, 2L, 2L, 2L)
      }
      expect_identical(actual[names(expected)], expected)
      expect_identical(actual$test_group_number, counts[at])
      expect_identical(
        actual$test_group,
        c("B;A", "B", "B;A", "B;A", "B", "", "")[at]
      )
    }
  }
  markers$group1 <- factor(c("", "B", "", "B", "B", "B", "B"))
  expect_identical(
    add_marker_group_summary(markers)$test_group[c(1L, 2L)],
    c("V1;B", "B")
  )
})

test_that("positive Wilcoxon markers preserve results for rare one-vs-rest groups", {
  optional <- thisutils::check_r(
    c("presto", "limma"),
    install = FALSE,
    verbose = FALSE
  )
  skip_if(
    any(vapply(optional, isTRUE, logical(1))),
    "Requires the base Wilcoxon path"
  )
  withr::local_seed(231L)
  for (sizes in list(c(50L, 23L, 17L), c(49L, 49L), c(91L, 2L, 6L))) {
    groups <- rep(letters[seq_along(sizes)], sizes)
    counts <- matrix(
      stats::rpois(12L * sum(sizes), 1.3),
      nrow = 12L,
      dimnames = list(paste0("g", seq_len(12L)), paste0("c", seq_along(groups)))
    )
    for (i in seq_along(sizes)) {
      counts[i, groups == letters[i]] <- counts[i, groups == letters[i]] + 9L
    }
    object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
      counts,
      sparse = TRUE
    ))
    object$group <- factor(groups, levels = rev(letters[seq_along(sizes)]))
    object <- Seurat::NormalizeData(object, verbose = FALSE)
    run <- function() {
      set.seed(416L)
      out <- RunDEtest(
        object,
        group.by = "group",
        markers_type = "all",
        only.pos = TRUE,
        fc.threshold = 1.5,
        verbose = FALSE
      )
      list(
        markers = out@tools$DEtest_group$AllMarkers_wilcox,
        rng = .Random.seed
      )
    }
    optimized <- run()
    reference <- local({
      testthat::local_mocked_bindings(
        RunDEtestFindAllMarkers = function(...) NULL,
        .package = "scop"
      )
      run()
    })
    expect_gt(nrow(reference$markers), 0L)
    expect_identical(optimized, reference)
  }
})
