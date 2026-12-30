test_that("split counts preserve shared disk storage and repeated selections", {
  x <- matrix(1:48, 6L, dimnames = list(paste0("g", 1:6), paste0("c", 1:8)))
  dm <- thismatrix::write_disk_matrix(
    methods::as(x, "dgCMatrix"),
    withr::local_tempdir(),
    overwrite = TRUE
  )
  make <- function(i) {
    SeuratObject::CreateSeuratObject(counts = dm[, i, drop = FALSE])
  }
  assay <- merge(make(1:4), make(5:8))[["RNA"]]
  for (cells in list(c("c8", "c3", "c1", "c8"), c("c4", "c1"))) {
    genes <- c("g5", "g1", "g5")
    v <- GetAssayData5(assay, layer = "counts", cells = cells, features = genes)
    expect_s4_class(v, "DiskMatrix")
    expect_identical(v@path, dm@path)
    expect_equal(as.matrix(v), x[genes, cells, drop = FALSE], tolerance = 0)
  }
})

test_that("lazy recovery retains exact uint32 counts, zero cells and subset order", {
  x <- matrix(
    c(2, 6, 4, 0, 0, 0, 15, 3, 6, 21, 0, 35),
    3L,
    dimnames = list(paste0("g", 1:3), paste0("c", 1:4))
  )
  dm <- thismatrix::write_disk_matrix(
    methods::as(x, "dgCMatrix"),
    withr::local_tempdir(),
    dtype = "uint32",
    overwrite = TRUE
  )
  for (method in c("LogNormalize", "RC")) {
    v <- thismatrix::normalize_disk_matrix(dm, method, scale_factor = 500)[
      c(3, 1),
      c(4, 2, 1),
      drop = FALSE
    ]
    s <- SeuratObject::CreateSeuratObject(counts = v)
    z <- RecoverCounts(s, verbose = FALSE)
    raw <- GetAssayData5(z, layer = "counts")
    expect_s4_class(raw, "DiskMatrix")
    expect_identical(raw@path, dm@path)
    expect_identical(raw@transform, "none")
    expect_identical(GetAssayData5(s, layer = "counts")@transform, v@transform)
    expect_identical(as.matrix(raw), x[c(3, 1), c(4, 2, 1)])
    expect_identical(z$nCount_RNA, colSums(x[c(3, 1), c(4, 2, 1)]))
    expect_true(methods::validObject(z))
  }
})

test_that("batched disk QC matches overlapping feature groups on reordered views", {
  x <- matrix(
    c(2, 6, 4, 0, 0, 0, 15, 3, 6, 21, 0, 35),
    3L,
    dimnames = list(paste0("g", 1:3), paste0("c", 1:4))
  )
  dm <- thismatrix::write_disk_matrix(
    methods::as(x, "dgCMatrix"),
    withr::local_tempdir(),
    overwrite = TRUE
  )
  m <- dm[c(3, 1, 2), c(4, 2, 1), drop = FALSE]
  sets <- list(mito = c("g1", "g2"), ribo = c("g2", "g3"), hb = character())
  p <- cellqc_disk_percentages(m, sets, Matrix::colSums(m))
  y <- x[, c(4, 2, 1)]
  for (k in names(sets)) {
    ref <- ifelse(
      colSums(y) > 0,
      colSums(y[sets[[k]], , drop = FALSE]) / colSums(y) * 100,
      0
    )
    expect_identical(p[[k]], ref)
  }
})

test_that("disk ssGSEA retains the group-wide background and score range across blocks", {
  x <- matrix(
    0,
    12,
    4111,
    dimnames = list(paste0("g", 1:12), paste0("c", 1:4111))
  )
  x[1:4, ] <- c(-1, 2, 0, 2)
  x[5:11, 4097:4111] <- c(-4, -4, 3, 2, 1, 3, 7)
  mat <- methods::as(x, "dgCMatrix")
  dm <- thismatrix::write_disk_matrix(
    mat,
    withr::local_tempdir(),
    dtype = "float64",
    overwrite = TRUE
  )
  sets <- list(a = c("g1", "g2", "g12"), b = c("g9", "g11"))
  for (norm in c(FALSE, TRUE)) {
    for (keep in c(FALSE, TRUE)) {
      score <- function(z) {
        run_ssgsea_scores(
          z,
          sets,
          min_gs_size = 2,
          normalize = norm,
          keep_zero_rows = keep
        )
      }
      expect_identical(score(dm), score(mat))
    }
  }
})

test_that("check_r fast path preserves thisutils::check_r return contract", {
  expect_identical(
    check_r("Matrix", install = FALSE, verbose = FALSE),
    list(Matrix = TRUE)
  )
  expect_identical(
    check_r(c("Matrix", "stats"), install = FALSE, verbose = FALSE),
    list(Matrix = TRUE, stats = TRUE)
  )
  expect_identical(
    check_r(
      c("Matrix", "DefinitelyMissingPkg999"),
      install = FALSE,
      verbose = FALSE
    ),
    list(Matrix = TRUE, DefinitelyMissingPkg999 = FALSE)
  )
})

test_that("disk helpers, TACSPlot, ClusterTreePlot, RunMetabolism, and FindAllMarkers match memory on DiskMatrix", {
  data("pancreas_sub", package = "scop")
  srt_mem <- suppressMessages(RunStandardWorkflow(
    pancreas_sub,
    verbose = FALSE
  ))
  srt_disk <- as_disk_seurat(pancreas_sub, path = withr::local_tempdir())
  srt_disk <- suppressMessages(RunStandardWorkflow(srt_disk, verbose = FALSE))
  srt_disk$CellType <- srt_mem$CellType
  srt_disk$SubCellType <- srt_mem$SubCellType

  data_disk <- GetAssayData5(srt_disk, layer = "data")
  data_mem <- GetAssayData5(srt_mem, layer = "data")
  expect_s4_class(data_disk, "DiskMatrix")

  expect_equal(
    disk_col_means(data_disk),
    disk_col_means(data_mem),
    tolerance = 1e-5
  )
  expect_identical(disk_row_nnz(data_disk), disk_row_nnz(data_mem))
  expect_identical(disk_col_nnz(data_disk), disk_col_nnz(data_mem))

  gm_disk <- grouped_column_means(data_disk, srt_disk$CellType)
  gm_mem <- as.matrix(grouped_column_means(data_mem, srt_mem$CellType))
  expect_equal(gm_disk, gm_mem, tolerance = 1e-5)

  f1 <- rownames(srt_disk)[[1L]]
  f2 <- rownames(srt_disk)[[2L]]
  sim_disk <- GetSimilarFeatures(srt_disk, f1, n = 15, verbose = FALSE)
  sim_mem <- GetSimilarFeatures(srt_mem, f1, n = 15, verbose = FALSE)
  expect_true(length(intersect(sim_disk, sim_mem)) >= 14L)

  fd_disk <- expect_warning(
    FetchDataZero(
      srt_disk,
      c(f1, f2, "MissingGeneXYZ"),
      verbose = FALSE
    ),
    "Some features are not available"
  )
  fd_mem <- expect_warning(
    FetchDataZero(srt_mem, c(f1, f2, "MissingGeneXYZ"), verbose = FALSE),
    "Some features are not available"
  )
  expect_no_warning(
    FetchDataZero(srt_disk, c(f1, f2), verbose = FALSE)
  )
  expect_equal(as.matrix(fd_disk), as.matrix(fd_mem), tolerance = 1e-5)
  expect_true(all(fd_disk[["MissingGeneXYZ"]] == 0))

  p_tacs <- TACSPlot(
    srt_disk,
    feature1 = f1,
    feature2 = f2,
    group.by = "CellType",
    num_features_add = 10,
    verbose = FALSE
  )
  expect_s3_class(p_tacs, "ggplot")
  p_tacs_nogrp <- TACSPlot(
    srt_disk,
    feature1 = f1,
    feature2 = f2,
    group.by = NULL,
    num_features_add = 10,
    verbose = FALSE
  )
  expect_s3_class(p_tacs_nogrp, "ggplot")

  srt_disk$res_0.2 <- as.character(srt_disk$CellType)
  srt_disk$res_0.5 <- as.character(srt_disk$SubCellType)
  p_tree <- ClusterTreePlot(
    srt_disk,
    cluster_cols = c("res_0.2", "res_0.5"),
    features = c(f1, f2),
    verbose = FALSE
  )
  expect_s3_class(p_tree, "ggplot")

  gs <- list(
    SetA = head(rownames(srt_disk), 20),
    SetB = tail(rownames(srt_disk), 20)
  )
  met_disk <- suppressMessages(RunMetabolism(
    srt_disk,
    layer = "data",
    method = "MeanExpression",
    gene_sets = gs,
    verbose = FALSE
  ))
  met_mem <- suppressMessages(RunMetabolism(
    srt_mem,
    layer = "data",
    method = "MeanExpression",
    gene_sets = gs,
    verbose = FALSE
  ))
  expect_equal(
    as.matrix(GetAssayData5(met_disk, assay = "METABOLISM", layer = "data")),
    as.matrix(GetAssayData5(met_mem, assay = "METABOLISM", layer = "data")),
    tolerance = 1e-5
  )

  met_grp_disk <- suppressMessages(RunMetabolism(
    srt_disk,
    layer = "data",
    method = "MeanExpression",
    group.by = "CellType",
    gene_sets = gs,
    verbose = FALSE
  ))
  met_grp_mem <- suppressMessages(RunMetabolism(
    srt_mem,
    layer = "data",
    method = "MeanExpression",
    group.by = "CellType",
    gene_sets = gs,
    verbose = FALSE
  ))
  expect_equal(
    met_grp_disk@tools$RunMetabolism$scores,
    met_grp_mem@tools$RunMetabolism$scores,
    tolerance = 1e-5
  )

  srt_one <- srt_disk
  SeuratObject::Idents(srt_one) <- factor(rep("OnlyGroup", ncol(srt_one)))
  res_one <- suppressWarnings(FindAllMarkers(srt_one, verbose = FALSE))
  expect_true(is.data.frame(res_one))
  expect_identical(nrow(res_one), 0L)

  srt_qc <- srt_disk
  srt_qc@meta.data$nCount_RNA <- NULL
  srt_qc@meta.data$nFeature_RNA <- NULL
  srt_qc <- cellqc_initialize_count_metrics(srt_qc, "RNA")
  expect_equal(
    srt_qc@meta.data$nCount_RNA,
    srt_mem@meta.data$nCount_RNA,
    tolerance = 1e-5
  )
  expect_equal(
    srt_qc@meta.data$nFeature_RNA,
    srt_mem@meta.data$nFeature_RNA,
    tolerance = 1e-5
  )
})

test_that("independent stores write only requested cells and feature unions", {
  withr::local_options(scop.disk.dir = withr::local_tempdir())
  x <- matrix(
    as.numeric(1:48),
    6L,
    dimnames = list(paste0("g", 1:6), paste0("c", 1:8))
  )
  make <- function(m) {
    SeuratObject::CreateSeuratObject(thismatrix::write_disk_matrix(
      thisutils::as_dgc_matrix(m),
      tempfile()
    ))
  }
  s <- merge(make(x[1:4, 1:4]), make(x[6:3, 5:8]))
  x[5:6, 1:4] <- x[1:2, 5:8] <- 0
  for (cells in list(c("c6", "c1", "c6"), c("c1", "c3"))) {
    for (genes in list(c("g5", "g1", "g5"), "g6")) {
      z <- GetAssayData5(s, layer = "counts", features = genes, cells = cells)
      expect_s4_class(z, "DiskMatrix")
      expect_identical(as.matrix(z), x[genes, cells, drop = FALSE])
      expect_equal(z@base_dim, c(length(unique(genes)), length(unique(cells))))
    }
  }
})
