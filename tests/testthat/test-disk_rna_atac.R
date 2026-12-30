test_that("custom peak assays retain modality and reuse method 1 TFIDF", {
  withr::local_options(list(scop.disk.dir = tempfile()))
  set.seed(3701)
  x <- methods::as(matrix(stats::rpois(150 * 128, 0.7), 150), "dgCMatrix")
  dimnames(x) <- list(paste0("p", 1:150), paste0("c", 1:128))
  d <- thismatrix::write_disk_matrix(x, tempfile())
  s <- SeuratObject::CreateSeuratObject(d, assay = "accessibility")
  s$grp <- rep(c("A", "B"), 64)
  s <- RunStandardWorkflow(
    s,
    normalization_method = "TFIDF",
    nHVF = 90,
    linear_reduction_dims = 8,
    linear_reduction_dims_use = 2:7,
    nonlinear_reduction = NULL,
    verbose = FALSE
  )
  expect_true(disk_peak_assay(s, "accessibility"))
  expect_error(
    RunDEtest(s, group.by = "grp", verbose = FALSE),
    "auto-normalized"
  )
  run <- function(o) {
    RunDEtest(o, group.by = "grp", feature_type = "peak", verbose = FALSE)
  }
  a <- run(s)
  v <- GetAssayData5(a, layer = "data")
  expect_s4_class(v, "DiskMatrix")
  expect_identical(v@dtype, "float64")
  ref <- log1p(
    sweep(
      sweep(as.matrix(x), 2, Matrix::colSums(x), "/"),
      1,
      ncol(x) / Matrix::rowSums(x),
      "*"
    ) *
      10000
  )
  expect_equal(as.matrix(v), ref, tolerance = 1e-12)
  expect_identical(GetAssayData5(run(a), layer = "data")@path, v@path)
})

test_that("multi-store RNA workflow and blocked linear regression preserve cell order", {
  withr::local_options(list(scop.disk.dir = tempfile()))
  set.seed(3702)
  x <- methods::as(matrix(stats::rpois(180 * 128, 1.5), 180), "dgCMatrix")
  x[1:30, 1:64] <- x[1:30, 1:64] + 4
  x[31:60, 65:128] <- x[31:60, 65:128] + 4
  dimnames(x) <- list(paste0("g", 1:180), paste0("c", 1:128))
  create <- function(i) {
    SeuratObject::CreateSeuratObject(
      thismatrix::write_disk_matrix(x[, i], tempfile())
    )
  }
  s <- merge(create(seq(1, 128, 2)), create(seq(2, 128, 2)))
  z <- RunStandardWorkflow(
    s,
    nHVF = 70,
    linear_reduction_dims = 8,
    linear_reduction_dims_use = 1:7,
    nonlinear_reduction = NULL,
    verbose = FALSE
  )
  expect_true(methods::validObject(z))
  expect_identical(colnames(z), colnames(s))
  expect_s4_class(GetAssayData5(z, layer = "data"), "DiskMatrix")
  expect_false("scale.data" %in% SeuratObject::Layers(z[["RNA"]]))
  mem <- NormalizeData(
    SeuratObject::CreateSeuratObject(x[, colnames(z)]),
    verbose = FALSE
  )
  scale <- function(o) {
    GetAssayData5(
      ScaleData(
        o,
        features = rownames(x)[1:70],
        vars.to.regress = c("nCount_RNA", "nFeature_RNA"),
        block.size = 13,
        verbose = FALSE
      ),
      layer = "scale.data"
    )
  }
  expect_equal(scale(z), scale(mem), tolerance = 1e-10)
})

test_that("mixed 10x counts retain paired modalities across reopening", {
  skip_if_not_installed("hdf5r")
  skip_if_not_installed("GenomicRanges")
  path <- tempfile(fileext = ".h5")
  h <- hdf5r::H5File$new(path, mode = "w")
  g <- h$create_group("matrix")
  f <- g$create_group("features")
  g[["shape"]] <- c(4L, 3L)
  g[["indptr"]] <- c(0L, 2L, 4L, 6L)
  g[["indices"]] <- c(0L, 1L, 2L, 3L, 0L, 3L)
  g[["data"]] <- c(1L, 3L, 1L, 2L, 3L, 4L)
  g[["barcodes"]] <- c("c1", "c2", "c3")
  f[["name"]] <- c("G1", "chr1:1-10", "G2", "chr1:11-20")
  f[["feature_type"]] <- rep(c("Gene Expression", "Peaks"), 2)
  h$close_all()
  d <- thismatrix::import_10x_h5(path, tempfile())
  s <- ReadMultiomeData(
    thismatrix::open_disk_matrix(d@path),
    assay = "accessibility",
    genome = "hg38",
    verbose = FALSE
  )
  expect_identical(wnn_assays(s), list(rna = "RNA", atac = "accessibility"))
  for (k in c("RNA", "accessibility")) {
    v <- GetAssayData5(s, assay = k, layer = "counts")
    expect_s4_class(v, "DiskMatrix")
    expect_identical(v@path, d@path)
    rows <- if (k == "RNA") c(1, 3) else c(2, 4)
    expect_identical(unname(as.matrix(v)), unname(as.matrix(d)[rows, ]))
  }
  expect_error(RunStreamingLSI(s, assay = "RNA"), "RNA modality")
  expect_error(RunStreamingLSI(d), "only Peaks")
})
