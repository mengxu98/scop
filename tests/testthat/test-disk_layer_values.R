test_that("assay replacement and split layers preserve named expression values", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  x <- matrix(
    as.numeric(1:48),
    6,
    dimnames = list(paste0("g", 1:6), paste0("c", 1:8))
  )
  x[6, ] <- 1000
  dm <- thismatrix::write_disk_matrix(
    methods::as(x, "dgCMatrix"),
    file.path(dir, "source")
  )
  make <- function(d) {
    NormalizeData(SeuratObject::CreateSeuratObject(d), verbose = FALSE)
  }
  a <- make(dm)
  b <- make(dm[6:1, 8:1, drop = FALSE])
  z <- srt_append(a, b, slots = "assays", overwrite = TRUE, verbose = FALSE)
  for (ly in c("counts", "data")) {
    expect_identical(
      as.matrix(GetAssayData5(z, layer = ly)),
      as.matrix(GetAssayData5(a, layer = ly))
    )
  }
  a <- a[1:4, ]
  ref <- as.matrix(GetAssayData5(a, layer = "data"))
  assay <- split(a[["RNA"]], f = factor(rep(c("A", "B"), 4)))
  assay[["flag"]] <- stats::setNames(1:4, rownames(assay))
  SeuratObject::LayerData(assay, layer = "extra") <- methods::as(
    x[1:4, ],
    "dgCMatrix"
  )
  a[["RNA"]] <- assay
  direct <- GetAssayData5(a, layer = "data")
  expect_identical(direct@path, dm@path)
  expect_identical(as.matrix(direct), ref)
  joined <- disk_join_seurat_layers(a)
  expect_true(methods::validObject(joined))
  expect_identical(as.matrix(GetAssayData5(joined, layer = "data")), ref)
  expect_identical(joined[["RNA"]][[]]$flag, 1:4)
  expect_true("extra" %in% SeuratObject::Layers(joined[["RNA"]]))
})

test_that("pseudobulk respects stored log values, missing groups and assay cells", {
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  x <- matrix(
    as.numeric(1:48),
    6,
    dimnames = list(paste0("g", 1:6), paste0("c", 1:8))
  )
  store <- function(m, name) {
    thismatrix::write_disk_matrix(
      methods::as(m, "dgCMatrix"),
      file.path(dir, name),
      dtype = "float64"
    )
  }
  dm <- store(x, "counts")
  s <- SeuratObject::CreateSeuratObject(dm)
  s$group <- rep(c("A", "B"), each = 4)
  s$batch <- c("F", NA, "F", "F", rep("M", 4))
  SeuratObject::LayerData(s, assay = "RNA", layer = "data") <- store(
    log1p(x),
    "logged"
  )
  avg <- AverageExpression(s, group.by = "group", verbose = FALSE)$RNA
  expect_equal(as.numeric(avg[1, ]), c(10, 34), tolerance = 1e-12)
  obj <- AverageExpression(
    s,
    group.by = "group",
    return.seurat = TRUE,
    verbose = FALSE
  )
  expect_true(methods::validObject(obj))
  expect_setequal(
    SeuratObject::Layers(obj[["RNA"]]),
    c("counts", "data", "scale.data")
  )
  expect_equal(
    as.matrix(GetAssayData5(obj, layer = "data")),
    log1p(as.matrix(avg)),
    tolerance = 1e-12
  )
  agg <- AggregateExpression(
    s,
    group.by = c("group", "batch"),
    verbose = FALSE
  )$RNA
  expect_identical(colnames(agg), c("A_F", "B_M"))
  expect_equal(as.numeric(agg[1, ]), c(33, 136))
  s[["ALT"]] <- SeuratObject::CreateSeuratObject(
    dm[, c(1, 3, 5, 7)],
    assay = "ALT"
  )[["ALT"]]
  partial <- AggregateExpression(
    s,
    assays = "ALT",
    group.by = "group",
    verbose = FALSE
  )$ALT
  expect_equal(as.numeric(partial[1, ]), c(14, 62))
})

test_that("H5AD CSR arrays include negative entries and scalar encoding attributes", {
  skip_if_not_installed("hdf5r")
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  x <- matrix(-as.numeric(1:12), 3, dimnames = list(letters[1:3], LETTERS[1:4]))
  m <- methods::as(x, "dgCMatrix")
  dm <- thismatrix::write_disk_matrix(
    m,
    file.path(dir, "neg"),
    dtype = "float64"
  )
  expect_equal(unname(disk_col_nnz(dm, FALSE)), rep(3, 4))
  expect_equal(unname(disk_row_nnz(dm, FALSE)), rep(4, 3))
  f <- file.path(dir, "test.h5ad")
  disk_write_h5ad_from_disk(dm, f, chunk_cells = 2L)
  h <- hdf5r::H5File$new(f, mode = "r")
  on.exit(h$close_all(), add = TRUE, after = FALSE)
  expect_equal(h[["X/data"]][], m@x)
  expect_equal(h[["X/indptr"]][], m@p)
  attr <- h[["X"]]$attr_open("encoding-type")
  expect_equal(attr$get_space()$get_simple_extent_ndims(), 0)
})

test_that("exact spot QC evaluates every finite observation", {
  x <- seq(0, 3, length.out = 200)
  y <- sin(x) + x / 2
  expected <- y -
    stats::predict(stats::loess(y ~ x), newdata = data.frame(x = x))
  expect_false("loess_method" %in% names(formals(RunSpotQC)))
  expect_equal(
    spot_qc_featurecount_dist(c(x, NA_real_, Inf), c(y, 1, 2)),
    c(unname(expected), NA_real_, NA_real_),
    tolerance = 1e-12
  )
  expect_equal(
    spot_qc_featurecount_dist(x, y),
    unname(expected),
    tolerance = 1e-12
  )
})
