test_that("disk-backed preprocessing matches official Seurat without replacing counts", {
  set.seed(221)
  counts <- Matrix::Matrix(
    matrix(
      rpois(120 * 60, 4),
      120,
      dimnames = list(paste0("g", 1:120), paste0("c", 1:60))
    ),
    sparse = TRUE
  )
  directory <- tempfile("spatial-counts-")
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  dm <- write_disk_matrix(counts, path = directory, block_cols = 16L)
  object <- SeuratObject::CreateSeuratObject(dm)
  original <- object
  expect_identical(
    CheckDataType(GetAssayData5(object), verbose = FALSE),
    "raw_counts"
  )
  expected <- Seurat::NormalizeData(
    SeuratObject::CreateSeuratObject(counts),
    verbose = FALSE
  )
  actual <- NormalizeData(object, verbose = FALSE)
  expect_identical(
    CheckDataType(GetAssayData5(actual, layer = "data"), verbose = FALSE),
    "log_normalized_counts"
  )
  expect_s4_class(GetAssayData5(actual, layer = "counts"), "DiskMatrix")
  expect_s4_class(GetAssayData5(actual, layer = "data"), "DiskMatrix")
  expect_equal(
    as.matrix(GetAssayData5(actual, layer = "data")),
    as.matrix(GetAssayData5(expected, layer = "data")),
    tolerance = 1e-10
  )
  actual <- FindVariableFeatures(actual, nfeatures = 25, verbose = FALSE)
  expected <- Seurat::FindVariableFeatures(
    expected,
    nfeatures = 25,
    verbose = FALSE
  )
  expect_identical(
    SeuratObject::VariableFeatures(actual),
    SeuratObject::VariableFeatures(expected)
  )
  before <- GetAssayData5(actual, layer = "data")
  expect_no_warning(actual <- ScaleData(actual, verbose = FALSE))
  expect_identical(GetAssayData5(actual, layer = "data"), before)
  expect_true(methods::validObject(actual))
  expected <- Seurat::ScaleData(expected, verbose = FALSE)
  expect_equal(
    as.matrix(GetAssayData5(actual, layer = "scale.data")),
    as.matrix(GetAssayData5(expected, layer = "scale.data")),
    tolerance = 1e-8
  )
  expect_identical(GetAssayData5(actual), GetAssayData5(original))
  sliced <- GetAssayData5(
    actual,
    features = c("g8", "g2"),
    cells = c("c5", "c1")
  )
  expect_identical(dimnames(sliced), list(c("g8", "g2"), c("c5", "c1")))
  expect_s4_class(sliced, "DiskMatrix")
  expect_equal(
    as.matrix(sliced),
    as.matrix(counts[c("g8", "g2"), c("c5", "c1")])
  )
  actual$x <- rep(1:10, 6)
  actual$y <- rep(1:6, each = 10)
  result <- RunSpatialVariableFeatures(
    actual,
    features = rownames(actual)[1:5],
    k = 3,
    min_spots = 2,
    nperm = 0,
    backend = "cpp",
    verbose = FALSE
  )
  expect_s4_class(GetAssayData5(result), "DiskMatrix")
  expect_setequal(
    result@tools$SpatialVariableFeatures$result$feature,
    rownames(actual)[1:5]
  )
})

test_that("disk scaling selects the same sparse features and cells as memory", {
  withr::local_seed(514L)
  x <- Matrix::rsparsematrix(150L, 90L, 0.12)
  dimnames(x) <- list(paste0("g", 1:150), paste0("c", 1:90))
  directory <- tempfile("scale-disk-")
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  features <- c("g81", "g4", "g62", "g19")
  cells <- c(63:85, 5:22)
  dir.create(directory)
  for (dtype in c("float64", "float32")) {
    disk <- write_disk_matrix(
      x,
      path = file.path(directory, dtype),
      dtype = dtype,
      block_cols = 11L
    )
    view <- disk[, cells, drop = FALSE]
    reference <- x[, cells]
    if (dtype == "float32") {
      values <- reference@x
      reference@x <- readBin(
        writeBin(values, raw(), size = 4L),
        "double",
        n = length(values),
        size = 4L
      )
    }
    expect_no_warning(
      observed <- ScaleData(view, features = features, verbose = FALSE)
    )
    expected <- ScaleData(reference, features = features, verbose = FALSE)
    expect_identical(observed, expected)
    expect_identical(rownames(observed), features)
    expect_identical(colnames(observed), colnames(x)[cells])
  }
})

test_that("split-layer extraction selects before joining and preserves requested order", {
  counts <- Matrix::Matrix(
    matrix(1:24, 4, dimnames = list(paste0("g", 1:4), paste0("c", 1:6))),
    sparse = TRUE
  )
  object <- SeuratObject::CreateAssay5Object(
    counts = list(a = counts[, 1:3], b = counts[, 4:6])
  )
  before <- object
  out <- GetAssayData5(object, features = c("g4", "g1"), cells = c("c6", "c2"))
  expect_equal(as.matrix(out), as.matrix(counts[c("g4", "g1"), c("c6", "c2")]))
  expect_identical(object, before)
  expect_equal(dim(GetAssayData5(object, features = "absent")), c(0L, 6L))
})
