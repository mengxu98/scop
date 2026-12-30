disk_dynamic_input <- function() {
  set.seed(753)
  x <- Matrix::rsparsematrix(80, 64, .45, rand.x = function(n) {
    sample(1:6, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:80), paste0("c", 1:64))
  make <- function(a) {
    s <- SeuratObject::CreateSeuratObject(a)
    s$batch <- rep(c("A", "B"), each = 32)
    SeuratObject::Idents(s) <- "batch"
    NormalizeData(s, verbose = FALSE)
  }
  list(
    memory = make(x),
    disk = make(thismatrix::write_disk_matrix(x, tempfile(), block_cols = 9L))
  )
}

test_that("disk fold changes preserve Seurat group and feature semantics", {
  skip_if_not_installed("thismatrix")
  pair <- disk_dynamic_input()
  features <- c("g27", "g2", "g80", "g59")
  for (slot in c("counts", "data")) {
    for (mean in list(NULL, Matrix::rowMeans)) {
      get_fc <- function(x) {
        FoldChange(
          x,
          ident.1 = "B",
          ident.2 = "A",
          features = features,
          slot = slot,
          mean.fxn = mean,
          fc.name = "delta"
        )
      }
      expect_equal(get_fc(pair$disk), get_fc(pair$memory), tolerance = 1e-14)
    }
  }
  expect_s4_class(GetAssayData5(pair$disk, layer = "data"), "DiskMatrix")
})

test_that("anchor inputs restrict split layers without mutating their source", {
  skip_if_not_installed("thismatrix")
  pair <- disk_dynamic_input()
  split_input <- function(x) {
    x[["RNA"]] <- split(x[["RNA"]], x$batch)
    x
  }
  source <- split_input(pair$disk)
  ref <- split_input(pair$memory)
  keep <- c("g2", "g5", "g18", "g80")
  y <- atac_anchor_input(source, "RNA", keep)
  expect_true(methods::validObject(y))
  expect_identical(rownames(y), keep)
  for (layer in SeuratObject::Layers(y[["RNA"]])) {
    read <- function(x) SeuratObject::LayerData(x, layer = layer)
    expect_s4_class(read(source), "DiskMatrix")
    expect_equal(read(y), read(ref)[keep, , drop = FALSE], tolerance = 1e-14)
  }
})

test_that("disk homolog sums keep mapped order and avoid unsigned overflow", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::Matrix(matrix(c(2^32 - 1, 2, 1, 0, 1, 3), 3), sparse = TRUE)
  dimnames(x) <- list(c("g1", "g2", "g3"), c("a", "b"))
  mat <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 1L)
  to <- c("z", "a", "z")
  result <- ConvertHomologs_collapse_matrix(mat, to)
  expect_s4_class(result, "DiskMatrix")
  expect_identical(
    as.matrix(result),
    as.matrix(ConvertHomologs_collapse_matrix(x, to))
  )
  expect_equal(as.matrix(result)[1, 1], 2^32)
})

test_that("disk peak filtering retains the source reference across subsets", {
  skip_if_not_installed("thismatrix")
  skip_if_not_installed("GenomicRanges")
  counts <- Matrix::Matrix(
    matrix(c(1, 0, 2, 1, 3, 1, 2, 0, 4, 0, 3, 1), 4),
    sparse = TRUE,
    dimnames = list(paste0("p", 1:4), paste0("c", 1:3))
  )
  ranges <- GenomicRanges::GRanges(c(
    "chr1:1-10",
    "chr1:21-30",
    "chr1:41-50",
    "chr1:61-70"
  ))
  GenomeInfoDb::seqlengths(ranges) <- 100L
  x <- ReadATACData(
    thismatrix::write_disk_matrix(counts, tempfile()),
    ranges = ranges,
    genome = "hg38",
    verbose = FALSE
  )
  y <- FilterATACPeaks(x, min.cells = 2L, verbose = FALSE)
  a <- y[["filtered_peaks"]]
  expect_s4_class(a$counts, "DiskMatrix")
  expect_identical(a$counts@path, x[["peaks"]]$counts@path)
  expect_identical(rownames(a), rownames(x)[c(1, 3, 4)])
  blocked <- a@misc$scop_atac_input$ranges[1]
  z <- FilterATACPeaks(
    y,
    assay = "filtered_peaks",
    new.assay = "again",
    blacklist = blocked,
    verbose = FALSE
  )
  expect_identical(rownames(z[["again"]]), rownames(a)[-1])
  GenomeInfoDb::seqlengths(blocked) <- 101L
  expect_error(
    FilterATACPeaks(x, blacklist = blocked, verbose = FALSE),
    "length"
  )
})

test_that("appending a counts-only assay preserves existing data", {
  skip_if_not_installed("thismatrix")
  x <- disk_dynamic_input()$disk
  y <- SeuratObject::CreateSeuratObject(GetAssayData5(x, layer = "counts"))
  out <- srt_append(x, y, slots = "assays", overwrite = TRUE, verbose = FALSE)
  expect_true(validObject(out))
  for (layer in c("counts", "data")) {
    expect_true(inherits(GetAssayData5(out, layer = layer), "DiskMatrix"))
    expect_identical(
      as.matrix(GetAssayData5(out, layer = layer)),
      as.matrix(GetAssayData5(x, layer = layer))
    )
  }
})

test_that("anchor preparation preserves partial layer membership and feature metadata", {
  pair <- disk_dynamic_input()
  s <- pair$disk
  map <- stats::setNames(seq_len(nrow(s)), rownames(s))
  s[["RNA"]][["source_index"]] <- map
  s[["RNA"]] <- split(s[["RNA"]], s$batch)
  sub <- c("g2", "g5", "g17", "g40")
  scale <- as.matrix(GetAssayData5(pair$memory, layer = "data")[
    sub,
    ,
    drop = FALSE
  ])
  SeuratObject::LayerData(s[["RNA"]], layer = "scale.data") <- scale
  features <- c("g17", "g3", "g5", "g22", "g3")
  expect_no_warning(out <- atac_anchor_input(s, "RNA", features))
  expect_true(methods::validObject(out))
  expect_identical(rownames(out), intersect(rownames(s), features))
  expect_identical(
    out[["RNA"]]@meta.data$source_index,
    unname(map[rownames(out)])
  )
  expect_identical(
    SeuratObject::LayerData(out, layer = "scale.data"),
    scale[c("g5", "g17"), ]
  )
  expect_identical(SeuratObject::LayerData(s, layer = "scale.data"), scale)
  expect_true(disk_assay_has_disk(s))
  expect_false(disk_assay_has_disk(out))
  expect_no_warning(other <- atac_anchor_input(s, "RNA", c("g3", "g22")))
  expect_true(methods::validObject(other))
  expect_false("scale.data" %in% SeuratObject::Layers(other[["RNA"]]))
  expect_identical(rownames(other), c("g3", "g22"))
  expect_identical(SeuratObject::LayerData(s, layer = "scale.data"), scale)
})

test_that("anchor selection reads counts once for matching lazy layers", {
  skip_if_not_installed("thismatrix")
  x <- Matrix::sparseMatrix(
    i = 1:6,
    j = c(1, 2, 3, 4, 1, 3),
    x = 1:6,
    dims = c(6, 5),
    dimnames = list(paste0("g", 1:6), paste0("c", 1:5))
  )
  d <- thismatrix::write_disk_matrix(x, tempfile())
  read <- disk_ensure_dgc
  for (method in c("LogNormalize", "RC")) {
    data <- thismatrix::normalize_disk_matrix(d, method = method)
    s <- SeuratObject::CreateSeuratObject(d)
    SeuratObject::LayerData(s, layer = "data") <- data
    calls <- 0L
    local_mocked_bindings(
      disk_ensure_dgc = function(x, ...) {
        calls <<- calls + 1L
        read(x, ...)
      },
      .package = "scop"
    )
    a <- integration_feature_assay(s[["RNA"]], rownames(x)[1:4])
    expect_identical(calls, 1L)
    expect_identical(
      SeuratObject::LayerData(a, layer = "data"),
      methods::as(data[1:4, , drop = FALSE], "dgCMatrix")
    )
    expect_null(integration_reuse_counts(data, d[, 5:1], a@layers$counts))
    expect_true(is_disk_matrix(s[["RNA"]]@layers$data))
  }
})
