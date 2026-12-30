test_that("fragment plotting checks files and preserves native length data", {
  skip_if_not_installed("Rsamtools")
  object <- make_atac_plot_test_object()
  expect_error(ATACQCPlot(object, plot_type = "fragment"), "indexed fragments")
  expect_error(
    ATACQCPlot(object, plot_type = "fragment", region = "chr1-1-1000"),
    "mapped fragment files"
  )
  directory <- tempfile("atac_plot_")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  plain <- file.path(directory, "fragments.tsv")
  writeLines(
    c(
      "chr1\t10\t50\tA\t4",
      "chr1\t20\t200\tB\t1",
      "chr1\t30\t400\tC\t2",
      "chr1\t40\t90\tD\t1"
    ),
    plain
  )
  path <- Rsamtools::bgzip(plain, dest = paste0(plain, ".gz"), overwrite = TRUE)
  Rsamtools::indexTabix(path, format = "bed")
  Signac::Fragments(object[["peaks"]]) <- Signac::CreateFragmentObject(
    path,
    cells = stats::setNames(colnames(object), colnames(object)),
    verbose = FALSE
  )
  before <- serialize(object, NULL)
  actual <- ATACQCPlot(
    object,
    plot_type = "fragment",
    region = "chr1-1-1000",
    group.by = "group"
  )
  expect_identical(serialize(object, NULL), before)
  native <- Signac::FragmentHistogram(
    object,
    region = "chr1-1-1000",
    group.by = "group"
  )
  expect_equal(actual$data, native$data)
  hist <- ATACQCPlot(object, plot_type = "fragment", return.data = TRUE)
  expect_equal(sum(hist$count), 4)
  expect_equal(hist$length[hist$count > 0], c(42.5, 52.5, 182.5, 372.5))
  expect_equal(sort(actual$data$length), c(40, 50, 180, 370))
  expect_s3_class(
    ATACQCPlot(
      object,
      plot_type = "fragment",
      region = "chr1-1-1000",
      cells = c("A", "C")
    ),
    "ggplot"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "fragment", region = "chr2-1-1000"),
    "No mapped fragments"
  )
  expect_error(
    ATACQCPlot(
      object,
      plot_type = "fragment",
      region = "chr1-1-1000",
      log.scale = NA
    ),
    "TRUE or FALSE"
  )
})


test_that("fragment histograms preserve per-file barcode maps and ignore inactive resources", {
  skip_if_not_installed("Rsamtools")
  object <- make_atac_plot_test_object()
  directory <- tempfile("atac_plot_maps_")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  maps <- list(c(A = "raw1", B = "raw2"), c(C = "raw1", D = "raw2"))
  records <- list(
    c("chr1\t10\t50\traw1\t7", "chr1\t20\t200\traw2\t1"),
    c("chr1\t30\t400\traw1\t5", "chr1\t40\t90\traw2\t1")
  )
  fragments <- lapply(seq_along(maps), function(i) {
    plain <- file.path(directory, paste0("sample", i, ".tsv"))
    writeLines(records[[i]], plain)
    path <- Rsamtools::bgzip(
      plain,
      dest = paste0(plain, ".gz"),
      overwrite = TRUE
    )
    Rsamtools::indexTabix(path, format = "bed")
    Signac::CreateFragmentObject(path, cells = maps[[i]], verbose = FALSE)
  })
  Signac::Fragments(object[["peaks"]]) <- fragments
  p <- ATACQCPlot(
    object,
    plot_type = "fragment",
    region = "chr1-1-1000",
    group.by = "group"
  )
  expect_equal(sort(p$data$length), c(40, 50, 180, 370))
  expect_equal(sort(unique(as.character(p$data$cell))), c("A", "B", "C", "D"))
  object[["peaks"]]@fragments[[2]]@path <- file.path(directory, "absent.tsv.gz")
  p <- ATACQCPlot(
    object,
    plot_type = "fragment",
    region = "chr1-1-1000",
    cells = c("B", "A")
  )
  expect_equal(sort(p$data$length), c(40, 180))
  expect_error(
    ATACQCPlot(object, plot_type = "fragment", region = "chr1-1-1000"),
    "accessible local"
  )
})

test_that("fragment plot input errors are actionable", {
  expect_error(ATACQCPlot(list(), plot_type = "fragment"), "Seurat")
  object <- make_atac_plot_test_object()
  expect_error(
    ATACQCPlot(object, plot_type = "fragment", assay = "missing"),
    "ChromatinAssay"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "fragment", group.by = "missing"),
    "metadata column"
  )
  object$group[1] <- NA
  expect_error(
    ATACQCPlot(object, plot_type = "fragment", group.by = "group"),
    "non-missing group"
  )
})

test_that("TSS profiles use only selected cells and preserve positional means", {
  object <- make_atac_plot_test_object()
  object$TSS.enrichment <- 5
  expect_error(ATACQCPlot(object, plot_type = "tss"), "fast = FALSE")
  matrix <- matrix(
    seq_len(20) / 5,
    nrow = 4,
    dimnames = list(colnames(object), as.character(-2:2))
  )
  object[["peaks"]]@positionEnrichment[["TSS"]] <- rbind(
    matrix,
    expected = rep(1, 5),
    motif = c(0, 0, 1, 0, 0)
  )
  before <- serialize(object, NULL)
  actual <- ATACQCPlot(
    object,
    plot_type = "tss",
    group.by = "group"
  )
  expect_equal(actual$data$position, rep(-2:2, 2))
  expect_equal(actual$data$group, rep(c("one", "two"), each = 5))
  expected <- unlist(
    lapply(c("one", "two"), function(group) {
      colMeans(matrix[object$group == group, , drop = FALSE])
    }),
    use.names = FALSE
  )
  expect_equal(actual$data$count, expected)
  expect_equal(actual$data$norm.value, expected)
  subset_plot <- ATACQCPlot(
    object,
    plot_type = "tss",
    group.by = "group",
    idents = "one"
  )
  expect_identical(unique(subset_plot$data$group), "one")
  single <- ATACQCPlot(
    object,
    plot_type = "tss",
    group.by = "group",
    cells = "A"
  )
  expect_equal(single$data$norm.value, as.numeric(matrix["A", ]))
  expect_identical(serialize(object, NULL), before)
  expect_error(
    ATACQCPlot(object, plot_type = "tss", group.by = c("group", "group")),
    "one existing"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "tss", idents = "missing"),
    "existing non-missing"
  )
  object[["peaks"]]@positionEnrichment[["TSS"]][1, 1] <- Inf
  expect_error(ATACQCPlot(object, plot_type = "tss"), "non-finite")
})


test_that("TSS profiles use selected-assay cells in partial-assay objects", {
  object <- make_atac_plot_test_object()
  matrix <- matrix(
    seq_len(20),
    nrow = 4,
    dimnames = list(colnames(object), as.character(-2:2))
  )
  object[["peaks"]]@positionEnrichment[["TSS"]] <- matrix
  rna <- Matrix::Matrix(
    matrix(
      1,
      2,
      5,
      dimnames = list(c("g1", "g2"), c("D", "RNA_only", "A", "B", "C"))
    ),
    sparse = TRUE
  )
  partial <- SeuratObject::CreateSeuratObject(rna, assay = "RNA")
  partial[["peaks"]] <- object[["peaks"]]
  partial[["lsi"]] <- object[["lsi"]]
  partial$group <- c("two", "rna", "one", "one", "two")
  partial$nCount_peaks <- c(9, NA, 3, 5, 7)
  actual <- ATACQCPlot(
    partial,
    plot_type = "tss",
    assay = "peaks",
    group.by = "group"
  )
  native <- ATACQCPlot(
    object,
    plot_type = "tss",
    group.by = "group"
  )
  actual_data <- actual$data[order(actual$data$group, actual$data$position), ]
  native_data <- native$data[order(native$data$group, native$data$position), ]
  rownames(actual_data) <- rownames(native_data) <- NULL
  expect_equal(actual_data, native_data)
})


test_that("tss plot input errors are actionable", {
  expect_error(ATACQCPlot(list(), plot_type = "tss"), "Seurat")
  object <- make_atac_plot_test_object()
  expect_error(
    ATACQCPlot(object, plot_type = "tss", assay = "missing"),
    "ChromatinAssay"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "tss", group.by = "missing"),
    "metadata column"
  )
  object$group[1] <- NA
  expect_error(
    ATACQCPlot(object, plot_type = "tss", group.by = "group"),
    "non-missing group"
  )
})

test_that("depth correlations are aligned, signed, and support one component", {
  object <- make_atac_plot_test_object()
  before <- serialize(object, NULL)
  result <- ATACQCPlot(
    object,
    plot_type = "depth",
    depth.column = "verified.depth",
    return.data = TRUE
  )
  expect_equal(result$correlation, c(1, -1, NA))
  expect_equal(result$n.cells, rep(4L, 3))
  one <- ATACQCPlot(object, plot_type = "depth", n = 1, return.data = TRUE)
  expect_equal(nrow(one), 1L)
  expect_equal(one$correlation, 1)
  expect_equal(
    ATACQCPlot(
      object,
      plot_type = "depth",
      method = "spearman",
      return.data = TRUE
    )$correlation,
    c(1, -1, NA)
  )
  plot <- ATACQCPlot(
    object,
    plot_type = "depth",
    n = 1,
    depth.column = "verified.depth"
  )
  expect_s3_class(plot, "ggplot")
  expect_null(plot$labels$subtitle)
  signed <- ATACQCPlot(
    object,
    plot_type = "depth",
    depth.column = "verified.depth"
  )
  layers <- ggplot2::ggplot_build(signed)$data
  expect_equal(layers[[2]]$yend, result$correlation)
  expect_equal(layers[[3]]$y, result$correlation)
  expect_identical(layers[[3]]$colour[1:2], c("#ED5736", "#1772B4"))
  expect_true(is.na(layers[[3]]$colour[3]))
  expect_identical(plot$labels$y, "pearson correlation with verified.depth")
  expect_equal(
    ATACQCPlot(object, plot_type = "depth", n = NULL, return.data = TRUE),
    ATACQCPlot(object, plot_type = "depth", n = 999, return.data = TRUE)
  )
  expect_equal(
    ATACQCPlot(
      object,
      plot_type = "depth",
      cells = c("D", "A", "C"),
      depth.column = "verified.depth",
      return.data = TRUE
    )$correlation,
    c(1, -1, NA)
  )
  expect_identical(serialize(object, NULL), before)
  object$nCount_peaks <- c(20, 1, 8, 3)
  expect_equal(
    ATACQCPlot(
      object,
      plot_type = "depth",
      n = 1,
      return.data = TRUE
    )$correlation,
    1
  )
  expect_equal(
    ATACQCPlot(
      object,
      plot_type = "depth",
      n = 1,
      depth.column = "nCount_peaks",
      return.data = TRUE
    )$correlation,
    stats::cor(1:4, c(20, 1, 8, 3))
  )
})


test_that("depth diagnostics do not silently discard cells or malformed inputs", {
  object <- make_atac_plot_test_object()
  expect_error(
    ATACQCPlot(object, plot_type = "depth", n = 0),
    "positive integer"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "depth", n = 1.5),
    "positive integer"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "depth", reduction = "missing"),
    "existing dimensional"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "depth", depth.column = "missing"),
    "metadata column"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "depth", cells = c("A", "A", "C")),
    "unique cell"
  )
  expect_error(
    ATACQCPlot(object, plot_type = "depth", cells = c("A", "B")),
    "at least three"
  )
  object$verified.depth <- 1
  expect_error(
    ATACQCPlot(object, plot_type = "depth", depth.column = "verified.depth"),
    "must vary"
  )
  object$verified.depth <- c(1, 2, NA, 4)
  expect_error(
    ATACQCPlot(object, plot_type = "depth", depth.column = "verified.depth"),
    "finite"
  )
  object$verified.depth <- c(1, 2, -1, 4)
  expect_error(
    ATACQCPlot(object, plot_type = "depth", depth.column = "verified.depth"),
    "non-negative"
  )
  object$verified.depth <- letters[1:4]
  expect_error(
    ATACQCPlot(object, plot_type = "depth", depth.column = "verified.depth"),
    "finite"
  )
  suppressWarnings(
    object[["lsi"]]@cell.embeddings <- object[["lsi"]]@cell.embeddings[
      1:3,
      ,
      drop = FALSE
    ]
  )
  expect_error(
    ATACQCPlot(object, plot_type = "depth"),
    "every selected assay cell"
  )
})


test_that("Depth correlations use selected-assay cells in partial-assay objects", {
  object <- make_atac_plot_test_object()
  matrix <- matrix(
    seq_len(20),
    nrow = 4,
    dimnames = list(colnames(object), as.character(-2:2))
  )
  object[["peaks"]]@positionEnrichment[["TSS"]] <- matrix
  rna <- Matrix::Matrix(
    matrix(
      1,
      2,
      5,
      dimnames = list(c("g1", "g2"), c("D", "RNA_only", "A", "B", "C"))
    ),
    sparse = TRUE
  )
  partial <- SeuratObject::CreateSeuratObject(rna, assay = "RNA")
  partial[["peaks"]] <- object[["peaks"]]
  partial[["lsi"]] <- object[["lsi"]]
  partial$group <- c("two", "rna", "one", "one", "two")
  partial$nCount_peaks <- c(9, NA, 3, 5, 7)
  expect_equal(
    ATACQCPlot(
      partial,
      plot_type = "depth",
      assay = "peaks",
      return.data = TRUE
    )$correlation,
    c(1, -1, NA)
  )
})

test_that("depth plot input errors are actionable", {
  expect_error(ATACQCPlot(list(), plot_type = "depth"), "Seurat")
  object <- make_atac_plot_test_object()
  expect_error(
    ATACQCPlot(object, plot_type = "depth", assay = "missing"),
    "ChromatinAssay"
  )
})

test_that("QC panels honor order, selection and fraction units", {
  object <- make_atac_plot_test_object()
  object$frip <- c(.25, .50, .75, 1)
  object$TSS.enrichment <- 1:4
  object$nucleosome_signal <- c(.5, .6, .7, .8)
  object$blacklist_ratio <- c(0, .001, .002, .003)
  panels <- c("peak", "depth", "nucleosome", "frip", "tss_score", "blacklist")
  d <- ATACQCPlot(
    object,
    plot_type = panels,
    cells = c("C", "B", "A"),
    return.data = TRUE
  )
  expect_identical(names(d), panels)
  expect_equal(d$frip$value, c(75, 50, 25))
  expect_equal(d$blacklist$value, c(.2, .1, 0))
  expect_equal(d$peak$cell, c("C", "B", "A"))
  expect_equal(
    d$peak$counts,
    as.numeric(Matrix::colSums(GetAssayData5(
      object,
      assay = "peaks",
      layer = "counts"
    )[, c("C", "B", "A")]))
  )
  p <- ATACQCPlot(object, plot_type = panels, group.by = "group", ncol = 3)
  expect_s3_class(p, "patchwork")
  expect_s3_class(patchwork::patchworkGrob(p), "gtable")
  expect_named(ATACQCPlot(object, plot_type = "frip", combine = FALSE), "frip")
  expect_error(ATACQCPlot(object, plot_type = c("peak", "peak")), "unique")
  expect_error(ATACQCPlot(object, plot_type = "bad"), "plot_type")
  expect_error(ATACQCPlot(object, plot_type = "peak", ncol = 0), "ncol")
  object$frip <- 75
  expect_error(ATACQCPlot(object, plot_type = "frip"), "Invalid QC")
  object$frip <- NULL
  expect_error(ATACQCPlot(object, plot_type = "frip"), "RunATACQC")
})
