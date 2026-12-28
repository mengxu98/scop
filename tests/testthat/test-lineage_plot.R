make_lineage_plot_srt <- function(ncells = 3000L) {
  cells <- paste0("cell", seq_len(ncells))
  counts <- Matrix::sparseMatrix(
    i = rep.int(1:2, ncells),
    j = rep(seq_len(ncells), each = 2L),
    x = 1,
    dims = c(2L, ncells),
    dimnames = list(c("gene1", "gene2"), cells)
  )
  srt <- Seurat::CreateSeuratObject(counts = counts)
  embedding <- cbind(
    UMAP_1 = seq(-1, 1, length.out = ncells),
    UMAP_2 = sin(seq(-pi, pi, length.out = ncells))
  )
  rownames(embedding) <- cells
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "UMAP_",
    assay = "RNA"
  )
  srt$Lineage1 <- seq(0, 1, length.out = ncells)
  srt
}

test_that("LineagePlot adapts large LOESS fit resolution while preserving trajectory extent", {
  srt <- make_lineage_plot_srt()

  layers <- LineagePlot(
    srt,
    lineages = "Lineage1",
    reduction = "umap",
    return_layer = TRUE
  )

  path_layers <- Filter(
    function(layer) inherits(layer$geom, "GeomPath"),
    layers$curve_layer
  )
  fitted <- path_layers[[1]]$data

  expect_lt(nrow(fitted), 2940L)
  expect_gt(nrow(fitted), 500L)
  expect_equal(range(fitted$index), c(31L, 2970L))
})

test_that("LineagePlot keeps small trajectories intact", {
  srt <- make_lineage_plot_srt(ncells = 100L)

  layers <- LineagePlot(
    srt,
    lineages = "Lineage1",
    reduction = "umap",
    return_layer = TRUE
  )
  path_layers <- Filter(
    function(layer) inherits(layer$geom, "GeomPath"),
    layers$curve_layer
  )

  expect_equal(nrow(path_layers[[1]]$data), 98L)
  expect_equal(range(path_layers[[1]]$data$index), c(2L, 99L))
})

test_that("LineagePlot handles NA-heavy lineages with whiskers", {
  srt <- make_lineage_plot_srt()
  srt$Lineage2 <- c(seq(0, 1, length.out = 1000L), rep(NA_real_, 2000L))

  layers <- LineagePlot(
    srt,
    lineages = c("Lineage1", "Lineage2"),
    reduction = "umap",
    whiskers = TRUE,
    return_layer = TRUE
  )
  whisker_layers <- Filter(
    function(layer) inherits(layer$geom, "GeomSegment"),
    layers$curve_layer
  )

  expect_length(whisker_layers, 2L)
  expect_true(all(vapply(
    whisker_layers,
    function(layer) all(stats::complete.cases(layer$data)),
    logical(1)
  )))
})

test_that("LineagePlot increases fitting resolution with trajectory size", {
  small <- lineage_plot_fit_index(
    pseudotime = seq(0, 1, length.out = 3000L),
    trim = c(0.01, 0.99),
    span = 0.75
  )
  large <- lineage_plot_fit_index(
    pseudotime = seq(0, 1, length.out = 50000L),
    trim = c(0.01, 0.99),
    span = 0.75
  )

  expect_gt(length(large), length(small))
  expect_lt(length(large), 49000L)
})

test_that("lineage overlays inherit the package categorical palette by default", {
  expect_identical(formals(CellDimPlot)$lineages_palette, "Chinese")
  expect_identical(formals(CellDimPlot3D)$lineages_palette, "Chinese")
  expect_identical(formals(FeatureDimPlot)$lineages_palette, "Chinese")
  expect_identical(formals(RunSlingshot)$lineage_palette, "Chinese")
})

test_that("CellDimPlot keeps the entire fitted trajectory inside its axes", {
  obj <- make_lineage_plot_srt(240L)
  obj[["umap"]]@cell.embeddings[, 2L] <- as.numeric(obj$Lineage1 > 0.5)
  plot <- NULL
  render <- as_grob
  local_mocked_bindings(
    as_grob = function(x, ...) {
      plot <<- x
      render(x, ...)
    }
  )
  invisible(CellDimPlot(
    obj,
    group.by = "orig.ident",
    reduction = "umap",
    lineages = "Lineage1",
    combine = FALSE
  ))
  paths <- which(vapply(
    plot$layers,
    function(x) inherits(x$geom, "GeomPath"),
    logical(1)
  ))
  expect_length(paths, 2L)
  fitted <- plot$layers[[paths[1L]]]$data$Axis_2
  expect_gt(max(fitted), 1)
  built <- ggplot2::ggplot_build(plot)
  for (i in paths) {
    expect_identical(built$data[[i]]$y, fitted)
  }
})

test_that("Slingshot plots only pseudotime and reverses each lineage by cell", {
  skip_if_not_installed("slingshot")
  withr::local_seed(189L)
  obj <- make_lineage_plot_srt(180L)
  obj$stage <- factor(rep(c("start", "left", "right"), each = 60L))
  t <- rep(seq(0.05, 1, length.out = 60L), 3L)
  xy <- cbind(
    UMAP_1 = ifelse(obj$stage == "start", t - 1, t),
    UMAP_2 = t * rep(c(0, 1, -2), each = 60L) + rnorm(length(t), sd = 0.04)
  )
  rownames(xy) <- colnames(obj)
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = xy,
    key = "UMAP_",
    assay = "RNA"
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  fit <- function(x, ...) {
    RunSlingshot(
      x,
      group.by = "stage",
      reduction = "umap",
      start = "start",
      end = c("left", "right"),
      prefix = "fit",
      ...
    )
  }
  seed <- .Random.seed
  expect_no_warning(z <- fit(obj, reverse = TRUE, align_start = TRUE))
  expect_identical(.Random.seed, seed)
  sl <- z@tools$Slingshot_stage_umap
  times <- slingshot::slingPseudotime(sl)
  expect_identical(ncol(times), 2L)
  expect_identical(rownames(times), colnames(z))
  expect_identical(
    unname(z[[]]$fit_BranchID),
    unname(slingshot::slingBranchID(sl))
  )
  shared <- fit(obj, reverse = TRUE, show_plot = FALSE)
  for (nm in colnames(times)) {
    values <- times[, nm]
    key <- paste0("fit_", nm)
    expect_identical(z[[]][[key]], unname(max(values, na.rm = TRUE) - values))
    expect_identical(
      shared[[]][[key]],
      unname(max(times, na.rm = TRUE) - values)
    )
  }
  observed <- NULL
  local_mocked_bindings(
    CellDimPlot3D = function(object, lineages, lineages_palette, ...) {
      observed <<- list(lineages, lineages_palette)
      invisible(NULL)
    }
  )
  obj[["umap"]] <- NULL
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = cbind(xy, UMAP_3 = t),
    key = "UMAP_",
    assay = "RNA"
  )
  invisible(capture.output(fit(obj, lineage_palette = "Set2")))
  expect_identical(observed, list(paste0("fit_", colnames(times)), "Set2"))
})
