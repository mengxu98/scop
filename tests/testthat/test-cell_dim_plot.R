make_cell_dim_plot_srt <- function(n_cells = 10L) {
  counts <- matrix(rpois(6L * n_cells, lambda = 5), nrow = 6)
  rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
  colnames(counts) <- paste0("cell", seq_len(ncol(counts)))
  counts <- Matrix::Matrix(counts, sparse = TRUE)
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$celltype <- rep(c("A1", "A2", "B1", "B2"), length.out = n_cells)
  srt$major_type <- ifelse(grepl("^A", srt$celltype), "A", "B")
  n_left <- ceiling(n_cells / 2)
  n_right <- n_cells - n_left
  embedding <- cbind(
    c(seq(0, 0.4, length.out = n_left), seq(2, 2.4, length.out = n_right)),
    c(seq(0, 0.4, length.out = n_left), seq(2, 2.4, length.out = n_right))
  )
  rownames(embedding) <- colnames(srt)
  colnames(embedding) <- c("UMAP_1", "UMAP_2")
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "UMAP_",
    assay = SeuratObject::DefaultAssay(srt)
  )
  srt
}

test_that("feature dimension plots align partial assays and embeddings by cell ID", {
  object <- make_cell_dim_plot_srt()
  cells <- colnames(object)
  observed <- cells[c(2, 5, 8)]
  counts <- matrix(
    c(2, 3, 4, 5, 6, 7),
    nrow = 2L,
    dimnames = list(c("adt1", "adt2"), observed)
  )
  object[["ADT"]] <- SeuratObject::CreateAssay5Object(
    counts = Matrix::Matrix(counts[, rev(observed)], sparse = TRUE)
  )
  object$meta_numeric <- seq_along(cells)
  partial <- SeuratObject::Embeddings(object, "umap")[observed, , drop = FALSE]
  colnames(partial) <- c("SUB_1", "SUB_2")
  object[["partial"]] <- SeuratObject::CreateDimReducObject(
    partial,
    key = "SUB_",
    assay = "RNA"
  )
  original <- object
  expect_warning(
    panels <- FeatureDimPlot(
      object,
      features = c("adt1", "adt2", "meta_numeric", "SUB_1"),
      assay = "ADT",
      layer = "counts",
      reduction = "umap",
      calculate_coexp = TRUE,
      bg_cutoff = -Inf,
      lower_cutoff = 0,
      upper_cutoff = 20,
      raster = FALSE,
      combine = FALSE,
      verbose = FALSE
    ),
    "meta_numeric.*is not used when calculating co-expression$"
  )
  expect_length(panels, 5L)
  values <- lapply(panels, function(panel) panel$data[cells, "value"])
  expected <- rep(NA_real_, length(cells))
  expected[match(observed, cells)] <- counts["adt1", ]
  expect_equal(values[[1L]], expected)
  expected[match(observed, cells)] <- counts["adt2", ]
  expect_equal(values[[2L]], expected)
  expect_equal(values[[3L]], seq_along(cells))
  expected[match(observed, cells)] <- partial[, "SUB_1"]
  expect_equal(values[[4L]], expected)
  expected[match(observed, cells)] <- sqrt(counts["adt1", ] * counts["adt2", ])
  expect_equal(values[[5L]], expected)
  expect_identical(object, original)
})

test_that("3D feature plots align values with the selected partial reduction", {
  skip_if_not_installed("plotly")
  object <- make_cell_dim_plot_srt()
  observed <- colnames(object)[c(2, 5, 8)]
  counts <- matrix(c(2, 4, 6), nrow = 1L, dimnames = list("adt1", observed))
  object[["ADT"]] <- SeuratObject::CreateAssay5Object(
    counts = Matrix::Matrix(counts, sparse = TRUE)
  )
  selected <- rev(observed)
  partial <- cbind(
    SeuratObject::Embeddings(object, "umap")[selected, , drop = FALSE],
    seq_along(selected)
  )
  colnames(partial) <- paste0("SUB_", seq_len(ncol(partial)))
  object[["partial"]] <- SeuratObject::CreateDimReducObject(
    partial,
    key = "SUB_",
    assay = "RNA"
  )
  score <- matrix(
    c(20, 30),
    ncol = 1L,
    dimnames = list(observed[-1L], "SCORE_1")
  )
  object[["score"]] <- SeuratObject::CreateDimReducObject(
    score,
    key = "SCORE_",
    assay = "RNA"
  )
  widget <- FeatureDimPlot3D(
    object,
    features = c("adt1", "SCORE_1"),
    assay = "ADT",
    layer = "counts",
    reduction = "partial",
    verbose = FALSE
  )
  built <- plotly::plotly_build(widget)
  trace <- built$x$data[[1L]]
  expect_equal(as.numeric(trace$x), unname(partial[observed, "SUB_1"]))
  expect_equal(as.numeric(trace$z), unname(partial[observed, "SUB_3"]))
  expect_equal(as.numeric(trace$marker$color), unname(counts["adt1", ]))
  expect_identical(
    as.vector(trace$text),
    paste0("Cell:", observed, "<br />Exp:", counts["adt1", ])
  )
  score_button <- built$x$layout$updatemenus[[2L]]$buttons[[2L]]
  expect_identical(score_button$label, "SCORE_1")
  expect_equal(
    as.numeric(score_button$args[[1L]]$marker$color),
    c(NA_real_, 20, 30)
  )
})

test_that("CellDimPlot density contours close within shared panel limits", {
  srt <- make_cell_dim_plot_srt(40L)
  for (show_na in c(FALSE, TRUE)) {
    plots <- CellDimPlot(
      srt,
      group.by = "celltype",
      split.by = "major_type",
      reduction = "umap",
      add_density = TRUE,
      show_na = show_na,
      raster = FALSE,
      combine = FALSE,
      verbose = FALSE
    )
    for (p in plots) {
      layer <- which(vapply(
        p$layers,
        function(l) inherits(l$stat, "StatDensity2d"),
        logical(1)
      ))
      paths <- ggplot2::ggplot_build(p)$data[[layer]]
      expect_gt(nrow(paths), 0L)
      closed <- vapply(
        split(paths, paths$group),
        function(d) {
          isTRUE(all.equal(
            as.numeric(d[1L, c("x", "y")]),
            as.numeric(d[nrow(d), c("x", "y")]),
            tolerance = 1e-8
          ))
        },
        logical(1)
      )
      expect_true(all(closed))
    }
    expect_equal(
      plots[[1L]]$scales$get_scales("x")$limits,
      plots[[2L]]$scales$get_scales("x")$limits
    )
    expect_equal(
      plots[[1L]]$scales$get_scales("y")$limits,
      plots[[2L]]$scales$get_scales("y")$limits
    )
  }
})

test_that("FeatureDimPlot reuses the expression layer for co-expression", {
  srt <- make_cell_dim_plot_srt()
  counts <- GetAssayData5(srt, assay = "RNA", layer = "counts")
  calls <- 0L
  testthat::local_mocked_bindings(
    GetAssayData5 = function(...) {
      calls <<- calls + 1L
      counts
    },
    CheckDataType = function(...) "raw_counts",
    .package = "scop"
  )

  expect_no_error(
    FeatureDimPlot(
      srt,
      features = c("gene1", "gene2"),
      reduction = "umap",
      layer = "counts",
      calculate_coexp = TRUE,
      force = TRUE,
      verbose = FALSE
    )
  )
  expect_identical(calls, 1L)
})

test_that("FeatureDimPlot3D supports sparse co-expression", {
  srt <- make_cell_dim_plot_srt()
  embedding <- cbind(
    srt[["umap"]]@cell.embeddings,
    UMAP_3 = seq_len(ncol(srt)) / ncol(srt)
  )
  srt[["umap3d"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "UMAP3D_",
    assay = SeuratObject::DefaultAssay(srt)
  )

  plot <- FeatureDimPlot3D(
    srt,
    features = c("gene1", "gene2"),
    reduction = "umap3d",
    layer = "counts",
    calculate_coexp = TRUE,
    force = TRUE,
    verbose = FALSE
  )
  expect_s3_class(plot, "plotly")
})

test_that("CellDimPlot keeps synthetic split metadata local", {
  srt <- make_cell_dim_plot_srt()
  original_meta <- srt@meta.data

  plot <- CellDimPlot(
    object = srt,
    group.by = "celltype",
    reduction = "umap",
    raster = FALSE,
    force = TRUE
  )

  expect_s3_class(plot, "ggplot")
  expect_identical(srt@meta.data, original_meta)
  expect_false("All.groups" %in% colnames(srt@meta.data))
  expect_identical(colnames(plot$data), c("x", "y", "group.by"))

  # split.by containing NA values must mask NA-split cells cleanly without error
  srt_na <- srt
  srt_na$major_type[1:2] <- NA
  split_plots <- CellDimPlot(
    object = srt_na,
    group.by = "celltype",
    split.by = "major_type",
    reduction = "umap",
    raster = FALSE,
    show_na = FALSE,
    combine = FALSE,
    force = TRUE
  )
  expect_length(split_plots, 2L)
  expect_true(all(vapply(
    split_plots,
    function(p) nrow(p$data) > 0L,
    logical(1)
  )))
})

test_that("raster point sizes stay continuous and scale with raster resolution", {
  expect_equal(dim_plot_raster_pt_size(0.3, auto = TRUE), 2)
  expect_equal(dim_plot_raster_pt_size(0.3, auto = FALSE), 0.3)
  expect_equal(dim_plot_raster_pt_size(1.2, auto = TRUE), 2)
  expect_equal(dim_plot_raster_pt_size(2.2, auto = TRUE), 2.2)
  expect_equal(
    dim_plot_raster_pt_size(
      0.3,
      auto = FALSE,
      pixels = c(2048, 2048)
    ),
    1.2
  )
  expect_equal(
    dim_plot_raster_pt_size(
      0.3,
      auto = TRUE,
      pixels = c(2048, 2048)
    ),
    8
  )
})

test_that("CellDimPlot validates atlas grid density", {
  srt <- make_cell_dim_plot_srt()

  expect_error(
    CellDimPlot(
      object = srt,
      group.by = "celltype",
      reduction = "umap",
      add_grid = TRUE,
      grid_n = 1,
      force = TRUE
    ),
    "grid_n"
  )
})

test_that("FeatureDimPlot subsets graph before dense conversion without changing values", {
  srt <- make_cell_dim_plot_srt()
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  graph <- Matrix::Matrix(0, ncol(srt), ncol(srt), sparse = TRUE)
  dimnames(graph) <- list(colnames(srt), colnames(srt))
  graph["cell1", "cell2"] <- 1
  graph["cell2", "cell1"] <- 1
  graph["cell1", "cell6"] <- 2
  graph["cell6", "cell1"] <- 2
  srt@graphs[["test_graph"]] <- methods::as(graph, "Graph")
  cells_use <- paste0("cell", 1:5)

  expect_equal(
    as_matrix(graph[cells_use, cells_use, drop = FALSE]),
    as_matrix(graph)[cells_use, cells_use]
  )

  plot <- FeatureDimPlot(
    srt,
    features = c("gene1", "gene2"),
    reduction = "umap",
    cells = cells_use,
    compare_features = TRUE,
    graph = "test_graph",
    force = TRUE,
    theme_use = theme_blank
  )

  expect_true(inherits(plot, "patchwork") || inherits(plot, "ggplot"))
})

test_that("3D dimension plots retain highlighted traces and feature menus", {
  skip_if_not_installed("plotly")
  object <- make_cell_dim_plot_srt()
  embedding <- cbind(
    SeuratObject::Embeddings(object, "umap"),
    UMAP_3 = seq_len(ncol(object))
  )
  object[["umap3d"]] <- SeuratObject::CreateDimReducObject(
    embedding,
    key = "UMAP3D_",
    assay = "RNA"
  )
  original <- object
  selected <- c("cell1", "cell3")
  categorical <- plotly::plotly_build(CellDimPlot3D(
    object,
    group.by = "celltype",
    reduction = "umap3d",
    cells.highlight = selected,
    verbose = FALSE
  ))
  feature <- plotly::plotly_build(FeatureDimPlot3D(
    object,
    features = c("gene1", "gene2"),
    reduction = "umap3d",
    split.by = "major_type",
    layer = "counts",
    cells.highlight = selected,
    verbose = FALSE
  ))
  expect_equal(
    sum(vapply(
      categorical$x$data,
      function(trace) {
        if (identical(trace$name, "highlight")) 0L else length(trace$x)
      },
      integer(1)
    )),
    ncol(object)
  )
  expect_equal(length(tail(categorical$x$data, 1L)[[1L]]$x), length(selected))
  expect_equal(length(feature$x$data), 2L)
  expect_equal(
    as.numeric(feature$x$data[[1L]]$marker$color),
    as.numeric(SeuratObject::LayerData(object, layer = "counts")["gene1", ])
  )
  expect_equal(feature$x$layout$scene$xaxis$range, range(embedding[, 1]))
  expect_identical(
    vapply(
      feature$x$layout$updatemenus[[2L]]$buttons,
      function(button) button$label,
      character(1)
    ),
    c("gene1", "gene2")
  )
  for (highlight in list(NULL, selected)) {
    view <- if (is.null(highlight)) {
      plotly::plotly_build(FeatureDimPlot3D(
        object,
        features = c("gene1", "gene2"),
        reduction = "umap3d",
        split.by = "major_type",
        layer = "counts",
        verbose = FALSE
      ))
    } else {
      feature
    }
    buttons <- view$x$layout$updatemenus[[1L]]$buttons
    restore <- buttons[[1L]]$args[[1L]]
    expect_identical(buttons[[1L]]$label, "All.cells")
    for (axis in seq_len(3L)) {
      name <- c("x", "y", "z")[[axis]]
      expect_equal(
        as.numeric(restore[[name]][[1L]]),
        as.numeric(embedding[, axis])
      )
      if (!is.null(highlight)) {
        expect_equal(
          as.numeric(restore[[name]][[2L]]),
          as.numeric(embedding[highlight, axis])
        )
      }
      for (button in buttons[-1L]) {
        expected <- as.numeric(embedding[, axis])
        expected[object$major_type != button$label] <- NA_real_
        expect_equal(as.numeric(button$args[[1L]][[name]][[1L]]), expected)
      }
    }
  }
  expect_identical(object, original)
})

test_that("2D highlights treat FALSE as no highlight and validate requested cell IDs", {
  withr::local_seed(11L)
  object <- make_cell_dim_plot_srt()
  original <- object
  plotters <- list(
    function(ids) {
      CellDimPlot(
        object,
        group.by = "celltype",
        reduction = "umap",
        raster = FALSE,
        show_stat = FALSE,
        cells.highlight = ids
      )
    },
    function(ids) {
      FeatureDimPlot(
        object,
        features = "gene1",
        layer = "counts",
        reduction = "umap",
        raster = FALSE,
        show_stat = FALSE,
        bg_cutoff = -Inf,
        cells.highlight = ids
      )
    }
  )
  for (draw in plotters) {
    without_highlights <- ggplot2::ggplot_build(draw(NULL))$data
    expect_identical(
      ggplot2::ggplot_build(draw(FALSE))$data,
      without_highlights
    )
    expect_identical(
      ggplot2::ggplot_build(draw(character()))$data,
      without_highlights
    )
    expect_error(draw("missing-cell"), "No cells.*found")
    expect_warning(
      kept <- draw(c("missing-cell", "cell2")),
      "Some cells.*not found"
    )
    expect_identical(
      ggplot2::ggplot_build(kept)$data,
      ggplot2::ggplot_build(draw("cell2"))$data
    )
    expect_equal(nrow(tail(draw(TRUE)$layers, 1L)[[1L]]$data), ncol(object))
  }
  expect_identical(object, original)
})

test_that("3D highlights preserve traces for the matched IDs only", {
  skip_if_not_installed("plotly")
  withr::local_seed(11L)
  object <- make_cell_dim_plot_srt()
  embedding <- cbind(
    SeuratObject::Embeddings(object, "umap"),
    seq_len(ncol(object))
  )
  colnames(embedding) <- paste0("UMAP3D_", seq_len(ncol(embedding)))
  object[["umap3d"]] <- SeuratObject::CreateDimReducObject(
    embedding,
    key = "UMAP3D_",
    assay = "RNA"
  )
  plotters <- list(
    function(ids) {
      CellDimPlot3D(
        object,
        group.by = "celltype",
        reduction = "umap3d",
        cells.highlight = ids
      )
    },
    function(ids) {
      FeatureDimPlot3D(
        object,
        features = "gene1",
        layer = "counts",
        reduction = "umap3d",
        cells.highlight = ids
      )
    }
  )
  traces <- function(plot) {
    lapply(plotly::plotly_build(plot)$x$data, function(x) {
      x[c("name", "x", "y", "z", "marker")]
    })
  }
  for (draw in plotters) {
    expect_identical(traces(draw(FALSE)), traces(draw(NULL)))
    expect_error(draw("missing-cell"), "No cells.*found")
    expect_warning(
      kept <- draw(c("missing-cell", "cell3")),
      "Some cells.*not found"
    )
    expect_identical(traces(kept), traces(draw("cell3")))
    expect_length(tail(traces(draw(TRUE)), 1L)[[1L]]$x, ncol(object))
  }
})

test_that("correlation and expression statistic plots normalize highlight inputs", {
  withr::local_seed(11L)
  object <- make_cell_dim_plot_srt()
  meta <- object[[]]
  meta$cells <- rownames(meta)
  plotters <- list(
    function(ids) {
      FeatureCorPlot(
        object,
        features = c("gene1", "gene2"),
        group.by = "celltype",
        layer = "counts",
        raster = FALSE,
        cells.highlight = ids
      )
    },
    function(ids) {
      ExpressionStatPlot(
        meta.data = meta,
        stat.by = "nCount_RNA",
        group.by = "celltype",
        plot_type = "box",
        add_point = TRUE,
        cells.highlight = ids
      )
    },
    function(ids) {
      FeatureStatPlot(
        object,
        stat.by = "nCount_RNA",
        group.by = "celltype",
        layer = "counts",
        plot_type = "box",
        add_point = TRUE,
        cells.highlight = ids
      )
    }
  )
  for (draw in plotters) {
    expect_no_error(draw(FALSE))
    expect_error(draw("missing-cell"), "No cells.*found")
    expect_warning(draw(c("missing-cell", "cell3")), "Some cells.*not found")
  }
})

test_that("CellDimPlot preserves selected cell IDs without a graph or highlights", {
  obj <- make_cell_dim_plot_srt()
  selected <- colnames(obj)[c(2, 5, 8)]
  plots <- CellDimPlot(
    obj,
    cells = selected,
    group.by = "celltype",
    reduction = "umap",
    combine = FALSE
  )
  expect_setequal(rownames(plots[[1L]]$data), selected)
})

test_that("hexagon centres outside the embedding range survive binning", {
  skip_if_not_installed("hexbin")
  object <- make_cell_dim_plot_srt(100L)
  object$score <- seq_len(ncol(object))
  for (bins in c(20L, 50L)) {
    cell <- CellDimPlot(
      object, group.by = "celltype", reduction = "umap",
      hex = TRUE, hex.bins = bins, raster = FALSE, verbose = FALSE
    )
    feature <- FeatureDimPlot(
      object, features = "score", reduction = "umap",
      hex = TRUE, hex.bins = bins, raster = FALSE, verbose = FALSE
    )
    for (plot in list(cell, feature)) {
      layer <- ggplot2::ggplot_build(plot)$data[[1L]]
      expect_gt(nrow(layer), 0L)
      expect_true(all(is.finite(layer$x) & is.finite(layer$y)))
    }
    expect_equal(sum(ggplot2::ggplot_build(cell)$data[[1L]]$count), ncol(object))
  }
})
