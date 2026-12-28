cnv_plot_fixture <- function() {
  x <- matrix(
    as.numeric(1:24),
    nrow = 4,
    dimnames = list(paste0("g", 1:4), paste0("C", 1:6))
  )
  srt <- Seurat::CreateSeuratObject(counts = Matrix::Matrix(x, sparse = TRUE))
  srt$sample <- factor(rep(c("A", "Z"), each = 3), levels = c("Z", "A", "unused"))
  srt$custom_fastCNV_prediction <- rep("other", 6)
  srt$CNV_prediction <- rep("previous", 6)
  info <- data.frame(
    cell = colnames(x),
    prediction = c("normal", "normal", "tumor", "tumor", "tumor", NA),
    cluster = c("a", "b", "b", "c", "c", "c"),
    score = seq_len(6) / 10
  )
  rownames(x) <- c("2.q1", "1.q1", "1.p10", "1.p2")
  srt@tools$custom <- list(
    active_method = "fastCNV",
    methods = list(fastCNV = list(
      method = "fastCNV",
      cnv_matrix = x,
      cell_info = info[6:1, ],
      parameters = list(prefix = "custom", sample.by = "sample", pooledReference = FALSE)
    ))
  )
  srt
}

test_that("CNV plots use the selected result and respect explicit metadata and colors", {
  srt <- cnv_plot_fixture()
  before <- srt[[]]
  colors <- c(normal = "#223344", tumor = "#EE9988")
  p <- CNVPlot(srt, "bar", tool_name = "custom", method = "FASTCNV", palcolor = colors)
  expect_identical(as.character(p$data$value), c("tumor", "normal", "NA"))
  expect_equal(p$data$n, c(3, 2, 1))
  expect_identical(
    p$scales$get_scales("fill")$palette(3),
    c(tumor = "#EE9988", normal = "#223344", "NA" = "#BDBDBD")
  )
  p <- CNVPlot(srt, "bar", tool_name = "custom", value = "custom_fastCNV_prediction")
  expect_identical(as.character(p$data$value), "other")
  p <- CNVPlot(srt, "bar", tool_name = "custom", group.by = "custom_fastCNV_prediction")
  expect_identical(unique(as.character(p$data$group)), "other")
  expect_equal(p$data$n, c(3, 2, 1))
  expect_identical(srt[[]], before)
  srt$label <- c("Missing", "A", NA, "A", "Missing", "")
  groups <- CNVPlot(srt, "bar", tool_name = "custom", group.by = "label")
  expect_equal(sum(groups$data$n), ncol(srt))
  expect_equal(nrow(unique(groups$data["group"])), 3L)
  expect_true(all(is.finite(groups$data$fraction)))
  srt@tools$custom$methods$fastCNV$cell_info <- NULL
  legacy <- CNVPlot(srt, "bar", tool_name = "custom")
  expect_identical(as.character(legacy$data$value), "other")
})

test_that("CNV trees use only current cells and warn on independent sample comparisons", {
  srt <- cnv_plot_fixture()
  tree <- function(x, by, ...) {
    CNVPlot(x, "tree", tool_name = "custom", cluster_tree_by = by, ...)
  }
  expect_warning(tree(srt, "cluster"), "pooledReference = TRUE")
  expect_warning(
    sampled <- tree(srt, "cell", sample_by = "sample", max_cells = 2),
    "pooledReference = TRUE"
  )
  expect_setequal(as.character(srt[[]][sampled$labels, "sample"]), c("A", "Z"))
  sub <- srt[, 1:3]
  expect_no_warning(cell_tree <- tree(sub, "cell"))
  expect_identical(cell_tree$labels, colnames(sub))
  expect_no_warning(cluster_tree <- tree(sub, "cluster"))
  expect_setequal(cluster_tree$labels, c("a", "b"))
  expect_error(tree(srt[, 1], "cell"), "two cells")
  srt@tools$custom$methods$fastCNV$parameters$pooledReference <- TRUE
  expect_no_warning(tree(srt, "cluster"))
})

test_that("CNV heatmaps retain group order, named colors and natural window order", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  srt <- cnv_plot_fixture()
  expect_no_warning(ht <- CNVPlot(
    srt,
    tool_name = "custom",
    palcolor = c(tumor = "#EE9988", normal = "#223344"),
    heatmap_legend_param = list(at = c(-0.5, 0.5)),
    use_raster = FALSE
  ))
  expect_identical(colnames(ht@matrix), c("1.p2", "1.p10", "1.q1", "2.q1"))
  expect_equal(ht@matrix_legend_param$at, c(-0.5, 0.5))
  expect_identical(ht@matrix_legend_param$labels, c("-0.5", "0.5"))
  expect_equal(ht@matrix_legend_param$legend_height, grid::unit(24, "mm"))
  cols <- ht@left_annotation@anno_list$group@color_mapping@colors
  expect_identical(unname(cols[c("normal", "tumor")]), c("#223344FF", "#EE9988FF"))
  expect_warning(
    agg <- CNVPlot(srt, tool_name = "custom", aggregate_by = "sample"),
    "pooledReference = TRUE"
  )
  expect_identical(rownames(agg@matrix), c("Z", "A"))
  expect_equal(
    agg@matrix["Z", ],
    rowMeans(srt@tools$custom$methods$fastCNV$cnv_matrix[colnames(agg@matrix), 4:6])
  )
  expect_no_warning(CNVPlot(srt[, 1:3], tool_name = "custom", aggregate_by = "sample"))
})

test_that("CNV colors override labels individually and missing predictions use clusters", {
  srt <- cnv_plot_fixture()
  srt@tools$custom$methods$fastCNV$cell_info$prediction <- NA_character_
  p <- CNVPlot(srt, "bar", tool_name = "custom", palcolor = c(b = "#123456"))
  expect_identical(p$scales$get_scales("fill")$palette(3)[["b"]], "#123456")
  expect_identical(as.character(p$data$value), c("a", "b", "c"))
  expect_equal(p$data$n, c(1, 2, 3))
})
