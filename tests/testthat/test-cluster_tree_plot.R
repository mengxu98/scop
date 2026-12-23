make_cluster_tree_seurat <- function() {
  counts <- matrix(
    c(
      5,
      0,
      1,
      0,
      4,
      1,
      0,
      3,
      0,
      4,
      1,
      0,
      2,
      1,
      5,
      0,
      0,
      3
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:3), paste0("Cell", 1:6))
  )
  counts <- methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt[["RNA_snn_res.1"]] <- factor(c("0", "1", "1", "2", "3", "4"))
  srt[["RNA_snn_res.0.2"]] <- factor(c("0", "0", "1", "1", "1", "2"))
  srt[["RNA_snn_res.0.8"]] <- factor(c("0", "0", "3", "1", "1", "2"))
  srt[["SCT_snn_res.0.2"]] <- factor(c("A", "A", "B", "B", "B", "C"))
  srt
}

test_that("ClusterTreePlot detects and sorts Seurat resolution columns", {
  srt <- make_cluster_tree_seurat()

  info <- clustertree_resolve_cluster_cols(srt, prefix = "RNA_snn")

  expect_equal(
    info$column,
    c("RNA_snn_res.0.2", "RNA_snn_res.0.8", "RNA_snn_res.1")
  )
  expect_equal(info$resolution, c(0.2, 0.8, 1))
})

test_that("ClusterTreePlot auto-detection keeps one clustering prefix", {
  srt <- make_cluster_tree_seurat()

  info <- clustertree_resolve_cluster_cols(srt)

  expect_equal(unique(info$prefix), "RNA_snn")
  expect_equal(
    info$column,
    c("RNA_snn_res.0.2", "RNA_snn_res.0.8", "RNA_snn_res.1")
  )
})

test_that("ClusterTreePlot auto-detection respects uppercase default SNN prefix", {
  srt <- make_cluster_tree_seurat()
  srt@meta.data[c(
    "RNA_snn_res.0.2",
    "RNA_snn_res.0.8",
    "RNA_snn_res.1"
  )] <- NULL
  srt[["RNA_SNN_res.0.2"]] <- factor(c("0", "0", "1", "1", "1", "2"))
  srt[["RNA_SNN_res.0.8"]] <- factor(c("0", "0", "3", "1", "1", "2"))
  srt[["SCT_snn_res.0.8"]] <- factor(c("A", "A", "C", "B", "B", "C"))
  srt[["SCT_snn_res.1"]] <- factor(c("A", "D", "C", "B", "B", "C"))

  info <- clustertree_resolve_cluster_cols(srt)

  expect_equal(unique(info$prefix), "RNA_SNN")
  expect_equal(info$column, c("RNA_SNN_res.0.2", "RNA_SNN_res.0.8"))
})

test_that("ClusterTreePlot respects manual cluster column order", {
  srt <- make_cluster_tree_seurat()

  info <- clustertree_resolve_cluster_cols(
    srt,
    cluster_cols = c("RNA_snn_res.1", "RNA_snn_res.0.2")
  )

  expect_equal(info$column, c("RNA_snn_res.1", "RNA_snn_res.0.2"))
})

test_that("ClusterTreePlot filters prefix and resolutions", {
  srt <- make_cluster_tree_seurat()

  info <- clustertree_resolve_cluster_cols(
    srt,
    prefix = "RNA_snn",
    resolutions = c(0.2, 1)
  )

  expect_equal(info$column, c("RNA_snn_res.0.2", "RNA_snn_res.1"))
})

test_that("ClusterTreePlot builds node and edge statistics", {
  srt <- make_cluster_tree_seurat()
  info <- clustertree_resolve_cluster_cols(srt, prefix = "RNA_snn")
  tree_data <- clustertree_build_data(srt@meta.data, info)

  node <- tree_data$nodes[tree_data$nodes$node_id == "RNA_snn_res.0.2::1", ]
  expect_equal(node$size, 3)

  edge <- tree_data$all_edges[
    tree_data$all_edges$from_node == "RNA_snn_res.0.2::1" &
      tree_data$all_edges$to_node == "RNA_snn_res.0.8::1",
  ]
  expect_equal(edge$count, 2)
  expect_equal(edge$in_prop, 1)
  expect_equal(edge$out_prop, 2 / 3)

  column_bottoms <- tapply(
    tree_data$nodes$y,
    tree_data$nodes$resolution_index,
    min
  )
  expect_equal(as.numeric(column_bottoms), rep(0, length(column_bottoms)))

  column_tops <- tapply(
    tree_data$nodes$y,
    tree_data$nodes$resolution_index,
    max
  )
  expect_gt(tail(column_tops, 1), column_tops[1])

  first_column_y <- tree_data$nodes$y[
    tree_data$nodes$resolution_index == min(tree_data$nodes$resolution_index)
  ]
  expect_gt(min(diff(sort(first_column_y))), 1)
})

test_that("ClusterTreePlot accepts numeric metadata feature overlays", {
  srt <- make_cluster_tree_seurat()
  srt$G2M_score <- seq_len(ncol(srt))

  plot <- ClusterTreePlot(srt, prefix = "RNA_snn", features = "G2M_score")
  feature_values <- clustertree_feature_values(
    srt,
    features = "G2M_score",
    cluster_cols = c("RNA_snn_res.0.2", "RNA_snn_res.0.8")
  )

  expect_s3_class(plot, "ggplot")
  expect_named(feature_values, "G2M_score")
})

test_that("ClusterTreePlot preserves named feature-list groups", {
  srt <- make_cluster_tree_seurat()

  plots <- ClusterTreePlot(
    srt,
    prefix = "RNA_snn",
    features = list(Beta = c("Gene1", "Gene2"), Alpha = "Gene1"),
    combine = FALSE
  )

  expect_type(plots, "list")
  expect_named(plots, c("Beta", "Alpha"))
})

test_that("ClusterTreePlot aligns feature values to metadata cells", {
  srt <- make_cluster_tree_seurat()
  values <- c(Cell3 = 10, Cell1 = 2, Cell5 = 4)

  feature_nodes <- clustertree_aggregate_feature_values(
    values = values,
    meta_data = srt@meta.data,
    cluster_cols = "RNA_snn_res.0.2"
  )

  expect_equal(
    feature_nodes$feature_value[feature_nodes$node_id == "RNA_snn_res.0.2::0"],
    2
  )
  expect_equal(
    feature_nodes$feature_value[feature_nodes$node_id == "RNA_snn_res.0.2::1"],
    7
  )
})

test_that("ClusterTreePlot preserves the return_data contract", {
  srt <- make_cluster_tree_seurat()

  out <- ClusterTreePlot(
    srt,
    prefix = "RNA_snn",
    return_data = TRUE
  )

  expect_named(
    out,
    c("plot", "nodes", "edges", "all_edges", "cluster_info")
  )
  expect_s3_class(out$plot, "ggplot")
  expect_gte(nrow(out$all_edges), nrow(out$edges))
})

test_that("ClusterTreePlot errors without multi-resolution columns", {
  counts <- matrix(
    1,
    nrow = 2,
    ncol = 3,
    dimnames = list(paste0("Gene", 1:2), paste0("Cell", 1:3))
  )
  counts <- methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
  srt <- Seurat::CreateSeuratObject(counts = counts)

  expect_error(
    ClusterTreePlot(srt),
    "No multi-resolution Seurat clustering columns"
  )
})

test_that("cluster tree margins use only cells observed at both resolutions", {
  info <- data.frame(
    column = c("low", "mid", "high"),
    resolution = 1:3,
    resolution_label = c("1", "2", "3")
  )
  metadata <- data.frame(
    low = c("A", "A", "2", NA, "NA", NA),
    mid = c("X", NA, "Y", "Y", "X", NA),
    high = c(NA, "I", NA, NA, NA, "J")
  )
  result <- clustertree_build_data(metadata, info)
  expect_equal(nrow(result$all_edges), 3L)
  expect_true(all(result$all_edges$to_column == "mid"))
  expect_equal(unname(result$all_edges$from_size), rep(1, 3L))
  expect_equal(
    result$all_edges$to_size[result$all_edges$to_cluster == "X"],
    c(2, 2)
  )
  expect_equal(nrow(result$nodes[result$nodes$column == "high", ]), 2L)
  expect_true(all(is.finite(result$nodes$y)))

  with_empty <- clustertree_build_data(
    transform(metadata, mid = NA_character_),
    info
  )
  expect_equal(nrow(with_empty$all_edges), 0L)
  expect_false("mid" %in% with_empty$nodes$column)
  expect_error(
    clustertree_build_data(
      transform(
        metadata,
        low = NA_character_,
        mid = NA_character_,
        high = NA_character_
      ),
      info
    ),
    "nonmissing cluster labels"
  )
})
