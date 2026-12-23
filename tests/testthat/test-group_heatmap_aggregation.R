group_heatmap_legacy_aggregate <- function(mat, groups, fun) {
  out <- Matrix::t(stats::aggregate(
    Matrix::t(mat),
    by = list(groups),
    FUN = fun
  ))
  colnames(out) <- out[1, , drop = FALSE]
  out <- out[-1, , drop = FALSE]
  class(out) <- "numeric"
  out
}

test_that("GroupHeatmap default aggregation and expression fractions match aggregate", {
  mat <- matrix(
    c(1, 0, 2, 4, 3, 1, 5, 2, 4, 6, 0, 8),
    nrow = 3,
    dimnames = list(paste0("Gene", 1:3), paste0("Cell", 1:4))
  )
  groups <- factor(c("B", "A", "B", "A"), levels = c("A", "B", "unused"))
  names(groups) <- colnames(mat)
  legacy_mean <- group_heatmap_legacy_aggregate(mat, groups, base::mean)
  legacy_fraction <- group_heatmap_legacy_aggregate(
    mat,
    groups,
    function(x) sum(x > 2) / length(x)
  )

  expect_identical(group_heatmap_aggregate_matrix(mat, groups), legacy_mean)
  expect_identical(
    group_heatmap_expression_fraction(mat, groups, exp_cutoff = 2),
    legacy_fraction
  )
})

test_that("GroupHeatmap custom aggregation retains the aggregate fallback", {
  mat <- matrix(
    c(1, 0, 2, 4, 3, 1, 5, 2, 4, 6, 0, 8),
    nrow = 3,
    dimnames = list(paste0("Gene", 1:3), paste0("Cell", 1:4))
  )
  groups <- factor(c("B", "A", "B", "A"), levels = c("A", "B"))
  names(groups) <- colnames(mat)
  expect_identical(
    group_heatmap_aggregate_matrix(mat, groups, stats::median),
    group_heatmap_legacy_aggregate(mat, groups, stats::median)
  )
})

test_that("GroupHeatmap single-feature aggregation retains values and gene names", {
  mat <- matrix(
    c(1, 0, 4, 2),
    nrow = 1,
    dimnames = list("Rpsa", paste0("Cell", 1:4))
  )
  groups <- factor(c("B", "A", "B", "A"), levels = c("A", "B", "unused"))
  names(groups) <- colnames(mat)

  expect_identical(
    group_heatmap_aggregate_matrix(mat, groups),
    matrix(c(1, 2.5), nrow = 1, dimnames = list("Rpsa", c("A", "B")))
  )
  expect_identical(
    group_heatmap_expression_fraction(mat, groups, exp_cutoff = 2),
    matrix(c(0, 0.5), nrow = 1, dimnames = list("Rpsa", c("A", "B")))
  )
})

test_that("GroupHeatmap single-feature aggregation supports one observed group", {
  mat <- matrix(
    c(1, 0, 4, 2),
    nrow = 1,
    dimnames = list("Rpsa", paste0("Cell", 1:4))
  )
  groups <- factor(rep("A", 4), levels = c("A", "unused"))
  names(groups) <- colnames(mat)

  expect_identical(
    group_heatmap_aggregate_matrix(mat, groups),
    matrix(1.75, nrow = 1, dimnames = list("Rpsa", "A"))
  )
  expect_identical(
    group_heatmap_expression_fraction(mat, groups, exp_cutoff = 2),
    matrix(0.25, nrow = 1, dimnames = list("Rpsa", "A"))
  )
})

test_that("GroupHeatmap yields the same library-normalized values from metadata and counts", {
  counts <- Matrix::Matrix(
    rbind(target = c(1, 4, 2, 3), reference = c(3, 0, 6, 7)),
    sparse = TRUE
  )
  colnames(counts) <- paste0("cell", 1:4)
  object <- SeuratObject::CreateSeuratObject(counts)
  object$group <- factor(c("B", "A", "B", "A"), levels = c("A", "B"))
  draw <- function(x) {
    GroupHeatmap(
      x,
      features = "target",
      group.by = "group",
      exp_method = "raw",
      lib_normalize = TRUE,
      verbose = FALSE
    )$matrix_list$group
  }
  expected <- matrix(
    c(3.9, 1.5),
    nrow = 1,
    dimnames = list("target", c("A", "B"))
  )
  expect_equal(draw(object), expected)
  object$nCount_RNA <- NULL
  expect_equal(draw(object), expected)
})

test_that("GroupHeatmap single-gene split heatmaps agree with multi-gene heatmaps", {
  counts <- Matrix::Matrix(
    rbind(Rpsa = c(1, 0, 4, 2), Reference = c(9, 10, 6, 8)),
    sparse = TRUE
  )
  colnames(counts) <- paste0("Cell", 1:4)
  object <- SeuratObject::CreateSeuratObject(counts = counts)
  object$celltype.1 <- factor(c("B", "A", "B", "A"), levels = c("A", "B"))
  object$group <- factor(c("CTRL", "CTRL", "Day1", "Day1"))

  single <- GroupHeatmap(
    object,
    features = "Rpsa",
    group.by = "celltype.1",
    split.by = "group",
    cell_split_palette = "Dark2"
  )
  expected <- matrix(
    (c(0, 2, 1, 4) - 1.75) / sqrt(35 / 12),
    nrow = 1,
    dimnames = list("Rpsa", c("A : CTRL", "A : Day1", "B : CTRL", "B : Day1"))
  )
  expect_identical(dimnames(single$matrix_list$celltype.1), dimnames(expected))
  expect_equal(c(single$matrix_list$celltype.1), c(expected))
  expect_identical(rownames(single$feature_metadata), "Rpsa")

  multiple <- GroupHeatmap(
    object,
    features = c("Rpsa", "Reference"),
    group.by = "celltype.1",
    split.by = "group",
    cell_split_palette = "Dark2"
  )
  expect_equal(
    c(single$matrix_list$celltype.1),
    c(multiple$matrix_list$celltype.1["Rpsa", , drop = FALSE])
  )

  flipped_dots <- GroupHeatmap(
    object,
    features = "Rpsa",
    group.by = "celltype.1",
    split.by = "group",
    cell_split_palette = "Dark2",
    flip = TRUE,
    add_dot = TRUE
  )
  expect_identical(
    dimnames(flipped_dots$matrix_list$celltype.1),
    dimnames(expected)
  )
  expect_equal(c(flipped_dots$matrix_list$celltype.1), c(expected))
})
