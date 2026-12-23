test_that("metacell native helpers preserve KNN graph and count aggregation", {
  knn_idx <- rbind(
    c(2L, 3L),
    c(1L, 3L),
    c(1L, 2L)
  )
  actual_graph <- metacell_knn_adjacency(knn_idx, n_cells = 3L)
  expected_graph <- Matrix::sparseMatrix(
    i = c(1L, 1L, 2L, 2L, 3L, 3L),
    j = c(2L, 3L, 1L, 3L, 1L, 2L),
    x = 1,
    dims = c(3L, 3L)
  )
  expect_equal(as.matrix(actual_graph), as.matrix(expected_graph))

  counts <- Matrix::Matrix(
    matrix(c(1, 0, 2, 3, 4, 0, 0, 5, 6), nrow = 3L),
    sparse = TRUE,
    dimnames = list(paste0("g", 1:3), paste0("c", 1:3))
  )
  membership <- c("MC2", "MC1", "MC2")
  actual_counts <- metacell_aggregate_counts(counts, membership)
  expected_counts <- cbind(
    MC2 = Matrix::rowSums(counts[, c(1L, 3L), drop = FALSE]),
    MC1 = Matrix::rowSums(counts[, 2L, drop = FALSE])
  )

  expect_equal(as.matrix(actual_counts), expected_counts)
  expect_identical(colnames(actual_counts), c("MC2", "MC1"))
})

test_that("MetaCellPlot supports one or more metacell centroids", {
  cells <- paste0("cell", seq_len(6))
  counts <- Matrix::Matrix(
    matrix(seq_len(12), nrow = 2),
    sparse = TRUE,
    dimnames = list(c("gene1", "gene2"), cells)
  )
  original <- Seurat::CreateSeuratObject(counts = counts)
  original[["CellType"]] <- factor(rep(c("A", "B"), each = 3))
  embedding <- matrix(
    seq_len(12) / 12,
    nrow = 6,
    dimnames = list(cells, c("PC_1", "PC_2"))
  )
  original[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = embedding,
    key = "PC_",
    assay = "RNA"
  )

  metacell_counts <- Matrix::Matrix(
    matrix(seq_len(4), nrow = 2),
    sparse = TRUE,
    dimnames = list(c("gene1", "gene2"), c("mc1", "mc2"))
  )
  metacells <- Seurat::CreateSeuratObject(counts = metacell_counts)
  metacells[["CellType"]] <- factor(c("A", "B"))
  metacells@misc[["original_srt"]] <- original

  metacells@misc[["cell_membership"]] <- stats::setNames(
    rep(c("mc1", "mc2"), each = 3),
    cells
  )
  expect_s3_class(
    MetaCellPlot(
      metacells,
      reduction = "pca",
      group.by = "CellType"
    ),
    "ggplot"
  )

  metacells@misc[["cell_membership"]] <- stats::setNames(
    rep("mc1", length(cells)),
    cells
  )
  expect_s3_class(
    MetaCellPlot(
      metacells,
      reduction = "pca",
      group.by = "CellType"
    ),
    "ggplot"
  )
})

test_that("metacell metadata modes retain factor and locale tie ordering", {
  membership <- rep(c("m2", "m1", "m3"), each = 4L)
  group_names <- names(table(membership))
  groups <- match(membership, group_names)
  for (values in list(
    c(
      "\u00e9",
      "e\u0301",
      "\u00e9",
      "e\u0301",
      "e\u0301",
      "\u00e9",
      "e\u0301",
      "\u00e9",
      NA_character_,
      "NA",
      "NA",
      NA_character_
    ),
    factor(
      c("a", "b", "b", "a", NA, NA, "a", NA, "", "", NA, ""),
      levels = c("b", "", "a", NA),
      exclude = NULL
    ),
    c(TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, NA, FALSE, rep(NA, 4L))
  )) {
    expected <- vapply(
      split(values, membership),
      function(v) {
        v <- v[!is.na(v)]
        if (!length(v)) {
          return(NA_character_)
        }
        names(sort(table(v), decreasing = TRUE))[1L]
      },
      character(1)
    )
    expect_identical(
      metacell_group_modes(values, membership, groups, group_names),
      expected
    )
  }
})

test_that("metacell group indices preserve interaction order and empty labels", {
  data <- data.frame(
    condition = factor(
      c("z", "", "z", "x.y", "", "x.y"),
      levels = c("x.y", "", "z")
    ),
    sample = factor(c("b", "b", "a", "a", "a", "a"), levels = c("b", "a"))
  )
  for (columns in list(data["condition"], data)) {
    group <- do.call(
      interaction,
      c(unname(columns), list(drop = TRUE, sep = "."))
    )
    expected <- stats::setNames(
      lapply(levels(group), function(x) which(group == x)),
      levels(group)
    )
    expect_identical(metacell_split_groups(columns), expected)
  }
})

test_that("metacell normalization preserves sparse values, storage and input", {
  sparse <- Matrix::sparseMatrix(
    i = c(1L, 2L, 3L, 1L, 2L),
    j = c(1L, 1L, 1L, 3L, 3L),
    x = c(0, 5, 11, 1e-250, 1e200),
    dims = c(5L, 4L),
    dimnames = list(letters[1:5], LETTERS[1:4])
  )
  sparse@factors <- list(previous = 1)
  dense <- sparse
  dense[,] <- 1
  for (counts in list(sparse, dense)) {
    before <- unserialize(serialize(counts, NULL))
    totals <- Matrix::colSums(counts)
    totals[totals == 0] <- 1
    for (scale in c(0, 1e-320, 10000)) {
      expected <- log1p(sweep(counts, 2, totals, "/") * scale)
      expect_identical(lognorm_counts(counts, scale), expected)
      expect_identical(counts, before)
    }
  }
})
