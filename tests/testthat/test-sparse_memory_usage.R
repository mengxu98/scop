test_that("scFEA comparison statistics match dense row SDs", {
  skip_if_not_installed("MatrixGenerics")
  mat <- Matrix::Matrix(
    c(
      0,
      1,
      0,
      3,
      2,
      0,
      0,
      4,
      0,
      5,
      6,
      0
    ),
    nrow = 3,
    byrow = TRUE,
    sparse = TRUE
  )
  rownames(mat) <- paste0("m", seq_len(nrow(mat)))
  colnames(mat) <- paste0("c", seq_len(ncol(mat)))

  sparse_sd <- MatrixGenerics::rowSds(mat)
  dense_sd <- apply(as_matrix(mat), 1, stats::sd)

  expect_equal(sparse_sd, dense_sd)
})

test_that("SCENICPlus sparse coercion preserves values and dimnames", {
  mat <- Matrix::rsparsematrix(8, 5, density = 0.25)
  rownames(mat) <- paste0("g", seq_len(nrow(mat)))
  colnames(mat) <- paste0("c", seq_len(ncol(mat)))

  out <- methods::as(Matrix::Matrix(mat, sparse = TRUE), "dgCMatrix")

  expect_s4_class(out, "dgCMatrix")
  expect_equal(dimnames(out), dimnames(mat))
  expect_equal(as_matrix(out), as_matrix(mat))
})

test_that("spatial sparse matrix coercion preserves values without imputing non-finite data", {
  mat <- matrix(c(1, 0, NA, 4, Inf, 0), nrow = 2)
  rownames(mat) <- c("g1", "g2")
  colnames(mat) <- paste0("c", seq_len(ncol(mat)))

  out <- spatial_integration_sparse_matrix(mat)

  expect_s4_class(out, "dgCMatrix")
  expect_equal(dimnames(out), dimnames(mat))
  expect_equal(as_matrix(out), mat)
  expect_true(is.na(out[1, 2]))
  expect_identical(out[1, 3], Inf)
})

test_that("spatial integration prepares merged objects without SplitObject", {
  counts <- Matrix::Matrix(
    c(
      1,
      0,
      2,
      0,
      0,
      3,
      0,
      4,
      5,
      0,
      0,
      6
    ),
    nrow = 3,
    byrow = TRUE,
    sparse = TRUE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt$sample <- rep(c("s1", "s2"), each = 2)
  srt$col <- c(1, 2, 1, 2)
  srt$row <- c(1, 1, 2, 2)

  testthat::local_mocked_bindings(
    SplitObject = function(...) stop("SplitObject should not be called"),
    .package = "Seurat"
  )

  input <- spatial_integration_prepare_input(
    object = srt,
    sample.by = "sample",
    assay = "RNA",
    layer = "counts",
    features = NULL,
    image = NULL,
    coord.cols = c("col", "row")
  )

  expect_s4_class(input$expr, "dgCMatrix")
  expect_equal(input$samples, c("s1", "s2"))
  expect_equal(names(input$expr_list), c("s1", "s2"))
})

test_that("RunUMAP2 crops requested dims to available embeddings", {
  counts <- Matrix::Matrix(
    c(
      1,
      0,
      2,
      0,
      3,
      0,
      0,
      2,
      0,
      3,
      0,
      4,
      5,
      0,
      4,
      0,
      3,
      0,
      0,
      1,
      0,
      2,
      0,
      3,
      4,
      0,
      3,
      0,
      2,
      0
    ),
    nrow = 5,
    byrow = TRUE,
    sparse = TRUE
  )
  rownames(counts) <- paste0("g", seq_len(nrow(counts)))
  colnames(counts) <- paste0("c", seq_len(ncol(counts)))
  srt <- Seurat::CreateSeuratObject(counts = counts)
  emb <- matrix(
    stats::rnorm(ncol(srt) * 3),
    nrow = ncol(srt),
    dimnames = list(colnames(srt), paste0("PC_", 1:3))
  )
  srt[["pca"]] <- Seurat::CreateDimReducObject(
    embeddings = emb,
    key = "PC_",
    assay = "RNA"
  )

  out <- RunUMAP2(
    srt,
    reduction = "pca",
    dims = 1:10,
    n.components = 2,
    n.neighbors = 3,
    n.epochs = 10,
    reduction.name = "crop_umap",
    reduction.key = "cropUMAP_",
    verbose = FALSE
  )

  expect_true("crop_umap" %in% SeuratObject::Reductions(out))
  expect_equal(ncol(Seurat::Embeddings(out, "crop_umap")), 2)
})

test_that("RunUMAP2 graph path handles fewer stored edges than requested", {
  graph <- Matrix::sparseMatrix(
    i = c(1, 2, 2, 3, 3, 4, 4, 5),
    j = c(2, 1, 3, 2, 4, 3, 5, 4),
    x = 1,
    dims = c(5, 5),
    dimnames = list(paste0("cell", 1:5), paste0("cell", 1:5))
  )
  graph <- methods::as(graph, "Graph")

  out <- RunUMAP2(
    graph,
    assay = "RNA",
    n.neighbors = 3,
    n.components = 2,
    n.epochs = 10,
    seed.use = 41,
    verbose = FALSE
  )

  expect_s4_class(out, "DimReduc")
  expect_equal(dim(Seurat::Embeddings(out)), c(5, 2))
  expect_false(anyNA(Seurat::Embeddings(out)))
})

test_that("CIBERSORT matrix validation handles sparse matrices once", {
  mat <- Matrix::Matrix(
    c(1, 0, 3, 4, 5, 6),
    nrow = 2,
    sparse = TRUE
  )
  rownames(mat) <- c("GeneA", "GeneB")
  colnames(mat) <- c("Sample1", "Sample2", "Sample3")

  out <- cibersort_check_matrix(mat, "count_matrix")

  expect_type(out, "double")
  expect_equal(dimnames(out), dimnames(mat))
  expect_equal(out, as_matrix(mat))
})

test_that("scTenifold network plot subsets sparse networks before dense conversion", {
  net <- Matrix::Matrix(
    c(
      0,
      1,
      0,
      0,
      2,
      0,
      3,
      0,
      0,
      4,
      0,
      5,
      0,
      0,
      6,
      0
    ),
    nrow = 4,
    byrow = TRUE,
    sparse = TRUE
  )
  dimnames(net) <- list(paste0("g", 1:4), paste0("g", 1:4))
  bundle <- list(
    result = list(tensorNetworks = list(WT = net)),
    parameters = list(gKO = "g1")
  )
  dr <- data.frame(
    gene = paste0("g", 1:4),
    FC = c(4, 3, 2, 1),
    p.adj = c(0.01, 0.02, 0.5, 0.8),
    status = factor(
      c("Knockout", "Significant", "NS", "NS"),
      levels = c("Knockout", "Significant", "NS")
    )
  )

  p <- sctenifold_plot_network(
    bundle = bundle,
    dr = dr,
    top_n = 3,
    features = NULL,
    label = FALSE,
    pt.size = 2,
    label.size = 3,
    edge_top_n = 5,
    edge_threshold = NULL,
    cols.sig = "#D7301F",
    cols.ns = "grey70",
    cols.ko = "#4575B4",
    title = NULL,
    theme_use = ggplot2::theme_void(),
    theme_args = list()
  )

  expect_s3_class(p, "ggplot")
})

test_that("Palantir boundary distance shortcuts match full distance matrices", {
  ms_data <- matrix(
    c(
      0,
      0,
      1,
      0,
      0,
      2,
      2,
      2,
      3,
      1
    ),
    ncol = 2,
    byrow = TRUE
  )
  early_cell <- 1L
  dm_boundaries <- c(2L, 3L, 5L)

  full_ec <- as.matrix(stats::dist(rbind(
    ms_data[early_cell, , drop = FALSE],
    ms_data[dm_boundaries, , drop = FALSE]
  )))
  shortcut_ec <- sqrt(rowSums(
    sweep(
      ms_data[dm_boundaries, , drop = FALSE],
      2,
      ms_data[early_cell, ],
      "-"
    )^2
  ))

  expect_equal(unname(shortcut_ec), unname(full_ec[1, -1]))
  expect_identical(
    dm_boundaries[which.min(shortcut_ec)],
    dm_boundaries[which.min(full_ec[1, -1])]
  )

  high_rank_ms <- ms_data[c(1L, 4L), , drop = FALSE]
  boundary_ms <- ms_data[c(2L, 3L, 5L), , drop = FALSE]
  full_boundary <- as.matrix(stats::dist(rbind(high_rank_ms, boundary_ms)))
  dist_part_full <- full_boundary[
    seq_len(nrow(high_rank_ms)),
    nrow(high_rank_ms) + seq_len(nrow(boundary_ms)),
    drop = FALSE
  ]
  dist_part_shortcut <- vapply(
    seq_len(nrow(boundary_ms)),
    function(j) sqrt(rowSums(sweep(high_rank_ms, 2, boundary_ms[j, ], "-")^2)),
    numeric(nrow(high_rank_ms))
  )

  expect_equal(unname(dist_part_shortcut), unname(dist_part_full))
  expect_equal(
    unname(apply(dist_part_shortcut, 1, which.min)),
    unname(apply(dist_part_full, 1, which.min))
  )
})

test_that("scFEA one-versus-rest reuses ranks without changing signed or tied statistics", {
  counts <- Matrix::Matrix(matrix(rep(c(1, 2, 3), 12), nrow = 3), sparse = TRUE)
  dimnames(counts) <- list(paste0("m", 1:3), paste0("c", 1:12))
  object <- SeuratObject::CreateSeuratObject(counts)
  object$group <- factor(
    rep(c("third", "first", "other"), length.out = 12),
    levels = c("first", "other", "third")
  )
  x <- matrix(
    rep(c(-1, 0, 1, 2, 2, -1, 5, 0), length.out = 36),
    nrow = 3,
    dimnames = dimnames(counts)
  )
  x[3, ] <- 0
  for (mat in list(x, Matrix::Matrix(abs(x), sparse = TRUE))) {
    contrasts <- scfea_prepare_contrasts(object, "group", mat, NULL, NULL)
    expect_identical(names(contrasts$items), levels(object$group))
    for (item in contrasts$items) {
      args <- list(
        mat = mat,
        group_df = item$group_df,
        ident.1 = item$ident.1,
        ident.2 = item$ident.2
      )
      expect_length(item$p_values, nrow(mat))
      expect_identical(
        do.call(
          scfea_compare_features,
          c(args, list(p_values = item$p_values))
        ),
        do.call(scfea_compare_features, args)
      )
    }
  }
  x[1, 1] <- NA_real_
  missing <- scfea_prepare_contrasts(object, "group", x, NULL, NULL)
  expect_true(all(vapply(
    missing$items,
    function(item) is.null(item$p_values),
    logical(1)
  )))
})

test_that("scFEA preserves both Wilcoxon tails for separated groups", {
  x <- rbind(
    forward = rep(c(1, 0), c(100, 200)),
    reverse = rep(c(-1, 0), c(100, 200))
  )
  colnames(x) <- paste0("cell", seq_len(ncol(x)))
  groups <- data.frame(
    cell = colnames(x),
    group = rep(c("a", "b"), c(100, 200))
  )
  sigma <- sqrt((100 * 200 / 12) * (301 - (100^3 + 200^3 - 300) / (300 * 299)))
  expected <- 2 * stats::pnorm(-(100 * 200 / 2 - 0.5) / sigma)
  for (m in list(x, Matrix::Matrix(x, sparse = TRUE))) {
    fit <- scfea_compare_features(
      m,
      ident.1 = "a",
      ident.2 = "b",
      group_df = groups
    )
    expect_true(all(fit$p_val > 0))
    expect_equal(fit$p_val / expected, c(1, 1), tolerance = 1e-14)
    expect_identical(fit$p_val[1], fit$p_val[2])
  }
})
