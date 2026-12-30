test_that("KNN vote maxima and compact winners preserve ties and missing rows", {
  labels <- rbind(
    Q1 = c("A", "B", "A", NA),
    Q2 = c("B", "A", "B", "A"),
    Q3 = rep(NA_character_, 4L)
  )
  votes <- knn_vote_labels(labels, levels = c("A", "B"))
  compact <- knn_vote_labels(
    labels,
    levels = c("A", "B"),
    keep_probability = FALSE
  )

  expect_identical(votes$maximum, apply(votes$probability, 1L, max))
  expect_identical(votes$best, c(Q1 = "A", Q2 = "A", Q3 = NA_character_))
  expect_identical(compact$best, votes$best)
  expect_null(compact$probability)
})

test_that("KNN probabilities leave unused levels at zero and empty rows missing", {
  labels <- rbind(
    first = c("C", "A", "C", NA),
    second = c("C", "A", "A", "C"),
    missing = c(NA, NA, NA, NA),
    last = c("A", "C", NA, NA)
  )
  levels <- c("A", "B", "C", "D")
  result <- knn_vote_labels(labels, levels = levels)
  compact <- knn_vote_labels(labels, levels = levels, keep_probability = FALSE)
  expect_identical(
    result$probability,
    rbind(
      first = c(A = 1 / 3, B = 0, C = 2 / 3, D = 0),
      second = c(0.5, 0, 0.5, 0),
      missing = rep(NA_real_, 4),
      last = c(0.5, 0, 0.5, 0)
    )
  )
  expect_identical(
    result$best,
    c(first = "C", second = "A", missing = NA_character_, last = "A")
  )
  expect_identical(compact$best, result$best)
})

test_that("matrix neighbor dispatch remains available to KNN reference mapping", {
  set.seed(17)
  reference <- matrix(
    stats::rnorm(80),
    nrow = 20,
    dimnames = list(paste0("ref", seq_len(20)), paste0("dim", seq_len(4)))
  )
  query <- matrix(
    stats::rnorm(40),
    nrow = 10,
    dimnames = list(paste0("query", seq_len(10)), paste0("dim", seq_len(4)))
  )

  observed <- Seurat::FindNeighbors(
    object = reference,
    query = query,
    k.param = 3,
    nn.method = "annoy",
    annoy.metric = "cosine",
    return.neighbor = TRUE,
    verbose = FALSE
  )

  expect_s4_class(observed, "Neighbor")
  expect_identical(dim(observed@nn.idx), c(10L, 3L))
  expect_identical(observed@cell.names, rownames(query))
  expect_true(all(observed@nn.idx >= 1L & observed@nn.idx <= nrow(reference)))
})

test_that("KNN reference mapping and prediction preserve a single selected dimension", {
  make_object <- function(cells, pca) {
    counts <- Matrix::Matrix(
      matrix(
        1,
        nrow = 3L,
        ncol = length(cells),
        dimnames = list(c("g1", "g2", "g3"), cells)
      ),
      sparse = TRUE
    )
    object <- SeuratObject::CreateSeuratObject(counts)
    dimnames(pca) <- list(cells, c("PC_1", "PC_2"))
    object[["pca"]] <- SeuratObject::CreateDimReducObject(
      embeddings = pca,
      assay = "RNA",
      key = "PC_"
    )
    object
  }
  reference_cells <- c("r4", "r1", "r2", "r3")
  query_cells <- c("q3", "q1", "q2")
  reference <- make_object(
    reference_cells,
    cbind(c(-4, 0, 10, 30), c(900, 100, -800, 8))
  )
  reference$kind <- c("A", "B", "C", "D")
  reference_umap <- cbind(UMAP_1 = 1:4, UMAP_2 = c(8, 3, 9, 6))
  rownames(reference_umap) <- reference_cells
  reference[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = reference_umap,
    assay = "RNA",
    key = "UMAP_"
  )
  query <- make_object(query_cells, cbind(c(2, 9, 28), c(870, 5, -750)))
  args <- list(
    srt_query = query,
    srt_ref = reference,
    ref_group = "kind",
    query_reduction = "pca",
    ref_reduction = "pca",
    query_dims = 1L,
    ref_dims = 1L,
    distance_metric = "euclidean",
    k = 1L,
    nn_method = "raw",
    verbose = FALSE
  )

  mapped <- do.call(
    RunKNNMap,
    c(args, list(ref_umap = "umap", projection_method = "knn"))
  )
  predicted <- do.call(RunKNNPredict, args)

  expect_identical(colnames(mapped), query_cells)
  expect_identical(colnames(predicted), query_cells)
  expect_identical(as.character(mapped$predicted_ref_group), c("B", "C", "D"))
  expect_identical(
    as.character(predicted$KNNPredict_classification),
    c("B", "C", "D")
  )

  args$k <- 2L
  args <- c(args, list(ref_umap = "umap", projection_method = "knn"))
  direct <- do.call(RunKNNMap, args)
  fallback <- do.call(RunKNNMap, c(args, list(vote_fun = base::mean)))
  expect_identical(
    SeuratObject::Embeddings(direct[["ref.embeddings"]]),
    SeuratObject::Embeddings(fallback[["ref.embeddings"]])
  )
  expect_identical(direct[[]], fallback[[]])

  expect_equal(unname(predicted$KNNPredict_dist), c(2, 1, 2), tolerance = 0)
  expect_equal(
    unname(SeuratObject::Embeddings(mapped[["ref.embeddings"]])[
      query_cells,
      ,
      drop = FALSE
    ]),
    unname(reference_umap[c("r1", "r2", "r3"), , drop = FALSE]),
    tolerance = 0
  )
})

test_that("KNN DE feature selection preserves the shared per-group budget and ranking", {
  de <- data.frame(
    gene = c("g1", "g2", "g3", "g4", "g1", "g5", "g6"),
    group1 = factor(
      c("B", "A", "A", "A", "A", "B", "B"),
      levels = c("A", "B", "C")
    ),
    avg_log2FC = c(6, 5, 4, 3, 2, 1, 9),
    p_val = c(0.02, 0.03, 0.01, 0.01, 0.001, 0.001, 0.01),
    p_val_adj = c(rep(0.02, 6), 0.2),
    power = c(0.7, 0.9, 0.8, 0.8, 1, 0.6, 1)
  )
  wilcox <- knn_select_de_features(de, "p_val_adj < 0.05", 3L, "wilcox")
  roc <- knn_select_de_features(de, "p_val_adj < 0.05", 3L, "roc")
  expect_identical(wilcox$nfeatures, 1L)
  expect_identical(
    as.character(unlist(as.list(wilcox$features))),
    c("g3", "g5", NA_character_)
  )
  expect_identical(roc$nfeatures, 1L)
  expect_identical(
    as.character(unlist(as.list(roc$features))),
    c("g2", "g1", NA_character_)
  )
})

test_that("KNN collapsed reference reuse does not change matching or its axes", {
  data("pancreas_sub", package = "scop", envir = environment())
  x <- pancreas_sub[, seq(1, ncol(pancreas_sub), length.out = 48)]
  x <- Seurat::NormalizeData(x, verbose = FALSE)
  x$group <- droplevels(factor(x$CellType))
  shared_assay <- x[["RNA"]]
  SeuratObject::Key(shared_assay) <- "copy_"
  x[["copy"]] <- shared_assay
  params <- list(
    srt_query = x,
    srt_ref = x,
    query_assay = "RNA",
    query_group = "group",
    ref_group = "group",
    query_collapsing = TRUE,
    ref_collapsing = TRUE,
    features = rownames(x)[1:150],
    nn_method = "raw",
    return_full_distance_matrix = TRUE,
    verbose = FALSE
  )
  shared <- do.call(RunKNNPredict, c(params, list(ref_assay = "RNA")))
  separate <- do.call(RunKNNPredict, c(params, list(ref_assay = "copy")))
  a <- shared@tools$KNNPredict_classification
  b <- separate@tools$KNNPredict_classification
  expect_identical(a$distance_matrix, b$distance_matrix)
  expect_identical(a$match_k_cell, b$match_k_cell)
  expect_identical(a$match_k_distance, b$match_k_distance)
  expect_identical(dimnames(a$distance_matrix), rep(list(levels(x$group)), 2L))
  expect_identical(shared@meta.data, separate@meta.data)
})

test_that("KNN raw similarity preserves proxyC distances and missing pairs", {
  m <- Matrix::Matrix(
    rbind(G1 = c(4, 0, 7), G2 = c(0, 0, 1), G3 = c(1, 0, 0)),
    sparse = TRUE
  )
  colnames(m) <- c("sample2", "sample1", "sample3")
  ref <- SeuratObject::CreateSeuratObject(m)
  SeuratObject::LayerData(ref[["RNA"]], layer = "data") <- m
  ref$group <- c("A", "B", "A")
  count <- m[, c(3L, 2L, 1L), drop = FALSE]
  colnames(count) <- c("query3", "query2", "query1")
  query <- SeuratObject::CreateSeuratObject(count)
  SeuratObject::LayerData(query[["RNA"]], layer = "data") <- count
  result <- suppressWarnings(RunKNNPredict(
    query,
    ref,
    ref_group = "group",
    features = rownames(m),
    query_collapsing = FALSE,
    ref_collapsing = FALSE,
    nn_method = "raw",
    distance_metric = "cosine",
    return_full_distance_matrix = TRUE,
    verbose = FALSE
  ))
  expected <- 1 -
    proxyC::simil(
      SeuratObject::as.sparse(Matrix::t(m)),
      SeuratObject::as.sparse(Matrix::t(count)),
      method = "cosine",
      use_nan = TRUE,
      sparse = TRUE
    )
  stored <- result@tools$KNNPredict_classification$distance_matrix
  expect_identical(stored, expected)
})

test_that("collapsed predictions write back by group label, not split order", {
  signatures <- matrix(c(6L, 1L, 2L, 1L, 6L, 4L), ncol = 2)
  actual_group <- c("Z", "A", "Z", "A", "Z", "Z")
  counts <- signatures[, ifelse(actual_group == "Z", 1L, 2L), drop = FALSE]
  dimnames(counts) <- list(paste0("Gene", 1:3), paste0("Cell", 1:6))
  counts <- Matrix::Matrix(counts, sparse = TRUE)
  query <- SeuratObject::CreateSeuratObject(counts)
  reference <- query
  query$cluster <- factor(actual_group, levels = c("Z", "A"))
  reference$celltype <- ifelse(actual_group == "Z", "rz", "ra")
  SeuratObject::LayerData(query[["RNA"]], layer = "data") <- log1p(counts)
  SeuratObject::LayerData(reference[["RNA"]], layer = "data") <- log1p(counts)
  for (case in list(
    c("euclidean", TRUE),
    c("cosine", TRUE),
    c("euclidean", FALSE)
  )) {
    out <- suppressWarnings(RunKNNPredict(
      query,
      reference,
      query_group = "cluster",
      ref_group = "celltype",
      features = rownames(counts),
      k = 2L,
      nn_method = "raw",
      distance_metric = case[1L],
      query_collapsing = TRUE,
      ref_collapsing = as.logical(case[2L]),
      verbose = FALSE
    ))
    result <- out@tools$KNNPredict_classification
    expect_identical(
      unname(out$KNNPredict_classification),
      unname(reference$celltype)
    )
    if (!is.null(result$match_prob)) {
      expected <- apply(result$match_prob, 1L, max)[actual_group]
      expect_identical(unname(out$KNNPredict_prob), unname(expected))
    } else {
      values <- result$match_k_distance[, 1L]
      if (case[1L] == "cosine") {
        values <- 1 - values
      }
      out_values <- if (case[1L] == "cosine") {
        out$KNNPredict_simil
      } else {
        out$KNNPredict_dist
      }
      expect_identical(unname(out_values), unname(values[actual_group]))
    }
  }
})

test_that("native KNN voting preserves first-level ties and missing labels", {
  vote <- getFromNamespace("knn_vote_labels", "scop")
  labels <- rbind(
    q1 = c("B", "A", "A"),
    q2 = c("B", "B", "C"),
    q3 = c("A", "C", "C"),
    q4 = c("B", "A", "C"),
    q5 = c(NA_character_, "A", "B"),
    q6 = rep(NA_character_, 3L)
  )
  levels <- c("B", "A", "C")
  out <- vote(labels, levels = levels)
  expected <- rbind(
    q1 = c(1 / 3, 2 / 3, 0),
    q2 = c(2 / 3, 0, 1 / 3),
    q3 = c(0, 1 / 3, 2 / 3),
    q4 = rep(1 / 3, 3L),
    q5 = c(0.5, 0.5, 0),
    q6 = rep(NA_real_, 3L)
  )
  colnames(expected) <- levels

  expect_identical(out$probability, expected)
  expect_identical(
    out$best,
    setNames(c("A", "B", "C", "B", "B", NA_character_), rownames(labels))
  )
})

test_that("expression prediction diagnoses missing normalized inputs before distance calculation", {
  mat <- Matrix::Matrix(
    matrix(1:36, 6, dimnames = list(LETTERS[1:6], letters[1:6])),
    sparse = TRUE
  )
  s <- SeuratObject::CreateSeuratObject(mat)
  s$label <- rep(c("A", "B"), each = 3)
  expect_error(
    RunKNNPredict(s, s, ref_group = "label", verbose = FALSE),
    "NormalizeData"
  )
  q <- Seurat::NormalizeData(s, verbose = FALSE)
  expect_error(
    RunKNNPredict(q, s, ref_group = "label", verbose = FALSE),
    "NormalizeData"
  )
})

test_that("collapsed expression distances match means before log transformation", {
  raw <- matrix(
    c(2, 0, 7, 1, 0, 4, 3, 1, 13, 3, 0, 2, 0, 6, 11, 2, 0, 5, 1, 7, 3, 2, 0, 8),
    nrow = 4,
    dimnames = list(paste0("G", 1:4), paste0("C", 1:6))
  )
  query <- factor(
    c("Z", "A", "Z", "A", "Z", "Z"),
    levels = c("Z", "A", "unused")
  )
  names(query) <- colnames(raw)
  reference <- factor(
    c("2", "1", "3", "2", "2", "2"),
    levels = c("2", "3", "1")
  )
  means <- function(labels) {
    vapply(
      levels(droplevels(labels)),
      function(label) {
        log1p(rowMeans(raw[, labels == label, drop = FALSE]))
      },
      numeric(nrow(raw))
    )
  }
  truth <- outer(
    seq_len(3L),
    seq_len(2L),
    Vectorize(function(i, j) {
      sqrt(sum((means(reference)[, i] - means(query)[, j])^2))
    })
  )
  dimnames(truth) <- list(levels(reference), levels(droplevels(query)))
  run <- function(object, groups) {
    RunKNNPredict(
      object,
      object,
      query_group = groups,
      ref_group = reference,
      features = rev(rownames(object)),
      distance_metric = "euclidean",
      return_full_distance_matrix = TRUE,
      k = 1L,
      nn_method = "raw",
      verbose = FALSE
    )
  }
  for (counts in list(raw, Matrix::Matrix(raw, sparse = TRUE))) {
    object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
      raw,
      sparse = TRUE
    ))
    SeuratObject::LayerData(object[["RNA"]], layer = "data") <- log1p(counts)
    out <- run(object, rev(query))
    distance <- out@tools$KNNPredict_classification$distance_matrix
    expect_equal(as.matrix(distance), truth, tolerance = 1e-12)
    calls <- rownames(truth)[apply(truth, 2L, which.min)]
    expect_identical(
      as.character(out$KNNPredict_classification),
      unname(calls[as.integer(query)])
    )
    expect_identical(colnames(out), colnames(object))
    names(query)[1] <- "unknown"
    expect_error(run(object, query), "every query cell")
    names(query) <- colnames(raw)
  }
})

test_that("reference order fixes the accumulation order for collapsed cosine queries", {
  set.seed(121)
  x <- matrix(
    stats::rpois(432L, 4),
    nrow = 36L,
    dimnames = list(paste0("g", 1:36), paste0("c", 1:12))
  )
  ref <- SeuratObject::CreateSeuratObject(Matrix::Matrix(x, sparse = TRUE))
  SeuratObject::LayerData(ref[["RNA"]], layer = "data") <- log1p(x)
  ref$group <- rep(c("b", "a", "c"), 4L)
  query <- ref[rev(rownames(ref)), ]
  result <- function(q, f) {
    out <- RunKNNPredict(
      q,
      ref,
      ref_group = "group",
      query_group = "group",
      features = f,
      nn_method = "raw",
      verbose = FALSE
    )
    out@tools$KNNPredict_classification
  }
  first <- result(ref, rownames(ref))
  second <- result(query, rev(rownames(ref)))
  expect_identical(first$match_k_cell, second$match_k_cell)
  expect_identical(first$match_k_distance, second$match_k_distance)
  expect_identical(first$match_best, second$match_best)
})
