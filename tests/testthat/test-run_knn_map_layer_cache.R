test_that("RunKNNMap reuses checked data layers for feature projection", {
  counts <- Matrix::Matrix(
    matrix(
      c(1, 3, 2, 4, 2, 1, 5, 3, 4, 2, 1, 6),
      nrow = 4,
      dimnames = list(paste0("Gene", 1:4), paste0("Cell", 1:3))
    ),
    sparse = TRUE
  )
  query <- Seurat::CreateSeuratObject(counts)
  reference <- Seurat::CreateSeuratObject(counts)
  SeuratObject::VariableFeatures(query) <- rownames(query)
  SeuratObject::VariableFeatures(reference) <- rownames(reference)
  umap <- SeuratObject::CreateDimReducObject(
    embeddings = matrix(
      seq_len(6),
      ncol = 2,
      dimnames = list(colnames(reference), c("UMAP_1", "UMAP_2"))
    ),
    assay = "RNA",
    key = "UMAP_"
  )
  umap@misc$model <- list(
    layout = matrix(0, nrow = 3, ncol = 2),
    config = list(n_neighbors = 2)
  )
  reference[["umap"]] <- umap

  query_data <- matrix(
    seq_len(12),
    nrow = 4,
    dimnames = list(rownames(query), colnames(query))
  )
  ref_data <- matrix(
    seq_len(12) + 20,
    nrow = 4,
    dimnames = list(rownames(reference), colnames(reference))
  )
  calls <- character()
  projection_input <- NULL

  testthat::local_mocked_bindings(
    GetAssayData5 = function(object, layer, assay, ...) {
      calls <<- c(calls, if (identical(object, query)) "query" else "reference")
      if (identical(object, query)) query_data else ref_data
    },
    CheckDataType = function(...) "lognormalized",
    RunUMAP2 = function(object, ...) {
      projection_input <<- object
      SeuratObject::CreateDimReducObject(
        embeddings = matrix(
          0,
          nrow(object),
          2,
          dimnames = list(rownames(object), c("REF_1", "REF_2"))
        ),
        assay = "RNA",
        key = "REF_"
      )
    },
    .package = "scop"
  )

  out <- RunKNNMap(
    srt_query = query,
    srt_ref = reference,
    ref_umap = "umap",
    features = rownames(query),
    projection_method = "model",
    verbose = FALSE
  )

  expect_identical(calls, c("query", "reference"))
  expect_equal(projection_input, t(query_data), tolerance = 1e-12)
  expect_true("ref.embeddings" %in% SeuratObject::Reductions(out))
})

test_that("RunKNNMap fills missing neighbor distances like the legacy loop", {
  distances <- matrix(
    c(NA_real_, NA_real_, 0.2, NA_real_, Inf, NA_real_, 0.5, 0.1, 0.3),
    nrow = 3,
    byrow = TRUE
  )
  legacy <- distances
  global_max <- max(legacy, na.rm = TRUE)
  for (i in seq_len(nrow(legacy))) {
    missing <- is.na(legacy[i, ])
    if (any(missing)) {
      legacy[i, missing] <- if (all(missing)) {
        global_max
      } else {
        max(legacy[i, !missing], na.rm = TRUE)
      }
    }
  }
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    .package = "scop"
  )

  expect_identical(knn_fill_missing_distances(distances), legacy)
})

test_that("raw KNN mapping preserves original similarity choices and coordinates", {
  counts <- Matrix::Matrix(
    rbind(
      G1 = c(1, 4, 0, 2),
      G2 = c(3, 1, 0, 4),
      G3 = c(0, 3, 0, 1),
      G4 = c(2, 0, 0, 3)
    ),
    sparse = TRUE
  )
  colnames(counts) <- paste0("R", 1:4)
  reference <- SeuratObject::CreateSeuratObject(counts)
  SeuratObject::LayerData(reference[["RNA"]], layer = "data") <- counts
  reference$group <- c("A", "B", "C", "D")
  xy <- cbind(AXIS_1 = c(2, 8, 9, 0), AXIS_2 = c(1, 4, 5, 3))
  rownames(xy) <- colnames(counts)
  reference[["axis"]] <- SeuratObject::CreateDimReducObject(
    embeddings = xy,
    key = "AXIS_",
    assay = "RNA"
  )
  original <- c(4L, 1L, 2L)
  query_data <- counts[, original]
  colnames(query_data) <- paste0("Q", 1:3)
  query <- SeuratObject::CreateSeuratObject(query_data)
  SeuratObject::LayerData(query[["RNA"]], layer = "data") <- query_data
  fit <- suppressWarnings(RunKNNMap(
    query,
    reference,
    ref_umap = "axis",
    ref_group = "group",
    features = rownames(counts),
    projection_method = "knn",
    nn_method = "raw",
    distance_metric = "pearson",
    k = 1L,
    verbose = FALSE
  ))
  similarity <- proxyC::simil(
    SeuratObject::as.sparse(Matrix::t(counts)),
    SeuratObject::as.sparse(Matrix::t(query_data)),
    method = "correlation",
    use_nan = TRUE,
    sparse = TRUE
  )
  expected_index <- vapply(
    seq_len(ncol(similarity)),
    function(i) which.max(similarity[, i]),
    integer(1)
  )
  expect_identical(expected_index, c(1L, 1L, 2L))
  expected <- xy[expected_index, , drop = FALSE]
  expect_identical(
    unname(fit@meta.data[colnames(query), "predicted_ref_group"]),
    unname(reference$group[expected_index])
  )
  coordinates <- SeuratObject::Embeddings(fit[["ref.embeddings"]])
  expect_setequal(rownames(coordinates), colnames(query))
  expect_equal(
    unname(coordinates[colnames(query), , drop = FALSE]),
    unname(expected),
    tolerance = 0
  )
})
