make_estimate_mock <- function(n_samples = 6, seed = 1) {
  set.seed(seed)
  sig <- estimate_get_signatures()
  genes <- unique(c(
    sig$stromal_signature[seq_len(20)],
    sig$immune_signature[seq_len(20)],
    sig$common_genes[seq_len(80)]
  ))
  mat <- matrix(
    stats::runif(length(genes) * n_samples, 0, 20),
    nrow = length(genes),
    ncol = n_samples,
    dimnames = list(genes, paste0("Sample", seq_len(n_samples)))
  )
  mat[
    sig$stromal_signature[seq_len(20)],
    seq_len(n_samples) <= n_samples / 2
  ] <-
    mat[
      sig$stromal_signature[seq_len(20)],
      seq_len(n_samples) <= n_samples / 2
    ] +
    20
  mat[sig$immune_signature[seq_len(20)], seq_len(n_samples) > n_samples / 2] <-
    mat[sig$immune_signature[seq_len(20)], seq_len(n_samples) > n_samples / 2] +
    20
  mat
}

estimate_ssgsea_scores_reference <- function(expr, gene_sets) {
  ranked <- apply(expr, 2L, function(x) {
    rank(as.numeric(x), ties.method = "average", na.last = "keep")
  })
  ranked <- as.matrix(ranked)
  ranked[!is.finite(ranked)] <- 0
  ranked <- 10000 * ranked / nrow(ranked)
  rownames(ranked) <- rownames(expr)
  colnames(ranked) <- colnames(expr)
  scores <- matrix(
    NA_real_,
    nrow = ncol(ranked),
    ncol = length(gene_sets),
    dimnames = list(colnames(ranked), names(gene_sets))
  )
  for (set_i in seq_along(gene_sets)) {
    common_genes <- intersect(gene_sets[[set_i]], rownames(ranked))
    if (length(common_genes) == 0L) {
      next
    }
    for (sample_i in seq_len(ncol(ranked))) {
      ord <- order(ranked[, sample_i], decreasing = TRUE)
      ordered <- ranked[ord, sample_i]
      names(ordered) <- rownames(ranked)[ord]
      hit_ind <- names(ordered) %in% common_genes
      no_hit_ind <- !hit_ind
      if (!any(hit_ind) || !any(no_hit_ind)) {
        next
      }
      ordered_weight <- ordered^0.25
      hit_exp <- ordered_weight[hit_ind]
      if (sum(hit_exp) <= 0) {
        next
      }
      no_hit_penalty <- cumsum(as.numeric(no_hit_ind) / sum(no_hit_ind))
      hit_reward <- cumsum(
        (as.numeric(hit_ind) * ordered_weight) / sum(hit_exp)
      )
      scores[sample_i, set_i] <- sum(hit_reward - no_hit_penalty)
    }
  }
  scores
}

test_that("ESTIMATE ssGSEA precomputation preserves reference scores", {
  expr <- rbind(
    c(0, 3, 3, 1),
    c(2, 0, 3, 1),
    c(2, 4, 0, 1),
    c(0, 4, 1, 1),
    c(1, 1, 1, 1)
  )
  rownames(expr) <- paste0("Gene", seq_len(nrow(expr)))
  colnames(expr) <- paste0("Sample", seq_len(ncol(expr)))
  gene_sets <- list(
    first = c("Gene1", "Gene3"),
    second = c("Gene2", "Gene4", "missing")
  )

  expect_equal(
    estimate_ssgsea_scores(expr, gene_sets),
    estimate_ssgsea_scores_reference(expr, gene_sets),
    tolerance = 1e-12
  )
})

test_that("RunESTIMATE returns fixed score columns for matrix input", {
  mat <- make_estimate_mock()
  out <- RunESTIMATE(
    count_matrix = mat,
    min_sig_genes = 5,
    verbose = FALSE
  )

  expect_equal(out$status, "success")
  expect_equal(
    colnames(out$scores),
    c("StromalScore", "ImmuneScore", "ESTIMATEScore", "TumorPurity")
  )
  expect_equal(rownames(out$scores), colnames(mat))
  expect_equal(
    out$scores$ESTIMATEScore,
    out$scores$StromalScore + out$scores$ImmuneScore,
    tolerance = 1e-10
  )
  expect_equal(
    out$scores$TumorPurity,
    cos(0.6049872018 + 0.0001467884 * out$scores$ESTIMATEScore),
    tolerance = 1e-12
  )
  expect_true(all(is.finite(out$scores$StromalScore)))
  expect_true(all(is.finite(out$scores$ImmuneScore)))
})

test_that("RunESTIMATE fails clearly with too few signature genes", {
  mat <- matrix(
    stats::runif(20),
    nrow = 5,
    dimnames = list(paste0("Gene", 1:5), paste0("Sample", 1:4))
  )
  expect_error(
    RunESTIMATE(count_matrix = mat, min_sig_genes = 3, verbose = FALSE),
    "No genes overlap|Too few ESTIMATE signature genes"
  )
})

test_that("RunESTIMATE stores SummarizedExperiment metadata", {
  skip_if_not_installed("SummarizedExperiment")
  mat <- make_estimate_mock()
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = mat),
    colData = S4Vectors::DataFrame(
      condition = rep(c("A", "B"), each = 3),
      row.names = colnames(mat)
    )
  )
  out <- RunESTIMATE(
    object = se,
    min_sig_genes = 5,
    verbose = FALSE
  )
  store <- S4Vectors::metadata(out)[["ESTIMATE"]]
  expect_equal(store$status, "success")
  expect_equal(rownames(store$scores), colnames(mat))
})

test_that("RunESTIMATE stores Seurat pseudo-bulk results", {
  skip_if_not_installed("Seurat")
  mat <- make_estimate_mock(n_samples = 4)
  counts <- matrix(
    rep(mat, each = 2),
    nrow = nrow(mat),
    dimnames = list(rownames(mat), paste0("Cell", seq_len(ncol(mat) * 2)))
  )
  meta <- data.frame(
    sample = rep(colnames(mat), each = 2),
    condition = rep(c("A", "B"), each = 4),
    row.names = colnames(counts)
  )
  srt <- Seurat::CreateSeuratObject(
    counts = methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix"),
    meta.data = meta
  )
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  out <- RunESTIMATE(
    object = srt,
    sample.by = "sample",
    group.by = "condition",
    min_sig_genes = 5,
    verbose = FALSE
  )

  expect_equal(out@tools$ESTIMATE$status, "success")
  expect_equal(rownames(out@tools$ESTIMATE$scores), colnames(mat))
  expect_equal(
    out@tools$ESTIMATE$details$sample_metadata$group,
    c("A", "A", "B", "B")
  )
})

test_that("RunESTIMATE aggregates only cells in the selected assay layer", {
  skip_if_not_installed("Seurat")
  counts <- round(make_estimate_mock(n_samples = 6)) + 1
  colnames(counts) <- paste0("Cell", seq_len(ncol(counts)))
  counts <- Matrix::Matrix(counts, sparse = TRUE)
  meta <- data.frame(
    sample = c("S1", "S2", "S1", "S1", "S2", NA_character_),
    condition = c("A", "B", "outside", "A", "B", NA_character_),
    row.names = colnames(counts)
  )
  srt <- Seurat::CreateSeuratObject(counts = counts, meta.data = meta)
  srt[["subset"]] <- SeuratObject::CreateAssay5Object(
    counts = counts[, c("Cell5", "Cell2", "Cell4", "Cell1")]
  )
  expect_true(methods::validObject(srt, test = TRUE))

  expected_sum <- cbind(
    S1 = Matrix::rowSums(counts[, c("Cell1", "Cell4")]),
    S2 = Matrix::rowSums(counts[, c("Cell2", "Cell5")])
  )
  expected_metadata <- data.frame(
    sample = c("S1", "S2"),
    group = c("A", "B"),
    row.names = c("S1", "S2")
  )
  for (aggregate_fun in c("sum", "mean")) {
    expected <- if (aggregate_fun == "sum") expected_sum else expected_sum / 2
    pseudo <- estimate_seurat_pseudobulk(
      srt,
      assay = "subset",
      layer = "counts",
      sample.by = "sample",
      group.by = "condition",
      aggregate_fun = aggregate_fun
    )
    expect_equal(pseudo$matrix, expected)
    expect_identical(pseudo$sample_metadata, expected_metadata)

    result <- RunESTIMATE(
      object = srt,
      assay = "subset",
      layer = "counts",
      sample.by = "sample",
      group.by = "condition",
      aggregate_fun = aggregate_fun,
      min_sig_genes = 5,
      verbose = FALSE
    )@tools$ESTIMATE
    scores <- RunESTIMATE(
      count_matrix = expected,
      min_sig_genes = 5,
      verbose = FALSE
    )$scores
    expect_identical(result$scores, scores)
    expect_identical(result$details$sample_metadata, expected_metadata)
  }
})

test_that("RunESTIMATE preserves sparse input results and leaves the input unchanged", {
  mat <- make_estimate_mock()
  extra <- matrix(
    1,
    nrow = 150L,
    ncol = ncol(mat),
    dimnames = list(paste0("NotInEstimate", seq_len(150L)), colnames(mat))
  )
  mat <- rbind(mat, extra, all_zero = 0, absent = c(Inf, -Inf, NA, NaN, 0, 0))
  mat[cbind(1:6, 1:6)] <- c(-1, Inf, -Inf, NA, NaN, -3)
  sparse <- as(Matrix::Matrix(mat, sparse = TRUE), "dgCMatrix")
  sparse@x[[1L]] <- -0.0
  original <- sparse
  dense <- as.matrix(sparse)
  common <- function() estimate_get_signatures()$common_genes
  expect_s4_class(
    estimate_prepare_matrix(sparse, sparse_common = common),
    "dgCMatrix"
  )
  expect_true(is.matrix(estimate_prepare_matrix(sparse)))
  expect_true(is.matrix(estimate_prepare_matrix(
    sparse[seq_len(40L), ],
    sparse_common = common
  )))
  for (filter in c(TRUE, FALSE)) {
    actual <- RunESTIMATE(
      count_matrix = sparse,
      filter_common_genes = filter,
      min_sig_genes = 5,
      verbose = FALSE
    )
    expected <- RunESTIMATE(
      count_matrix = dense,
      filter_common_genes = filter,
      min_sig_genes = 5,
      verbose = FALSE
    )
    expect_identical(actual, expected, num.eq = FALSE)
  }
  expect_identical(sparse, original, num.eq = FALSE)

  attributed <- sparse
  attributed@Dimnames[[2L]] <- setNames(
    colnames(attributed),
    seq_len(ncol(attributed))
  )
  expect_true(is.matrix(estimate_prepare_matrix(
    attributed,
    sparse_common = common
  )))
  expect_identical(
    RunESTIMATE(count_matrix = attributed, min_sig_genes = 5, verbose = FALSE),
    RunESTIMATE(
      count_matrix = as.matrix(attributed),
      min_sig_genes = 5,
      verbose = FALSE
    ),
    num.eq = FALSE
  )

  annotated_values <- sparse
  attr(annotated_values@x, "provenance") <- "custom annotation"
  expect_true(is.matrix(estimate_prepare_matrix(
    annotated_values,
    sparse_common = common
  )))
  expect_identical(
    RunESTIMATE(
      count_matrix = annotated_values,
      min_sig_genes = 5,
      verbose = FALSE
    ),
    RunESTIMATE(
      count_matrix = as.matrix(annotated_values),
      min_sig_genes = 5,
      verbose = FALSE
    ),
    num.eq = FALSE
  )

  rownames(sparse)[2L] <- tolower(rownames(sparse)[1L])
  expect_identical(
    RunESTIMATE(count_matrix = sparse, min_sig_genes = 5, verbose = FALSE),
    RunESTIMATE(
      count_matrix = as.matrix(sparse),
      min_sig_genes = 5,
      verbose = FALSE
    ),
    num.eq = FALSE
  )
})

test_that("RunESTIMATE keeps sparse preprocessing errors", {
  mat <- make_estimate_mock()
  empty <- Matrix::sparseMatrix(
    i = integer(),
    j = integer(),
    x = numeric(),
    dims = dim(mat),
    dimnames = dimnames(mat)
  )
  expect_error(
    RunESTIMATE(count_matrix = empty, verbose = FALSE),
    "No usable expression values"
  )
  nameless <- as(Matrix::Matrix(mat, sparse = TRUE), "dgCMatrix")
  rownames(nameless) <- NULL
  expect_error(
    RunESTIMATE(count_matrix = nameless, verbose = FALSE),
    "must have gene names"
  )
})

test_that("RunESTIMATE keeps the legacy path for overallocated sparse slots", {
  mat <- make_estimate_mock()
  extra <- matrix(
    0,
    nrow = 150L,
    ncol = ncol(mat),
    dimnames = list(paste0("NotInEstimate", seq_len(150L)), colnames(mat))
  )
  extra[, 1L] <- 1
  extra[150L, ] <- 0
  sparse <- as(Matrix::Matrix(rbind(mat, extra), sparse = TRUE), "dgCMatrix")
  sparse@i <- c(sparse@i, nrow(sparse) - 1L)
  sparse@x <- c(sparse@x, 7)
  if (!isTRUE(methods::validObject(sparse, test = TRUE))) {
    skip("Matrix version does not allow overallocated sparse slots")
  }
  common <- function() estimate_get_signatures()$common_genes
  expect_true(is.matrix(estimate_prepare_matrix(
    sparse,
    sparse_common = common
  )))
  expect_identical(
    RunESTIMATE(count_matrix = sparse, min_sig_genes = 5, verbose = FALSE),
    RunESTIMATE(
      count_matrix = as.matrix(sparse),
      min_sig_genes = 5,
      verbose = FALSE
    ),
    num.eq = FALSE
  )
})

test_that("ESTIMATE reduces disk layers before creating the sample matrix", {
  x <- Matrix::sparseMatrix(
    i = c(1, 2, 3, 2, 1),
    j = c(1, 2, 3, 4, 4),
    x = c(1, 4, 3, 2, 5),
    dimnames = list(c("A", "B", "C"), paste0("c", 1:4))
  )
  make <- function(m) {
    obj <- SeuratObject::CreateSeuratObject(m)
    obj$sample <- c("z", "b", "z", "a")
    obj
  }
  a <- make(x)
  b <- make(thismatrix::write_disk_matrix(x, tempfile()))
  for (fun in c("sum", "mean")) {
    get_pb <- function(obj) {
      estimate_seurat_pseudobulk(
        obj,
        layer = "counts",
        sample.by = "sample",
        features = c("b", "a"),
        aggregate_fun = fun
      )
    }
    expect_identical(get_pb(a), get_pb(b))
  }
})

test_that("ESTIMATE disk blocks share a global gene filter and collapse case variants", {
  skip_if_not_installed("thismatrix")
  x <- make_estimate_mock(7)
  x[1, 1:6] <- 0
  x[2, ] <- 0
  x <- rbind(x, x[3, , drop = FALSE] * -1)
  rownames(x)[nrow(x)] <- tolower(rownames(x)[3])
  d <- thismatrix::write_disk_matrix(x, tempfile(), dtype = "float64")
  dense <- disk_ensure_dense
  local_mocked_bindings(
    disk_column_chunks = function(x) list(1:3, 4:6, 7L),
    disk_ensure_dense = function(x, cells) {
      expect_lte(length(cells), 3L)
      dense(x, cells = cells)
    },
    .package = "scop"
  )
  for (common in c(FALSE, TRUE)) {
    run <- function(z) {
      RunESTIMATE(
        object = z,
        filter_common_genes = common,
        min_sig_genes = 5,
        verbose = FALSE
      )
    }
    expect_identical(run(d), run(x), num.eq = FALSE)
    for (m in list(x[-nrow(x), ], round(abs(x[-nrow(x), ])))) {
      view <- thismatrix::write_disk_matrix(m, tempfile())
      expect_identical(run(view), run(m), num.eq = FALSE)
    }
  }
})
