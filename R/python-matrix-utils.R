python_cells_by_features <- function(x) {
  if (is_disk_matrix(x)) {
    return(disk_transpose(x, sparse = TRUE))
  }
  if (inherits(x, "sparseMatrix")) {
    return(methods::as(Matrix::t(x), "CsparseMatrix"))
  }
  Matrix::t(as.matrix(x))
}

python_anndata_from_matrix <- function(
  x,
  embeddings = list(),
  anndata_module = NULL
) {
  if (is.null(rownames(x)) || is.null(colnames(x))) {
    log_message(
      "Expression matrix must have feature and cell names",
      message_type = "error"
    )
  }
  anndata_module <- anndata_module %||% reticulate::import("anndata")
  if (
    is_disk_matrix(x) &&
      isTRUE(check_r("hdf5r", install = FALSE, verbose = FALSE)[["hdf5r"]])
  ) {
    tmp_h5ad <- tempfile("scop_py_adata_", fileext = ".h5ad")
    backed <- x@nnz > .Machine$integer.max &&
      as.double(nrow(x)) * ncol(x) > .Machine$integer.max
    if (!backed) {
      on.exit(unlink(tmp_h5ad, force = TRUE), add = TRUE)
    }
    obsm_map <- list()
    for (name in names(embeddings)) {
      embedding <- as.matrix(embeddings[[name]])
      if (!is.null(rownames(embedding))) {
        missing_cells <- setdiff(colnames(x), rownames(embedding))
        if (length(missing_cells) > 0) {
          log_message(
            "Embedding {.val {name}} is missing cells",
            message_type = "error"
          )
        }
        embedding <- embedding[colnames(x), , drop = FALSE]
      } else if (nrow(embedding) != ncol(x)) {
        log_message(
          "Embedding {.val {name}} has incompatible dimensions",
          message_type = "error"
        )
      }
      obsm_map[[name]] <- embedding
    }
    disk_write_h5ad_from_disk(
      mat = x,
      h5ad_path = tmp_h5ad,
      obsm = if (length(obsm_map) > 0L) obsm_map else NULL
    )
    if (backed) {
      return(anndata_module$read_h5ad(tmp_h5ad, backed = "r"))
    }
    return(anndata_module$read_h5ad(tmp_h5ad))
  }
  adata <- anndata_module$AnnData(X = python_cells_by_features(x))
  adata$obs_names <- as.character(colnames(x))
  adata$var_names <- as.character(rownames(x))
  for (name in names(embeddings)) {
    embedding <- as.matrix(embeddings[[name]])
    if (!is.null(rownames(embedding))) {
      missing_cells <- setdiff(colnames(x), rownames(embedding))
      if (length(missing_cells) > 0) {
        log_message(
          "Embedding {.val {name}} is missing cells",
          message_type = "error"
        )
      }
      embedding <- embedding[colnames(x), , drop = FALSE]
    } else if (nrow(embedding) != ncol(x)) {
      log_message(
        "Embedding {.val {name}} has incompatible dimensions",
        message_type = "error"
      )
    }
    adata$obsm[[name]] <- embedding
  }
  adata
}
