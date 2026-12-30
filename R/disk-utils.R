disk_assay_has_disk <- function(object, assay = NULL, layers = NULL) {
  if (
    !inherits(object, "Seurat") &&
      !inherits(object, "Assay5") &&
      !inherits(object, "StdAssay")
  ) {
    return(is_disk_matrix(object))
  }
  assay_obj <- if (inherits(object, "Seurat")) {
    assay_use <- assay %||% SeuratObject::DefaultAssay(object)
    if (!assay_use %in% SeuratObject::Assays(object)) {
      return(FALSE)
    }
    object[[assay_use]]
  } else {
    object
  }
  if (
    !inherits(assay_obj, "StdAssay") || !methods::.hasSlot(assay_obj, "layers")
  ) {
    return(FALSE)
  }
  all_layers <- methods::slot(assay_obj, "layers")
  if (length(all_layers) == 0L) {
    return(FALSE)
  }
  if (!is.null(layers)) {
    hit <- unique(unlist(
      lapply(layers, function(pat) {
        if (pat %in% names(all_layers)) {
          return(pat)
        }
        if (!any(grepl(pat, names(all_layers)))) {
          return(character())
        }
        SeuratObject::Layers(assay_obj, search = pat)
      }),
      use.names = FALSE
    ))
    all_layers <- all_layers[intersect(hit, names(all_layers))]
  }
  any(vapply(all_layers, is_disk_matrix, logical(1L)))
}

disk_slice_view <- function(x, features = NULL, cells = NULL) {
  if (!is.null(features)) {
    if (is.character(features) && !is.null(rownames(x))) {
      features <- features[features %in% rownames(x)]
    }
    x <- x[features, , drop = FALSE]
  }
  if (!is.null(cells)) {
    if (is.character(cells) && !is.null(colnames(x))) {
      cells <- cells[cells %in% colnames(x)]
    }
    x <- x[, cells, drop = FALSE]
  }
  x
}

disk_ensure_dgc <- function(x, features = NULL, cells = NULL) {
  thisutils::as_dgc_matrix(
    disk_slice_view(x, features = features, cells = cells)
  )
}

disk_ensure_dense <- function(x, features = NULL, cells = NULL) {
  x <- disk_slice_view(x, features = features, cells = cells)
  if (is.matrix(x)) {
    return(x)
  }
  if (is_disk_matrix(x)) {
    if (as.double(nrow(x)) * ncol(x) > 2^24 && x@transform != "gt_zero") {
      return(disk_dense_blocks(x, FALSE))
    }
    return(as.matrix(x))
  }
  as_matrix(x)
}

disk_dense_blocks <- function(x, transpose) {
  chunks <- disk_column_chunks(x, disk_entry_bounds(x))
  if (!transpose && length(chunks) == 1L) {
    return(as.matrix(x))
  }
  read <- function(i) disk_ensure_dgc(x, cells = chunks[[i]])
  labels <- dimnames(x)
  Rcpp::Module("scop_native", PACKAGE = "scop")$dense_blocks(
    nrow(x),
    ncol(x),
    length(chunks),
    read,
    if (transpose) rev(labels) else labels,
    transpose
  )
}

disk_transpose <- function(x, sparse = FALSE, features = NULL, cells = NULL) {
  x <- disk_slice_view(x, features = features, cells = cells)
  if (is_disk_matrix(x)) {
    if (isTRUE(sparse)) {
      return(Matrix::t(methods::as(x, "dgCMatrix")))
    }
    if (x@transform == "gt_zero" || !nrow(x) || !ncol(x)) {
      return(base::t(as.matrix(x)))
    }
    return(disk_dense_blocks(x, TRUE))
  }
  if (isTRUE(sparse)) {
    return(Matrix::t(x))
  }
  if (is.matrix(x)) {
    return(base::t(x))
  }
  as_matrix(Matrix::t(x))
}

disk_col_sums <- function(x) {
  if (is_disk_matrix(x)) {
    return(thismatrix::colSums(x))
  }
  Matrix::colSums(x)
}

disk_row_sums <- function(x) {
  if (is_disk_matrix(x)) {
    return(thismatrix::rowSums(x))
  }
  Matrix::rowSums(x)
}

disk_row_means <- function(x) {
  if (is_disk_matrix(x)) {
    return(thismatrix::rowMeans(x))
  }
  Matrix::rowMeans(x)
}

disk_col_means <- function(x) {
  if (is_disk_matrix(x)) {
    return(thismatrix::colMeans(x))
  }
  Matrix::colMeans(x)
}

disk_col_nnz <- function(x, positive_only = TRUE) {
  thisutils::col_nnz(x, positive_only = positive_only)
}

disk_row_nnz <- function(x, positive_only = TRUE) {
  thisutils::row_nnz(x, positive_only = positive_only)
}

disk_nonzero_rows <- function(x) {
  if (is_disk_matrix(x)) {
    return(disk_row_nnz(x, positive_only = identical(x@dtype, "uint32")) > 0)
  }
  Matrix::rowSums(x != 0) > 0
}

disk_to_sce <- function(
  srt,
  assay = NULL,
  layers = c("counts", "data"),
  features = NULL,
  cells = NULL
) {
  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  if (!disk_assay_has_disk(srt, assay = assay)) {
    if (is.null(features) && is.null(cells)) {
      return(Seurat::as.SingleCellExperiment(srt, assay = assay))
    }
  }
  check_r("SingleCellExperiment", verbose = FALSE)
  assay_obj <- srt[[assay]]
  avail <- SeuratObject::Layers(assay_obj)
  assay_list <- list()
  for (ly in layers) {
    matched <- if (ly %in% avail) {
      ly
    } else {
      SeuratObject::Layers(assay_obj, search = ly)
    }
    if (length(matched) == 0L) {
      next
    }
    mat <- GetAssayData5(
      srt,
      assay = assay,
      layer = ly,
      features = features,
      cells = cells
    )
    if (is.null(mat) || nrow(mat) == 0L || ncol(mat) == 0L) {
      next
    }
    sce_name <- if (identical(ly, "data")) "logcounts" else ly
    assay_list[[sce_name]] <- if (is_disk_matrix(mat)) {
      mat
    } else {
      disk_ensure_dgc(mat)
    }
  }
  if (length(assay_list) == 0L) {
    log_message(
      "No valid layers ({.val {layers}}) found in assay {.val {assay}} for {.cls SingleCellExperiment} conversion",
      message_type = "error"
    )
  }
  ref_mat <- assay_list[[1L]]
  cells_use <- colnames(ref_mat)
  feats_use <- rownames(ref_mat)
  col_meta <- srt@meta.data[cells_use, , drop = FALSE]
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = assay_list,
    colData = S4Vectors::DataFrame(col_meta)
  )
  rownames(sce) <- feats_use
  colnames(sce) <- cells_use
  red_names <- SeuratObject::Reductions(srt)
  for (rn in red_names) {
    emb <- tryCatch(
      SeuratObject::Embeddings(srt, reduction = rn),
      error = function(e) NULL
    )
    if (!is.null(emb) && all(cells_use %in% rownames(emb))) {
      SingleCellExperiment::reducedDim(sce, toupper(rn)) <- as.matrix(
        emb[cells_use, , drop = FALSE]
      )
    }
  }
  sce
}

disk_align_layer <- function(mat, assay) {
  align <- function(source, target) {
    if (
      is.null(source) ||
        anyNA(source) ||
        anyDuplicated(source) ||
        !all(source %in% target)
    ) {
      stop(
        "Layer names must be unique, non-missing and present in the target assay"
      )
    }
    target[target %in% source]
  }
  rn <- align(rownames(mat), rownames(assay))
  cn <- align(colnames(mat), colnames(assay))
  if (!identical(rownames(mat), rn) || !identical(colnames(mat), cn)) {
    mat <- mat[rn, cn, drop = FALSE]
  }
  mat
}

disk_merge_layers <- function(mats, out_dir = NULL, view_only = FALSE) {
  first <- mats[[1L]]
  cn <- unlist(lapply(mats, colnames), use.names = FALSE)
  if (anyDuplicated(cn) || anyNA(cn)) {
    if (view_only) {
      return(NULL)
    }
    stop("Split assay layers must have disjoint, non-missing cell names")
  }
  same_store <- is_disk_matrix(first) &&
    all(vapply(
      mats,
      function(x) {
        is_disk_matrix(x) &&
          identical(x@path, first@path) &&
          identical(x@row_idx, first@row_idx) &&
          identical(rownames(x), rownames(first)) &&
          identical(x@transform, first@transform) &&
          identical(attr(x@col_scale, "idf"), attr(first@col_scale, "idf")) &&
          identical(x@scale_factor, first@scale_factor) &&
          ncol(x) > 0L
      },
      logical(1L)
    ))
  if (same_store && is.null(out_dir)) {
    ids <- unlist(
      lapply(mats, function(x) {
        if (length(x@col_idx)) x@col_idx else seq_len(ncol(x))
      }),
      use.names = FALSE
    )
    first@dim[2L] <- length(ids)
    first@col_idx <- if (identical(ids, seq_len(first@base_dim[2L]))) {
      integer()
    } else {
      ids
    }
    scales <- attributes(first@col_scale)
    first@col_scale <- unlist(
      lapply(mats, function(x) x@col_scale),
      use.names = FALSE
    )
    if (identical(first@transform, "tfidf")) {
      attributes(first@col_scale) <- scales
    }
    dimnames(first) <- list(rownames(first), cn)
    return(first)
  }
  if (view_only) {
    return(NULL)
  }
  if (is.null(out_dir)) {
    out_dir <- disk_layer_path("join_")
  }
  thismatrix::merge_disk_matrices(
    mats,
    out_dir = out_dir,
    align_features = "union"
  )
}

disk_layer_path <- function(prefix) {
  root <- getOption(
    "scop.disk.dir",
    file.path(tools::R_user_dir("scop", "data"), "layers")
  )
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(root)) {
    stop("Cannot create the layer directory set by scop.disk.dir")
  }
  tempfile(prefix, tmpdir = root)
}

disk_join_seurat_layers <- function(
  srt,
  assay = NULL,
  out_dir = NULL,
  verbose = FALSE
) {
  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  a <- srt[[assay]]
  if (!inherits(a, "Assay5")) {
    return(srt)
  }
  if (!disk_assay_has_disk(a)) {
    srt[[assay]] <- SeuratObject::JoinLayers(a)
    return(srt)
  }
  layers <- SeuratObject::Layers(a)
  defaults <- SeuratObject::DefaultLayer(a)
  for (kind in c("counts", "data")) {
    split <- layers[startsWith(layers, paste0(kind, "."))]
    if (!length(split) || (length(split) == 1L && !kind %in% layers)) {
      next
    }
    if (kind %in% layers) {
      stop("Cannot join overlapping split and unsplit assay layers")
    }
    mats <- lapply(split, function(ly) assay5_layer_dgc_fast(a, ly))
    dest <- if (!is.null(out_dir)) file.path(out_dir, paste0(assay, "_", kind))
    merged <- disk_merge_layers(mats, out_dir = dest)
    SeuratObject::LayerData(a, layer = kind) <- disk_align_layer(merged, a)
    if (any(defaults %in% split)) {
      defaults <- unique(replace(defaults, defaults %in% split, kind))
      SeuratObject::DefaultLayer(a) <- defaults
    }
    for (ly in split) {
      SeuratObject::LayerData(a, layer = ly) <- NULL
    }
  }
  methods::validObject(a)
  srt[[assay]] <- a
  srt
}

disk_h5_scalar <- function(group, name, value) {
  space <- get_namespace_fun("hdf5r", "H5S")$new(type = "scalar")
  on.exit(space$close(), add = TRUE)
  group$create_attr(name, robj = value, space = space)$close()
}

disk_write_csr <- function(
  parent,
  name,
  mat,
  chunk_cells = 4096L,
  float32 = FALSE
) {
  types <- get_namespace_fun("hdf5r", "h5types")
  nr <- nrow(mat)
  nc <- ncol(mat)
  grp <- parent$create_group(name)
  disk_h5_scalar(grp, "encoding-type", "csr_matrix")
  disk_h5_scalar(grp, "encoding-version", "0.1.0")
  grp$create_attr("shape", robj = c(nc, nr))$close()
  indices <- grp$create_dataset(
    "indices",
    dims = 0,
    dtype = types$H5T_NATIVE_INT32,
    chunk_dims = 65536L,
    gzip_level = 0L
  )
  values <- grp$create_dataset(
    "data",
    dims = 0,
    dtype = if (float32) types$H5T_NATIVE_FLOAT else types$H5T_NATIVE_DOUBLE,
    chunk_dims = 65536L,
    gzip_level = 0L
  )
  append_values <- function(dataset, x, offset) {
    dataset$set_extent(offset + length(x))
    space <- dataset$get_space()
    on.exit(space$close(), add = TRUE)
    space$select_hyperslab(start = offset + 1, count = length(x))
    dataset$write_low_level(robj = x, file_space = space)
  }
  ptr <- numeric(as.double(nc) + 1)
  pos <- 0
  if (nc > 0L) {
    step <- min(chunk_cells, disk_chunk_width(mat))
    for (start in seq.int(1, nc, by = step)) {
      end <- min(nc, start + step - 1)
      part <- disk_ensure_dgc(mat[, start:end, drop = FALSE])
      ptr[(start + 1):(end + 1)] <- pos + as.numeric(part@p[-1L])
      n <- length(part@x)
      if (n > 0L) {
        append_values(indices, part@i, pos)
        append_values(values, part@x, pos)
        pos <- pos + n
      }
    }
  }
  stopifnot(ptr[nc + 1] == pos, indices$dims == pos, values$dims == pos)
  ptr_ds <- grp$create_dataset(
    "indptr",
    dims = length(ptr),
    dtype = if (pos > .Machine$integer.max) {
      types$H5T_NATIVE_INT64
    } else {
      types$H5T_NATIVE_INT32
    }
  )
  ptr_ds$write_low_level(robj = ptr)
  invisible(NULL)
}

disk_write_h5ad_from_disk <- function(
  mat,
  h5ad_path,
  obs_df = NULL,
  var_df = NULL,
  obsm = NULL,
  layers = NULL,
  chunk_cells = 16384L
) {
  check_r("hdf5r", verbose = FALSE)
  h5file_cls <- get_namespace_fun("hdf5r", "H5File")
  stage <- tempfile(
    "scop_h5ad_",
    tmpdir = dirname(h5ad_path),
    fileext = ".h5ad"
  )
  h5 <- h5file_cls$new(stage, mode = "w")
  on.exit(
    {
      if (h5$is_valid) {
        h5$close_all()
      }
      unlink(stage)
    },
    add = TRUE
  )

  disk_h5_scalar(h5, "encoding-type", "anndata")
  disk_h5_scalar(h5, "encoding-version", "0.1.0")

  write_array <- function(group, name, value) {
    ds <- group$create_dataset(name, robj = value)
    disk_h5_scalar(
      ds,
      "encoding-type",
      if (is.character(value)) "string-array" else "array"
    )
    disk_h5_scalar(ds, "encoding-version", "0.2.0")
    ds$close()
  }

  write_df_group <- function(parent_grp, name, df, index_names) {
    grp <- parent_grp$create_group(name)
    disk_h5_scalar(grp, "encoding-type", "dataframe")
    disk_h5_scalar(grp, "encoding-version", "0.2.0")
    disk_h5_scalar(grp, "_index", "_index")
    write_array(grp, "_index", as.character(index_names))
    col_order <- character(0L)
    if (!is.null(df) && is.data.frame(df) && ncol(df) > 0L) {
      for (cn in colnames(df)) {
        v <- df[[cn]]
        if (is.factor(v)) {
          v <- as.character(v)
        }
        if (
          is.character(v) || is.numeric(v) || is.integer(v) || is.logical(v)
        ) {
          if (is.logical(v)) {
            v <- as.integer(v)
          }
          if (is.character(v)) {
            v[is.na(v)] <- ""
          }
          write_array(grp, cn, v)
          col_order <- c(col_order, cn)
        }
      }
    }
    grp$create_attr("column-order", robj = col_order)
    invisible(NULL)
  }

  disk_write_csr(h5, "X", mat, chunk_cells)
  rn <- rownames(mat) %||% paste0("Feature", seq_len(nrow(mat)))
  cn <- colnames(mat) %||% paste0("Cell", seq_len(ncol(mat)))
  write_df_group(h5, "obs", obs_df, cn)
  write_df_group(h5, "var", var_df, rn)

  if (!is.null(layers) && length(layers) > 0L) {
    lgrp <- h5$create_group("layers")
    disk_h5_scalar(lgrp, "encoding-type", "dict")
    disk_h5_scalar(lgrp, "encoding-version", "0.1.0")
    for (nm in names(layers)) {
      if (!is.null(layers[[nm]])) {
        disk_write_csr(lgrp, nm, layers[[nm]], chunk_cells)
      }
    }
  }
  if (!is.null(obsm) && length(obsm) > 0L) {
    ogrp <- h5$create_group("obsm")
    disk_h5_scalar(ogrp, "encoding-type", "dict")
    disk_h5_scalar(ogrp, "encoding-version", "0.1.0")
    for (nm in names(obsm)) {
      emb <- as.matrix(obsm[[nm]])
      write_array(ogrp, nm, base::t(emb))
    }
  }
  h5$close_all()
  if (!file.rename(stage, h5ad_path)) {
    stop("Cannot finalize AnnData file")
  }
  invisible(h5ad_path)
}

disk_chunk_width <- function(x) {
  min(4096L, max(1L, floor(2^22 / max(1L, nrow(x)))))
}

disk_column_chunks <- function(x, depth = NULL) {
  cells <- seq_len(ncol(x))
  if (!is.null(depth)) {
    limit <- max(1L, min(4096L, .Machine$integer.max %/% max(1L, nrow(x))))
    cost <- pmin(nrow(x), as.double(depth))
    group <- floor((cumsum(cost) - cost) / 2^22)
    return(unname(split(cells, group + (cells - 1L) %/% limit)))
  }
  width <- disk_chunk_width(x)
  unname(split(cells, (cells - 1L) %/% width))
}

is_peak_assay <- function(object, assay) {
  inherits(object[[assay]], "ChromatinAssay") || is_peak_counts(object, assay)
}

disk_peak_assay <- function(object, assay) {
  disk_assay_has_disk(object, assay, "counts") && is_peak_counts(object, assay)
}

is_peak_counts <- function(object, assay) {
  if (!assay %in% SeuratObject::Assays(object)) {
    return(FALSE)
  }
  a <- object[[assay]]
  if (
    !inherits(a, "Assay5") || !any(grepl("^counts([.]|$)", names(a@layers)))
  ) {
    return(FALSE)
  }
  recorded <- a@misc[["scop_modality"]]
  if (!is.null(recorded)) {
    return(identical(recorded, "ATAC"))
  }
  layers <- a@layers[grep("^counts([.]|$)", names(a@layers))]
  types <- unique(unlist(lapply(
    layers,
    attr,
    which = "feature_type",
    exact = TRUE
  )))
  if (length(types) > 1L) {
    stop(
      "Separate modalities with ReadMultiomeData before analysis.",
      call. = FALSE
    )
  }
  if (length(types)) {
    return(identical(types, "Peaks"))
  }
  tolower(assay) %in% c("atac", "peaks")
}

disk_group_totals <- function(x, groups, compute_expm1 = FALSE) {
  reduce <- get0(
    "disk_group_reduce",
    asNamespace("thismatrix"),
    inherits = FALSE,
    ifnotfound = thismatrix::disk_group_stats
  )
  out <- reduce(x, groups = groups, compute_expm1 = compute_expm1)
  dimnames(out$sum) <- list(rownames(x), levels(groups))
  out
}

disk_sparse_group_sums <- function(x, groups) {
  index <- seq_along(levels(groups))
  width <- max(1L, floor(2^21 / max(1L, nrow(x))))
  if (length(index) <= width) {
    return(thisutils::as_dgc_matrix(disk_group_totals(x, groups)$sum))
  }
  batches <- split(index, (index - 1L) %/% width)
  cells <- split(seq_along(groups), (as.integer(groups) - 1L) %/% width)
  parts <- lapply(names(batches), function(key) {
    j <- cells[[key]]
    g <- factor(groups[j], levels = levels(groups)[batches[[key]]])
    thisutils::as_dgc_matrix(disk_group_totals(x[, j, drop = FALSE], g)$sum)
  })
  do.call(cbind, parts)
}

disk_transform_columns <- function(
  x,
  fun,
  features = rownames(x),
  path = tempfile("matrix-")
) {
  disk_write_columns(
    path,
    features,
    colnames(x),
    disk_column_chunks(x),
    function(cells) {
      fun(disk_ensure_dgc(x, cells = cells))
    }
  )
}

disk_write_columns <- function(path, features, cells, blocks, read_block) {
  if (file.exists(path)) {
    stop("Matrix output path already exists.")
  }
  finished <- FALSE
  on.exit(if (!finished) unlink(path, recursive = TRUE), add = TRUE)
  writer <- thismatrix::open_disk_matrix_writer(
    path,
    nrow = length(features),
    dtype = "float64"
  )
  for (index in blocks) {
    thismatrix::append_disk_matrix(writer, read_block(index))
  }
  result <- thismatrix::finalize_disk_matrix(
    writer,
    rownames = features,
    colnames = cells
  )
  finished <- TRUE
  result
}

matrix_value_issue <- function(x, integer_tol = NULL, nonnegative = TRUE) {
  check <- function(values) {
    if (any(!is.finite(values)) || (nonnegative && any(values < 0))) {
      return(2L)
    }
    if (
      !is.null(integer_tol) && any(abs(values - round(values)) > integer_tol)
    ) {
      return(1L)
    }
    0L
  }
  if (!is_disk_matrix(x)) {
    return(check(matrix_values(x)))
  }
  if (identical(x@dtype, "uint32") && identical(x@transform, "none")) {
    return(0L)
  }
  issue <- 0L
  for (cells in disk_column_chunks(x)) {
    issue <- max(issue, check(disk_ensure_dgc(x, cells = cells)@x))
    if (issue == 2L) break
  }
  issue
}

disk_gene_matrix <- function(x, backend, genes_in) {
  if (identical(genes_in, "columns")) {
    if (is_disk_matrix(x)) {
      disk_backend_notice(x, backend, dense = TRUE)
      return(disk_transpose(x))
    }
    return(t(as.matrix(x)))
  }
  as.matrix(disk_backend_matrix(x, backend, dense = TRUE))
}

disk_backend_matrix <- function(x, backend, dense = FALSE) {
  if (!is_disk_matrix(x)) {
    return(x)
  }
  disk_backend_notice(x, backend, dense = dense)
  if (dense) disk_ensure_dense(x) else disk_ensure_dgc(x)
}

disk_backend_notice <- function(x, backend, dense = FALSE) {
  if (is_disk_matrix(x)) {
    type <- if (dense) "dense" else "sparse"
    size <- as.double(nrow(x)) * ncol(x)
    payload <- if (dense) {
      sprintf("Dense payload %.2f MiB", 8 * size / 2^20)
    } else {
      bytes <- disk_sparse_bytes(x, min(size, disk_sparse_bound(x)))
      sprintf("Sparse payload at most %.2f MiB", bytes / 2^20)
    }
    warning(
      backend,
      " requires an in-memory ",
      type,
      " matrix (",
      nrow(x),
      " features x ",
      ncol(x),
      " cells). ",
      payload,
      " excluding names and working copies.",
      call. = FALSE
    )
  }
}

disk_write_mtx <- function(x, path) {
  if (!is_disk_matrix(x)) {
    return(Matrix::writeMM(disk_ensure_dgc(x), path))
  }
  header <- function(n) {
    line <- sprintf(
      "%%%%MatrixMarket matrix coordinate real general\n%d %d %20.0f\n",
      nrow(x),
      ncol(x),
      n
    )
    con <- file(path, if (n == 0) "wb" else "r+b")
    on.exit(close(con))
    writeBin(charToRaw(line), con)
  }
  header(0)
  total <- 0
  fast <- isTRUE(check_r("data.table", install = FALSE, verbose = FALSE)[[
    "data.table"
  ]])
  raw_counts <- identical(x@dtype, "uint32") && identical(x@transform, "none")
  for (cells in disk_column_chunks(x)) {
    part <- disk_ensure_dgc(x, cells = cells)
    if (!length(part@x)) {
      next
    }
    cols <- rep.int(cells, diff(part@p))
    if (fast && raw_counts) {
      data.table::fwrite(
        list(part@i + 1L, cols, part@x),
        file = path,
        append = TRUE,
        sep = " ",
        col.names = FALSE,
        eol = "\n",
        nThread = 1L
      )
    } else {
      for (start in seq.int(1L, length(cols), by = 65536L)) {
        idx <- seq.int(start, min(start + 65535L, length(cols)))
        lines <- sprintf(
          "%d %d %.17g",
          part@i[idx] + 1L,
          cols[idx],
          part@x[idx]
        )
        cat(chartr(",", ".", lines), file = path, sep = "\n", append = TRUE)
      }
    }
    total <- total + length(cols)
  }
  if (total > 0) {
    header(total)
  }
  invisible(NULL)
}

disk_sce_counts <- function(sce, backend) {
  counts <- SummarizedExperiment::assay(sce, "counts")
  if (is_disk_matrix(counts)) {
    SummarizedExperiment::assay(sce, "counts") <- disk_backend_matrix(
      counts,
      backend
    )
  }
  sce
}

disk_pair_chunks <- function(chunks) {
  n <- length(chunks)
  if (n > 1L && length(chunks[[1L]]) == 1L) {
    chunks <- unname(split(
      unlist(chunks, use.names = FALSE),
      (seq_len(n) - 1L) %/% 2L
    ))
    n <- length(chunks)
  }
  if (n > 1L && length(chunks[[n]]) == 1L) {
    chunks[[n - 1L]] <- c(chunks[[n - 1L]], chunks[[n]])
    chunks[[n]] <- NULL
  }
  chunks
}

disk_feature_variances <- function(x, unbiased = TRUE) {
  if (!is_disk_matrix(x)) {
    return(fast_row_vars(x, unbiased = unbiased))
  }
  n <- ncol(x)
  if (n > 1L && as.double(nrow(x)) * n > 2^22) {
    chunks <- disk_column_chunks(x, disk_entry_bounds(x))
    m <- Rcpp::Module("scop_native", PACKAGE = "scop")$row_moment_blocks(
      nrow(x),
      n,
      length(chunks),
      function(i) disk_ensure_dgc(x, cells = chunks[[i]])
    )
    centered <- m[[2L]] - m[[1L]] * m[[1L]] / n
    unstable <- which(
      !is.finite(centered) |
        (m[[2L]] > 0 & centered <= sqrt(.Machine$double.eps) * m[[2L]])
    )
    values <- pmax(centered / (n - as.integer(unbiased)), 0)
    if (length(unstable)) {
      values[unstable] <- disk_variance_rows(
        x[unstable, , drop = FALSE],
        unbiased
      )
    }
    return(stats::setNames(values, rownames(x)))
  }
  disk_variance_rows(x, unbiased)
}

disk_variance_rows <- function(x, unbiased) {
  values <- unlist(
    lapply(disk_row_chunks(x), function(rows) {
      fast_row_vars(disk_ensure_dgc(x, features = rows), unbiased = unbiased)
    }),
    use.names = FALSE
  )
  stats::setNames(as.numeric(values), rownames(x))
}

disk_variable_features <- function(x, features) {
  if (!is_disk_matrix(x)) {
    return(filter_nonzero_variance_features(x, features))
  }
  selected <- x[features, , drop = FALSE]
  vars <- disk_feature_variances(selected)
  selected[!is.na(vars) & vars > 0, , drop = FALSE]
}

disk_row_chunks <- function(x) {
  rows <- seq_len(nrow(x))
  width <- max(1, floor(2^22 / max(1L, ncol(x))))
  unname(split(rows, (rows - 1L) %/% width))
}

disk_analysis_blocks <- function(n, extent, cap = 256L, limit = 2^22) {
  width <- min(cap, max(1L, floor(limit / max(1L, extent))))
  index <- seq_len(n)
  unname(split(index, ceiling(index / width)))
}

disk_feature_blocks <- function(x) {
  if (!is_disk_matrix(x)) {
    return(list(seq_len(nrow(x))))
  }
  disk_analysis_blocks(nrow(x), ncol(x), cap = 1024L, limit = 2^20)
}

spatial_stat_blocks <- function(expr, sparse = FALSE) {
  if (is_disk_matrix(expr) && nrow(expr) > 1024L) {
    return(disk_analysis_blocks(
      nrow(expr),
      ncol(expr),
      cap = 8192L,
      limit = if (sparse) 2^22 else 2^21
    ))
  }
  disk_feature_blocks(expr)
}

spatial_dense_rows <- function(x, features = NULL) {
  mat <- disk_ensure_dense(x, features = features)
  storage.mode(mat) <- "double"
  if (!is_disk_matrix(x) || x@dtype != "uint32" || x@transform != "none") {
    mat[!is.finite(mat)] <- 0
  }
  mat
}

disk_entry_bounds <- function(x) {
  if (!"disk_column_sizes" %in% getNamespaceExports("thismatrix")) {
    return(NULL)
  }
  thismatrix::disk_column_sizes(x)
}

disk_sparse_bound <- function(x) {
  if (
    !is_disk_matrix(x) ||
      anyDuplicated(x@row_idx) ||
      anyDuplicated(x@col_idx) ||
      !is.finite(x@nnz)
  ) {
    return(Inf)
  }
  if (length(x@col_idx) || length(x@row_idx)) {
    sizes <- disk_entry_bounds(x)
    if (!is.null(sizes)) return(min(x@nnz, sum(as.double(sizes))))
  }
  x@nnz
}

disk_sparse_bytes <- function(x, entries = disk_sparse_bound(x)) {
  12 * entries + 4 * (1 + ncol(x))
}

grouped_sparse_stats <- function(
  read,
  blocks,
  groups,
  rows,
  moments = FALSE,
  threshold = 0,
  inverse = FALSE
) {
  kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
  kernel$grouped_sparse_stats(
    read,
    blocks,
    as.integer(groups),
    nlevels(groups),
    rows,
    moments,
    threshold,
    inverse
  )
}

disk_grouped_expression <- function(x, groups, threshold, inverse) {
  blocks <- disk_analysis_blocks(ncol(x), nrow(x), cap = 2048L, limit = 2^24)
  grouped_sparse_stats(
    function(i) disk_ensure_dgc(x, cells = blocks[[i]]),
    length(blocks),
    groups,
    nrow(x),
    FALSE,
    threshold,
    inverse
  )
}

disk_row_tiles <- function(x, folder, budget = 32 * 1024^2, groups = NULL) {
  entries <- disk_sparse_bound(x)
  if (disk_sparse_bytes(x, entries) <= budget) {
    data <- disk_ensure_dgc(x)
    stats <- if (!is.null(groups)) {
      grouped_sparse_stats(function(i) data, 1L, groups, nrow(x), TRUE)
    }
    return(list(
      chunks = list(seq_len(nrow(x))),
      stats = stats,
      read = function(i) {
        if (identical(i, seq_len(nrow(data)))) data else data[i, , drop = FALSE]
      }
    ))
  }
  if (!dir.create(folder)) {
    stop("Cannot create temporary matrix directory.")
  }
  limit <- if (entries <= prod(as.double(dim(x))) / 8) 2^24 else 2^22
  chunks <- disk_analysis_blocks(nrow(x), ncol(x), cap = 8192L, limit = limit)
  cols <- disk_analysis_blocks(ncol(x), nrow(x), cap = 2048L, limit = limit)
  files <- file.path(folder, seq_along(cols))
  stage <- function(part) {
    block <- disk_ensure_dgc(x, cells = cols[[part]])
    dimnames(block) <- NULL
    z <- Matrix::t(block)
    con <- file(files[part], "wb")
    on.exit(close(con))
    writeBin(z@p, con)
    writeBin(z@i, con)
    writeBin(z@x, con)
    block
  }
  stats <- if (is.null(groups)) {
    for (part in seq_along(cols)) {
      stage(part)
    }
    NULL
  } else {
    grouped_sparse_stats(stage, length(cols), groups, nrow(x), TRUE)
  }
  read_part <- function(part, i) {
    con <- file(files[part], "rb")
    on.exit(close(con))
    p <- readBin(con, integer(), nrow(x) + 1L)
    if (
      length(p) != nrow(x) + 1L || anyNA(p) || p[1L] != 0L || is.unsorted(p)
    ) {
      stop("Invalid reference column offsets.")
    }
    start <- p[i]
    end <- p[i + 1L]
    n <- end - start
    offset <- 4 * length(p)
    values <- offset + 4 * p[length(p)]
    if (file.size(files[part]) != offset + 12 * p[length(p)]) {
      stop("Invalid reference file size.")
    }
    fetch <- function(left, right) {
      size <- right - left
      seek(con, offset + 4 * left)
      index <- readBin(con, integer(), size)
      seek(con, values + 8 * left)
      data <- readBin(con, numeric(), size)
      if (length(index) != size || length(data) != size) {
        stop("Incomplete reference block.")
      }
      list(i = index, x = data)
    }
    if (length(i) == 1L || all(diff(i) == 1L)) {
      v <- fetch(start[1L], end[length(i)])
    } else if (length(i) >= 128L) {
      left <- min(start)
      data <- fetch(left, max(end))
      take <- sequence(n, from = start - left + 1L)
      v <- list(i = data$i[take], x = data$x[take])
    } else {
      pieces <- Map(fetch, start, end)
      v <- list(
        i = unlist(lapply(pieces, `[[`, "i")),
        x = unlist(lapply(pieces, `[[`, "x"))
      )
    }
    list(counts = n, index = v$i, values = v$x)
  }
  read <- function(i) {
    if (!length(i)) {
      return(Matrix::sparseMatrix(
        i = integer(),
        j = integer(),
        x = numeric(),
        dims = c(0L, ncol(x)),
        dimnames = list(NULL, colnames(x))
      ))
    }
    if (anyNA(i) || any(i < 1L | i > nrow(x))) {
      stop("Invalid reference row.")
    }
    parts <- lapply(seq_along(cols), read_part, i = i)
    kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
    result <- kernel$join_sparse_rows(parts, lengths(cols), length(i))
    dimnames(result) <- list(rownames(x)[i], colnames(x))
    result
  }
  list(chunks = chunks, read = read, stats = stats)
}

ordered_group_rows <- function(
  x,
  groups = NULL,
  variance = FALSE,
  totals = FALSE
) {
  if (is.null(groups)) {
    groups <- factor(rep.int(1L, ncol(x)))
  }
  if (length(groups) != ncol(x) || !is.factor(groups)) {
    stop("Invalid column groups.")
  }
  Rcpp::Module("scop_native", PACKAGE = "scop")$ordered_group_rows(
    count_block_reader(x),
    nrow(x),
    as.integer(groups),
    nlevels(groups),
    variance,
    totals
  )
}
