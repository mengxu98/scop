#' @title Get expression data from `Assay5` or Seurat object
#'
#' @description
#' A re-implementation of the [SeuratObject::GetAssayData] function to compatible with Assay5 objects.
#'
#' @md
#' @inheritParams SeuratObject::GetAssayData
#' @param features Optional vector of feature names to extract.
#' @param cells Optional vector of cell names to extract.
#' @param ... Arguments passed to other functions.
#' @return A matrix or data frame containing the assay data. Compatible layers from one disk store retain a DiskMatrix view when sliced. Joining different disk stores writes a new store under the directory configured by the scop.disk.dir option.
#' @export
#' @seealso [SeuratObject::GetAssayData]
#'
#' @examples
#' data(pancreas_sub)
#' GetAssayData5(
#'   pancreas_sub,
#'   layer = "counts",
#'   assay = "RNA"
#' )[1:5, 1:5]
#'
#' data(panc8_sub)
#' GetAssayData5(
#'   panc8_sub,
#'   layer = "counts",
#'   assay = "RNA"
#' )[1:5, 1:5]
GetAssayData5 <- function(object, ...) {
  UseMethod(generic = "GetAssayData5", object = object)
}

#' @rdname GetAssayData5
#' @method GetAssayData5 Seurat
#' @export
GetAssayData5.Seurat <- function(
  object,
  layer = "counts",
  assay = NULL,
  features = NULL,
  cells = NULL,
  ...
) {
  assay <- assay %||% SeuratObject::DefaultAssay(object = object)
  assays_available <- SeuratObject::Assays(object)
  if (!assay %in% assays_available) {
    cli::cli_abort(
      "{.val {assay}} is not an assay present in the given object. Available assays are: {.val {assays_available}}"
    )
  }
  assay_obj <- object[[assay]]
  data <- GetAssayData5(
    object = assay_obj,
    layer = layer,
    features = features,
    cells = cells,
    ...
  )
  return(data)
}

#' @rdname GetAssayData5
#' @method GetAssayData5 Assay5
#' @export
GetAssayData5.Assay5 <- function(
  object,
  layer = "counts",
  features = NULL,
  cells = NULL,
  ...
) {
  layer_chr <- if (
    length(layer) == 1L && (is.character(layer) || is.factor(layer))
  ) {
    as.character(layer)
  } else {
    NULL
  }
  all_layers <- SeuratObject::Layers(object)
  matching_layers <- if (!is.null(layer_chr) && layer_chr %in% all_layers) {
    layer_chr
  } else {
    SeuratObject::Layers(object, search = layer)
  }
  if (length(matching_layers) > 1L && length(list(...)) == 0L) {
    joined <- join_assay5_layers_direct(
      object = object,
      matching_layers = matching_layers,
      features = features,
      cells = cells
    )
    if (!is.null(joined)) {
      return(subset_assay_data(joined, features, cells))
    }
  }
  if (length(matching_layers) > 1L) {
    object <- SeuratObject::JoinLayers(object, layers = layer, new = layer)
  }
  if (
    length(matching_layers) == 1L &&
      length(list(...)) == 0L &&
      methods::.hasSlot(object, "layers")
  ) {
    raw_layer <- methods::slot(object, "layers")[[matching_layers]]
    if (inherits(raw_layer, "DiskMatrix")) {
      rn <- SeuratObject::Features(object, layer = matching_layers)
      cn <- SeuratObject::Cells(object, layer = matching_layers)
      if (length(rn) == nrow(raw_layer) && length(cn) == ncol(raw_layer)) {
        dimnames(raw_layer) <- list(rn, cn)
        return(subset_assay_data(raw_layer, features, cells))
      }
    }
    if (inherits(raw_layer, "dgCMatrix")) {
      rn <- SeuratObject::Features(object, layer = matching_layers)
      cn <- SeuratObject::Cells(object, layer = matching_layers)
      if (length(rn) == nrow(raw_layer) && length(cn) == ncol(raw_layer)) {
        if (is.null(features) && is.null(cells)) {
          if (
            is.null(raw_layer@Dimnames[[1L]]) ||
              !identical(raw_layer@Dimnames[[1L]], rn)
          ) {
            raw_layer@Dimnames[[1L]] <- rn
          }
          if (
            is.null(raw_layer@Dimnames[[2L]]) ||
              !identical(raw_layer@Dimnames[[2L]], cn)
          ) {
            raw_layer@Dimnames[[2L]] <- cn
          }
          return(raw_layer)
        }
        if (!is.null(features)) {
          f_idx <- match(features, rn, nomatch = 0L)
          f_idx <- f_idx[f_idx > 0L]
          if (
            length(f_idx) > 0L &&
              !anyDuplicated(f_idx) &&
              !identical(f_idx, seq_len(nrow(raw_layer)))
          ) {
            sub_mat <- sparse_subset_rows_cpp(
              raw_layer,
              as.integer(f_idx),
              rn[f_idx]
            )
            sub_mat@Dimnames[[2L]] <- cn
            if (!is.null(cells) && !identical(cells, cn)) {
              cells_use <- cells[cells %in% cn]
              sub_mat <- sub_mat[, cells_use, drop = FALSE]
            }
            return(sub_mat)
          }
        }
      }
    }
  }
  data <- SeuratObject::GetAssayData(object, layer = layer, ...)
  subset_assay_data(data, features, cells)
}

assay5_layer_dgc_fast <- function(assay_obj, layer_name) {
  layer_chr <- as.character(layer_name)
  if (
    inherits(assay_obj, "Assay5") &&
      methods::.hasSlot(assay_obj, "layers") &&
      length(layer_chr) == 1L &&
      !is.na(layer_chr) &&
      layer_chr %in% names(methods::slot(assay_obj, "layers"))
  ) {
    raw_layer <- methods::slot(assay_obj, "layers")[[layer_chr]]
    if (inherits(raw_layer, "DiskMatrix")) {
      rn <- SeuratObject::Features(assay_obj, layer = layer_chr)
      cn <- SeuratObject::Cells(assay_obj, layer = layer_chr)
      if (length(rn) == nrow(raw_layer) && length(cn) == ncol(raw_layer)) {
        dimnames(raw_layer) <- list(rn, cn)
        return(raw_layer)
      }
    }
    if (inherits(raw_layer, "dgCMatrix")) {
      rn <- SeuratObject::Features(assay_obj, layer = layer_chr)
      cn <- SeuratObject::Cells(assay_obj, layer = layer_chr)
      if (length(rn) == nrow(raw_layer) && length(cn) == ncol(raw_layer)) {
        if (
          is.null(raw_layer@Dimnames[[1L]]) ||
            !identical(raw_layer@Dimnames[[1L]], rn)
        ) {
          raw_layer@Dimnames[[1L]] <- rn
        }
        if (
          is.null(raw_layer@Dimnames[[2L]]) ||
            !identical(raw_layer@Dimnames[[2L]], cn)
        ) {
          raw_layer@Dimnames[[2L]] <- cn
        }
        return(raw_layer)
      }
    }
  }
  SeuratObject::LayerData(assay_obj, layer = layer_chr)
}

join_assay5_layers_direct <- function(
  object,
  matching_layers,
  features = NULL,
  cells = NULL
) {
  layer_features <- SeuratObject::Features(
    object,
    layer = matching_layers,
    simplify = TRUE
  )
  layer_cells <- SeuratObject::Cells(
    object,
    layer = matching_layers,
    simplify = TRUE
  )
  obj_features <- rownames(object)
  obj_cells <- colnames(object)
  all_features <- if (length(obj_features)) {
    obj_features[obj_features %in% layer_features]
  } else {
    layer_features
  }
  all_cells <- if (length(obj_cells)) {
    obj_cells[obj_cells %in% layer_cells]
  } else {
    layer_cells
  }
  target_features <- if (is.null(features)) {
    all_features
  } else {
    all_features[all_features %in% features]
  }
  target_cells <- if (is.null(cells)) {
    all_cells
  } else {
    all_cells[all_cells %in% cells]
  }
  if (!length(target_features) || !length(target_cells)) {
    out_features <- if (is.null(features)) {
      target_features
    } else {
      features[features %in% all_features]
    }
    out_cells <- if (is.null(cells)) {
      target_cells
    } else {
      cells[cells %in% all_cells]
    }
    return(Matrix::sparseMatrix(
      i = integer(),
      j = integer(),
      dims = c(length(out_features), length(out_cells)),
      dimnames = list(out_features, out_cells)
    ))
  }

  raw_layers <- lapply(matching_layers, function(lyr) {
    assay5_layer_dgc_fast(object, lyr)
  })
  has_disk <- any(vapply(
    raw_layers,
    inherits,
    logical(1L),
    what = "DiskMatrix"
  ))
  supported <- vapply(
    raw_layers,
    function(m) is.matrix(m) || inherits(m, c("Matrix", "DiskMatrix")),
    logical(1)
  )
  if (!all(supported)) {
    return(NULL)
  }

  if (has_disk) {
    selected <- Filter(
      function(x) any(colnames(x) %in% target_cells),
      raw_layers
    )
    if (any(vapply(selected, is_disk_matrix, logical(1L)))) {
      pieces <- lapply(selected, function(x) {
        cols <- which(colnames(x) %in% target_cells)
        rows <- which(rownames(x) %in% target_features)
        if (!length(rows)) {
          return(Matrix::sparseMatrix(
            i = integer(),
            j = integer(),
            x = numeric(),
            dims = c(length(target_features), length(cols)),
            dimnames = list(target_features, colnames(x)[cols])
          ))
        }
        x[rows, cols, drop = FALSE]
      })
      absent <- setdiff(
        target_features,
        unlist(lapply(pieces, rownames), use.names = FALSE)
      )
      if (length(absent)) {
        pieces[[length(pieces) + 1L]] <- Matrix::sparseMatrix(
          i = integer(),
          j = integer(),
          x = numeric(),
          dims = c(length(absent), 0L),
          dimnames = list(absent, NULL)
        )
      }
      merged <- disk_merge_layers(pieces)
      return(merged[target_features, target_cells, drop = FALSE])
    }
  }

  all_sparse <- all(vapply(
    raw_layers,
    function(m) inherits(m, c("sparseMatrix", "DiskMatrix")),
    logical(1)
  ))
  if (all_sparse) {
    i_parts <- vector("list", length(raw_layers))
    j_parts <- vector("list", length(raw_layers))
    x_parts <- vector("list", length(raw_layers))
    for (idx in seq_along(raw_layers)) {
      mat <- raw_layers[[idx]]
      lf <- rownames(mat) %||%
        SeuratObject::Features(object, layer = matching_layers[[idx]])
      lc <- colnames(mat) %||%
        SeuratObject::Cells(object, layer = matching_layers[[idx]])
      f_pos <- which(lf %in% target_features)
      c_pos <- which(lc %in% target_cells)
      if (!length(f_pos) || !length(c_pos)) {
        next
      }
      sub_mat <- if (length(f_pos) == nrow(mat) && length(c_pos) == ncol(mat)) {
        mat
      } else {
        mat[f_pos, c_pos, drop = FALSE]
      }
      if (inherits(sub_mat, "DiskMatrix")) {
        sub_mat <- methods::as(sub_mat, "dgCMatrix")
      } else if (!inherits(sub_mat, "dgCMatrix")) {
        sub_mat <- methods::as(
          methods::as(sub_mat, "generalMatrix"),
          "CsparseMatrix"
        )
      }
      if (!length(sub_mat@x)) {
        next
      }
      row_map <- match(lf[f_pos], target_features)
      col_map <- match(lc[c_pos], target_cells)
      i_parts[[idx]] <- row_map[sub_mat@i + 1L]
      j_parts[[idx]] <- rep.int(col_map, diff(sub_mat@p))
      x_parts[[idx]] <- as.numeric(sub_mat@x)
    }
    nz_i <- unlist(i_parts, use.names = FALSE) %||% integer()
    nz_j <- unlist(j_parts, use.names = FALSE) %||% integer()
    nz_x <- unlist(x_parts, use.names = FALSE) %||% numeric()
    return(Matrix::sparseMatrix(
      i = nz_i,
      j = nz_j,
      x = nz_x,
      dims = c(length(target_features), length(target_cells)),
      dimnames = list(target_features, target_cells)
    ))
  }

  out <- matrix(
    0,
    nrow = length(target_features),
    ncol = length(target_cells),
    dimnames = list(target_features, target_cells)
  )
  for (idx in seq_along(raw_layers)) {
    mat <- raw_layers[[idx]]
    lf <- rownames(mat) %||%
      SeuratObject::Features(object, layer = matching_layers[[idx]])
    lc <- colnames(mat) %||%
      SeuratObject::Cells(object, layer = matching_layers[[idx]])
    f_pos <- which(lf %in% target_features)
    c_pos <- which(lc %in% target_cells)
    if (!length(f_pos) || !length(c_pos)) {
      next
    }
    sub_mat <- as.matrix(mat[f_pos, c_pos, drop = FALSE])
    storage.mode(sub_mat) <- "double"
    out[lf[f_pos], lc[c_pos]] <- sub_mat
  }
  out
}

#' @rdname GetAssayData5
#' @method GetAssayData5 StdAssay
#' @export
GetAssayData5.StdAssay <- GetAssayData5.Assay5

#' @rdname GetAssayData5
#' @method GetAssayData5 Assay
#' @export
GetAssayData5.Assay <- function(
  object,
  layer = "counts",
  features = NULL,
  cells = NULL,
  ...
) {
  data <- SeuratObject::GetAssayData(
    object = object,
    layer = layer,
    ...
  )
  subset_assay_data(data, features, cells)
}

fast_subset_rows_dgc <- function(data, idx, feature_names = NULL) {
  if (
    inherits(data, "dgCMatrix") &&
      length(idx) > 0L &&
      !anyNA(idx) &&
      !anyDuplicated(idx)
  ) {
    if (identical(idx, seq_len(nrow(data)))) {
      return(data)
    }
    return(sparse_subset_rows_cpp(data, as.integer(idx), feature_names))
  }
  data[idx, , drop = FALSE]
}

subset_assay_data <- function(data, features, cells) {
  if (!is.null(features) && !is.null(cells)) {
    features_use <- features[features %in% rownames(data)]
    cells_use <- cells[cells %in% colnames(data)]
    if (
      inherits(data, "dgCMatrix") &&
        length(features_use) > 0L &&
        !anyDuplicated(features_use)
    ) {
      f_idx <- match(features_use, rownames(data))
      c_idx <- match(cells_use, colnames(data))
      data <- if (identical(c_idx, seq_len(ncol(data)))) {
        data
      } else {
        data[, c_idx, drop = FALSE]
      }
      return(fast_subset_rows_dgc(data, f_idx, features_use))
    }
    return(data[features_use, cells_use, drop = FALSE])
  }
  if (!is.null(features)) {
    rn <- rownames(data)
    f_idx <- match(features, rn, nomatch = 0L)
    f_idx <- f_idx[f_idx > 0L]
    if (
      inherits(data, "dgCMatrix") && length(f_idx) > 0L && !anyDuplicated(f_idx)
    ) {
      data <- fast_subset_rows_dgc(data, f_idx, rn[f_idx])
    } else {
      data <- data[f_idx, , drop = FALSE]
    }
  }
  if (!is.null(cells)) {
    cells_use <- cells[cells %in% colnames(data)]
    data <- data[, cells_use, drop = FALSE]
  }
  return(data)
}
