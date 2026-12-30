disk_pseudobulk_groups <- function(object, group.by, add.ident, cells) {
  cols <- if (is.null(add.ident)) group.by else c("ident", add.ident)
  meta <- object[[]]
  idx <- match(cells, rownames(meta))
  if (anyNA(idx)) {
    stop("Assay cells are missing from object metadata")
  }
  parts <- lapply(rev(cols), function(col) {
    if (identical(col, "ident")) {
      SeuratObject::Idents(object)[cells]
    } else if (col %in% names(meta)) {
      meta[[col]][idx]
    } else {
      stop("Grouping column not found in metadata: ", col)
    }
  })
  keep <- Reduce("&", lapply(parts, function(x) !is.na(x)))
  if (!any(keep)) {
    stop("No cells have complete grouping metadata")
  }
  parts <- lapply(parts, function(x) as.factor(x[keep]))
  parts <- parts[vapply(parts, nlevels, integer(1L)) > 1L]
  codes <- rep.int(NA_integer_, length(cells))
  if (!length(parts)) {
    codes[keep] <- 1L
    lvls <- "all"
  } else if (length(parts) == 1L) {
    f <- droplevels(parts[[1L]])
    codes[keep] <- as.integer(f)
    lvls <- gsub("_", "-", levels(f), fixed = TRUE)
  } else {
    labels <- as.data.frame(parts, optional = TRUE)
    catmat <- Seurat::CreateCategoryMatrix(
      labels,
      method = "aggregate",
      cells.name = cells[keep]
    )
    lvls <- colnames(catmat)
    ids <- integer(nrow(catmat))
    ids[catmat@i + 1L] <- rep.int(seq_len(ncol(catmat)), diff(catmat@p))
    codes[keep] <- ids
  }
  invalid <- !grepl("^[a-zA-Z]|^\\.[^0-9]", lvls)
  lvls[invalid] <- paste0("g", lvls[invalid])
  if (anyDuplicated(lvls)) {
    stop("Grouping labels are ambiguous after name conversion")
  }
  structure(codes, levels = lvls, class = "factor")
}

disk_pseudobulk_matrix <- function(
  object,
  assays = NULL,
  features = NULL,
  group.by = "ident",
  add.ident = NULL,
  layer = "counts",
  mode = c("sum", "mean"),
  return.seurat = FALSE,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  margin = 1
) {
  mode <- match.arg(mode)
  assays_use <- assays %||% SeuratObject::Assays(object)
  if (length(layer) == 1L) {
    layer <- rep(layer, length(assays_use))
  }
  if (length(layer) != length(assays_use)) {
    stop("Specify one layer per assay")
  }
  if (!is.list(features) || is.null(features)) {
    features <- rep(list(features), length(assays_use))
  }
  if (length(features) != length(assays_use)) {
    stop("Specify one feature set per assay")
  }
  res <- list()
  for (i in seq_along(assays_use)) {
    ay <- assays_use[[i]]
    requested <- features[[i]]
    if (!is.null(requested)) {
      available <- rownames(object[[ay]])
      missing_features <- setdiff(requested, available)
      if (length(missing_features)) {
        log_message(
          "Features not found in assay {.val {ay}}: {.val {missing_features}}",
          message_type = "warning"
        )
      }
      requested <- intersect(available, requested)
    }
    mat <- GetAssayData5(
      object,
      assay = ay,
      layer = layer[[i]],
      features = requested
    )
    if (!nrow(mat)) {
      log_message(
        "None of the requested features were found in assay {.val {ay}}",
        message_type = "warning"
      )
      next
    }
    grp <- disk_pseudobulk_groups(object, group.by, add.ident, colnames(mat))
    lvls <- levels(grp)
    is_log_data <- identical(mode, "mean") && identical(layer[[i]], "data")
    if (is_disk_matrix(mat)) {
      summarize_groups <- if (
        identical(mode, "sum") &&
          !is_log_data ||
          !identical(mode, "sum") && is_log_data
      ) {
        disk_group_totals
      } else {
        thismatrix::disk_group_stats
      }
      gs <- summarize_groups(
        mat,
        groups = grp,
        compute_expm1 = is_log_data
      )
      out_m <- if (identical(mode, "sum")) {
        gs$sum
      } else if (is_log_data) {
        n_g <- as.numeric(gs$n_cells)
        n_g[n_g == 0] <- 1
        sweep(gs$sum_expm1, 2L, n_g, "/")
      } else {
        gs$mean
      }
      rownames(out_m) <- rownames(mat)
      colnames(out_m) <- lvls
      res[[ay]] <- methods::as(
        Matrix::Matrix(out_m, sparse = TRUE),
        "dgCMatrix"
      )
    } else {
      dgc <- disk_ensure_dgc(mat)
      keep <- !is.na(grp)
      g_codes <- as.integer(grp[keep])
      if (is_log_data) {
        dgc_sub <- dgc[, keep, drop = FALSE]
        if (length(dgc_sub@x) > 0L) {
          dgc_sub@x <- expm1(dgc_sub@x)
        }
        st <- thisutils::sparse_group_stats(
          dgc_sub,
          g_codes,
          length(lvls),
          transform = "identity"
        )
      } else {
        st <- thisutils::sparse_group_stats(
          dgc[, keep, drop = FALSE],
          g_codes,
          length(lvls),
          transform = "identity"
        )
      }
      out_m <- if (identical(mode, "sum")) {
        st$sum
      } else {
        n_g <- as.numeric(tabulate(g_codes, nbins = length(lvls)))
        n_g[n_g == 0] <- 1
        sweep(st$sum, 2L, n_g, "/")
      }
      rownames(out_m) <- rownames(dgc)
      colnames(out_m) <- lvls
      res[[ay]] <- methods::as(
        Matrix::Matrix(out_m, sparse = TRUE),
        "dgCMatrix"
      )
    }
  }
  if (isTRUE(return.seurat)) {
    if (!length(res)) {
      log_message(
        "No requested features were found in the selected assays",
        message_type = "error"
      )
    }
    keep <- assays_use %in% names(res)
    assays_use <- assays_use[keep]
    features <- features[keep]
    layer <- layer[keep]
    count_res <- res
    for (i in which(layer == "scale.data")) {
      ay <- assays_use[[i]]
      count_res[[ay]] <- disk_pseudobulk_matrix(
        object,
        ay,
        features[[i]],
        group.by,
        add.ident,
        "counts",
        mode
      )[[ay]]
    }
    first <- assays_use[[1L]]
    pb <- SeuratObject::CreateSeuratObject(
      counts = count_res[[first]],
      assay = first,
      project = if (mode == "sum") "Aggregate" else "Average"
    )
    for (i in seq_along(assays_use)) {
      ay <- assays_use[[i]]
      if (i > 1L) {
        pb[[ay]] <- SeuratObject::CreateAssayObject(counts = count_res[[ay]])
      }
      if (layer[[i]] == "scale.data") {
        SeuratObject::LayerData(pb, assay = ay, layer = "scale.data") <- res[[
          ay
        ]]
      } else {
        out <- as.matrix(res[[ay]])
        SeuratObject::LayerData(pb, assay = ay, layer = "data") <- if (
          mode == "mean"
        ) {
          log1p(out)
        } else {
          Seurat::NormalizeData(
            out,
            normalization.method = normalization.method,
            scale.factor = scale.factor,
            margin = margin,
            verbose = FALSE
          )
        }
      }
    }
    default <- SeuratObject::DefaultAssay(object)
    if (default %in% assays_use) {
      SeuratObject::DefaultAssay(pb) <- default
      if (layer[[match(default, assays_use)]] != "scale.data") {
        values <- SeuratObject::LayerData(pb, assay = default, layer = "data")
        SeuratObject::LayerData(pb, assay = default, layer = "scale.data") <-
          Seurat::ScaleData(as.matrix(values), verbose = FALSE)
      }
    }
    cells <- colnames(pb)
    SeuratObject::Idents(pb) <- cells
    pb$orig.ident <- cells
    groups <- if (is.null(add.ident)) group.by else c("ident", add.ident)
    fields <- strsplit(cells, "_", fixed = TRUE)
    for (k in seq_along(groups)) {
      key <- if (groups[k] == "ident") "orig.ident" else groups[k]
      pb[[key]] <- vapply(fields, function(v) v[k], character(1L))
    }
    return(pb)
  }
  res
}

#' Aggregate expression by cell group
#'
#' Seurat already performs this operation as sparse matrix multiplication.
#' scop preserves its complete parameter and object contract, and streams
#' `DiskMatrix`-backed assays directly via [thismatrix::disk_group_stats()].
#'
#' @inheritParams Seurat::AggregateExpression
#' @param ... Arguments passed to other functions.
#' @return A named list of aggregated matrices or a Seurat object.
#' @export
AggregateExpression <- function(
  object,
  assays = NULL,
  features = NULL,
  return.seurat = FALSE,
  group.by = "ident",
  add.ident = NULL,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  margin = 1,
  verbose = TRUE,
  ...
) {
  assays_check <- assays %||% SeuratObject::Assays(object)
  has_disk <- inherits(object, "Seurat") &&
    any(vapply(
      assays_check,
      function(ay) disk_assay_has_disk(object, assay = ay, layers = "counts"),
      logical(1L)
    ))
  if (has_disk && length(list(...)) == 0L) {
    return(disk_pseudobulk_matrix(
      object = object,
      assays = assays,
      features = features,
      group.by = group.by,
      add.ident = add.ident,
      layer = "counts",
      mode = "sum",
      return.seurat = return.seurat,
      normalization.method = normalization.method,
      scale.factor = scale.factor,
      margin = margin
    ))
  }
  Seurat::AggregateExpression(
    object = object,
    assays = assays,
    features = features,
    return.seurat = return.seurat,
    group.by = group.by,
    add.ident = add.ident,
    normalization.method = normalization.method,
    scale.factor = scale.factor,
    margin = margin,
    verbose = verbose,
    ...
  )
}

#' Average expression by cell group
#'
#' Seurat already performs this operation as sparse matrix multiplication.
#' scop preserves its complete parameter and object contract, and streams
#' `DiskMatrix`-backed assays directly via [thismatrix::disk_group_stats()].
#'
#' @inheritParams Seurat::AverageExpression
#' @param ... Arguments passed to other functions.
#' @return A named list of averaged matrices or a Seurat object.
#' @export
AverageExpression <- function(
  object,
  assays = NULL,
  features = NULL,
  return.seurat = FALSE,
  group.by = "ident",
  add.ident = NULL,
  layer = "data",
  slot = lifecycle::deprecated(),
  verbose = TRUE,
  ...
) {
  layer_use <- if (lifecycle::is_present(slot)) slot else layer
  assays_check <- assays %||% SeuratObject::Assays(object)
  has_disk <- inherits(object, "Seurat") &&
    any(vapply(
      assays_check,
      function(ay) disk_assay_has_disk(object, assay = ay, layers = layer_use),
      logical(1L)
    ))
  if (has_disk && length(list(...)) == 0L) {
    return(disk_pseudobulk_matrix(
      object = object,
      assays = assays,
      features = features,
      group.by = group.by,
      add.ident = add.ident,
      layer = layer_use,
      mode = "mean",
      return.seurat = return.seurat
    ))
  }
  args <- list(
    object = object,
    assays = assays,
    features = features,
    return.seurat = return.seurat,
    group.by = group.by,
    add.ident = add.ident,
    layer = layer,
    verbose = verbose,
    ...
  )
  if (lifecycle::is_present(slot)) {
    args$slot <- slot
  }
  do.call(Seurat::AverageExpression, args)
}
