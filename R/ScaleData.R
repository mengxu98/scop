sct_regress_out <- function(mat, latent.df) {
  renamed <- latent.df
  names(renamed) <- paste0("v", seq_len(ncol(latent.df)))
  design <- stats::model.matrix(
    stats::as.formula(paste("~", paste(names(renamed), collapse = " + "))),
    data = renamed
  )
  xtx <- crossprod(design)
  xty <- t(mat %*% design)
  beta <- tryCatch(
    if (rcond(xtx) < 1e-8) NULL else solve(xtx, xty),
    error = function(e) NULL
  )
  if (is.null(beta) || any(!is.finite(beta))) {
    fit <- stats::lm.fit(design, t(mat))
    resid <- t(fit$residuals)
  } else {
    resid <- mat - t(beta) %*% t(design)
  }
  dimnames(resid) <- dimnames(mat)
  resid
}

sct_fastrowscale <- function(mat_dense, do.scale, do.center, scale.max) {
  cm <- if (isTRUE(do.center)) {
    rowMeans(mat_dense)
  } else {
    rep(0, nrow(mat_dense))
  }
  mat_dense <- mat_dense - cm
  if (isTRUE(do.scale)) {
    n <- ncol(mat_dense)
    rv <- sqrt(pmax(rowSums(mat_dense^2) / pmax(n - 1, 1), 0))
    rv[rv == 0] <- 1
    mat_dense <- mat_dense / rv
    if (!is.na(scale.max)) {
      mat_dense[mat_dense > scale.max] <- scale.max
      mat_dense[mat_dense < -scale.max] <- -scale.max
    }
  }
  mat_dense
}

sct_scale_general <- function(
  mat,
  latent_df,
  split_levels,
  do.scale,
  do.center,
  scale.max,
  use.umi = FALSE
) {
  cells <- colnames(mat)
  groups <- if (is.null(split_levels)) {
    list(all = cells)
  } else {
    lapply(levels(droplevels(split_levels)), function(lvl) {
      cells[as.character(split_levels) == lvl]
    })
  }
  blocks <- lapply(groups, function(gcells) {
    sub <- mat[, gcells, drop = FALSE]
    y <- methods::as(sub, "matrix")
    storage.mode(y) <- "double"
    if (!is.null(latent_df)) {
      y <- sct_regress_out(y, latent_df[gcells, , drop = FALSE])
      if (isTRUE(use.umi)) {
        y <- log1p(y - fast_row_mins(y))
      }
    }
    sct_fastrowscale(y, do.scale, do.center, scale.max)
  })
  out <- do.call(cbind, blocks)[, cells, drop = FALSE]
  out
}

#' @export
ScaleData.Seurat <- function(
  object,
  features = NULL,
  assay = NULL,
  vars.to.regress = NULL,
  latent.data = NULL,
  split.by = NULL,
  model.use = "linear",
  use.umi = FALSE,
  do.scale = TRUE,
  do.center = TRUE,
  scale.max = 10,
  block.size = 1000,
  min.cells.to.block = 3000,
  verbose = TRUE,
  ...
) {
  dots <- list(...)
  n_threads <- dots$cores
  dots$cores <- NULL
  if (
    !identical(model.use, "linear") ||
      !all(vapply(
        list(use.umi, do.scale, do.center),
        function(x) is.logical(x) && length(x) == 1L && !is.na(x),
        logical(1)
      ))
  ) {
    return(invoke_fun(
      "ScaleData.Seurat",
      c(
        list(
          object = object,
          features = features,
          assay = assay,
          vars.to.regress = vars.to.regress,
          split.by = split.by,
          model.use = model.use,
          use.umi = use.umi,
          do.scale = do.scale,
          do.center = do.center,
          scale.max = scale.max,
          block.size = block.size,
          min.cells.to.block = min.cells.to.block,
          verbose = verbose
        ),
        dots
      ),
      .env = asNamespace("Seurat")
    ))
  }
  assay_name <- if (is.null(assay)) {
    SeuratObject::DefaultAssay(object)
  } else {
    assay[1L]
  }
  if (
    disk_assay_has_disk(object, assay_name, "data") &&
      length(SeuratObject::Layers(object[[assay_name]], search = "data")) > 1L
  ) {
    object <- disk_join_seurat_layers(object, assay_name)
  }
  assay_obj <- methods::slot(object, "assays")[[assay_name]]
  assay_layers <- if (inherits(assay_obj, "StdAssay")) {
    methods::slot(assay_obj, "layers")
  } else {
    list()
  }
  delegate_layers <- any(
    !vapply(
      assay_layers,
      inherits,
      logical(1),
      what = c("matrix", "sparseMatrix")
    )
  )
  standard <- is.null(vars.to.regress) &&
    is.null(split.by) &&
    !use.umi &&
    do.scale &&
    do.center
  if (
    delegate_layers &&
      inherits(assay_obj, "Assay5") &&
      is.null(split.by) &&
      !use.umi &&
      !length(dots)
  ) {
    layers <- grep("^data([.]|$)", names(assay_layers), value = TRUE)
    if (length(layers) == 1L && is_disk_matrix(assay_layers[[layers]])) {
      delegate_layers <- FALSE
      features <- features %||% SeuratObject::VariableFeatures(assay_obj)
      if (!length(features)) {
        stop(
          "Select features before scaling a DiskMatrix in memory or use streaming RunPCA.",
          call. = FALSE
        )
      }
    }
  }
  if (delegate_layers || length(dots) > 0L || inherits(assay_obj, "SCTAssay")) {
    return(invoke_fun(
      "ScaleData.Seurat",
      c(
        list(
          object = object,
          features = features,
          assay = assay_name,
          vars.to.regress = vars.to.regress,
          split.by = split.by,
          model.use = model.use,
          use.umi = use.umi,
          do.scale = do.scale,
          do.center = do.center,
          scale.max = scale.max,
          block.size = block.size,
          min.cells.to.block = min.cells.to.block,
          verbose = verbose
        ),
        dots
      ),
      .env = asNamespace("Seurat")
    ))
  }
  features <- if (is.null(features)) {
    SeuratObject::VariableFeatures(object)
  } else {
    features
  }
  if (length(features) == 0L) {
    features <- rownames(assay_obj)
  }
  all_genes <- rownames(assay_obj)
  if (identical(features, all_genes)) {
    idx <- seq_along(all_genes) - 1L
  } else {
    m <- match(features, all_genes)
    m <- sort(unique(m[!is.na(m)]))
    features <- all_genes[m]
    idx <- m - 1L
  }

  want_counts <- isTRUE(use.umi)
  if (inherits(assay_obj, "Assay") && !inherits(assay_obj, "StdAssay")) {
    src_layer <- if (want_counts) "counts" else "data"
    data_mat <- tryCatch(
      SeuratObject::GetAssayData(assay_obj, layer = src_layer),
      error = function(e) methods::slot(assay_obj, src_layer)
    )
    if (!inherits(data_mat, "dgCMatrix")) {
      data_mat <- tryCatch(
        methods::as(data_mat, "dgCMatrix"),
        error = function(e) NULL
      )
      if (is.null(data_mat)) {
        log_message(
          "ScaleData.Seurat requires the {src_layer} layer convertible to dgCMatrix.",
          message_type = "error"
        )
      }
    }
    cell_names <- colnames(data_mat)
  } else {
    if (!inherits(assay_obj, "Assay5")) {
      log_message(
        "ScaleData.Seurat requires an Assay5 object for the layers path.",
        message_type = "error"
      )
    }
    prefix <- if (want_counts) "counts" else "data"
    if (length(SeuratObject::Layers(assay_obj, search = prefix)) == 0L) {
      log_message(
        "ScaleData.Seurat requires an Assay5 object with a {prefix} layer.",
        message_type = "error"
      )
    }
    src_layers <- SeuratObject::Layers(assay_obj, search = prefix)
    src_layers <- src_layers[grepl(paste0("^", prefix, "(\\.|$)"), src_layers)]
    if (length(src_layers) == 0L) {
      log_message(
        "ScaleData.Seurat requires an Assay5 object with a {prefix} layer.",
        message_type = "error"
      )
    }
    assay_cells <- colnames(assay_obj)
    can_direct <- FALSE
    if (length(src_layers) == 1L && standard) {
      raw_layer <- methods::slot(assay_obj, "layers")[[src_layers[[1L]]]]
      fm_col <- methods::slot(assay_obj, "features")[, src_layers[[1L]]]
      cm_col <- methods::slot(assay_obj, "cells")[, src_layers[[1L]]]
      can_direct <- inherits(raw_layer, "dgCMatrix") &&
        is.logical(fm_col) &&
        is.logical(cm_col) &&
        length(fm_col) == length(all_genes) &&
        length(cm_col) == length(assay_cells) &&
        all(fm_col) &&
        all(cm_col) &&
        nrow(raw_layer) == length(all_genes) &&
        ncol(raw_layer) == length(assay_cells) &&
        (is.null(rownames(raw_layer)) ||
          identical(rownames(raw_layer), all_genes)) &&
        (is.null(colnames(raw_layer)) ||
          identical(colnames(raw_layer), assay_cells))
    }
    if (can_direct) {
      data_mat <- raw_layer
      cell_names <- assay_cells
    } else {
      data_mats <- lapply(src_layers, function(src_layer) {
        SeuratObject::LayerData(
          assay_obj,
          layer = src_layer,
          features = features
        )
      })
      data_mat <- if (length(data_mats) == 1L) {
        data_mats[[1L]]
      } else {
        SeuratObject::StitchMatrix(
          x = data_mats[[1L]],
          y = data_mats[-1L],
          rowmap = methods::slot(assay_obj, "features")[
            features,
            src_layers,
            drop = FALSE
          ],
          colmap = methods::slot(assay_obj, "cells")[,
            src_layers,
            drop = FALSE
          ]
        )
      }
      if (
        !identical(rownames(data_mat), features) ||
          !identical(colnames(data_mat), assay_cells)
      ) {
        cells_use <- assay_cells[assay_cells %in% colnames(data_mat)]
        data_mat <- data_mat[features, cells_use, drop = FALSE]
      }
      cell_names <- colnames(data_mat)
      idx <- seq_along(features) - 1L
    }
  }

  sct_latent_df <- NULL
  regress_vars <- vars.to.regress
  if (length(regress_vars) > 0L) {
    meta <- methods::slot(object, "meta.data")
    found_meta <- intersect(regress_vars, colnames(meta))
    cell_order <- colnames(data_mat)
    sct_latent_df <- if (length(found_meta)) {
      meta[match(cell_order, rownames(meta)), found_meta, drop = FALSE]
    } else {
      data.frame(row.names = cell_order)
    }
    feature_vars <- setdiff(vars.to.regress, colnames(sct_latent_df))
    feature_vars <- intersect(feature_vars, rownames(assay_obj))
    if (length(feature_vars) > 0L) {
      covariates <- if (is_disk_matrix(data_mat)) {
        GetAssayData5(
          object,
          assay = assay_name,
          layer = "data",
          features = feature_vars
        )
      } else {
        data_mat
      }
      expr_rows <- as.matrix(covariates[
        match(feature_vars, rownames(covariates)),
        cell_order,
        drop = FALSE
      ])
      df_feature <- as.data.frame(t(expr_rows))
      sct_latent_df <- cbind(sct_latent_df, df_feature)
    }
    if (!is.null(latent.data)) {
      extra <- as.data.frame(latent.data)
      missing_cells <- setdiff(cell_order, rownames(extra))
      if (length(missing_cells) > 0L) {
        log_message(
          "{.val {missing_cells}} are missing rows in {.val latent.data}.",
          message_type = "error"
        )
      }
      extra <- extra[cell_order, , drop = FALSE]
      extra <- extra[,
        !colnames(extra) %in% colnames(sct_latent_df),
        drop = FALSE
      ]
      if (ncol(extra) > 0L) {
        sct_latent_df <- cbind(sct_latent_df, extra)
      }
    }
    missing_vars <- setdiff(regress_vars, colnames(sct_latent_df))
    if (
      length(missing_vars) == length(regress_vars) &&
        length(regress_vars) > 0L
    ) {
      log_message(
        "None of the requested variables to regress are present in the object.",
        message_type = "error"
      )
    }
    if (length(missing_vars) > 0L) {
      log_message(
        "Requested variables to regress not in object: {missing_vars}.",
        message_type = "warning",
        verbose = verbose
      )
    }
    if (any(!stats::complete.cases(sct_latent_df))) {
      log_message(
        "Regression variables contain missing values; ScaleData requires complete cases.",
        message_type = "error"
      )
    }
  }

  disk_regression <- is_disk_matrix(data_mat) &&
    (!is.null(sct_latent_df) || !do.scale || !do.center)
  if (is_disk_matrix(data_mat) && !disk_regression) {
    data_mat <- disk_ensure_dgc(data_mat, features = idx + 1L)
    idx <- seq_along(idx) - 1L
  }
  fast_path <-
    is.null(sct_latent_df) &&
    is.null(split.by) &&
    isFALSE(use.umi) &&
    isTRUE(do.scale) &&
    isTRUE(do.center)
  is_direct_fast <- exists("can_direct", inherits = FALSE) &&
    isTRUE(can_direct) &&
    isTRUE(fast_path)
  if (fast_path) {
    result <- scale_sparse_full(
      data_mat,
      idx,
      scale.max,
      normalize_thread_count(n_threads)
    )
    if (!is_direct_fast) {
      dimnames(result) <- list(features, cell_names)
    }
  } else if (disk_regression) {
    step <- max(1L, min(as.integer(block.size), floor(2^22 / ncol(data_mat))))
    result <- matrix(
      0,
      length(idx),
      ncol(data_mat),
      dimnames = list(features, cell_names)
    )
    for (start in seq.int(1L, length(idx), by = step)) {
      rows <- seq.int(start, min(length(idx), start + step - 1L))
      sub <- disk_ensure_dgc(data_mat, features = idx[rows] + 1L)
      result[rows, ] <- sct_scale_general(
        sub,
        sct_latent_df,
        NULL,
        do.scale,
        do.center,
        scale.max
      )
    }
  } else {
    sub <- data_mat[idx + 1L, , drop = FALSE]
    split_levels <- if (!is.null(split.by)) {
      meta <- methods::slot(object, "meta.data")
      factor(meta[match(cell_names, rownames(meta)), split.by[1]])
    } else {
      NULL
    }
    general <- sct_scale_general(
      sub,
      sct_latent_df,
      split_levels,
      do.scale,
      do.center,
      scale.max,
      use.umi = want_counts
    )
    dimnames(general) <- list(features, cell_names)
    result <- general
  }

  if (inherits(assay_obj, "Assay") && !inherits(assay_obj, "StdAssay")) {
    methods::slot(assay_obj, "scale.data") <- result
    methods::slot(object, "assays")[[assay_name]] <- assay_obj
    assay <- assay_name
    return(SeuratObject::LogSeuratCommand(object))
  }
  if (is_direct_fast) {
    layers_out <- methods::slot(assay_obj, "layers")
    layers_out[["scale.data"]] <- result
    methods::slot(assay_obj, "layers") <- layers_out

    cm_out <- methods::slot(assay_obj, "cells")
    cm_mat <- methods::slot(cm_out, ".Data")
    src_col <- src_layers[[1L]]
    if (!"scale.data" %in% colnames(cm_mat)) {
      added_cm <- cm_mat[, src_col, drop = FALSE]
      colnames(added_cm) <- "scale.data"
      methods::slot(cm_out, ".Data") <- cbind(cm_mat, added_cm)
    } else {
      cm_mat[, "scale.data"] <- cm_mat[, src_col]
      methods::slot(cm_out, ".Data") <- cm_mat
    }
    methods::slot(assay_obj, "cells") <- cm_out

    fm_out <- methods::slot(assay_obj, "features")
    fm_mat <- methods::slot(fm_out, ".Data")
    f_vec <- rep(FALSE, length(all_genes))
    f_vec[idx + 1L] <- TRUE
    if (!"scale.data" %in% colnames(fm_mat)) {
      added_fm <- matrix(
        f_vec,
        ncol = 1L,
        dimnames = list(rownames(fm_mat), "scale.data")
      )
      methods::slot(fm_out, ".Data") <- cbind(fm_mat, added_fm)
    } else {
      fm_mat[, "scale.data"] <- f_vec
      methods::slot(fm_out, ".Data") <- fm_mat
    }
    methods::slot(assay_obj, "features") <- fm_out
  } else {
    SeuratObject::LayerData(assay_obj, layer = "scale.data") <- result
  }
  methods::slot(object, "assays")[[assay_name]] <- assay_obj
  assay <- assay_name
  SeuratObject::LogSeuratCommand(object)
}

#' Scale expression data
#'
#' @param object Object containing expression data.
#' @param ... Arguments passed to other functions.
#' @return The input object with scaled data. Scaling a DiskMatrix data layer creates an in-memory result and requires selected or variable features. Linear regression on disk data reads selected rows in blocks and stores the final scaled values in memory.
#' @export
ScaleData <- function(object, ...) {
  UseMethod("ScaleData")
}

#' @export
ScaleData.default <- function(
  object,
  features = NULL,
  vars.to.regress = NULL,
  latent.data = NULL,
  split.by = NULL,
  model.use = "linear",
  use.umi = FALSE,
  do.scale = TRUE,
  do.center = TRUE,
  scale.max = 10,
  block.size = 1000,
  min.cells.to.block = 3000,
  verbose = TRUE,
  ...
) {
  dots <- list(...)
  n_threads <- dots$cores
  dots$cores <- NULL
  fallback <- function() {
    do.call(
      utils::getFromNamespace("ScaleData.default", "Seurat"),
      c(
        list(
          object = object,
          features = features,
          vars.to.regress = vars.to.regress,
          latent.data = latent.data,
          split.by = split.by,
          model.use = model.use,
          use.umi = use.umi,
          do.scale = do.scale,
          do.center = do.center,
          scale.max = scale.max,
          block.size = block.size,
          min.cells.to.block = min.cells.to.block,
          verbose = verbose
        ),
        dots
      )
    )
  }
  disk <- is_disk_matrix(object) &&
    is.null(vars.to.regress) &&
    is.null(split.by) &&
    isFALSE(use.umi) &&
    isTRUE(do.scale) &&
    isTRUE(do.center)
  if (
    (!disk && !inherits(object, "dgCMatrix")) ||
      !identical(model.use, "linear") ||
      !all(vapply(
        list(use.umi, do.scale, do.center),
        function(x) is.logical(x) && length(x) == 1L && !is.na(x),
        logical(1)
      )) ||
      length(dots) > 0L
  ) {
    return(fallback())
  }
  features <- features %||% rownames(object)
  features <- intersect(features, rownames(object))
  data <- if (disk) {
    disk_ensure_dgc(object, features = features)
  } else {
    object[features, , drop = FALSE]
  }
  latent <- NULL
  if (!is.null(vars.to.regress)) {
    latent <- if (is.null(latent.data)) {
      data.frame(row.names = colnames(data))
    } else {
      as.data.frame(latent.data)[colnames(data), , drop = FALSE]
    }
    feature_vars <- intersect(vars.to.regress, rownames(data))
    if (length(feature_vars)) {
      latent <- cbind(
        latent,
        as.data.frame(t(data[feature_vars, , drop = FALSE]))
      )
    }
    present <- intersect(vars.to.regress, colnames(latent))
    if (!length(present)) {
      return(fallback())
    }
    latent <- latent[, present, drop = FALSE]
    if (any(!stats::complete.cases(latent))) {
      return(fallback())
    }
  }
  split_levels <- if (is.null(split.by)) NULL else factor(split.by)
  if (!is.null(split_levels) && length(split_levels) != ncol(data)) {
    return(fallback())
  }
  if (
    is.null(latent) &&
      is.null(split_levels) &&
      isTRUE(do.scale) &&
      isTRUE(do.center)
  ) {
    out <- scale_sparse_full(
      data,
      seq_len(nrow(data)) - 1L,
      scale.max,
      normalize_thread_count(n_threads)
    )
    dimnames(out) <- dimnames(data)
    return(out)
  }
  out <- sct_scale_general(
    data,
    latent,
    split_levels,
    do.scale,
    do.center,
    scale.max,
    use.umi = use.umi
  )
  out[is.na(out)] <- 0
  dimnames(out) <- dimnames(data)
  out
}
