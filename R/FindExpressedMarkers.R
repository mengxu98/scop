#' @title Find Expressed Markers
#'
#' @inheritParams FeatureDimPlot
#' @inheritParams RunStandardWorkflow
#' @inheritParams Seurat::FindMarkers
#' @param min.expression Expression values at or below this cutoff are excluded from expressed means and tied at zero in sparse Wilcoxon tests. DiskMatrix input requires a nonnegative cutoff, the default mean and an unscaled layer. For lazy LogNormalize views of uint32 counts, two-group Wilcoxon tests use temporary ordered count blocks. Joint MAST and DESeq2 tests require an in-memory input.
#'
#' @seealso
#' [RunDEtest]
#'
#' @export
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' markers <- FindExpressedMarkers(
#'   pancreas_sub,
#'   cells.1 = SeuratObject::WhichCells(
#'     pancreas_sub,
#'     expression = Phase == "G2M"
#'   )
#' )
#' head(markers)
#'
#' FeatureStatPlot(
#'   pancreas_sub,
#'   rownames(markers)[1],
#'   group.by = "Phase",
#'   add_point = TRUE
#' )
FindExpressedMarkers <- function(
  object,
  ident.1 = NULL,
  ident.2 = NULL,
  cells.1 = NULL,
  cells.2 = NULL,
  features = NULL,
  assay = NULL,
  layer = "data",
  min.expression = 0,
  test.use = "wilcox",
  logfc.threshold = 0.25,
  base = 2,
  pseudocount.use = 1,
  mean.fxn = NULL,
  fc.name = NULL,
  min.pct = 0.1,
  min.diff.pct = -Inf,
  max.cells.per.ident = Inf,
  latent.vars = NULL,
  only.pos = FALSE,
  min.cells.group = 3,
  min.cells.feature = 3,
  norm.method = "LogNormalize",
  seed = 11,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% DefaultAssay(object)

  if (!is.null(cells.1)) {
    if (is.null(cells.2)) {
      cells.2 <- setdiff(colnames(object), cells.1)
    }
  } else {
    cells.1 <- SeuratObject::WhichCells(
      object = object,
      idents = ident.1
    )
    cells.2 <- SeuratObject::WhichCells(
      object = object,
      idents = ident.2
    )
  }

  if (!is.null(latent.vars)) {
    latent.vars <- SeuratObject::FetchData(
      object = object,
      vars = latent.vars,
      cells = c(cells.1, cells.2)
    )
  }

  data.use <- GetAssayData5(
    object = object,
    assay = assay,
    layer = layer
  )

  pseudocount.use <- pseudocount.use %||% 1
  data_layer <- ifelse(
    test = test.use %in% c("negbinom", "poisson", "DESeq2"),
    yes = "counts",
    no = layer
  )

  detected <- disk_nonzero_mask(data.use)
  if (is.null(detected)) {
    detected <- disk_row_sums(data.use) > 0
  }
  features_detected <- rownames(data.use)[detected]
  n_features_total <- length(features_detected)
  if (identical(data_layer, "scale.data")) {
    GetAssayData5(object = object, layer = "counts", assay = assay)
  }

  features <- intersect(features %||% features_detected, features_detected)
  layer <- data_layer

  log1pdata.mean.fxn <- function(x) {
    return(log(
      x = rowMeans(x = expm1(x), na.rm = TRUE) + pseudocount.use,
      base = base
    ))
  }
  scaledata.mean.fxn <- function(x) {
    return(rowMeans(x, na.rm = TRUE))
  }
  counts.mean.fxn <- function(x) {
    return(
      log(
        x = rowMeans(x = x, na.rm = TRUE) + pseudocount.use,
        base = base
      )
    )
  }
  if (!is.null(norm.method)) {
    if (norm.method != "LogNormalize") {
      new.mean.fxn <- counts.mean.fxn
    } else {
      new.mean.fxn <- switch(
        EXPR = layer,
        "data" = log1pdata.mean.fxn,
        "scale.data" = scaledata.mean.fxn,
        "counts" = counts.mean.fxn,
        counts.mean.fxn
      )
    }
  } else {
    new.mean.fxn <- switch(
      EXPR = layer,
      "data" = log1pdata.mean.fxn,
      "scale.data" = scaledata.mean.fxn,
      "counts" = counts.mean.fxn,
      log1pdata.mean.fxn
    )
  }
  mean_fxn_custom <- !is.null(mean.fxn)
  mean.fxn <- mean.fxn %||% new.mean.fxn
  base.text <- ifelse(
    test = base == exp(1),
    yes = "",
    no = base
  )
  fc.name <- fc.name %||%
    ifelse(
      test = layer == "scale.data",
      yes = "avg_diff",
      no = paste0("avg_log", base.text, "FC")
    )
  use_sparse_fc <- (inherits(data.use, "sparseMatrix") ||
    is_disk_matrix(data.use)) &&
    !isTRUE(mean_fxn_custom) &&
    !identical(layer, "scale.data") &&
    isTRUE(min.expression >= 0)
  if (is_disk_matrix(data.use) && !use_sparse_fc) {
    stop(
      "DiskMatrix requires the default mean, a non-scaled layer and non-negative min.expression."
    )
  }
  count_stats <- NULL
  disk_kernel <- NULL
  if (is_disk_matrix(data.use) && test.use == "wilcox") {
    disk_kernel <- get0(
      "disk_wilcox_values",
      asNamespace("thismatrix"),
      inherits = FALSE
    )
    if (
      !is.function(disk_kernel) ||
        !"min_expression" %in% names(formals(disk_kernel))
    ) {
      disk_kernel <- NULL
    }
  }
  disk_test <- function(rows) {
    disk_kernel(
      data.use[, c(cells.1, cells.2), drop = FALSE],
      groups = factor(
        rep.int(1:2, c(length(cells.1), length(cells.2))),
        levels = 1:2
      ),
      features = rows,
      reference = 0L,
      min_expression = min.expression,
      cores = list(...)[["cores"]]
    )
  }
  if (
    !is.null(disk_kernel) &&
      identical(data.use@dtype, "uint32") &&
      max.cells.per.ident >= max(length(cells.1), length(cells.2)) &&
      length(features) &&
      length(cells.1) &&
      length(cells.2)
  ) {
    full_p <- NULL
    if (
      identical(layer, "counts") &&
        identical(data.use@transform, "none") &&
        is.function(get0(
          "disk_count_distribution",
          asNamespace("thismatrix"),
          inherits = FALSE
        ))
    ) {
      full_p <- disk_test(features)
    } else if (
      identical(layer, "data") &&
        identical(data.use@transform, "log1p_norm") &&
        (is.null(norm.method) || identical(norm.method, "LogNormalize"))
    ) {
      ordered <- get0(
        "disk_ordered_wilcox",
        asNamespace("thismatrix"),
        inherits = FALSE
      )
      if (is.function(ordered)) {
        full_p <- ordered(
          data.use[features, c(cells.1, cells.2), drop = FALSE],
          rep.int(0:1, c(length(cells.1), length(cells.2))),
          min.expression,
          list(...)[["cores"]]
        )
      }
    }
    count_stats <- attr(full_p, "count_stats", exact = TRUE)
  }
  if (!is.null(count_stats)) {
    expressed <- count_stats[, 3:4, drop = FALSE]
    means <- log(
      count_stats[, 1:2, drop = FALSE] / expressed + pseudocount.use,
      base = base
    )
    fc.results <- data.frame(
      difference = means[, 1L] - means[, 2L],
      pct.1 = round(expressed[, 1L] / length(cells.1), 3),
      pct.2 = round(expressed[, 2L] / length(cells.2), 3),
      row.names = features
    )
    colnames(fc.results)[1L] <- fc.name
  } else if (isTRUE(use_sparse_fc)) {
    fc.results <- find_expressed_markers_sparse_fc(
      object = data.use,
      cells.1 = cells.1,
      cells.2 = cells.2,
      features = features,
      layer = layer,
      norm.method = norm.method,
      min.expression = min.expression,
      pseudocount.use = pseudocount.use,
      base = base,
      fc.name = fc.name
    )
  } else {
    data.use <- as_matrix(data.use[features_detected, , drop = FALSE])
    data.use[data.use <= min.expression] <- NA
    fc.results <- FoldChange.default(
      object = data.use,
      cells.1 = cells.1,
      cells.2 = cells.2,
      features = features,
      mean.fxn = mean.fxn,
      fc.name = fc.name
    )
  }

  ValidateCellGroups <- get_namespace_fun("Seurat", "ValidateCellGroups")
  ValidateCellGroups(
    object = data.use,
    cells.1 = cells.1,
    cells.2 = cells.2,
    min.cells.group = min.cells.group
  )

  if (test.use %in% "DESeq2") {
    min.diff.pct <- -Inf
    logfc.threshold <- 0
  }
  alpha.min <- pmax(fc.results$pct.1, fc.results$pct.2)
  names(x = alpha.min) <- rownames(x = fc.results)
  features <- names(x = which(x = alpha.min >= min.pct))
  if (length(features) == 0) {
    log_message(
      "No features pass min.pct threshold; returning empty data.frame",
      message_type = "warning"
    )
    return(fc.results[features, ])
  }
  alpha.diff <- alpha.min - pmin(fc.results$pct.1, fc.results$pct.2)
  features <- names(
    x = which(x = alpha.min >= min.pct & alpha.diff >= min.diff.pct)
  )
  if (length(features) == 0) {
    log_message(
      "No features pass min.diff.pct threshold; returning empty data.frame",
      message_type = "warning"
    )
    return(fc.results[features, ])
  }
  if (layer != "scale.data") {
    total.diff <- fc.results[, 1]
    names(total.diff) <- rownames(fc.results)
    features.diff <- if (only.pos) {
      names(x = which(x = total.diff >= logfc.threshold))
    } else {
      names(x = which(x = abs(x = total.diff) >= logfc.threshold))
    }
    features <- intersect(x = features, y = features.diff)
    if (length(features) == 0) {
      log_message(
        "No features pass logfc.threshold threshold; returning empty data.frame",
        message_type = "warning"
      )
      return(fc.results[features, ])
    }
  }
  if (max.cells.per.ident < Inf) {
    set.seed(seed)
    if (length(cells.1) > max.cells.per.ident) {
      cells.1 <- sample(x = cells.1, size = max.cells.per.ident)
    }
    if (length(cells.2) > max.cells.per.ident) {
      cells.2 <- sample(x = cells.2, size = max.cells.per.ident)
    }
    if (!is.null(latent.vars)) {
      latent.vars <- latent.vars[c(cells.1, cells.2), , drop = FALSE]
    }
  }

  run_test <- function(mat, rows) {
    PerformDE(
      object = mat,
      cells.1 = cells.1,
      cells.2 = cells.2,
      features = rows,
      test.use = test.use,
      verbose = verbose,
      min.cells.feature = min.cells.feature,
      latent.vars = latent.vars,
      min.expression = min.expression,
      ...
    )
  }
  if (!is_disk_matrix(data.use)) {
    de.results <- run_test(data.use, features)
  } else {
    cells <- c(cells.1, cells.2)
    if (!is.null(disk_kernel)) {
      p <- if (!is.null(count_stats)) {
        full_p[features, 1L]
      } else {
        disk_test(features)[, 1L]
      }
      tiny <- which(p < 0)
      p[tiny] <- exp(p[tiny])
      de.results <- data.frame(p_val = p, row.names = features)
    } else {
      if (test.use %in% c("MAST", "DESeq2")) {
        stop(
          "This joint test requires an explicitly materialized expression matrix."
        )
      }
      size <- max(1L, 8000000L %/% length(cells))
      batches <- split(features, (seq_along(features) - 1L) %/% size)
      de.results <- do.call(
        rbind,
        lapply(unname(batches), function(rows) {
          run_test(
            disk_ensure_dgc(data.use, features = rows, cells = cells),
            rows
          )
        })
      )
    }
  }
  de.results <- cbind(
    de.results,
    fc.results[rownames(x = de.results), , drop = FALSE]
  )
  if (only.pos) {
    de.results <- de.results[de.results[, 2] > 0, , drop = FALSE]
  }
  if (test.use %in% "roc") {
    de.results <- de.results[order(-de.results$power, -de.results[, 1]), ]
  } else {
    de.results <- de.results[order(de.results$p_val, -de.results[, 1]), ]
    de.results$p_val_adj <- stats::p.adjust(
      p = de.results$p_val,
      method = "bonferroni",
      n = n_features_total
    )
  }

  return(de.results)
}

find_expressed_markers_sparse_fc <- function(
  object,
  cells.1,
  cells.2,
  features,
  layer,
  norm.method,
  min.expression,
  pseudocount.use,
  base,
  fc.name
) {
  if (
    is_disk_matrix(object) &&
      length(features) &&
      length(cells.1) &&
      length(cells.2) &&
      (!identical(object@dtype, "uint32") || min.expression > 0)
  ) {
    cells <- c(cells.1, cells.2)
    groups <- factor(rep.int(1:2, c(length(cells.1), length(cells.2))))
    if (is.character(cells)) {
      cells <- match(cells, colnames(object))
    }
    if (anyNA(cells)) {
      stop("Unknown cell in marker comparison.")
    }
    if (
      !is.unsorted(cells[seq_along(cells.1)]) &&
        !is.unsorted(cells[length(cells.1) + seq_along(cells.2)])
    ) {
      index <- order(cells)
      groups <- groups[index]
      cells <- cells[index]
    }
    view <- object[features, cells, drop = FALSE]
    counts <- identical(layer, "counts") ||
      (!is.null(norm.method) && !identical(norm.method, "LogNormalize"))
    inverse <- !counts && identical(layer, "data")
    totals <- disk_grouped_expression(view, groups, min.expression, inverse)
    means <- totals$values / totals$counts
    if (counts || inverse) {
      means <- log(means + pseudocount.use, base = base)
    }
    group1 <- list(
      mean = means[, 1L],
      pct = round(totals$counts[, 1L] / length(cells.1), 3)
    )
    group2 <- list(
      mean = means[, 2L],
      pct = round(totals$counts[, 2L] / length(cells.2), 3)
    )
  } else {
    group1 <- find_expressed_markers_sparse_group_stats(
      object = object,
      features = features,
      cells = cells.1,
      min.expression = min.expression,
      layer = layer,
      norm.method = norm.method,
      pseudocount.use = pseudocount.use,
      base = base
    )
    group2 <- find_expressed_markers_sparse_group_stats(
      object = object,
      features = features,
      cells = cells.2,
      min.expression = min.expression,
      layer = layer,
      norm.method = norm.method,
      pseudocount.use = pseudocount.use,
      base = base
    )
  }
  fc.results <- as.data.frame(
    cbind(
      group1[["mean"]] - group2[["mean"]],
      group1[["pct"]],
      group2[["pct"]]
    )
  )
  rownames(fc.results) <- features
  colnames(fc.results) <- c(fc.name, "pct.1", "pct.2")
  fc.results
}

find_expressed_markers_sparse_group_stats <- function(
  object,
  features,
  cells,
  min.expression,
  layer,
  norm.method,
  pseudocount.use,
  base
) {
  use_counts_mean <- identical(layer, "counts") ||
    (!is.null(norm.method) && !identical(norm.method, "LogNormalize"))
  use_log1p_mean <- !use_counts_mean && identical(layer, "data")
  if (is_disk_matrix(object)) {
    sub_dm <- object[features, cells, drop = FALSE]
    if (min.expression == 0 && identical(object@dtype, "uint32")) {
      gs <- thismatrix::disk_group_stats(
        sub_dm,
        groups = factor(rep("g", length(cells)), levels = "g"),
        compute_expm1 = use_log1p_mean
      )
      detected <- as.numeric(gs$nnz[, 1L])
      sums <- as.numeric(
        if (use_log1p_mean) gs$sum_expm1[, 1L] else gs$sum[, 1L]
      )
    } else {
      gs <- disk_grouped_expression(
        sub_dm,
        factor(rep(1L, ncol(sub_dm))),
        min.expression,
        use_log1p_mean
      )
      detected <- gs$counts[, 1L]
      sums <- gs$values[, 1L]
    }
    pct <- round(detected / length(cells), digits = 3)
    mean_vals <- sums / detected
    mean_vals[detected == 0] <- NaN
    if (use_counts_mean || use_log1p_mean) {
      mean_vals <- log(mean_vals + pseudocount.use, base = base)
    }
    names(mean_vals) <- features
    names(pct) <- features
    return(list(mean = mean_vals, pct = pct))
  }
  mat <- object[features, cells, drop = FALSE]
  mat <- methods::as(mat, "dgCMatrix")
  if (all(is.finite(mat@x))) {
    if (min.expression > 0 || min(mat@x, 0) < 0) {
      mat@x[which(mat@x <= min.expression)] <- 0
    }
    stats <- thisutils::sparse_group_stats(
      mat,
      rep.int(1L, length(cells)),
      1L,
      transform = if (use_log1p_mean) "expm1" else "identity"
    )
    detected <- stats$detected[, 1L]
    sums <- stats$sum[, 1L]
  } else {
    if (min.expression > 0) {
      mat@x[mat@x <= min.expression] <- 0
      mat <- Matrix::drop0(mat)
    }
    detected <- Matrix::rowSums(mat > min.expression)
    if (use_log1p_mean) {
      mat@x <- expm1(mat@x)
    }
    sums <- Matrix::rowSums(mat)
  }
  pct <- round(detected / length(cells), digits = 3)
  mean_vals <- sums / detected
  mean_vals[detected == 0] <- NaN
  if (use_counts_mean || use_log1p_mean) {
    mean_vals <- log(mean_vals + pseudocount.use, base = base)
  }
  names(mean_vals) <- features
  names(pct) <- features
  list(mean = mean_vals, pct = pct)
}

FindConservedMarkers2 <- function(
  object,
  grouping.var,
  ident.1,
  ident.2 = NULL,
  cells.1 = NULL,
  cells.2 = NULL,
  features = NULL,
  test.use = "wilcox",
  logfc.threshold = 0.25,
  base = 2,
  pseudocount.use = 1,
  mean.fxn = NULL,
  min.pct = 0.1,
  min.diff.pct = -Inf,
  max.cells.per.ident = Inf,
  latent.vars = NULL,
  only.pos = FALSE,
  assay = NULL,
  layer = "data",
  min.cells.group = 3,
  min.cells.feature = 3,
  meta.method = c(
    "maximump",
    "minimump",
    "wilkinsonp",
    "meanp",
    "sump",
    "votep"
  ),
  meta_backend = c("cpp", "r"),
  norm.method = "LogNormalize",
  verbose = TRUE,
  find_markers = FindMarkers,
  ...
) {
  meta.method <- match.arg(meta.method)
  meta_backend <- match.arg(meta_backend)
  object.var <- SeuratObject::FetchData(object = object, vars = grouping.var)
  levels.split <- names(x = sort(x = table(object.var[, 1])))
  num.groups <- length(levels.split)
  assay <- assay %||% DefaultAssay(object)

  cells <- list()
  for (i in 1:num.groups) {
    cells[[i]] <- rownames(
      x = object.var[object.var[, 1] == levels.split[i], , drop = FALSE]
    )
  }
  marker.test <- list()
  use_idents <- is.null(cells.1)
  if (use_idents) {
    cells.1 <- SeuratObject::WhichCells(object = object, idents = ident.1)
    if (!is.null(ident.2)) {
      cells.2 <- cells.2 %||%
        SeuratObject::WhichCells(object = object, idents = ident.2)
    } else {
      cells.2 <- setdiff(colnames(object), cells.1)
    }
    object <- SeuratObject::SetIdent(
      object = object,
      cells = colnames(x = object),
      value = paste(
        SeuratObject::Idents(object = object),
        object.var[, 1],
        sep = "_"
      )
    )
    ident.2.save <- ident.2
  }
  for (i in 1:num.groups) {
    level.use <- levels.split[i]
    if (use_idents) {
      ident.use.1 <- paste(ident.1, level.use, sep = "_")
      ident.use.1.exists <- ident.use.1 %in%
        SeuratObject::Idents(object = object)
      if (!all(ident.use.1.exists)) {
        bad.ids <- ident.1[!ident.use.1.exists]
        log_message(
          "Identity: {.val {bad.ids}} not present in group {.val {level.use}}. Skipping {.val {level.use}}",
          message_type = "warning"
        )
        next
      }
      ident.2 <- ident.2.save
      cells.1.use <- SeuratObject::WhichCells(
        object = object,
        idents = ident.use.1
      )
      if (length(cells.1.use) < min.cells.group) {
        log_message(
          "{.val {level.use}} has fewer than {.val {min.cells.group}} cells in Identity: {.val {ident.1}}. Skipping {.val {level.use}}",
          message_type = "warning"
        )
        next
      }
      if (is.null(ident.2)) {
        cells.2.use <- setdiff(
          x = cells[[i]],
          y = cells.1.use
        )
        ident.use.2 <- names(
          x = which(
            x = table(SeuratObject::Idents(object = object)[cells.2.use]) > 0
          )
        )
        ident.2 <- gsub(
          pattern = paste0("_", level.use),
          replacement = "",
          x = ident.use.2
        )
        if (length(ident.use.2) == 0) {
          log_message(
            "Only one identity class present: {.val {ident.1}}",
            message_type = "error"
          )
        }
      } else {
        ident.use.2 <- paste(ident.2, level.use, sep = "_")
        cells.2.use <- SeuratObject::WhichCells(
          object = object,
          idents = ident.use.2
        )
      }
      if (length(cells.2.use) < min.cells.group) {
        log_message(
          "{.val {level.use}} has fewer than {.val {min.cells.group}} cells. Skipping {.val {level.use}}",
          message_type = "warning"
        )
        next
      }

      log_message(
        "Testing group {.val {level.use}}: ({.val {ident.1}}) vs ({.val {ident.2}})",
        verbose = verbose
      )

      ident.use.2.exists <- ident.use.2 %in%
        SeuratObject::Idents(object = object)
      if (!all(ident.use.2.exists)) {
        bad.ids <- ident.2[!ident.use.2.exists]
        log_message(
          "Identity: {.val {bad.ids}} not present in group {.val {level.use}}. Skipping {.val {level.use}}",
          message_type = "warning"
        )
        next
      }
    } else {
      cells.1.use <- intersect(cells[[i]], cells.1)
      if (length(cells.1.use) < min.cells.group) {
        log_message(
          "{.val {level.use}} has fewer than {.val {min.cells.group}} cells. Skipping {.val {level.use}}",
          message_type = "warning"
        )
        next
      }
      if (is.null(cells.2)) {
        cells.2.use <- setdiff(x = cells[[i]], y = cells.1.use)
      } else {
        cells.2.use <- intersect(cells[[i]], cells.2)
      }
      if (length(cells.2.use) < min.cells.group) {
        log_message(
          "{.val {level.use}} has fewer than {.val {min.cells.group}} cells. Skipping {.val {level.use}}",
          message_type = "warning"
        )
        next
      }
      log_message(
        "Testing group {.val {level.use}}: ({.val {cells.1}}) vs ({.val {cells.2}})",
        verbose = verbose
      )
    }
    marker.test[[level.use]] <- find_markers(
      object = object,
      assay = assay,
      layer = layer,
      cells.1 = cells.1.use,
      cells.2 = cells.2.use,
      features = features,
      test.use = test.use,
      logfc.threshold = logfc.threshold,
      min.pct = min.pct,
      min.diff.pct = min.diff.pct,
      max.cells.per.ident = max.cells.per.ident,
      min.cells.group = min.cells.group,
      min.cells.feature = min.cells.feature,
      norm.method = norm.method,
      base = base,
      pseudocount.use = pseudocount.use,
      mean.fxn = mean.fxn,
      latent.vars = latent.vars,
      only.pos = only.pos,
      verbose = verbose,
      ...
    )
  }
  marker.test <- marker.test[!sapply(marker.test, is.null)]
  if (length(marker.test) == 0) {
    log_message(
      "No group was tested",
      message_type = "warning"
    )
    return(NULL)
  }
  genes.conserved <- Reduce(
    f = intersect,
    x = lapply(
      X = marker.test,
      FUN = function(x) {
        return(rownames(x = x))
      }
    )
  )
  markers.conserved <- list()
  for (i in 1:length(marker.test)) {
    markers.conserved[[i]] <- marker.test[[i]][genes.conserved, , drop = FALSE]
    colnames(
      x = markers.conserved[[i]]
    ) <- paste(
      names(x = marker.test)[i],
      colnames(x = markers.conserved[[i]]),
      sep = "_"
    )
  }
  markers.combined <- do.call(cbind, markers.conserved)
  fc <- Seurat::FoldChange(
    Seurat::GetAssay(object, assay),
    layer = layer,
    cells.1 = cells.1,
    cells.2 = cells.2,
    features = genes.conserved,
    norm.method = norm.method,
    base = base,
    pseudocount.use = pseudocount.use,
    mean.fxn = mean.fxn
  )
  markers.combined <- cbind(
    markers.combined,
    fc[genes.conserved, , drop = FALSE]
  )
  logFC.codes <- colnames(
    x = markers.combined
  )[grepl(pattern = "*avg_log.*FC$", x = colnames(x = markers.combined))]
  markers.combined <- markers.combined[
    find_conserved_marker_sign_keep(
      markers.combined[, logFC.codes, drop = FALSE],
      only.pos = only.pos
    ),
    ,
    drop = FALSE
  ]
  pval.codes <- colnames(
    x = markers.combined
  )[grepl(pattern = "*_p_val$", x = colnames(x = markers.combined))]
  if (length(pval.codes) > 1) {
    markers.combined[["max_pval"]] <- find_conserved_marker_max_pval(
      markers.combined[, pval.codes, drop = FALSE]
    )
    combined.pval <- data.frame(
      cp = find_conserved_marker_combine_pval(
        markers.combined[, pval.codes, drop = FALSE],
        method = meta.method,
        backend = meta_backend
      )
    )
    meta.method.name <- meta.method
    colnames(x = combined.pval) <- paste0(meta.method.name, "_p_val")
    markers.combined <- cbind(markers.combined, combined.pval)
    markers.combined[, "p_val"] <- markers.combined[, paste0(
      meta.method.name,
      "_p_val"
    )]
    markers.combined <- markers.combined[
      order(markers.combined[, paste0(meta.method.name, "_p_val")]),
      ,
      drop = FALSE
    ]
  } else {
    markers.combined[, "max_pval"] <- markers.combined[,
      "p_val"
    ] <- markers.combined[, pval.codes]
    log_message(
      "Only a single group was tested",
      message_type = "warning"
    )
  }
  return(markers.combined)
}

find_conserved_marker_sign_keep <- function(logfc, only.pos = FALSE) {
  row_all <- function(x) {
    has_false <- rowSums(!x, na.rm = TRUE) > 0L
    out <- !has_false
    out[!has_false & rowSums(is.na(x)) > 0L] <- NA
    out
  }
  positive_all <- row_all(logfc > 0)
  if (isTRUE(only.pos)) {
    return(positive_all)
  }
  negative_all <- row_all(logfc < 0)
  negative_all | positive_all
}

find_conserved_marker_max_pval <- function(pvalues) {
  check_r("matrixStats", verbose = FALSE)
  out <- matrixStats::rowMaxs(as.matrix(pvalues))
  names(out) <- rownames(pvalues)
  out
}

find_conserved_marker_combine_pval <- function(
  pvalues,
  method = c(
    "maximump",
    "minimump",
    "wilkinsonp",
    "meanp",
    "sump",
    "votep"
  ),
  backend = c("cpp", "r")
) {
  method <- match.arg(method)
  backend <- match.arg(backend)
  pvalues <- as.matrix(pvalues)
  out <- if (identical(backend, "cpp")) {
    combine_conserved_pvalues_cpp(pvalues, method)
  } else if (identical(method, "sump")) {
    apply(pvalues, 1L, conserved_marker_sump_r)
  } else {
    apply(pvalues, 1, function(x) metap(x, method = method)$p)
  }
  names(out) <- rownames(pvalues)
  out
}

conserved_marker_sump_r <- function(p) {
  p <- p[is.finite(p) & p >= 0 & p <= 1]
  k <- length(p)
  if (k < 2L) {
    return(NA_real_)
  }

  x <- sum(p)
  if (x <= 0) {
    return(0)
  }
  if (x >= k) {
    return(1)
  }
  if (x == k / 2) {
    return(0.5)
  }

  # Irwin-Hall CDF: reflect to the lower half and avoid the cancellation
  # of the alternating polynomial. Same one-sided convention as C++.
  reflect <- x > k / 2
  if (reflect) {
    x <- k - x
  }
  if (x <= 1) {
    lower <- exp(k * log(x) - lgamma(k + 1))
  } else {
    # At each order work[i+1] contains the CDF at x-i. Entries
    # outside the support remain 1 (left) or 0 (right).
    last <- as.integer(x)
    shifted <- x - seq.int(0L, last)
    work <- c(rep(1, last), shifted[last + 1L], 0)
    for (order in seq.int(2L, k)) {
      active <- seq.int(max(1L, last - order + 2L), last + 1L)
      weight <- shifted[active] / order
      work[active] <- weight * work[active] + (1 - weight) * work[active + 1L]
    }
    lower <- work[1L]
  }
  if (reflect) 1 - lower else lower
}

metap <- function(
  p,
  method = c(
    "maximump",
    "minimump",
    "wilkinsonp",
    "meanp",
    "sump",
    "votep"
  ),
  ...
) {
  method <- match.arg(method)
  res <- do.call(method, args = list(p = p, ...))
  return(res)
}
