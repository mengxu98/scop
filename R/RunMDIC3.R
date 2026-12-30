#' @title Run MDIC3 cell-cell communication inference
#'
#' @inheritParams thisutils::log_message
#' @param object A Seurat object or a gene-by-cell expression matrix.
#' @param group.by Metadata column used as cell labels when `object` is a Seurat
#' object.
#' @param grn Gene-by-gene GRN matrix aligned to expression genes, or a data
#' frame with columns `TF`, `target`, and `importance`.
#' `RunGRN(return_type = "edges")` supplies this table.
#' @param grn_method GRN inference method used when `grn = NULL`.
#' `"grnboost2"` calls [RunGRNBoost2()]; `"gniplr"` calls [RunGNIPLR()];
#' `"correlation"` uses absolute expression correlation as a lightweight GRN
#' approximation.
#' @param grn_backend Backend passed to [RunGRNBoost2()] when
#' `grn_method = "grnboost2"`.
#' @param assay Assay used when `object` is a Seurat object.
#' @param layer Assay layer used when `object` is a Seurat object.
#' @param labels Cell labels used when `object` is a matrix.
#' @param genes_in Matrix orientation for matrix inputs. `"rows"` means genes x
#' cells; `"columns"` means cells x genes.
#' @param backend Runtime backend for the MDIC3 scoring step. Supports `"cpp"`
#' and `"python"`. With `"cpp"`, GRN inference cannot use Python.
#' @param envname Python environment used when `backend = "python"`.
#' @param conda Conda-compatible executable used when `backend = "python"`.
#' @param ... Arguments passed to other functions.
#' @return A Seurat object with results stored in `object@tools[["MDIC3"]]`, or
#' a list for matrix input.
#'
#' @export
#' @examples
#' data(pancreas_sub)
#' expr <- GetAssayData5(
#'   pancreas_sub,
#'   assay = SeuratObject::DefaultAssay(pancreas_sub),
#'   layer = "counts"
#' )
#' expr <- as.matrix(expr[, seq_len(8)])
#' expr <- expr[
#'   names(sort(apply(expr, 1, stats::var), decreasing = TRUE))[seq_len(5)],
#' ]
#' labels <- as.character(pancreas_sub$SubCellType[seq_len(8)])
#'
#' mdic3 <- RunMDIC3(
#'   expr,
#'   labels = labels,
#'   grn_method = "gniplr",
#'   correlation_threshold = 0,
#'   lasso_degree = 1,
#'   max_lag = 1,
#'   max_edges_per_target = 2
#' )
#' mdic3$celltype_communication
RunMDIC3 <- function(object, ...) {
  UseMethod("RunMDIC3", object)
}

#' @rdname RunMDIC3
#' @export
RunMDIC3.Seurat <- function(
  object,
  group.by,
  grn = NULL,
  grn_method = c("grnboost2", "gniplr", "correlation"),
  grn_backend = c("cpp", "python"),
  assay = NULL,
  layer = "data",
  backend = c("cpp", "python"),
  envname = "scop_env",
  conda = "auto",
  verbose = TRUE,
  ...
) {
  if (!inherits(object, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (missing(group.by) || !group.by %in% colnames(object[[]])) {
    log_message(
      "{.arg group.by} must be a valid metadata column",
      message_type = "error"
    )
  }
  assay <- assay %||% SeuratObject::DefaultAssay(object)
  expr <- GetAssayData5(object, assay = assay, layer = layer)
  res <- RunMDIC3.default(
    expr,
    labels = object[[group.by, drop = TRUE]],
    grn = grn,
    grn_method = grn_method,
    grn_backend = grn_backend,
    genes_in = "rows",
    backend = backend,
    envname = envname,
    conda = conda,
    verbose = verbose,
    ...
  )
  res$parameters$assay <- assay
  res$parameters$layer <- layer
  res$parameters$group.by <- group.by
  object@tools[["MDIC3"]] <- res
  ccc_update_unified_bundle(
    srt = object,
    method = "MDIC3",
    bundle = res,
    backend = match.arg(backend)
  )
}

#' @rdname RunMDIC3
#' @export
RunMDIC3.default <- function(
  object,
  labels,
  grn = NULL,
  grn_method = c("grnboost2", "gniplr", "correlation"),
  grn_backend = c("cpp", "python"),
  genes_in = c("rows", "columns"),
  backend = c("cpp", "python"),
  envname = "scop_env",
  conda = "auto",
  verbose = TRUE,
  ...
) {
  backend <- match.arg(backend)
  grn_method <- match.arg(grn_method)
  grn_backend <- match.arg(grn_backend)
  if (!is.null(grn) || grn_method == "correlation") {
    rlang::check_dots_empty()
  }
  if (
    backend == "cpp" &&
      is.null(grn) &&
      grn_method %in% c("grnboost2", "gniplr") &&
      grn_backend == "python"
  ) {
    log_message(
      "{.arg backend = 'cpp'} cannot infer a GRN with {.arg grn_backend = 'python'}; use the C++ GRN backend or supply a fitted GRN.",
      message_type = "error"
    )
  }
  genes_in <- match.arg(genes_in)

  expr <- disk_gene_matrix(object, "MDIC3", genes_in)
  if (!is.numeric(expr)) {
    storage.mode(expr) <- "double"
  }

  if (is.null(rownames(expr)) || any(!nzchar(rownames(expr)))) {
    log_message(
      "{.arg object} must have gene names as row names",
      message_type = "error"
    )
  }
  if (is.null(colnames(expr)) || any(!nzchar(colnames(expr)))) {
    colnames(expr) <- paste0("cell", seq_len(ncol(expr)))
  }
  expr[!is.finite(expr)] <- 0

  labels <- as.character(labels)
  if (length(labels) != ncol(expr)) {
    log_message(
      "{.arg labels} length must match the number of cells",
      message_type = "error"
    )
  }
  if (anyNA(labels) || any(!nzchar(labels))) {
    log_message(
      "{.arg labels} must not contain missing or empty values",
      message_type = "error"
    )
  }
  group <- factor(labels, levels = unique(labels))
  group_ids <- as.integer(group)
  group_levels <- levels(group)
  genes <- rownames(expr)

  if (!is.null(grn)) {
    grn_method_used <- "external"
  } else if (identical(grn_method, "grnboost2")) {
    grn_method_used <- "grnboost2"
    grn <- RunGRNBoost2(
      expr,
      genes_in = "rows",
      backend = grn_backend,
      verbose = verbose,
      ...
    )
  } else if (identical(grn_method, "gniplr")) {
    grn_method_used <- "gniplr"
    grn_adjacency <- RunGNIPLR(
      expr,
      targets = genes,
      genes_in = "rows",
      backend = grn_backend,
      envname = envname,
      conda = conda,
      verbose = verbose,
      ...
    )
    grn <- attr(grn_adjacency, "grn_matrix")
    if (is.null(grn)) {
      grn <- grn_adjacency
    }
  } else {
    grn_method_used <- "correlation"
    grn <- abs(suppressWarnings(stats::cor(
      t(expr),
      use = "pairwise.complete.obs"
    )))
    grn[!is.finite(grn)] <- 0
    diag(grn) <- 0
  }

  if (is.data.frame(grn)) {
    required <- c("TF", "target", "importance")
    if (!all(required %in% colnames(grn))) {
      log_message(
        "{.arg grn} data frame must contain columns {.field TF}, {.field target}, and {.field importance}",
        message_type = "error"
      )
    }
    grn_matrix <- matrix(
      0,
      nrow = length(genes),
      ncol = length(genes),
      dimnames = list(genes, genes)
    )
    from <- match(as.character(grn$TF), genes)
    to <- match(as.character(grn$target), genes)
    keep <- !is.na(from) & !is.na(to)
    grn_matrix[cbind(
      from[keep],
      to[keep]
    )] <- suppressWarnings(as.numeric(grn$importance[keep]))
  } else {
    grn_matrix <- as.matrix(grn)
    if (!is.numeric(grn_matrix)) {
      storage.mode(grn_matrix) <- "double"
    }
    if (nrow(grn_matrix) != ncol(grn_matrix)) {
      log_message(
        "{.arg grn} must be a square gene-by-gene matrix",
        message_type = "error"
      )
    }
    if (!is.null(rownames(grn_matrix)) && !is.null(colnames(grn_matrix))) {
      missing_genes <- setdiff(
        genes,
        intersect(rownames(grn_matrix), colnames(grn_matrix))
      )
      if (length(missing_genes) > 0L) {
        log_message(
          "{.arg grn} is missing {.val {length(missing_genes)}} expression genes",
          message_type = "error"
        )
      }
      grn_matrix <- grn_matrix[genes, genes, drop = FALSE]
    } else if (nrow(grn_matrix) != length(genes)) {
      log_message(
        "{.arg grn} without dimnames must have the same size as expression genes",
        message_type = "error"
      )
    } else {
      dimnames(grn_matrix) <- list(genes, genes)
    }
  }
  grn_matrix[!is.finite(grn_matrix)] <- 0

  log_message(
    "Running {.pkg MDIC3} with {.arg backend = {backend}} and {.arg grn_method = {grn_method_used}} on {.val {nrow(expr)}} genes and {.val {ncol(expr)}} cells",
    verbose = verbose
  )

  if (identical(backend, "cpp")) {
    raw <- mdic3_score_cpp(
      expression = as.matrix(expr),
      grn = grn_matrix,
      group = group_ids
    )
  } else {
    PrepareEnv(
      envname = envname,
      conda = conda,
      modules = "scanpy",
      verbose = verbose
    )
    check_python(
      packages = "numpy",
      envname = envname,
      conda = conda,
      verbose = verbose
    )
    conda_resolved <- resolve_conda(conda)
    python_path <- conda_python(conda = conda_resolved, envname = envname)
    assert_python_runtime_switchable(
      python_path,
      restart_hint = python_runtime_restart_hint(
        envname = envname,
        modules = "scanpy"
      )
    )
    configure_python_runtime(python_path)
    np <- reticulate::import("numpy", convert = FALSE)
    aa <- np$array(expr, dtype = "float64")
    grn_np <- np$array(grn_matrix, dtype = "float64")
    svd <- np$linalg$svd(aa, full_matrices = FALSE)
    singular_values <- reticulate::py_get_item(svd, 1L)
    rm(svd)
    n_singular <- min(dim(expr))
    if (reticulate::py_to_r(np$isfinite(singular_values)$all())) {
      grn_columns <- if (n_singular == nrow(expr)) {
        grn_np
      } else {
        np$take(grn_np, np$arange(n_singular), axis = 1L)
      }
      weighted <- np$add(np$multiply(grn_columns, singular_values), 0)
      if (n_singular < ncol(expr)) {
        weighted <- np$hstack(list(
          weighted,
          np$zeros(c(nrow(expr), ncol(expr) - n_singular))
        ))
      }
    } else {
      s_rect <- np$diag(singular_values)
      if (nrow(expr) < ncol(expr)) {
        s_rect <- np$hstack(list(
          s_rect,
          np$zeros(c(nrow(expr), ncol(expr) - nrow(expr)))
        ))
      } else if (nrow(expr) > ncol(expr)) {
        s_rect <- np$vstack(list(
          s_rect,
          np$zeros(c(nrow(expr) - ncol(expr), ncol(expr)))
        ))
      }
      weighted <- np$dot(grn_np, s_rect)
    }
    projection <- np$dot(np$linalg$pinv(weighted), aa)
    active <- ncol(expr)
    if (nrow(expr) <= ncol(expr) %/% 2L) {
      tail_rows <- reticulate::import_builtins(convert = FALSE)$slice(
        nrow(expr),
        NULL
      )
      if (
        reticulate::py_to_r(np$count_nonzero(reticulate::py_get_item(
          projection,
          tail_rows
        ))) ==
          0
      ) {
        active <- nrow(expr)
      }
    }
    m <- reticulate::py_to_r(projection)
    dimnames(m) <- list(colnames(expr), colnames(expr))
    raw <- mdic3_communication_cpp(m, group_ids, active)
  }

  dimnames(raw$celltype_communication_raw) <- list(group_levels, group_levels)
  dimnames(raw$celltype_communication) <- list(group_levels, group_levels)

  long_idx <- which(is.finite(raw$celltype_communication), arr.ind = TRUE)
  long_table <- data.frame(
    sender = rownames(raw$celltype_communication)[long_idx[, 1]],
    receiver = colnames(raw$celltype_communication)[long_idx[, 2]],
    ligand = "",
    receptor = "",
    interaction_name = "MDIC3",
    interaction_label = "MDIC3",
    pair_lr = "MDIC3",
    pathway_name = "MDIC3",
    score = as.numeric(raw$celltype_communication[long_idx]),
    pvalue = NA_real_,
    significant = NA,
    significance_basis = "not_tested",
    method = "MDIC3",
    stringsAsFactors = FALSE
  )
  c(
    raw,
    list(
      grn = grn_matrix,
      labels = data.frame(
        cell = colnames(expr),
        label = labels,
        stringsAsFactors = FALSE
      ),
      long_table = long_table,
      pair_table = aggregate_ccc_long(long_table, backend = "cpp"),
      parameters = list(
        method = "MDIC3",
        backend = backend,
        grn_method = grn_method_used,
        grn_backend = if (grn_method_used %in% c("grnboost2", "gniplr")) {
          grn_backend
        } else {
          NA_character_
        }
      )
    )
  )
}
