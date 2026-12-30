#' @title Infer gene regulatory networks with GENIE3
#'
#' @description
#' Run GENIE3 regulatory network inference and return a
#' standardized adjacency table with columns `TF`, `target`, and `importance`.
#' With genes in disk-backed rows and one worker, a restricted regulator set
#' is reused across target blocks. GENIE3 1.28.0 and 1.34.0 can also share sparse input
#' for all predictors or multiple Unix workers. Each active tree fit needs a
#' single-precision predictor buffer. Targets follow the supplied order for seeded fits.
#'
#' @param object A Seurat object or expression matrix.
#' @param assay Assay used when `object` is a Seurat object.
#' @param layer Assay layer used when `object` is a Seurat object.
#' @param regulators Candidate transcription factor genes.
#' @param targets Optional target genes. If `NULL`, all genes are considered.
#' @param genes_in Matrix orientation for matrix inputs. `"rows"` means genes x
#' cells; `"columns"` means cells x genes.
#' @param max_edges_per_target Maximum incoming regulator edges retained per
#' target. The default `Inf` keeps all positive-importance links.
#' @param output_file Optional path where the adjacency table is written.
#' @param cores Number of workers used by GENIE3.
#' @param force Whether to rebuild existing `output_file`.
#' @param verbose Whether to print progress messages.
#' @param ... Arguments passed to other functions.
#' @return A data frame with columns `TF`, `target`, and `importance`.
#' @export
RunGENIE3 <- function(object, ...) {
  UseMethod("RunGENIE3", object)
}

#' @rdname RunGENIE3
#' @export
RunGENIE3.Seurat <- function(
  object,
  assay = NULL,
  layer = "counts",
  regulators = NULL,
  targets = NULL,
  max_edges_per_target = Inf,
  output_file = NULL,
  cores = 1,
  force = FALSE,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% SeuratObject::DefaultAssay(object)
  grn_matrix <- GetAssayData5(object, assay = assay, layer = layer)
  RunGENIE3.default(
    grn_matrix,
    regulators = regulators,
    targets = targets,
    genes_in = "rows",
    max_edges_per_target = max_edges_per_target,
    output_file = output_file,
    cores = cores,
    force = force,
    verbose = verbose,
    ...
  )
}

#' @rdname RunGENIE3
#' @export
RunGENIE3.default <- function(
  object,
  regulators = NULL,
  targets = NULL,
  genes_in = c("rows", "columns"),
  max_edges_per_target = Inf,
  output_file = NULL,
  cores = 1,
  force = FALSE,
  verbose = TRUE,
  ...
) {
  check_r("GENIE3", verbose = FALSE)
  genes_in <- match.arg(genes_in)
  disk <- is_disk_matrix(object)
  grn_matrix <- if (disk && genes_in == "rows") {
    if (
      is.null(rownames(object)) ||
        is.null(colnames(object)) ||
        min(dim(object)) < 2L
    ) {
      stop("GRN inference requires at least two named samples and genes.")
    }
    object
  } else {
    features <- if (disk && !is.null(regulators) && !is.null(targets)) {
      intersect(colnames(object), union(regulators, targets))
    }
    grn_matrix_from_object(object, genes_in = genes_in, features = features)
  }
  inputs <- normalize_grn_inputs(
    grn_matrix,
    regulators = regulators,
    targets = targets
  )
  regs <- inputs$regulators
  genes <- if (is.null(targets)) {
    inputs$targets
  } else {
    intersect(as.character(targets), inputs$targets)
  }
  workers <- as.integer(max(1L, cores))
  fit <- function(mat, selected) {
    GENIE3::GENIE3(
      exprMatrix = mat,
      regulators = regs,
      targets = selected,
      nCores = workers,
      ...
    )
  }
  options <- list(...)
  use_sparse <- is_disk_matrix(grn_matrix) &&
    (length(regs) == nrow(grn_matrix) || workers > 1L) &&
    (workers == 1L || .Platform$OS.type == "unix") &&
    as.character(utils::packageVersion("GENIE3")) %in% c("1.28.0", "1.34.0") &&
    (length(options) == 0L ||
      (!is.null(names(options)) &&
        all(names(options) %in% c("treeMethod", "K", "nTrees"))))
  if (use_sparse) {
    adjacency <- genie3_disk_edges(grn_matrix, regs, genes, workers, ...)
  } else {
    if (is_disk_matrix(grn_matrix)) {
      expr <- grn_matrix
      blocks <- if (workers == 1L && length(regs) < nrow(expr)) {
        disk_analysis_blocks(length(genes), ncol(expr), cap = 256L)
      } else {
        disk_backend_notice(
          expr[union(regs, genes), , drop = FALSE],
          "GENIE3",
          dense = TRUE
        )
        list(seq_along(genes))
      }
      read_genes <- function(features) {
        block <- disk_ensure_dense(expr, features = features)
        if (any(!is.finite(block))) {
          stop("GRN expression values must be finite numbers.", call. = FALSE)
        }
        block
      }
      predictors <- read_genes(regs)
      weight_matrix <- do.call(
        cbind,
        lapply(blocks, function(idx) {
          extra <- setdiff(genes[idx], regs)
          mat <- if (length(extra)) {
            rbind(predictors, read_genes(extra))
          } else {
            predictors
          }
          fit(mat, genes[idx])
        })
      )
    } else {
      weight_matrix <- fit(as.matrix(Matrix::t(grn_matrix)), genes)
    }
    adjacency <- GENIE3::getLinkList(weightMatrix = weight_matrix)
    colnames(adjacency)[1:3] <- c("TF", "target", "importance")
    adjacency <- adjacency[, c("TF", "target", "importance"), drop = FALSE]
  }
  adjacency <- cap_grn_edges_per_target(
    adjacency,
    max_edges_per_target = max_edges_per_target
  )
  if (nrow(adjacency) == 0L) {
    log_message("GENIE3 returned no edges", message_type = "error")
  }
  write_grn_adjacency(
    adjacency,
    output_file = output_file,
    force = force
  )
}

genie3_disk_edges <- function(
  expr,
  regs,
  genes,
  workers,
  treeMethod = "RF",
  K = "sqrt",
  nTrees = 1000
) {
  genes_used <- union(regs, genes)
  validate <- get_namespace_fun("GENIE3", ".checkArguments")
  validate(
    matrix(0, length(genes_used), 1L, dimnames = list(genes_used, NULL)),
    regs,
    genes,
    treeMethod,
    K,
    nTrees,
    workers,
    FALSE
  )
  if (
    !is.finite(nTrees) ||
      nTrees > .Machine$integer.max ||
      (is.numeric(K) && (!is.finite(K) || K > .Machine$integer.max))
  ) {
    stop("Invalid GENIE3 tree parameters.")
  }
  if (as.double(length(regs)) * ncol(expr) > .Machine$integer.max) {
    stop("GENIE3 requires fewer than 2^31 predictor entries per tree fit.")
  }
  symbol <- getNativeSymbolInfo("BuildTreeEns", PACKAGE = "GENIE3")
  if (!identical(symbol$numParameters, 12L)) {
    stop("Unsupported GENIE3 native interface.")
  }
  mtry <- get_namespace_fun("GENIE3", ".setMtry")
  data <- disk_transpose(expr, sparse = TRUE, features = genes_used)
  if (any(!is.finite(data@x))) {
    stop("GRN expression values must be finite numbers.", call. = FALSE)
  }
  target_index <- stats::setNames(match(genes, genes_used), genes)
  sparse_fit <- Rcpp::Module("scop_native", PACKAGE = "scop")$genie3_fit
  rf <- as.integer(treeMethod == "RF")
  ids <- seq_along(regs)
  fit <- function(target) {
    idx <- ids[regs != target]
    n <- length(idx)
    k <- as.integer(mtry(K, n))
    weights <- sparse_fit(
      data,
      idx,
      target_index[[target]],
      rf,
      k,
      as.integer(nTrees)
    )
    weights <- weights / sum(weights)
    keep <- which(is.finite(weights) & weights > 0)
    list(index = idx[keep], weight = weights[keep])
  }
  workers <- min(workers, length(genes))
  regulator_order <- ids
  if (workers == 1L) {
    parts <- lapply(genes, fit)
  } else {
    register <- get_namespace_fun("doParallel", "registerDoParallel")
    foreach <- get_namespace_fun("foreach", "foreach")
    `%dorng%` <- get_namespace_fun("doRNG", "%dorng%")
    register(cores = workers)
    target <- NULL
    parts <- foreach(target = genes) %dorng% fit(target)
    regulator_order <- c(ids[regs != genes[1L]], ids[regs == genes[1L]])
  }
  labels <- function(x) {
    converted <- utils::type.convert(x, as.is = TRUE)
    if (is.character(converted)) {
      factor(converted, levels = unique(converted))
    } else {
      converted
    }
  }
  indices <- unlist(lapply(parts, `[[`, "index"), use.names = FALSE)
  values <- unlist(lapply(parts, `[[`, "weight"), use.names = FALSE)
  data.frame(
    TF = labels(regs[regulator_order])[match(indices, regulator_order)],
    target = rep(
      labels(genes),
      vapply(parts, function(p) length(p$index), integer(1L))
    ),
    importance = values
  )
}
