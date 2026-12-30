#' @title Infer gene regulatory networks with GRNBoost2
#'
#' @description
#' Run GRNBoost2-like regulatory network inference and return a
#' standardized adjacency table with columns `TF`, `target`, and `importance`.
#'
#' @param object A Seurat object or expression matrix.
#' @param assay Assay used when `object` is a Seurat object.
#' @param layer Assay layer used when `object` is a Seurat object.
#' @param regulators Candidate transcription factor genes.
#' @param targets Optional target genes. If `NULL`, all genes in the GRN matrix
#' are considered as candidate targets.
#' @param genes_in Matrix orientation for matrix inputs. `"rows"` means genes x
#' cells; `"columns"` means cells x genes.
#' @param backend Runtime backend. Supports `"cpp"` and `"python"`. With genes in rows and correlation fill disabled, C++ keeps regulators in memory and reads disk targets in blocks.
#' @param max_edges_per_target Maximum incoming regulator edges retained per
#' target. The default `Inf` keeps all positive-importance links, matching
#' arboreto GRNBoost2 output.
#' @param n_rounds Number of boosting rounds for GRNBoost2-like tree ensemble
#' inference. The default follows arboreto `SGBM_KWARGS`.
#' @param learning_rate GRNBoost2-like tree ensemble learning rate.
#' @param max_depth Maximum depth of each regression tree.
#' @param max_features Fraction of candidate regulators sampled at each tree
#' split.
#' @param subsample Fraction of cells sampled for each boosting round.
#' @param early_stop_window_length Out-of-bag improvement window used for
#' GRNBoost2 early stopping.
#' @param exclude_self Whether GRNBoost2-like inference excludes a target
#' gene from its own regulator feature set.
#' @param importance_norm_power Power used to normalize GRNBoost2-like
#' edge importance by the total importance for each target. Set to `0` to
#' disable normalization.
#' @param correlation_fill Whether GRNBoost2-like inference should fill
#' missing TF-target candidates with expression-correlation support before
#' applying `max_edges_per_target`.
#' @param correlation_weight Weight of the correlation-fill score relative to
#' boosting importance.
#' @param boost_weight Weight of the boosting score used when
#' correlation fill is enabled.
#' @param covariance_weight Weight of the covariance score used when
#' correlation fill is enabled.
#' @param correlation_method Correlation method used for GRNBoost2-like
#' candidate filling.
#' @param output_file Optional path where the adjacency table is written.
#' @param work_dir Working directory used by Python backends.
#' @param prefix Prefix for temporary Python backend files.
#' @param envname Python environment used by Python backends. If `NULL`,
#' `backend = "python"` uses the isolated `"scenic_env"` environment.
#' @param conda Conda-compatible executable used by Python backends.
#' @param cores Number of workers used by GRNBoost2.
#' @param seed Random seed passed to supported backends.
#' @param force Whether to rebuild existing `output_file`.
#' @param verbose Whether to print progress messages.
#' @param ... Arguments passed to other functions.
#' @return A data frame with columns `TF`, `target`, and `importance`.
#' @export
RunGRNBoost2 <- function(object, ...) {
  UseMethod("RunGRNBoost2", object)
}

#' @rdname RunGRNBoost2
#' @export
RunGRNBoost2.Seurat <- function(
  object,
  assay = NULL,
  layer = "counts",
  regulators = NULL,
  targets = NULL,
  backend = c("cpp", "python"),
  max_edges_per_target = Inf,
  n_rounds = 5000,
  learning_rate = 0.01,
  max_depth = 3,
  max_features = 0.1,
  subsample = 0.9,
  early_stop_window_length = 25,
  exclude_self = TRUE,
  importance_norm_power = 0,
  correlation_fill = FALSE,
  boost_weight = 0.5,
  correlation_weight = 0.8,
  covariance_weight = 0.4,
  correlation_method = c("pearson", "spearman"),
  output_file = NULL,
  work_dir = tempdir(),
  prefix = "grnboost2",
  envname = NULL,
  conda = "auto",
  cores = 1,
  seed = 1234,
  force = FALSE,
  verbose = TRUE,
  ...
) {
  assay <- assay %||% SeuratObject::DefaultAssay(object)
  req_features <- if (!is.null(regulators) && !is.null(targets)) {
    unique(as.character(c(regulators, targets)))
  } else {
    NULL
  }
  counts <- GetAssayData5(
    object,
    assay = assay,
    layer = layer,
    features = req_features
  )
  RunGRNBoost2.default(
    counts,
    regulators = regulators,
    targets = targets,
    genes_in = "rows",
    backend = backend,
    max_edges_per_target = max_edges_per_target,
    n_rounds = n_rounds,
    learning_rate = learning_rate,
    max_depth = max_depth,
    max_features = max_features,
    subsample = subsample,
    early_stop_window_length = early_stop_window_length,
    exclude_self = exclude_self,
    importance_norm_power = importance_norm_power,
    correlation_fill = correlation_fill,
    boost_weight = boost_weight,
    correlation_weight = correlation_weight,
    covariance_weight = covariance_weight,
    correlation_method = correlation_method,
    output_file = output_file,
    work_dir = work_dir,
    prefix = prefix,
    envname = envname,
    conda = conda,
    cores = cores,
    seed = seed,
    force = force,
    verbose = verbose,
    ...
  )
}

#' @rdname RunGRNBoost2
#' @export
RunGRNBoost2.default <- function(
  object,
  regulators = NULL,
  targets = NULL,
  genes_in = c("rows", "columns"),
  backend = c("cpp", "python"),
  max_edges_per_target = Inf,
  n_rounds = 5000,
  learning_rate = 0.01,
  max_depth = 3,
  max_features = 0.1,
  subsample = 0.9,
  early_stop_window_length = 25,
  exclude_self = TRUE,
  importance_norm_power = 0,
  correlation_fill = FALSE,
  boost_weight = 0.5,
  correlation_weight = 0.8,
  covariance_weight = 0.4,
  correlation_method = c("pearson", "spearman"),
  seed = 1234,
  output_file = NULL,
  work_dir = tempdir(),
  prefix = "grnboost2",
  envname = NULL,
  conda = "auto",
  cores = 1,
  force = FALSE,
  verbose = TRUE,
  ...
) {
  rlang::check_dots_empty()
  backend <- match.arg(backend)
  req_features <- if (!is.null(regulators) && !is.null(targets)) {
    unique(as.character(c(regulators, targets)))
  } else {
    NULL
  }
  genes_in <- match.arg(genes_in)
  if (is_disk_matrix(object) && genes_in == "rows") {
    if (
      is.null(rownames(object)) ||
        is.null(colnames(object)) ||
        nrow(object) < 2L ||
        ncol(object) < 2L
    ) {
      stop("GRN inference requires at least two named samples and genes.")
    }
    grn_matrix <- object
    genes <- rownames(object)
  } else {
    grn_matrix <- grn_matrix_from_object(
      object,
      genes_in = genes_in,
      features = req_features
    )
    genes <- colnames(grn_matrix)
  }
  regulators <- regulators %||% genes
  targets <- targets %||% genes
  if (identical(backend, "python")) {
    envname <- envname %||% "scenic_env"
    return(grnboost_python(
      grn_matrix = grn_matrix,
      regulators = regulators,
      targets = targets,
      max_edges_per_target = max_edges_per_target,
      n_rounds = n_rounds,
      learning_rate = learning_rate,
      max_depth = max_depth,
      max_features = max_features,
      subsample = subsample,
      early_stop_window_length = early_stop_window_length,
      output_file = output_file,
      work_dir = work_dir,
      prefix = prefix,
      envname = envname,
      conda = conda,
      cores = cores,
      seed = seed,
      force = force,
      verbose = verbose
    ))
  }
  grnboost(
    grn_matrix = grn_matrix,
    regulators = regulators,
    targets = targets,
    max_edges_per_target = max_edges_per_target,
    n_rounds = n_rounds,
    learning_rate = learning_rate,
    max_depth = max_depth,
    max_features = max_features,
    subsample = subsample,
    early_stop_window_length = early_stop_window_length,
    exclude_self = exclude_self,
    importance_norm_power = importance_norm_power,
    correlation_fill = correlation_fill,
    boost_weight = boost_weight,
    correlation_weight = correlation_weight,
    covariance_weight = covariance_weight,
    correlation_method = correlation_method,
    cores = cores,
    seed = seed,
    output_file = output_file,
    force = force,
    verbose = verbose
  )
}

filter_grn_adjacency_file <- function(
  input_file,
  output_file,
  targets,
  verbose = TRUE
) {
  adjacency <- utils::read.delim(
    input_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if (!"target" %in% colnames(adjacency)) {
    log_message(
      "GRN adjacency file must contain a {.field target} column",
      message_type = "error"
    )
  }
  adjacency <- adjacency[
    adjacency[["target"]] %in% targets,
    ,
    drop = FALSE
  ]
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(
    adjacency,
    file = output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  log_message(
    "Filtered GRN adjacency to {.val {nrow(adjacency)}} edges",
    verbose = verbose
  )
  invisible(output_file)
}

fill_grnboost_edges <- function(
  adjacency,
  grn_matrix,
  regulators,
  targets,
  max_edges_per_target = 50,
  boost_weight = 0.5,
  correlation_weight = 0.8,
  covariance_weight = 0.4,
  correlation_method = c("pearson", "spearman")
) {
  correlation_method <- match.arg(correlation_method)
  boost_weight <- suppressWarnings(as.numeric(boost_weight))
  correlation_weight <- suppressWarnings(as.numeric(correlation_weight))
  covariance_weight <- suppressWarnings(as.numeric(covariance_weight))
  if (length(boost_weight) != 1L || is.na(boost_weight) || boost_weight < 0) {
    boost_weight <- 0
  }
  if (
    length(correlation_weight) != 1L ||
      is.na(correlation_weight) ||
      correlation_weight < 0
  ) {
    correlation_weight <- 0
  }
  if (
    length(covariance_weight) != 1L ||
      is.na(covariance_weight) ||
      covariance_weight < 0
  ) {
    covariance_weight <- 0
  }
  if (boost_weight <= 0 && correlation_weight <= 0 && covariance_weight <= 0) {
    return(adjacency)
  }
  read_expr <- function(genes) {
    block <- if (is_disk_matrix(grn_matrix)) {
      disk_transpose(grn_matrix, sparse = TRUE, features = genes)
    } else {
      grn_matrix[, genes, drop = FALSE]
    }
    if (inherits(block, "dgCMatrix")) {
      block@x <- log1p(block@x)
      return(as.matrix(block))
    }
    log1p(as.matrix(block))
  }
  reg_mat <- read_expr(regulators)
  spearman <- correlation_method == "spearman"
  rank_columns <- function(x) {
    ranked <- matrixStats::colRanks(
      x,
      ties.method = "average",
      preserveShape = TRUE
    )
    dimnames(ranked) <- dimnames(x)
    ranked
  }
  rank_reg <- if (spearman && all(is.finite(reg_mat))) rank_columns(reg_mat)
  compute <- function(index) {
    target_mat <- read_expr(targets[index])
    if (!spearman) {
      result <- grn_finite_pearson_cpp(
        reg_mat,
        target_mat,
        capabilities("long.double")
      )
      if (!is.null(result)) return(result)
    } else if (!is.null(rank_reg) && all(is.finite(target_mat))) {
      return(list(
        correlation = suppressWarnings(stats::cor(
          rank_reg,
          rank_columns(target_mat)
        )),
        covariance = stats::cov(
          reg_mat,
          target_mat,
          use = "pairwise.complete.obs"
        )
      ))
    }
    list(
      correlation = suppressWarnings(stats::cor(
        reg_mat,
        target_mat,
        method = correlation_method,
        use = "pairwise.complete.obs"
      )),
      covariance = stats::cov(
        reg_mat,
        target_mat,
        use = "pairwise.complete.obs"
      )
    )
  }
  nr <- length(regulators)
  blocks <- disk_analysis_blocks(
    length(targets),
    max(nrow(reg_mat), 4 * nr),
    cap = 2048L
  )
  tf <- match(adjacency[["TF"]], regulators)
  gene <- match(adjacency[["target"]], targets)
  self <- match(targets, regulators)
  scores <- function(index) {
    part <- compute(index)
    corr <- abs(part$correlation)
    cov <- abs(part$covariance)
    corr[!is.finite(corr)] <- 0
    same <- self[index]
    matched <- which(!is.na(same))
    corr[cbind(same[matched], matched)] <- 0
    cov[!is.finite(cov) | corr == 0] <- 0
    boost <- matrix(0, nr, length(index))
    use <- which(!is.na(tf) & gene >= index[1L] & gene <= index[length(index)])
    position <- cbind(tf[use], gene[use] - index[1L] + 1L)
    boost[position] <- adjacency[["importance"]][use]
    boost[position[corr[position] == 0, , drop = FALSE]] <- 0
    list(boost, corr, cov)
  }
  cache <- as.double(nr) * length(targets) <= 2^20
  parts <- vector("list", length(blocks))
  maxima <- numeric(3L)
  for (i in seq_along(blocks)) {
    part <- scores(blocks[[i]])
    maxima <- pmax(maxima, vapply(part, max, numeric(1L)))
    if (cache) {
      parts[[i]] <- part
    }
    rm(part)
  }
  if (maxima[2L] == 0) {
    return(adjacency)
  }
  maxima[maxima == 0] <- 1
  limit <- suppressWarnings(as.numeric(max_edges_per_target))
  trim <- length(limit) == 1L && is.finite(limit) && limit > 0 && limit < nr
  if (trim) {
    tie_order <- xtfrm(regulators)
  }
  for (i in seq_along(blocks)) {
    index <- blocks[[i]]
    part <- if (cache) parts[[i]] else scores(index)
    value <- boost_weight *
      (part[[1L]] / maxima[1L]) +
      correlation_weight * (part[[2L]] / maxima[2L]) +
      covariance_weight * (part[[3L]] / maxima[3L])
    if (trim) {
      for (j in seq_along(index)) {
        column <- value[, j]
        if (sum(column > 0) > limit) {
          keep <- order(-column, tie_order, method = "radix")[seq_len(trunc(
            limit
          ))]
          value[, j] <- 0
          value[keep, j] <- column[keep]
        }
      }
    }
    pos <- which(value > 0 & is.finite(value), arr.ind = TRUE)
    parts[[i]] <- data.frame(
      TF = regulators[pos[, 1L]],
      target = targets[index[pos[, 2L]]],
      importance = value[pos],
      stringsAsFactors = FALSE
    )
  }
  cap_grn_edges_per_target(do.call(rbind, parts))
}

grnboost <- function(
  grn_matrix,
  regulators,
  targets = NULL,
  max_edges_per_target = Inf,
  n_rounds = 5000,
  learning_rate = 0.01,
  max_depth = 3,
  max_features = 0.1,
  subsample = 0.9,
  early_stop_window_length = 25,
  exclude_self = TRUE,
  importance_norm_power = 0,
  correlation_fill = FALSE,
  boost_weight = 0.5,
  correlation_weight = 0.8,
  covariance_weight = 0.4,
  correlation_method = c("pearson", "spearman"),
  cores = 1,
  seed = 1234,
  output_file = NULL,
  force = FALSE,
  verbose = TRUE
) {
  if (!is.null(output_file) && file.exists(output_file) && isFALSE(force)) {
    log_message("Reusing existing GRNBoost2 output", verbose = verbose)
    return(utils::read.delim(
      output_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ))
  }
  correlation_method <- match.arg(correlation_method)
  cores <- suppressWarnings(as.integer(cores))
  if (length(cores) != 1L || is.na(cores) || cores < 1L) {
    cores <- 1L
  }
  inputs <- normalize_grn_inputs(
    grn_matrix,
    regulators = regulators,
    targets = targets
  )
  genes_keep <- union(inputs[["regulators"]], inputs[["targets"]])
  disk <- is_disk_matrix(grn_matrix)
  if (disk && as.double(length(genes_keep)) * ncol(grn_matrix) <= 2^20) {
    grn_matrix <- disk_transpose(
      grn_matrix,
      sparse = TRUE,
      features = genes_keep
    )
    if (any(!is.finite(grn_matrix@x))) {
      stop("GRN expression values must be finite numbers.")
    }
    disk <- FALSE
  } else if (!disk) {
    grn_matrix <- grn_matrix[, genes_keep, drop = FALSE]
  }
  gene_names <- genes_keep
  max_edges_per_target_cpp <- suppressWarnings(as.numeric(max_edges_per_target))
  max_edges_per_target_cpp <- if (
    length(max_edges_per_target_cpp) != 1L ||
      !is.finite(max_edges_per_target_cpp) ||
      max_edges_per_target_cpp <= 0
  ) {
    0L
  } else {
    as.integer(max_edges_per_target_cpp)
  }
  regulator_idx <- as.integer(match(inputs[["regulators"]], gene_names))
  target_idx <- as.integer(match(inputs[["targets"]], gene_names))
  n_targets <- length(target_idx)
  if (n_targets == 0L) {
    log_message(
      "No target genes remain after filtering",
      message_type = "error"
    )
  }
  fit <- function(expr, regulators, targets) {
    if (inherits(expr, "dgCMatrix")) {
      limit <- suppressWarnings(as.numeric(getOption(
        "scop.grnboost_dense_max_entries",
        1e7
      )[[1L]]))
      if (!is.finite(limit) || limit < 0) {
        limit <- 1e7
      }
      if (as.double(nrow(expr)) * ncol(expr) <= limit) expr <- as.matrix(expr)
    } else {
      expr <- as.matrix(expr)
    }
    kernel <- if (inherits(expr, "dgCMatrix")) {
      grnboost_tree_sparse_parallel
    } else {
      grnboost_tree_parallel
    }
    kernel(
      expr = expr,
      regulator_idx = regulators,
      target_idx = targets,
      n_rounds = as.integer(max(1L, n_rounds)),
      learning_rate = learning_rate,
      max_edges_per_target = max_edges_per_target_cpp,
      max_depth = as.integer(max(1L, max_depth)),
      max_features = max_features,
      subsample = subsample,
      early_stop_window_length = as.integer(max(0L, early_stop_window_length)),
      random_seed = as.integer(seed %||% 1234L),
      exclude_self = isTRUE(exclude_self),
      cores = cores
    )
  }
  edge_idx <- if (disk) {
    grnboost_target_blocks(
      grn_matrix,
      gene_names,
      regulator_idx,
      target_idx,
      fit
    )
  } else {
    fit(grn_matrix, regulator_idx, target_idx)
  }
  if (nrow(edge_idx) == 0L) {
    log_message(
      "C++ GRNBoost2 inference returned no edges",
      message_type = "error"
    )
  }
  adjacency <- data.frame(
    TF = gene_names[edge_idx[["regulator"]]],
    target = gene_names[edge_idx[["target"]]],
    importance = edge_idx[["importance"]],
    stringsAsFactors = FALSE
  )
  importance_norm_power <- suppressWarnings(as.numeric(importance_norm_power))
  if (
    length(importance_norm_power) == 1L &&
      !is.na(importance_norm_power) &&
      importance_norm_power > 0
  ) {
    target_total <- stats::ave(
      abs(adjacency[["importance"]]),
      adjacency[["target"]],
      FUN = sum
    )
    target_total[!is.finite(target_total) | target_total <= 0] <- 1
    adjacency[["importance"]] <- adjacency[["importance"]] /
      (target_total^importance_norm_power)
  }
  if (isTRUE(correlation_fill)) {
    adjacency <- fill_grnboost_edges(
      adjacency = adjacency,
      grn_matrix = grn_matrix,
      regulators = inputs[["regulators"]],
      targets = inputs[["targets"]],
      max_edges_per_target = max_edges_per_target,
      boost_weight = boost_weight,
      correlation_weight = correlation_weight,
      covariance_weight = covariance_weight,
      correlation_method = correlation_method
    )
  }
  adjacency <- adjacency[
    order(-adjacency[["importance"]], adjacency[["TF"]], adjacency[["target"]]),
    ,
    drop = FALSE
  ]
  write_grn_adjacency(
    adjacency,
    output_file = output_file,
    force = force
  )
}

grnboost_python <- function(
  grn_matrix,
  regulators,
  targets = NULL,
  max_edges_per_target = Inf,
  n_rounds = 5000,
  learning_rate = 0.01,
  max_depth = 3,
  max_features = 0.1,
  subsample = 0.9,
  early_stop_window_length = 25,
  output_file = NULL,
  work_dir = tempdir(),
  prefix = "grnboost2",
  envname = NULL,
  conda = "auto",
  cores = 1,
  seed = 1234,
  force = FALSE,
  verbose = TRUE
) {
  cores <- suppressWarnings(as.integer(cores))
  if (length(cores) != 1L || is.na(cores) || cores < 1L) {
    cores <- 1L
  }
  envname <- envname %||% "scenic_env"
  if (is.null(output_file)) {
    work_dir <- tempfile("grnboost2-", tmpdir = work_dir)
    on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
    output_file <- file.path(work_dir, paste0(prefix, "_adj.tsv"))
  }
  if (file.exists(output_file) && isFALSE(force)) {
    log_message("Reusing existing Python GRNBoost2 output", verbose = verbose)
  } else {
    inputs <- normalize_grn_inputs(
      grn_matrix,
      regulators = regulators,
      targets = targets
    )
    dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
    expr_csv <- file.path(work_dir, paste0(prefix, "_expression_mtx.csv"))
    regulators_file <- file.path(work_dir, paste0(prefix, "_regulators.txt"))
    disk <- is_disk_matrix(grn_matrix)
    genes <- if (disk) rownames(grn_matrix) else colnames(grn_matrix)
    raw_file <- if (identical(inputs[["targets"]], genes)) {
      output_file
    } else {
      file.path(work_dir, paste0(prefix, "_adj_raw.tsv"))
    }
    genes_keep <- union(inputs[["regulators"]], inputs[["targets"]])
    grn_sub <- if (disk) {
      grn_matrix[genes_keep, , drop = FALSE]
    } else {
      grn_matrix[, genes_keep, drop = FALSE]
    }
    grn_write_expression(
      grn_sub,
      expr_csv,
      genes_in_rows = disk,
      quote = "auto"
    )
    writeLines(inputs[["regulators"]], regulators_file, useBytes = TRUE)
    PrepareEnv(
      envname = envname,
      conda = conda,
      modules = "scenic",
      verbose = verbose
    )
    check_python(
      packages = grn_python_packages(),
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
        modules = "scenic"
      )
    )
    configure_python_runtime(python_path)
    functions <- import_bundled_python("functions", convert = TRUE)
    functions$RunSCENICGrn(
      expression_mtx = expr_csv,
      regulators = regulators_file,
      adj_output = raw_file,
      n_rounds = as.integer(n_rounds),
      learning_rate = as.numeric(learning_rate),
      max_depth = as.integer(max_depth),
      max_features = as.numeric(max_features),
      subsample = as.numeric(subsample),
      early_stop_window_length = as.integer(early_stop_window_length),
      cores = as.integer(cores),
      seed = as.integer(seed),
      force = TRUE,
      verbose = isTRUE(verbose)
    )
    if (!identical(raw_file, output_file)) {
      filter_grn_adjacency_file(
        raw_file,
        output_file,
        inputs[["targets"]],
        verbose = verbose
      )
    }
  }
  adjacency <- utils::read.delim(
    output_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  if (is.finite(max_edges_per_target) && max_edges_per_target > 0) {
    adjacency <- cap_grn_edges_per_target(adjacency, max_edges_per_target)
  }
  adjacency
}

grnboost_target_blocks <- function(
  counts,
  genes,
  regulators,
  targets,
  fit,
  limit = 2^22
) {
  width <- max(1L, min(1024L, floor(limit / ncol(counts))))
  read <- function(index) {
    x <- disk_transpose(counts, sparse = TRUE, features = genes[index])
    if (any(!is.finite(x@x))) {
      stop("GRN expression values must be finite numbers.")
    }
    x
  }
  predictors <- read(regulators)
  batches <- split(targets, (seq_along(targets) - 1L) %/% width)
  pieces <- lapply(batches, function(batch) {
    extra <- setdiff(batch, regulators)
    map <- c(regulators, extra)
    expr <- if (length(extra)) cbind(predictors, read(extra)) else predictors
    edges <- fit(expr, seq_along(regulators), match(batch, map))
    edges$regulator <- map[edges$regulator]
    edges$target <- map[edges$target]
    edges
  })
  out <- do.call(rbind, unname(pieces))
  out <- out[order(out$target, -out$importance, out$regulator), , drop = FALSE]
  rownames(out) <- NULL
  out
}

grn_write_expression <- function(x, path, genes_in_rows, quote = TRUE) {
  n <- if (genes_in_rows) ncol(x) else nrow(x)
  extent <- if (genes_in_rows) nrow(x) else ncol(x)
  blocks <- disk_analysis_blocks(n, extent, cap = 2048L, limit = 2^19)
  if (!length(blocks) || !extent) {
    stop("Empty GRN expression matrix.")
  }
  fast <- isTRUE(check_r("data.table", install = FALSE, verbose = FALSE)[[
    "data.table"
  ]])
  for (index in blocks) {
    first <- index[1L] == 1L
    block <- if (genes_in_rows) {
      disk_transpose(x, cells = index)
    } else {
      as.matrix(x[index, , drop = FALSE])
    }
    if (is.null(rownames(block))) {
      rownames(block) <- as.character(index)
    }
    if (fast) {
      columns <- lapply(seq_len(ncol(block)), function(j) block[, j])
      table <- stats::setNames(
        c(list(rownames(block)), columns),
        c("", colnames(block))
      )
      data.table::fwrite(
        table,
        file = path,
        quote = quote,
        nThread = 1L,
        append = !first,
        col.names = first
      )
    } else {
      utils::write.table(
        block,
        file = path,
        sep = ",",
        row.names = TRUE,
        col.names = if (first) NA else FALSE,
        append = !first,
        qmethod = "double"
      )
    }
  }
  invisible(path)
}
