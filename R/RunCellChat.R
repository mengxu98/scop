#' @title Run CellChat analysis
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams CellDimPlot
#' @inheritParams scop-params
#' @param species `"Homo_sapiens"`, `"Mus_musculus"`, or `"zebrafish"`.
#' @param annotation_selected Cell types to include. `NULL` uses all.
#' @param group_column Metadata column defining conditions or groups.
#' @param group_cmp Pairwise condition comparisons for differential CellChat.
#' @param thresh Threshold for centrality scores.
#' @param seed.use Random seed for communication probability permutations.
#' @param min.cells Minimum expressed cells required for genes used in CCC.
#' @param do.fast Use CellChat's fast Wilcoxon via `presto` (must be installed).
#' @param backend Post-processing / unified CCC table backend. Does not change
#' upstream CellChat inference. With disk input, the returned CellChat data slot retains only genes in the signaling database. The source assay is unchanged.
#' @return A `Seurat` object with `CellChat` results stored in `srt@tools[["CellChat"]]`.
#'
#' @export
#'
#' @seealso
#' [CCCHeatmap], [CCCStatPlot], [CCCNetworkPlot]
#'
#' @references
#' [CellChat](https://github.com/jinworks/CellChat)
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunCellChat(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   species = "Mus_musculus"
#' )
#'
#' CCCNetworkPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   plot_type = "bipartite"
#' )
#'
#' CCCHeatmap(
#'   pancreas_sub,
#'   method = "CellChat",
#'   plot_type = "heatmap"
#' )
#'
#' CCCStatPlot(
#'   pancreas_sub,
#'   method = "CellChat",
#'   plot_type = "violin",
#'   top_n = 50
#' )
RunCellChat <- function(
  object,
  group.by,
  species = c("Homo_sapiens", "Mus_musculus", "zebrafish"),
  split.by = NULL,
  annotation_selected = NULL,
  group_column = NULL,
  group_cmp = NULL,
  thresh = 0.05,
  min.cells = 10,
  do.fast = FALSE,
  backend = c("cpp", "r"),
  assay = NULL,
  layer = "data",
  verbose = TRUE,
  seed.use = 1L
) {
  check_named_tail("seed.use")
  srt <- object
  backend <- match.arg(backend)
  log_message(
    "Start {.pkg CellChat} analysis",
    verbose = verbose
  )

  check_r("jinworks/CellChat", verbose = FALSE)
  identifyOverExpressedGenes <- get_namespace_fun(
    "CellChat",
    "identifyOverExpressedGenes"
  )
  identify_formals <- names(formals(identifyOverExpressedGenes))
  uses_fast_path <- isTRUE(do.fast) &&
    ("..." %in% identify_formals || "do.fast" %in% identify_formals)
  if (
    uses_fast_path &&
      !isTRUE(check_r("immunogenomics/presto", verbose = FALSE)[["presto"]])
  ) {
    log_message(
      "The optional {.pkg presto} package required by {.arg do.fast = TRUE} is unavailable",
      message_type = "error"
    )
  }

  validate_cc_input(
    srt = srt,
    group.by = group.by,
    split.by = split.by,
    assay = assay %||% DefaultAssay(srt),
    layer = layer,
    annotation_selected = annotation_selected
  )

  assay <- assay %||% DefaultAssay(srt)
  species <- match.arg(species)
  srt_cc <- Seurat::DietSeurat(
    object = srt,
    assays = assay,
    dimreducs = NULL,
    graphs = NULL,
    misc = FALSE
  )
  SeuratObject::DefaultAssay(srt_cc) <- assay

  results <- list()
  comparisons <- list()

  if (is.null(group_column)) {
    res <- run_one_cc(
      seu = srt_cc,
      label = "ALL",
      group.by = group.by,
      split.by = split.by,
      annotation_selected = annotation_selected,
      assay = assay,
      layer = layer,
      species = species,
      thresh = thresh,
      min.cells = min.cells,
      do.fast = do.fast,
      seed.use = seed.use,
      verbose = verbose
    )
    if (!is.null(res)) {
      results[["ALL"]] <- res
    }
  } else {
    if (!group_column %in% colnames(srt@meta.data)) {
      log_message(
        "{.val {group_column}} does not exist in {.cls Seurat}",
        message_type = "error"
      )
    }

    cond_vec <- as.character(srt@meta.data[[group_column]])
    conditions <- unique(cond_vec)
    conditions <- conditions[!is.na(conditions)]

    for (condition in conditions) {
      log_message(
        "Processing condition: {.val {condition}}",
        verbose = verbose
      )
      cells_i <- colnames(srt_cc)[cond_vec == condition]
      seu_i <- srt_cc[, cells_i, drop = FALSE]
      res_i <- run_one_cc(
        seu = seu_i,
        label = condition,
        group.by = group.by,
        split.by = split.by,
        annotation_selected = annotation_selected,
        assay = assay,
        layer = layer,
        species = species,
        thresh = thresh,
        min.cells = min.cells,
        do.fast = do.fast,
        seed.use = seed.use,
        verbose = verbose
      )
      if (!is.null(res_i)) {
        results[[condition]] <- res_i
      }
    }

    pairwise_cmp <- expand_pairwise_spec(
      cmp_spec = group_cmp,
      available_names = names(results),
      label = "group_cmp",
      verbose = verbose
    )

    comparisons <- build_comparison_results(
      result_list = results,
      pairwise_cmp = pairwise_cmp,
      verbose = verbose
    )
  }

  bundle <- list(
    results = results,
    comparisons = comparisons,
    parameters = list(
      group.by = group.by,
      species = species,
      split.by = split.by,
      annotation_selected = annotation_selected,
      group_column = group_column,
      group_cmp = group_cmp,
      thresh = thresh,
      min.cells = min.cells,
      do.fast = do.fast,
      backend = backend,
      backend_scope = "result aggregation and unified-table construction",
      assay = assay,
      layer = layer
    )
  )

  srt@tools[["CellChat"]] <- bundle
  cellchat_long <- ccc_build_cellchat_long_table(srt, thresh = thresh)
  bundle$long_table <- cellchat_long
  bundle$primary_table <- cellchat_long
  bundle$pair_table <- aggregate_ccc_long(cellchat_long, backend = backend)
  bundle$metadata <- list(
    updated_at = as.character(Sys.time()),
    backend = backend
  )
  bundle$provenance <- list(
    producer = "RunCellChat",
    backend_version = as.character(utils::packageVersion("CellChat"))
  )
  srt@tools[["CellChat"]] <- bundle
  srt <- ccc_update_unified_bundle(
    srt = srt,
    method = "CellChat",
    bundle = bundle,
    thresh = thresh,
    backend = backend
  )

  log_message(
    "{.pkg CellChat} analysis completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}
validate_cc_input <- function(
  srt,
  group.by,
  split.by = NULL,
  assay = NULL,
  layer = "data",
  annotation_selected = NULL
) {
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (
    length(group.by) != 1L ||
      !is.character(group.by) ||
      !group.by %in% colnames(srt@meta.data)
  ) {
    log_message(
      "{.arg group.by} must be a valid metadata column in {.cls Seurat}",
      message_type = "error"
    )
  }
  if (!is.null(split.by) && !split.by %in% colnames(srt@meta.data)) {
    log_message(
      "{.val {split.by}} does not exist in {.cls Seurat}",
      message_type = "error"
    )
  }
  assay <- assay %||% DefaultAssay(srt)
  if (!assay %in% names(srt@assays)) {
    log_message(
      "{.val {assay}} does not exist in {.cls Seurat}",
      message_type = "error"
    )
  }
  if (!is.character(layer) || length(layer) != 1L || is.na(layer)) {
    log_message(
      "{.arg layer} must be a single non-missing character string",
      message_type = "error"
    )
  }

  if (!is.null(annotation_selected)) {
    available_annotations <- unique(as.character(srt@meta.data[[group.by]]))
    missing_annotations <- setdiff(annotation_selected, available_annotations)
    if (length(missing_annotations) > 0L) {
      log_message(
        "Missing annotations in {.val {group.by}}: {.val {missing_annotations}}",
        message_type = "error"
      )
    }
  }

  invisible(TRUE)
}

expand_pairwise_spec <- function(
  cmp_spec = NULL,
  available_names,
  label = "group_cmp",
  verbose = TRUE
) {
  available_names <- unique(as.character(stats::na.omit(available_names)))
  if (length(available_names) < 2L) {
    return(list())
  }

  if (is.null(cmp_spec)) {
    out <- utils::combn(available_names, 2, simplify = FALSE)
    names(out) <- vapply(
      out,
      function(x) paste0(x[1], "_vs_", x[2]),
      character(1)
    )
    return(out)
  }

  if (!is.list(cmp_spec)) {
    cmp_spec <- list(cmp_spec)
  }

  raw_names <- names(cmp_spec)
  out <- list()
  out_names <- character()

  for (i in seq_along(cmp_spec)) {
    cmp_i <- cmp_spec[[i]]

    if (is.numeric(cmp_i)) {
      idx <- as.integer(cmp_i)
      if (
        any(is.na(idx)) || any(idx < 1L) || any(idx > length(available_names))
      ) {
        log_message(
          "{.arg {label}} entry {.val {i}} contains indices outside the available range",
          message_type = "error"
        )
      }
      cmp_i <- available_names[idx]
    } else {
      cmp_i <- as.character(cmp_i)
    }

    cmp_i <- unique(stats::na.omit(cmp_i))
    if (length(cmp_i) < 2L) {
      log_message(
        "Each entry of {.arg {label}} must contain at least two groups. Entry {.val {i}} was skipped",
        message_type = "warning",
        verbose = verbose
      )
      next
    }

    missing_groups <- setdiff(cmp_i, available_names)
    if (length(missing_groups) > 0L) {
      log_message(
        "Missing groups in {.arg {label}}: {.val {missing_groups}}",
        message_type = "error"
      )
    }

    pairs_i <- if (length(cmp_i) == 2L) {
      list(cmp_i)
    } else {
      log_message(
        "Entry {.val {i}} of {.arg {label}} contains more than two groups; all pairwise comparisons will be created",
        verbose = verbose
      )
      utils::combn(cmp_i, 2, simplify = FALSE)
    }

    for (j in seq_along(pairs_i)) {
      pair_j <- as.character(pairs_i[[j]])
      nm <- if (
        !is.null(raw_names) && nzchar(raw_names[i]) && length(pairs_i) == 1L
      ) {
        raw_names[i]
      } else {
        paste0(pair_j[1], "_vs_", pair_j[2])
      }
      out[[length(out) + 1L]] <- pair_j
      out_names <- c(out_names, nm)
    }
  }

  if (length(out) == 0L) {
    return(list())
  }

  names(out) <- make.unique(out_names, sep = "_")
  out
}

run_one_cc <- function(
  seu,
  label,
  group.by,
  split.by = NULL,
  annotation_selected = NULL,
  assay = NULL,
  layer = "data",
  species,
  thresh = 0.05,
  min.cells = 10,
  do.fast = FALSE,
  verbose = TRUE,
  seed.use = 1L
) {
  if (!inherits(seu, "Seurat")) {
    log_message(
      "{.arg seu} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }

  assay <- assay %||% DefaultAssay(seu)
  Idents(seu) <- seu@meta.data[[group.by]]

  if (!is.null(split.by)) {
    seu$samples <- as.factor(seu@meta.data[[split.by]])
  } else {
    seu$samples <- as.factor("All")
  }

  if (!is.null(annotation_selected)) {
    keep_cells <- colnames(seu)[
      as.character(seu@meta.data[[group.by]]) %in% annotation_selected
    ]
    if (length(keep_cells) == 0L) {
      log_message(
        "No cells retained for {.val {label}} after filtering {.arg annotation_selected}",
        message_type = "warning",
        verbose = verbose
      )
      return(NULL)
    }
    seu <- seu[, keep_cells, drop = FALSE]
    Idents(seu) <- seu@meta.data[[group.by]]
  }

  if (ncol(seu) == 0L) {
    log_message(
      "No cells found for {.val {label}}",
      message_type = "warning",
      verbose = verbose
    )
    return(NULL)
  }

  cc <- DoCellChat(
    object = seu,
    assay = assay,
    layer = layer,
    species = species,
    thresh = thresh,
    min.cells = min.cells,
    do.fast = do.fast,
    seed.use = seed.use
  )

  list(
    cellchat_object = cc,
    seurat_object = seu
  )
}

build_comparison_results <- function(
  result_list,
  pairwise_cmp,
  verbose = TRUE
) {
  if (length(pairwise_cmp) == 0L) {
    return(list())
  }

  out <- list()
  for (i in seq_along(pairwise_cmp)) {
    pair_i <- as.character(pairwise_cmp[[i]])
    nm_i <- names(pairwise_cmp)[i] %||% paste0(pair_i[1], "_vs_", pair_i[2])

    if (length(pair_i) != 2L) {
      log_message(
        "Comparison {.val {nm_i}} skipped because it does not contain exactly two datasets/groups",
        message_type = "warning",
        verbose = verbose
      )
      next
    }
    if (!all(pair_i %in% names(result_list))) {
      log_message(
        "Comparison {.val {nm_i}} skipped because one or more groups were not successfully analyzed",
        message_type = "warning",
        verbose = verbose
      )
      next
    }

    log_message(
      "Merging CellChat objects for comparison {.val {nm_i}}",
      verbose = verbose
    )

    object.list <- lapply(pair_i, function(x) result_list[[x]]$cellchat_object)
    names(object.list) <- pair_i

    merged_cc <- get_namespace_fun("CellChat", "mergeCellChat")(
      object.list = object.list,
      add.names = names(object.list)
    )

    out[[nm_i]] <- list(
      comparison_object = merged_cc,
      object.list = object.list,
      groups = pair_i
    )
  }

  out
}

DoCellChat <- function(
  object,
  assay = NULL,
  layer = "data",
  species,
  thresh = 0.05,
  min.cells = 10,
  do.fast = FALSE,
  seed.use = 1L
) {
  assay <- assay %||% DefaultAssay(object)

  cell_labels <- as.character(Idents(object))
  if (any(cell_labels == "0")) {
    replacement <- "C0"
    while (replacement %in% cell_labels) {
      replacement <- paste0(replacement, "_")
    }
    cell_labels[cell_labels == "0"] <- replacement
    log_message(
      sprintf(
        "Cell labels contain the CellChat-reserved value \"0\"; remapped to \"%s\"",
        replacement
      ),
      message_type = "warning",
      verbose = TRUE
    )
  }
  metadata <- data.frame(label = cell_labels)
  metadata <- cbind(metadata, object@meta.data)

  expr_mat <- ccc_expression_matrix(object, assay, layer)
  database <- cellchat_database(species = species)
  if (is_disk_matrix(expr_mat)) {
    signaling <- get_namespace_fun("CellChat", "extractGene")(database)
    rows <- which(rownames(expr_mat) %in% signaling)
    if (!length(rows)) {
      stop("No CellChat signaling genes match the expression layer.")
    }
    expr_mat <- disk_ensure_dgc(expr_mat, features = rows)
  }

  object <- get_namespace_fun("CellChat", "createCellChat")(
    object = expr_mat,
    meta = metadata,
    group.by = "label"
  )

  object@DB <- database

  object <- get_namespace_fun("CellChat", "subsetData")(object)
  identifyOverExpressedGenes <- get_namespace_fun(
    "CellChat",
    "identifyOverExpressedGenes"
  )
  identify_args <- list(
    object = object,
    thresh.p = thresh,
    min.cells = min.cells,
    do.fast = isTRUE(do.fast)
  )
  identify_formals <- names(formals(identifyOverExpressedGenes))
  if (!"..." %in% identify_formals) {
    identify_args <- identify_args[names(identify_args) %in% identify_formals]
  }
  object <- do.call(identifyOverExpressedGenes, identify_args)
  object <- get_namespace_fun("CellChat", "identifyOverExpressedInteractions")(
    object
  )
  compute_prob <- get_namespace_fun("CellChat", "computeCommunProb")
  object <- cellchat_compute_commun_prob_fast(
    object,
    compute_prob = compute_prob,
    seed.use = seed.use
  )
  object <- get_namespace_fun("CellChat", "filterCommunication")(
    object,
    min.cells = min.cells
  )
  object <- get_namespace_fun("CellChat", "computeCommunProbPathway")(
    object,
    thresh = thresh
  )
  object <- get_namespace_fun("CellChat", "aggregateNet")(
    object,
    thresh = thresh
  )
  object <- get_namespace_fun("CellChat", "netAnalysis_computeCentrality")(
    object,
    thresh = thresh
  )

  object
}

cellchat_compute_commun_prob_fast <- function(
  object,
  compute_prob,
  type = "triMean",
  trim = NULL,
  LR.use = NULL,
  raw.use = TRUE,
  population.size = FALSE,
  nboot = 100L,
  seed.use = 1L,
  Kh = 0.5,
  n = 1
) {
  # Guard: only take exact C++ fast path for RNA datatype, triMean, raw.use, finite non-negative signaling data
  can_fast <- identical(object@options$datatype, "RNA") &&
    identical(type, "triMean") &&
    isTRUE(raw.use) &&
    is.null(LR.use) &&
    !is.null(object@LR$LRsig) &&
    nrow(object@LR$LRsig) > 0L

  if (!can_fast) {
    environment(compute_prob) <- list2env(
      list(aggregate = cellchat_group_aggregate),
      parent = environment(compute_prob)
    )
    return(compute_prob(
      object,
      type = type,
      trim = trim,
      LR.use = LR.use,
      raw.use = raw.use,
      population.size = population.size,
      nboot = nboot,
      seed.use = seed.use,
      Kh = Kh,
      n = n
    ))
  }

  ptm <- Sys.time()
  data_sig <- object@data.signaling
  if (inherits(data_sig, "Matrix") && !inherits(data_sig, "dgCMatrix")) {
    data_sig <- methods::as(data_sig, "dgCMatrix")
  }
  if (inherits(data_sig, "dgCMatrix")) {
    x_vals <- data_sig@x
    max_val <- if (length(x_vals) > 0L) max(x_vals) else 0
    min_val <- if (length(x_vals) > 0L) min(0, min(x_vals)) else 0
  } else {
    data_sig <- as.matrix(data_sig)
    storage.mode(data_sig) <- "double"
    max_val <- if (length(data_sig) > 0L) max(data_sig) else 0
    min_val <- if (length(data_sig) > 0L) min(data_sig) else 0
  }
  if (!is.finite(max_val) || max_val <= 0 || isTRUE(min_val < 0)) {
    environment(compute_prob) <- list2env(
      list(aggregate = cellchat_group_aggregate),
      parent = environment(compute_prob)
    )
    return(compute_prob(
      object,
      type = type,
      trim = trim,
      LR.use = LR.use,
      raw.use = raw.use,
      population.size = population.size,
      nboot = nboot,
      seed.use = seed.use,
      Kh = Kh,
      n = n
    ))
  }

  pairLRsig <- object@LR$LRsig
  group <- object@idents
  numCluster <- nlevels(group)
  if (numCluster != length(unique(group))) {
    stop(
      "Please check `unique(object@idents)` and ensure that the factor levels are correct!",
      call. = FALSE
    )
  }

  gene_names <- rownames(data_sig)
  gene_idx_map <- stats::setNames(seq_along(gene_names) - 1L, gene_names)
  nC <- ncol(data_sig)
  nLR <- nrow(pairLRsig)

  complex_input <- object@DB$complex
  cofactor_input <- object@DB$cofactor
  sub_cols <- grep("^subunit", colnames(complex_input))
  cof_cols <- grep("cofactor", colnames(cofactor_input))

  resolve_lr <- function(genes_vec) {
    out <- vector("list", length(genes_vec))
    in_data <- genes_vec %in% gene_names
    for (i in seq_along(genes_vec)) {
      g <- genes_vec[i]
      if (in_data[i]) {
        out[[i]] <- unname(gene_idx_map[g])
      } else if (!is.null(complex_input) && g %in% rownames(complex_input)) {
        subs <- unlist(
          complex_input[g, sub_cols, drop = TRUE],
          use.names = FALSE
        )
        subs <- subs[!is.na(subs) & nzchar(subs)]
        idx <- unname(gene_idx_map[subs])
        if (anyNA(idx)) {
          out[[i]] <- integer()
        } else {
          out[[i]] <- as.integer(idx)
        }
      } else {
        out[[i]] <- integer()
      }
    }
    out
  }

  resolve_cof <- function(col_vec) {
    out <- vector("list", length(col_vec))
    if (is.null(col_vec) || is.null(cofactor_input)) {
      for (i in seq_along(out)) {
        out[[i]] <- integer()
      }
      return(out)
    }
    active <- which(!is.na(col_vec) & nzchar(col_vec))
    for (i in seq_along(col_vec)) {
      out[[i]] <- integer()
    }
    for (i in active) {
      key <- as.character(col_vec[i])
      if (key %in% rownames(cofactor_input)) {
        vals <- unlist(
          cofactor_input[key, cof_cols, drop = TRUE],
          use.names = FALSE
        )
        vals <- vals[!is.na(vals) & nzchar(vals)]
        vals <- intersect(vals, gene_names)
        if (length(vals) > 0L) {
          out[[i]] <- as.integer(unname(gene_idx_map[vals]))
        }
      }
    }
    out
  }

  lig_genes <- resolve_lr(as.character(pairLRsig$ligand))
  rec_genes <- resolve_lr(as.character(pairLRsig$receptor))
  coA_genes <- resolve_cof(pairLRsig$co_A_receptor)
  coI_genes <- resolve_cof(pairLRsig$co_I_receptor)
  ag_genes <- resolve_cof(pairLRsig$agonist)
  an_genes <- resolve_cof(pairLRsig$antagonist)

  # Exact same RNG draw sequence as CellChat::computeCommunProb
  set.seed(seed.use)
  permutation <- replicate(as.integer(nboot), sample.int(nC, size = nC))
  if (!is.matrix(permutation)) {
    permutation <- matrix(permutation, nrow = nC, ncol = as.integer(nboot))
  }
  storage.mode(permutation) <- "integer"

  group_int <- as.integer(group) - 1L
  res <- cellchat_compute_commun_prob_cpp(
    data_use = data_sig,
    group_int = group_int,
    n_groups = as.integer(numCluster),
    permutation = permutation,
    lig_genes = lig_genes,
    rec_genes = rec_genes,
    coA_genes = coA_genes,
    coI_genes = coI_genes,
    ag_genes = ag_genes,
    an_genes = an_genes,
    Kh = as.numeric(Kh),
    n_hill = as.numeric(n),
    population_size = isTRUE(population.size),
    scale_max = as.numeric(max_val)
  )

  Prob <- array(
    res$prob,
    dim = c(numCluster, numCluster, nLR),
    dimnames = list(levels(group), levels(group), rownames(pairLRsig))
  )
  Pval <- array(
    res$pval,
    dim = c(numCluster, numCluster, nLR),
    dimnames = dimnames(Prob)
  )

  execution.time <- Sys.time() - ptm
  object@options$run.time <- as.numeric(execution.time, units = "secs")
  object@options$parameter <- list(
    type.mean = type,
    trim = trim,
    raw.use = raw.use,
    population.size = population.size,
    nboot = nboot,
    seed.use = seed.use,
    Kh = Kh,
    n = n,
    distance.use = NULL,
    interaction.range = NULL,
    ratio = NULL,
    tol = NULL,
    k.min = NULL,
    contact.dependent = FALSE,
    contact.range = NULL,
    contact.knn.k = NULL,
    contact.dependent.forced = FALSE
  )
  object@net <- list(prob = Prob, pval = Pval)
  object
}

cellchat_group_aggregate <- function(x, by, FUN, ...) {
  if (!is.matrix(x) || length(by) != 1L || ncol(x) == 0L || length(list(...))) {
    return(stats::aggregate(x, by, FUN, ...))
  }
  groups <- split(seq_len(nrow(x)), by[[1L]], drop = TRUE)
  if (!length(groups)) {
    return(stats::aggregate(x, by, FUN, ...))
  }
  zero_trimean <- identical(formals(FUN)$na.rm, TRUE) &&
    identical(
      body(FUN),
      quote({
        mean(collapse::fquantile(
          x,
          probs = c(0.25, 0.5, 0.5, 0.75),
          na.rm = na.rm
        ))
      })
    ) &&
    isTRUE(formals(get_namespace_fun("collapse", "fquantile"))$type == 7) &&
    is.numeric(x) &&
    isTRUE(min(x) >= 0)
  values <- vapply(
    groups,
    function(i) {
      if (!zero_trimean) {
        return(apply(x[i, , drop = FALSE], 2L, FUN, ...))
      }
      need <- matrixStats::colCounts(
        x,
        rows = i,
        value = 0L,
        useNames = FALSE
      ) <
        ceiling(1 + 0.75 * (length(i) - 1L))
      out <- numeric(ncol(x))
      if (any(need)) {
        out[need] <- apply(x[i, need, drop = FALSE], 2L, FUN, ...)
      }
      out
    },
    numeric(ncol(x))
  )
  values <- matrix(
    values,
    nrow = ncol(x),
    dimnames = list(colnames(x), names(groups))
  )
  key <- unname(by[[1L]][match(names(groups), as.character(by[[1L]]))])
  out <- data.frame(key)
  names(out) <- names(by) %||% "Group.1"
  out <- cbind(out, t(values))
  rownames(out) <- NULL
  out
}

cellchat_database <- function(species) {
  data_name <- switch(
    species,
    "Mus_musculus" = "CellChatDB.mouse",
    "Homo_sapiens" = "CellChatDB.human",
    "zebrafish" = "CellChatDB.zebrafish",
    log_message(
      "Invalid species. Must be one of {.val {c('Homo_sapiens', 'Mus_musculus', 'zebrafish')}}",
      message_type = "error"
    )
  )

  db <- tryCatch(getExportedValue("CellChat", data_name), error = function(e) {
    NULL
  })
  if (!is.null(db)) {
    return(db)
  }

  data_env <- new.env(parent = emptyenv())
  utils::data(list = data_name, package = "CellChat", envir = data_env)
  db <- get0(data_name, envir = data_env, inherits = FALSE)
  if (!is.null(db)) {
    return(db)
  }

  log_message(
    "Cannot load {.pkg CellChat} database object {.val {data_name}}. Update {.pkg CellChat} or report the output of {.code utils::data(package = 'CellChat')}.",
    message_type = "error"
  )
}
