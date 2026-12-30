#' @title Run LIANA cell-cell communication analysis
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams RunStandardWorkflow
#' @param group.by Metadata column defining cell groups. Passed to
#' `liana::liana_wrap()` as `idents_col`.
#' @param method LIANA methods to run. Defaults to LIANA's internal methods.
#' @param resource LIANA ligand-receptor resource(s). If `NULL`, `"Consensus"`
#' is used for human data and `"MouseConsensus"` for mouse data. This is a
#' ligand-receptor resource choice, not a multi-method result consensus.
#' @param species Species used to select the default ligand-receptor resource.
#' @param consensus Multi-method result aggregation. `"auto"` uses
#' `rank_aggregate()` when at least two methods are requested and does not
#' invent a consensus for a single method. `"rank"` returns magnitude and
#' specificity consensus ranks, `"aggregate"` uses `liana_aggregate()`, and
#' `"none"` keeps only method-specific results.
#' @param consensus_args Named arguments passed to the selected LIANA
#' aggregation function.
#' @param assay Assay used by LIANA. If `NULL`, LIANA uses the default assay.
#' @param min_cells Minimum cells per identity retained by LIANA.
#' @param return_all Whether LIANA should return all possible interactions.
#' @param backend Backend used only for result post-processing and unified CCC table
#' aggregation. Upstream LIANA inference is unchanged.
#' @param ... Arguments passed to other functions.
#' @return A `Seurat` object with LIANA results stored in
#' `srt@tools[["LIANA"]]`.
#' @export
RunLIANA <- function(
  object,
  group.by,
  method = c("natmi", "connectome", "logfc", "sca", "cellphonedb"),
  resource = NULL,
  assay = NULL,
  min_cells = 5,
  return_all = FALSE,
  backend = c("cpp", "r"),
  verbose = TRUE,
  species = c("human", "mouse"),
  consensus = c("auto", "rank", "aggregate", "none"),
  consensus_args = list(),
  ...
) {
  check_removed_arguments(...names())
  srt <- object
  backend <- match.arg(backend)
  species <- match.arg(species)
  consensus <- match.arg(consensus)
  check_r(c("saezlab/liana", "SingleCellExperiment"), verbose = FALSE)
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (
    !is.character(group.by) ||
      length(group.by) != 1L ||
      !group.by %in% colnames(srt[[]])
  ) {
    log_message(
      "{.arg group.by} must be a valid metadata column in {.cls Seurat}",
      message_type = "error"
    )
  }
  if (
    !is.character(method) ||
      length(method) == 0L ||
      anyNA(method) ||
      any(!nzchar(method))
  ) {
    log_message(
      "{.arg method} must contain at least one LIANA method name",
      message_type = "error"
    )
  }
  if (!is.list(consensus_args) || is.data.frame(consensus_args)) {
    log_message(
      "{.arg consensus_args} must be a named list",
      message_type = "error"
    )
  }
  resource <- liana_resolve_resources(resource = resource, species = species)

  log_message(
    "Running {.pkg LIANA} cell-cell communication analysis...",
    verbose = verbose
  )

  counts <- ccc_expression_matrix(srt, assay, "counts")
  logcounts <- ccc_expression_matrix(srt, assay, "data")
  if (!setequal(rownames(logcounts), rownames(counts))) {
    stop("LIANA requires the same genes in counts and data.", call. = FALSE)
  }
  if (!identical(rownames(logcounts), rownames(counts))) {
    logcounts <- logcounts[rownames(counts), , drop = FALSE]
  }
  sce <- get_namespace_fun("SingleCellExperiment", "SingleCellExperiment")(
    assays = list(
      counts = disk_backend_matrix(counts, "LIANA counts"),
      logcounts = disk_backend_matrix(logcounts, "LIANA logcounts")
    ),
    colData = srt[[]]
  )

  dots <- list(...)
  if (is.null(dots$base)) {
    dots$base <- exp(1)
  }
  res <- do.call(
    get_namespace_fun("liana", "liana_wrap"),
    c(
      list(
        sce = sce,
        method = method,
        resource = resource,
        idents_col = group.by,
        assay = NULL,
        min_cells = min_cells,
        return_all = return_all,
        verbose = verbose
      ),
      dots
    )
  )

  long_table <- standardize_liana_result(res, method)
  result_resources <- liana_result_resources(res, requested = resource)
  if (nrow(long_table) > 0L && length(result_resources) == 1L) {
    missing_resource <- is.na(long_table$resource) |
      !nzchar(as.character(long_table$resource))
    long_table$resource[missing_resource] <- result_resources[[1L]]
  }
  liana_table <- ccc_long_to_liana(long_table)
  pair_table <- aggregate_ccc_long(long_table, backend = backend)
  consensus_result <- liana_build_consensus(
    res = res,
    method = method,
    resource = resource,
    consensus = consensus,
    consensus_args = consensus_args,
    verbose = verbose
  )
  consensus_table <- consensus_result$table
  primary_table <- if (nrow(consensus_table) > 0L) {
    consensus_table
  } else {
    ccc_semantic_long_table(long_table, method = "LIANA")
  }
  primary_pair_table <- aggregate_ccc_long(primary_table, backend = backend)

  bundle <- list(
    method = "LIANA",
    results = res,
    long_table = long_table,
    liana_table = liana_table,
    pair_table = pair_table,
    consensus_by_resource = consensus_result$by_resource,
    consensus_table = consensus_table,
    primary_table = primary_table,
    primary_pair_table = primary_pair_table,
    provenance = list(
      producer = "RunLIANA",
      backend = "liana",
      backend_version = {
        version_fun <- get_namespace_fun("utils", "packageVersion")
        as.character(version_fun("liana"))
      }
    ),
    parameters = list(
      group.by = group.by,
      method = method,
      resource = resource,
      species = species,
      consensus = consensus_result$mode,
      consensus_status = consensus_result$status,
      consensus_args = consensus_args,
      assay = assay,
      min_cells = min_cells,
      return_all = return_all,
      backend = backend,
      backend_scope = "result aggregation and unified-table construction"
    )
  )
  srt@tools[["LIANA"]] <- bundle
  srt <- ccc_update_unified_bundle(
    srt = srt,
    method = "LIANA",
    bundle = bundle,
    backend = backend
  )

  log_message(
    "{.pkg LIANA} analysis completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}

#' @title List CCC ligand-receptor and prior-model databases
#'
#' @description
#' Enumerates the ligand-receptor databases and prior models exposed by the
#' installed cell-cell communication methods: LIANA resources,
#' CellChat databases, NicheNet prior models, and CellphoneDB input data.
#' Databases are listed without being loaded, and resources that are not
#' installed or not configured are reported with their status instead of
#' failing.
#'
#' @param db CCC methods or resources to inspect. Any subset of `"LIANA"`,
#' `"CellChat"`, `"Nichenetr"`, and `"CellphoneDB"`; the default inspects all
#' supported resources.
#' @param species Optional species filter: any subset of `"human"`,
#' `"mouse"`, and `"zebrafish"`.
#'
#' @return A data frame with columns `db`, `resource`, `species`,
#' `default`, `status`, and `description`. A row with an `NA` resource and a
#' non-`"available"` status describes a resource that could not be inspected.
#' @export
ListCCCDB <- function(
  db = c("LIANA", "CellChat", "Nichenetr", "CellphoneDB"),
  species = NULL
) {
  db <- match.arg(db, several.ok = TRUE)
  if (!is.null(species)) {
    species <- match.arg(
      species,
      c("human", "mouse", "zebrafish"),
      several.ok = TRUE
    )
  }
  pieces <- list()
  if ("LIANA" %in% db) {
    pieces[["LIANA"]] <- ccc_resources_liana()
  }
  if ("CellChat" %in% db) {
    pieces[["CellChat"]] <- ccc_resources_cellchat()
  }
  if ("Nichenetr" %in% db) {
    pieces[["Nichenetr"]] <- ccc_resources_nichenetr()
  }
  if ("CellphoneDB" %in% db) {
    pieces[["CellphoneDB"]] <- ccc_resources_cellphonedb()
  }
  out <- do.call(rbind, pieces)
  if (is.null(out)) {
    return(data.frame())
  }
  rownames(out) <- NULL
  if (!is.null(species)) {
    out <- out[out$species %in% species, , drop = FALSE]
  }
  names(out)[match(
    c("db", "resource", "species", "default", "status", "description"),
    names(out)
  )] <-
    c("Database", "Resource", "Species", "Default", "Status", "Description")
  out <- out[,
    c("Database", "Resource", "Species", "Default", "Status", "Description"),
    drop = FALSE
  ]
  out
}

ccc_resources_liana <- function() {
  empty <- data.frame(
    db = "LIANA",
    resource = NA_character_,
    species = NA_character_,
    default = NA,
    status = "backend_not_installed",
    description = "Install saezlab/liana to inspect LIANA resources",
    stringsAsFactors = FALSE
  )
  tryCatch(
    check_r(
      c("saezlab/liana", "SingleCellExperiment"),
      install = FALSE,
      verbose = FALSE
    ),
    error = function(e) NULL
  )
  resources <- tryCatch(
    unique(as.character(get_namespace_fun("liana", "show_resources")())),
    error = function(e) character(0)
  )
  resources <- resources[!is.na(resources) & nzchar(resources)]
  if (length(resources) == 0L) {
    return(empty)
  }
  data.frame(
    db = "LIANA",
    resource = resources,
    species = ifelse(resources == "MouseConsensus", "mouse", "human"),
    default = resources %in% c("Consensus", "MouseConsensus"),
    status = "available",
    description = vapply(resources, liana_resource_description, character(1)),
    stringsAsFactors = FALSE
  )
}

ccc_resources_cellchat <- function() {
  if (!check_pkg_status("CellChat", lib = .libPaths())) {
    return(data.frame(
      db = "CellChat",
      resource = NA_character_,
      species = NA_character_,
      default = NA,
      status = "backend_not_installed",
      description = "Install jinworks/CellChat to inspect CellChat databases",
      stringsAsFactors = FALSE
    ))
  }
  db_specs <- c(
    human = "CellChatDB.human",
    mouse = "CellChatDB.mouse",
    zebrafish = "CellChatDB.zebrafish"
  )
  data.frame(
    db = "CellChat",
    resource = unname(db_specs),
    species = names(db_specs),
    default = TRUE,
    status = "available",
    description = paste0(
      "CellChat curated ligand-receptor database (",
      names(db_specs),
      ")"
    ),
    stringsAsFactors = FALSE
  )
}

ccc_resources_nichenetr <- function() {
  if (!check_pkg_status("nichenetr", lib = .libPaths())) {
    return(data.frame(
      db = "Nichenetr",
      resource = NA_character_,
      species = NA_character_,
      default = NA,
      status = "backend_not_installed",
      description = "Install saeyslab/nichenetr to inspect NicheNet prior models",
      stringsAsFactors = FALSE
    ))
  }
  models <- data.frame(
    resource = c(
      "lr_network",
      "ligand_target_matrix",
      "weighted_networks",
      "lr_network_mouse_21122021",
      "ligand_target_matrix_nsga2r_final_mouse",
      "weighted_networks_nsga2r_final_mouse"
    ),
    species = rep(c("human", "mouse"), each = 3),
    stringsAsFactors = FALSE
  )
  models$db <- "Nichenetr"
  models$default <- TRUE
  models$status <- "available"
  models$description <- "NicheNet prior model (package data or Zenodo download)"
  models[,
    c("db", "resource", "species", "default", "status", "description"),
    drop = FALSE
  ]
}

ccc_resources_cellphonedb <- function() {
  py_ok <- tryCatch(
    check_python(c("cellphonedb==5.0.1"), verbose = FALSE),
    error = function(e) FALSE
  )
  if (!isTRUE(py_ok)) {
    return(data.frame(
      db = "CellphoneDB",
      resource = NA_character_,
      species = NA_character_,
      default = NA,
      status = "requires_python_cellphonedb",
      description = "Configure the cellphonedb Python environment to inspect CellphoneDB input data",
      stringsAsFactors = FALSE
    ))
  }
  data.frame(
    db = "CellphoneDB",
    resource = c("complex_input", "gene_input", "curated_ligand_receptor"),
    species = c("human", "human", "human"),
    default = c(TRUE, TRUE, TRUE),
    status = "available",
    description = "CellphoneDB input data file inside the installed cellphonedb package",
    stringsAsFactors = FALSE
  )
}

liana_resource_description <- function(resource) {
  switch(
    resource,
    Consensus = "Curated human consensus ligand-receptor resource",
    MouseConsensus = "Mouse orthology-converted consensus ligand-receptor resource",
    Default = "Alias selected by the installed LIANA version",
    OmniPath = "Composite OmniPath ligand-receptor resource",
    paste0("LIANA upstream resource: ", resource)
  )
}

liana_resolve_resources <- function(
  resource = NULL,
  species = c("human", "mouse")
) {
  species <- match.arg(species)
  resource <- resource %||%
    if (species == "mouse") "MouseConsensus" else "Consensus"
  if (is.data.frame(resource)) {
    if (nrow(resource) == 0L || ncol(resource) < 2L) {
      log_message(
        "A custom LIANA resource must be a non-empty ligand-receptor data frame",
        message_type = "error"
      )
    }
    return(resource)
  }
  if (
    !is.character(resource) ||
      length(resource) == 0L ||
      anyNA(resource) ||
      any(!nzchar(resource))
  ) {
    log_message(
      "{.arg resource} must contain valid LIANA resource names",
      message_type = "error"
    )
  }
  available <- ListCCCDB(db = "LIANA")
  valid <- c(available$Resource, "all", "custom")
  invalid <- setdiff(resource, valid)
  if (length(invalid) > 0L) {
    log_message(
      "Unknown LIANA resources: {.val {invalid}}. Use {.fn ListCCCDB} to inspect available databases.",
      message_type = "error"
    )
  }
  if (species == "mouse" && any(resource == "all")) {
    log_message(
      "{.val resource = 'all'} contains human resources. Use {.val MouseConsensus} or a custom mouse resource.",
      message_type = "error"
    )
  }
  if (
    species == "mouse" &&
      any(resource %in% available$Resource[available$Species == "human"])
  ) {
    log_message(
      "Human LIANA resources cannot be selected with {.val species = 'mouse'}. Use {.val MouseConsensus} or {.val custom}.",
      message_type = "error"
    )
  }
  unique(resource)
}

liana_result_resources <- function(res, requested) {
  if (!is.list(res) || length(res) == 0L) {
    return(character(0))
  }
  first <- res[[1]]
  if (is.data.frame(requested)) {
    return("custom")
  }
  if (is.data.frame(first)) {
    return(if (identical(requested, "all")) "Consensus" else requested[1])
  }
  if (is.list(first)) {
    out <- names(first)
    return(out[!is.na(out) & nzchar(out)])
  }
  character(0)
}

liana_standardize_consensus <- function(df, resource, mode) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(data.frame())
  }
  has_magnitude_rank <- "magnitude_rank" %in% colnames(df)
  magnitude_rank <- if (has_magnitude_rank) {
    suppressWarnings(as.numeric(df$magnitude_rank))
  } else {
    rep(NA_real_, nrow(df))
  }
  has_specificity_rank <- "specificity_rank" %in% colnames(df)
  specificity_rank <- if (has_specificity_rank) {
    suppressWarnings(as.numeric(df$specificity_rank))
  } else {
    rep(NA_real_, nrow(df))
  }
  has_aggregate_rank <- "aggregate_rank" %in% colnames(df)
  aggregate_rank <- if (has_aggregate_rank) {
    suppressWarnings(as.numeric(df$aggregate_rank))
  } else {
    rep(NA_real_, nrow(df))
  }
  out <- standardize_long_df(df)
  interaction_name <- paste(out$ligand, out$receptor, sep = "_")
  interaction_label <- paste(out$ligand, out$receptor, sep = " - ")
  missing_interaction <- is.na(out$interaction_name) |
    !nzchar(as.character(out$interaction_name))
  out$interaction_name[missing_interaction] <- interaction_name[
    missing_interaction
  ]
  missing_label <- is.na(out$interaction_label) |
    !nzchar(as.character(out$interaction_label))
  out$interaction_label[missing_label] <- interaction_label[missing_label]
  out$pair_lr <- paste(out$ligand, out$receptor, sep = "-")
  out$interaction_display <- out$interaction_label
  if (has_magnitude_rank) {
    out$magnitude_rank <- magnitude_rank
  }
  if (has_specificity_rank) {
    out$specificity_rank <- specificity_rank
  }
  if (has_aggregate_rank) {
    out$aggregate_rank <- aggregate_rank
  }
  out$priority_rank <- if (identical(mode, "rank")) {
    magnitude_rank
  } else {
    aggregate_rank
  }
  finite <- is.finite(out$priority_rank)
  out$priority_score <- NA_real_
  if (any(finite)) {
    vals <- out$priority_rank[finite]
    out$priority_score[finite] <- if (all(vals >= 0 & vals <= 1)) {
      1 - vals
    } else {
      1 - rank(vals, ties.method = "average") / length(vals)
    }
  }
  out$score <- out$priority_score
  out$pvalue <- if (identical(mode, "rank")) {
    specificity_rank
  } else {
    aggregate_rank
  }
  out$method <- "LIANA"
  out$resource <- resource
  out$score_type <- "liana_consensus_priority"
  out$score_direction <- "higher_better"
  out$pvalue_type <- if (identical(mode, "rank")) {
    "specificity_rank_not_pvalue"
  } else {
    "aggregate_rank_not_pvalue"
  }
  out$significance_basis <- "not_tested"
  out$support_type <- if (identical(mode, "rank")) {
    "liana_rank_aggregate"
  } else {
    "liana_aggregate"
  }
  out <- ccc_mark_significance(out)
  out$significant <- NULL
  out$neglog10_pvalue <- NULL
  out
}

liana_build_consensus <- function(
  res,
  method,
  resource,
  consensus,
  consensus_args = list(),
  verbose = TRUE
) {
  mode <- consensus
  if (identical(mode, "auto")) {
    mode <- if (length(unique(tolower(method))) >= 2L) "rank" else "none"
  }
  if (
    mode %in% c("rank", "aggregate") && length(unique(tolower(method))) < 2L
  ) {
    log_message(
      "LIANA multi-method consensus requires at least two methods",
      message_type = "error"
    )
  }
  if (identical(mode, "none")) {
    return(list(
      mode = "none",
      status = if (length(unique(tolower(method))) < 2L) {
        "not_applicable_single_method"
      } else {
        "disabled"
      },
      by_resource = list(),
      table = data.frame()
    ))
  }
  forbidden <- intersect("resource", names(consensus_args))
  if (length(forbidden) > 0L) {
    log_message(
      "{.arg consensus_args} cannot override {.arg resource}",
      message_type = "error"
    )
  }
  resources <- liana_result_resources(res, requested = resource)
  if (length(resources) == 0L) {
    log_message(
      "LIANA returned no resource results to aggregate",
      message_type = "error"
    )
  }
  nested <- is.list(res[[1]]) && !is.data.frame(res[[1]])
  fun <- get_namespace_fun(
    "liana",
    if (identical(mode, "rank")) "rank_aggregate" else "liana_aggregate"
  )
  by_resource <- lapply(resources, function(resource_name) {
    args <- c(list(liana_res = res), consensus_args)
    if (nested) {
      args$resource <- resource_name
    }
    do.call(fun, args)
  })
  names(by_resource) <- resources
  table <- ccc_bind_long_tables(Map(
    function(df, resource_name) {
      liana_standardize_consensus(df, resource = resource_name, mode = mode)
    },
    by_resource,
    names(by_resource)
  ))
  list(
    mode = mode,
    status = "completed",
    by_resource = by_resource,
    table = table
  )
}


#' @title Convert CCC results to a LIANA-like table
#'
#' @md
#' @inheritParams CCCHeatmap
#' @param aggregate Whether to aggregate duplicate
#' `source-target-ligand-receptor` rows. This should usually stay `TRUE` for
#' OmicVerse compatibility.
#' @param sample_col Optional column used as sample/context/dataset key. If
#' `NULL`, the first available column among `"sample"`, `"context"`,
#' `"condition"`, and `"dataset"` is used.
#' @param score_col Column used as the exported communication score.
#' @param pvalue_col Column used as the exported p-value/rank-like support.
#' @param result LIANA result representation to export. `"primary"` prefers the
#' official consensus, `"consensus"` requires it, `"legacy"` uses scop's
#' historical post-processing, and `"raw"` uses method-specific rows.
#'
#' @return A data frame with LIANA/LIANA+ compatible columns:
#' `source`, `target`, `ligand_complex`, `receptor_complex`, `score`, and
#' `pvalue`, plus scop/OV-friendly metadata.
#' @export
ccc_to_liana <- function(
  object,
  method = NULL,
  condition = NULL,
  dataset = 1,
  slot.name = "net",
  signaling = NULL,
  pairLR.use = NULL,
  sender.use = NULL,
  receiver.use = NULL,
  ligand.use = NULL,
  receptor.use = NULL,
  interaction.use = NULL,
  thresh = 0.05,
  result = c("primary", "consensus", "legacy", "raw"),
  aggregate = TRUE,
  sample_col = NULL,
  score_col = "score",
  pvalue_col = "pvalue"
) {
  srt <- object
  result <- match.arg(result)
  method <- detect_method(srt = srt, method = method)
  if (identical(method, "LIANA") && !identical(result, "primary")) {
    bundle <- get_bundle(srt, "LIANA")
    df <- switch(
      result,
      consensus = bundle$consensus_table %||% data.frame(),
      legacy = bundle$long_table %||% data.frame(),
      raw = bundle$long_table %||% data.frame()
    )
    if (identical(result, "consensus") && nrow(df) == 0L) {
      log_message(
        "No LIANA consensus result is stored; rerun with at least two methods and consensus enabled",
        message_type = "error"
      )
    }
    df <- filter_long_df(
      standardize_long_df(df),
      sender.use = sender.use,
      receiver.use = receiver.use,
      ligand.use = ligand.use,
      receptor.use = receptor.use,
      interaction.use = interaction.use,
      signaling = signaling,
      pairLR.use = pairLR.use
    )
  } else {
    df <- ccc_result_long_table(
      srt = srt,
      method = method,
      condition = condition,
      dataset = dataset,
      slot.name = slot.name,
      signaling = signaling,
      pairLR.use = pairLR.use,
      sender.use = sender.use,
      receiver.use = receiver.use,
      ligand.use = ligand.use,
      receptor.use = receptor.use,
      interaction.use = interaction.use,
      thresh = thresh
    )
  }
  if (!missing(thresh)) {
    df <- ccc_filter_native_pvalue(df, thresh)
  }
  if (
    is.null(sample_col) &&
      "method" %in% colnames(df) &&
      length(unique(as.character(df$method))) > 1L
  ) {
    sample_col <- "method"
  }
  ccc_long_to_liana(
    df = df,
    aggregate = aggregate,
    sample_col = sample_col,
    score_col = score_col,
    pvalue_col = pvalue_col
  )
}


#' @title Convert CCC results to OmicVerse communication AnnData
#'
#' @md
#' @inheritParams ccc_to_liana
#' @param liana_res Optional precomputed LIANA-like data frame. If supplied,
#' `object` is not required.
#' @param score_key Column in `liana_res` used for `layers[["means"]]`.
#' @param pvalue_key Column in `liana_res` used for `layers[["pvalues"]]`.
#' @param inverse_score Whether smaller `score_key` values should be converted
#' to larger communication strengths. Useful for rank-like metrics.
#' @param inverse_pvalue Whether smaller `pvalue_key` values should be inverted
#' before writing to `layers[["pvalues"]]`.
#' @param verbose Whether to print progress messages.
#' @param h5ad_path Optional output path. If provided, the AnnData object is
#' written to this file before being returned.
#'
#' @return A Python `anndata.AnnData` communication object compatible with
#' `ov.pl.ccc_*` plotting functions.
#' @export
ccc_to_adata <- function(
  object = NULL,
  method = NULL,
  condition = NULL,
  dataset = 1,
  slot.name = "net",
  signaling = NULL,
  pairLR.use = NULL,
  sender.use = NULL,
  receiver.use = NULL,
  ligand.use = NULL,
  receptor.use = NULL,
  interaction.use = NULL,
  thresh = 0.05,
  liana_res = NULL,
  score_key = "score",
  pvalue_key = "pvalue",
  inverse_score = FALSE,
  inverse_pvalue = FALSE,
  sample_col = NULL,
  h5ad_path = NULL,
  verbose = TRUE
) {
  srt <- object
  if (is.null(liana_res)) {
    if (is.null(srt)) {
      log_message(
        "Provide either {.arg object} or {.arg liana_res}",
        message_type = "error"
      )
    }
    liana_res <- ccc_to_liana(
      object = srt,
      method = method,
      condition = condition,
      dataset = dataset,
      slot.name = slot.name,
      signaling = signaling,
      pairLR.use = pairLR.use,
      sender.use = sender.use,
      receiver.use = receiver.use,
      ligand.use = ligand.use,
      receptor.use = receptor.use,
      interaction.use = interaction.use,
      thresh = thresh,
      sample_col = sample_col
    )
  } else {
    liana_res <- ccc_long_to_liana(
      df = liana_res,
      aggregate = TRUE,
      sample_col = sample_col,
      score_col = score_key,
      pvalue_col = pvalue_key
    )
    score_key <- "score"
    pvalue_key <- "pvalue"
  }

  if (
    !all(
      c("source", "target", "ligand_complex", "receptor_complex") %in%
        colnames(liana_res)
    )
  ) {
    log_message(
      "{.arg liana_res} must contain source, target, ligand_complex, and receptor_complex columns",
      message_type = "error"
    )
  }
  if (!score_key %in% colnames(liana_res)) {
    log_message(
      "{.arg score_key} ({.val {score_key}}) is not present in {.arg liana_res}",
      message_type = "error"
    )
  }
  if (!pvalue_key %in% colnames(liana_res)) {
    log_message(
      "{.arg pvalue_key} ({.val {pvalue_key}}) is not present in {.arg liana_res}",
      message_type = "error"
    )
  }

  PrepareEnv(modules = "scanpy")
  check_python(c("anndata", "numpy"), verbose = FALSE)
  ad <- reticulate::import("anndata", convert = FALSE)
  np <- reticulate::import("numpy", convert = FALSE)

  sample_col <- ccc_resolve_sample_col(liana_res, sample_col)
  row_id <- paste(liana_res$source, liana_res$target, sep = "|")
  if (!is.null(sample_col)) {
    row_id <- paste0(row_id, "|", sample_col, "=", liana_res[[sample_col]])
  }
  col_id <- paste(
    liana_res$ligand_complex,
    liana_res$receptor_complex,
    sep = " -> "
  )

  obs_levels <- sort(unique(row_id))
  var_levels <- sort(unique(col_id))
  score_matrix <- matrix(
    0,
    nrow = length(obs_levels),
    ncol = length(var_levels),
    dimnames = list(obs_levels, var_levels)
  )
  pvalue_matrix <- matrix(
    1,
    nrow = length(obs_levels),
    ncol = length(var_levels),
    dimnames = list(obs_levels, var_levels)
  )

  score_values <- ccc_prepare_metric_values(
    liana_res[[score_key]],
    invert = inverse_score,
    fill = 0
  )
  pvalue_values <- ccc_prepare_metric_values(
    liana_res[[pvalue_key]],
    invert = inverse_pvalue,
    fill = 1
  )
  idx <- cbind(match(row_id, obs_levels), match(col_id, var_levels))
  score_matrix[idx] <- score_values
  pvalue_matrix[idx] <- pvalue_values

  obs <- unique(data.frame(
    row_id = row_id,
    sender = as.character(liana_res$source),
    receiver = as.character(liana_res$target),
    cell_type_pair = row_id,
    stringsAsFactors = FALSE
  ))
  if (!is.null(sample_col)) {
    obs[[sample_col]] <- as.character(liana_res[[sample_col]][match(
      obs$row_id,
      row_id
    )])
  }
  rownames(obs) <- obs$row_id
  obs <- obs[obs_levels, setdiff(colnames(obs), "row_id"), drop = FALSE]
  obs[] <- lapply(obs, function(x) {
    x <- as.character(x)
    x[is.na(x)] <- ""
    x
  })

  var <- unique(data.frame(
    var_id = col_id,
    interacting_pair = as.character(liana_res$interacting_pair),
    pair_lr = as.character(liana_res$pair_lr),
    interaction_name = as.character(liana_res$interaction_name),
    interaction_name_2 = as.character(liana_res$interaction_name_2),
    classification = as.character(liana_res$classification),
    pathway_name = as.character(liana_res$classification),
    signaling = as.character(liana_res$classification),
    gene_a = as.character(liana_res$ligand_complex),
    gene_b = as.character(liana_res$receptor_complex),
    ligand = as.character(liana_res$ligand_complex),
    receptor = as.character(liana_res$receptor_complex),
    annotation_strategy = "scop_ccc_to_liana",
    classification_source = "scop",
    stringsAsFactors = FALSE
  ))
  var <- var[!duplicated(var$var_id), , drop = FALSE]
  rownames(var) <- var$var_id
  var <- var[var_levels, setdiff(colnames(var), "var_id"), drop = FALSE]
  var[] <- lapply(var, function(x) {
    x <- as.character(x)
    x[is.na(x)] <- ""
    x
  })

  adata <- ad$AnnData(
    X = reticulate::np_array(score_matrix, dtype = np$float32),
    obs = obs,
    var = var
  )
  adata$obs_names <- reticulate::r_to_py(as.list(rownames(obs)))
  adata$var_names <- reticulate::r_to_py(as.list(rownames(var)))
  adata$layers$`__setitem__`(
    "means",
    reticulate::np_array(score_matrix, dtype = np$float32)
  )
  adata$layers$`__setitem__`(
    "pvalues",
    reticulate::np_array(pvalue_matrix, dtype = np$float32)
  )
  uns_liana_res <- liana_res
  uns_liana_res[] <- lapply(uns_liana_res, function(x) {
    if (is.factor(x)) {
      x <- as.character(x)
    }
    if (is.character(x)) {
      x[is.na(x)] <- ""
      return(x)
    }
    if (is.logical(x)) {
      x[is.na(x)] <- FALSE
      return(x)
    }
    if (is.numeric(x) || is.integer(x)) {
      return(x)
    }
    x <- as.character(x)
    x[is.na(x)] <- ""
    x
  })
  adata$uns$`__setitem__`("liana_res", reticulate::r_to_py(uns_liana_res))
  adata$uns$`__setitem__`("liana_score_key", score_key)
  adata$uns$`__setitem__`("liana_pvalue_key", pvalue_key)
  adata$uns$`__setitem__`("liana_uns_key", "liana_res")
  adata$uns$`__setitem__`("liana_sample_key", sample_col %||% "none")
  adata$uns$`__setitem__`("liana_classification_reference", "scop")
  adata$uns$`__setitem__`("liana_classification_fallback", "Unclassified")

  if (!is.null(h5ad_path)) {
    h5ad_path <- normalizePath(h5ad_path, mustWork = FALSE)
    adata$write_h5ad(h5ad_path)
    log_message(
      "Wrote CCC communication AnnData to {.file {h5ad_path}}",
      verbose = verbose
    )
  }

  adata
}


ccc_result_long_table <- function(
  srt,
  method = NULL,
  condition = NULL,
  dataset = 1,
  slot.name = "net",
  signaling = NULL,
  pairLR.use = NULL,
  sender.use = NULL,
  receiver.use = NULL,
  ligand.use = NULL,
  receptor.use = NULL,
  interaction.use = NULL,
  thresh = 0.05
) {
  method <- detect_method(srt = srt, method = method)
  df <- ccc_long_table_for_method(
    srt = srt,
    method = method,
    condition = condition,
    dataset = dataset,
    slot.name = slot.name,
    signaling = signaling,
    pairLR.use = pairLR.use,
    sources.use = sender.use,
    targets.use = receiver.use,
    thresh = thresh
  )
  df <- standardize_long_df(df)
  if (nrow(df) == 0L) {
    return(df)
  }
  df <- filter_long_df(
    df = df,
    sender.use = sender.use,
    receiver.use = receiver.use,
    ligand.use = ligand.use,
    receptor.use = receptor.use,
    interaction.use = interaction.use,
    signaling = signaling,
    pairLR.use = pairLR.use
  )
  if (nrow(df) == 0L) {
    return(df)
  }
  if (!"method" %in% colnames(df)) {
    df$method <- method
  }
  df <- ccc_mark_significance(df, thresh = thresh)
  df
}


ccc_long_to_liana <- function(
  df,
  aggregate = TRUE,
  sample_col = NULL,
  score_col = "score",
  pvalue_col = "pvalue"
) {
  df <- standardize_long_df(df)
  if (is.null(df) || nrow(df) == 0L) {
    return(data.frame())
  }

  ligand <- as.character(df$ligand)
  receptor <- as.character(df$receptor)
  missing_lr <- is.na(ligand) |
    !nzchar(ligand) |
    is.na(receptor) |
    !nzchar(receptor)
  if (any(missing_lr)) {
    parsed <- ccc_parse_lr_label(df$pair_lr[missing_lr])
    empty_parsed <- !nzchar(parsed$ligand) | !nzchar(parsed$receptor)
    if (any(empty_parsed)) {
      parsed2 <- ccc_parse_lr_label(df$interaction_label[missing_lr][
        empty_parsed
      ])
      parsed$ligand[empty_parsed] <- parsed2$ligand
      parsed$receptor[empty_parsed] <- parsed2$receptor
    }
    ligand[missing_lr] <- ifelse(
      nzchar(parsed$ligand),
      parsed$ligand,
      ligand[missing_lr]
    )
    receptor[missing_lr] <- ifelse(
      nzchar(parsed$receptor),
      parsed$receptor,
      receptor[missing_lr]
    )
  }

  sample_col <- ccc_resolve_sample_col(df, sample_col)
  score <- ccc_numeric_column(df, score_col)
  if (all(!is.finite(score))) {
    score <- ccc_numeric_column(
      df,
      c(
        "means",
        "prob",
        "interaction_score",
        "prioritization_score",
        "LRscore",
        "lrscore",
        "magnitude",
        "weight",
        "specificity"
      )
    )
  }
  pvalue <- ccc_numeric_column(df, pvalue_col)
  if (all(!is.finite(pvalue))) {
    pvalue <- ccc_numeric_column(
      df,
      c(
        "pvalue",
        "pval",
        "cellphone_pvals",
        "pvalues",
        "aggregate_rank",
        "specificity_rank",
        "magnitude_rank",
        "cellphonedb.pvalue"
      )
    )
  }
  if (all(!is.finite(score)) && any(is.finite(pvalue))) {
    score <- ccc_score_from_rank_like(pvalue)
  }
  score[!is.finite(score)] <- 0
  pvalue[!is.finite(pvalue)] <- 1

  out <- data.frame(
    source = as.character(df$sender),
    target = as.character(df$receiver),
    ligand_complex = ccc_clean_identifier(ligand, drop_receptor_suffix = FALSE),
    receptor_complex = ccc_clean_identifier(
      receptor,
      drop_receptor_suffix = FALSE
    ),
    score = score,
    pvalue = pvalue,
    stringsAsFactors = FALSE
  )
  out$ligand_complex[is.na(out$ligand_complex)] <- ""
  out$receptor_complex[is.na(out$receptor_complex)] <- ""
  out$interaction_name_2 <- paste(
    out$ligand_complex,
    out$receptor_complex,
    sep = " - "
  )
  out$interacting_pair <- paste(
    out$ligand_complex,
    out$receptor_complex,
    sep = "_"
  )
  out$pair_lr <- paste(out$ligand_complex, out$receptor_complex, sep = "-")
  out$interaction_name <- if ("interaction_name" %in% colnames(df)) {
    as.character(df$interaction_name)
  } else {
    out$interacting_pair
  }
  missing_interaction <- is.na(out$interaction_name) |
    !nzchar(out$interaction_name)
  out$interaction_name[missing_interaction] <-
    out$interacting_pair[missing_interaction]
  out$classification <- as.character(df$classification %||% df$pathway_name)
  out$classification[
    is.na(out$classification) | !nzchar(out$classification)
  ] <- "Unclassified"
  out$method <- if ("method" %in% colnames(df)) {
    as.character(df$method)
  } else {
    NA_character_
  }
  if ("liana_method" %in% colnames(df)) {
    out$liana_method <- as.character(df$liana_method)
  }
  if ("resource" %in% colnames(df)) {
    out$resource <- as.character(df$resource)
  }
  semantic_cols <- intersect(
    c(
      "score_type",
      "score_direction",
      "pvalue_type",
      "support_type",
      "priority_rank",
      "priority_score",
      "magnitude_rank",
      "specificity_rank",
      "aggregate_rank",
      "id_cp_interaction",
      "significance_basis",
      "native_retained"
    ),
    colnames(df)
  )
  for (nm in semantic_cols) {
    out[[nm]] <- df[[nm]]
  }
  if (!is.null(sample_col)) {
    out[[sample_col]] <- as.character(df[[sample_col]])
  }

  keep <- !is.na(out$source) &
    nzchar(out$source) &
    !is.na(out$target) &
    nzchar(out$target) &
    !is.na(out$ligand_complex) &
    nzchar(out$ligand_complex) &
    !is.na(out$receptor_complex) &
    nzchar(out$receptor_complex)
  out <- out[keep, , drop = FALSE]
  if (nrow(out) == 0L) {
    return(out)
  }

  if (isTRUE(aggregate)) {
    out <- ccc_aggregate_liana_table(out, sample_col = sample_col)
  }
  liana_rank_consensus <- "pvalue_type" %in%
    colnames(out) &&
    any(
      as.character(out$pvalue_type) == "specificity_rank_not_pvalue",
      na.rm = TRUE
    )
  liana_aggregate_consensus <- "pvalue_type" %in%
    colnames(out) &&
    any(
      as.character(out$pvalue_type) == "aggregate_rank_not_pvalue",
      na.rm = TRUE
    )
  if (
    !"specificity_rank" %in% colnames(out) &&
      !liana_aggregate_consensus
  ) {
    out$specificity_rank <- rank(
      -out$score,
      ties.method = "average",
      na.last = "keep"
    )
  }
  if (
    !"magnitude_rank" %in% colnames(out) &&
      !liana_aggregate_consensus
  ) {
    out$magnitude_rank <- out$specificity_rank
  }
  if (!"aggregate_rank" %in% colnames(out) && !liana_rank_consensus) {
    out$aggregate_rank <- ifelse(
      is.finite(out$pvalue),
      out$pvalue,
      out$specificity_rank
    )
  }
  rownames(out) <- NULL
  out
}


standardize_liana_result <- function(res, method = NULL) {
  raw <- ccc_flatten_liana_result(res)
  if (nrow(raw) == 0L) {
    return(data.frame())
  }
  if ("method" %in% colnames(raw)) {
    raw$liana_method <- as.character(raw$method)
  } else if (!"liana_method" %in% colnames(raw)) {
    raw$liana_method <- NA_character_
  }
  if (length(method) == 1L) {
    raw$liana_method[
      is.na(raw$liana_method) | !nzchar(raw$liana_method)
    ] <- method
  }
  raw$method <- "LIANA"
  out <- standardize_long_df(raw)
  get_values <- function(candidates) {
    values <- rep(NA_real_, nrow(out))
    for (name in intersect(candidates, names(out))) {
      x <- suppressWarnings(as.numeric(as.character(out[[name]])))
      take <- !is.finite(values) & is.finite(x)
      values[take] <- x[take]
    }
    values
  }
  pvalue <- get_values(c(
    "pvalue",
    "pval",
    "cellphone_pvals",
    "cellphonedb.pvalue"
  ))
  score <- get_values(c(
    "score",
    "sca.LRscore",
    "LRscore",
    "lrscore",
    "magnitude",
    "lr_means",
    "lr.mean",
    "lr_mean",
    "edge_specificity",
    "natmi.edge_specificity",
    "weight_sc",
    "logfc_comb",
    "crosstalk_score",
    "expr_prod",
    "weight",
    "specificity",
    "log2fc"
  ))
  missing <- !is.finite(score) & is.finite(pvalue)
  score[missing] <- ccc_score_from_rank_like(pvalue[missing])
  out$score <- score
  out$pvalue <- pvalue
  out$significance_basis <- ifelse(is.finite(pvalue), "pvalue", "not_tested")
  out <- ccc_mark_significance(out)
  out
}


ccc_flatten_liana_result <- function(x, path = character()) {
  if (is.null(x)) {
    return(data.frame())
  }
  if (inherits(x, "python.builtin.object")) {
    x <- py_to_r2(x)
  }
  if (is.data.frame(x)) {
    out <- standardize_df(x)
    out$liana_method <- path[1] %||% NA_character_
    out$resource <- path[2] %||% NA_character_
    return(out)
  }
  if (!is.list(x)) {
    return(data.frame())
  }
  nms <- names(x)
  pieces <- lapply(seq_along(x), function(i) {
    nm <- nms[i] %||% paste0("result_", i)
    if (is.na(nm) || !nzchar(nm)) {
      nm <- paste0("result_", i)
    }
    ccc_flatten_liana_result(x[[i]], path = c(path, nm))
  })
  ccc_bind_long_tables(pieces)
}


ccc_parse_lr_label <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  parse_one <- function(value) {
    value <- trimws(value)
    if (!nzchar(value)) {
      return(c(ligand = "", receptor = ""))
    }
    for (pattern in c("\\s+-\\s+", "\\s+->\\s+", "\\|", "_", "-")) {
      parts <- strsplit(value, pattern, perl = TRUE)[[1]]
      parts <- trimws(parts)
      parts <- parts[nzchar(parts)]
      if (length(parts) >= 2L) {
        return(c(
          ligand = parts[1],
          receptor = paste(parts[-1], collapse = "_")
        ))
      }
    }
    c(ligand = "", receptor = "")
  }
  parsed <- t(vapply(x, parse_one, character(2)))
  data.frame(
    ligand = parsed[, "ligand"],
    receptor = parsed[, "receptor"],
    stringsAsFactors = FALSE
  )
}


ccc_numeric_column <- function(df, candidates) {
  for (candidate in candidates) {
    col <- ccc_pick_col(df, candidate)
    if (is.null(col)) {
      next
    }
    values <- suppressWarnings(as.numeric(df[[col]]))
    if (any(is.finite(values))) {
      return(values)
    }
  }
  rep(NA_real_, nrow(df))
}


ccc_score_from_rank_like <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  out <- rep(NA_real_, length(x))
  finite <- is.finite(x)
  if (!any(finite)) {
    return(out)
  }
  x_finite <- x[finite]
  if (all(x_finite >= 0 & x_finite <= 1)) {
    out[finite] <- 1 - x_finite
  } else {
    out[finite] <- 1 / (x_finite + 1e-12)
  }
  out
}


ccc_prepare_metric_values <- function(x, invert = FALSE, fill = 0) {
  x <- suppressWarnings(as.numeric(x))
  if (isTRUE(invert)) {
    x <- ccc_score_from_rank_like(x)
  }
  x[!is.finite(x)] <- fill
  x
}


ccc_aggregate_liana_table <- function(
  out,
  sample_col = NULL,
  backend = c("cpp", "r")
) {
  backend <- match.arg(backend)
  if (is.null(out) || nrow(out) == 0L) {
    return(out)
  }
  key_cols <- c("source", "target", "ligand_complex", "receptor_complex")
  has_resource_context <- "resource" %in%
    colnames(out) &&
    any(!is.na(out$resource) & nzchar(as.character(out$resource)))
  if (has_resource_context) {
    key_cols <- c(key_cols, "resource")
  }
  if (!is.null(sample_col) && sample_col %in% colnames(out)) {
    key_cols <- c(key_cols, sample_col)
  }
  if (
    identical(backend, "cpp") &&
      !has_resource_context &&
      nrow(out) >= 1000L &&
      all(
        c(
          "source",
          "target",
          "ligand_complex",
          "receptor_complex",
          "score",
          "pvalue"
        ) %in%
          colnames(out)
      )
  ) {
    has_sample <- !is.null(sample_col) && sample_col %in% colnames(out)
    score_vals <- suppressWarnings(as.numeric(out$score))
    pvalue_vals <- suppressWarnings(as.numeric(out$pvalue))
    classification_chr <- if ("classification" %in% colnames(out)) {
      as.character(out$classification)
    } else {
      character(nrow(out))
    }
    method_chr <- if ("method" %in% colnames(out)) {
      as.character(out$method)
    } else {
      character(nrow(out))
    }
    liana_method_chr <- if ("liana_method" %in% colnames(out)) {
      as.character(out$liana_method)
    } else {
      character(nrow(out))
    }
    resource_chr <- if ("resource" %in% colnames(out)) {
      as.character(out$resource)
    } else {
      character(nrow(out))
    }
    sample_chr <- if (has_sample) {
      as.character(out[[sample_col]])
    } else {
      character(nrow(out))
    }
    cpp_result <- tryCatch(
      ccc_aggregate_liana_table_cpp(
        source = as.character(out$source),
        target = as.character(out$target),
        ligand_complex = as.character(out$ligand_complex),
        receptor_complex = as.character(out$receptor_complex),
        sample = sample_chr,
        score = score_vals,
        pvalue = pvalue_vals,
        classification = classification_chr,
        method = method_chr,
        liana_method = liana_method_chr,
        resource = resource_chr,
        has_sample = has_sample
      ),
      error = function(e) NULL
    )
    if (!is.null(cpp_result) && nrow(cpp_result) > 0L) {
      if (
        has_sample &&
          "sample" %in% colnames(cpp_result) &&
          !sample_col %in% colnames(cpp_result)
      ) {
        colnames(cpp_result)[colnames(cpp_result) == "sample"] <- sample_col
      }
      remaining_cols <- setdiff(
        colnames(out),
        c(
          "source",
          "target",
          "ligand_complex",
          "receptor_complex",
          "score",
          "pvalue",
          "classification",
          "method",
          "liana_method",
          "resource"
        )
      )
      if (has_sample) {
        remaining_cols <- setdiff(remaining_cols, sample_col)
      }
      key_vals <- do.call(paste, c(unname(out[key_cols]), sep = "\r"))
      cpp_keys <- do.call(paste, c(unname(cpp_result[key_cols]), sep = "\r"))
      key_to_idx <- match(cpp_keys, key_vals)
      for (col in remaining_cols) {
        if (col %in% colnames(cpp_result)) {
          next
        }
        cpp_result[[col]] <- out[[col]][key_to_idx]
      }
      out_order <- match(colnames(out), colnames(cpp_result))
      out_order <- out_order[!is.na(out_order)]
      extra_cols <- setdiff(colnames(out), colnames(cpp_result))
      for (col in extra_cols) {
        cpp_result[[col]] <- out[[col]][key_to_idx]
      }
      cpp_result <- cpp_result[,
        union(colnames(out), colnames(cpp_result)),
        drop = FALSE
      ]
      cpp_order <- do.call(
        order,
        c(unname(cpp_result[key_cols]), list(na.last = TRUE))
      )
      cpp_result <- cpp_result[cpp_order, , drop = FALSE]
      rownames(cpp_result) <- NULL
      return(cpp_result)
    }
  }
  key <- do.call(paste, c(unname(out[key_cols]), sep = "\r"))
  split_idx <- split(seq_len(nrow(out)), key, drop = TRUE)
  first <- vapply(split_idx, function(idx) idx[1L], integer(1L))
  collapsed <- out[first, , drop = FALSE]
  scores <- suppressWarnings(as.numeric(out$score))
  pvalues <- suppressWarnings(as.numeric(out$pvalue))
  collapsed$score <- vapply(
    split_idx,
    function(idx) sum(scores[idx], na.rm = TRUE),
    numeric(1L),
    USE.NAMES = FALSE
  )
  collapsed$pvalue <- vapply(
    split_idx,
    function(idx) {
      values <- pvalues[idx]
      values <- values[is.finite(values)]
      if (length(values)) min(values) else 1
    },
    numeric(1L),
    USE.NAMES = FALSE
  )
  if ("classification" %in% colnames(out)) {
    labels <- as.character(out$classification)
    collapsed$classification <- vapply(
      split_idx,
      function(idx) {
        ccc_first_nonempty(labels[idx], "Unclassified")
      },
      character(1L),
      USE.NAMES = FALSE
    )
  }
  for (column in intersect(
    c("method", "liana_method", "resource"),
    colnames(out)
  )) {
    labels <- as.character(out[[column]])
    collapsed[[column]] <- vapply(
      split_idx,
      function(idx) {
        values <- labels[idx]
        paste(unique(values[!is.na(values)]), collapse = ";")
      },
      character(1L),
      USE.NAMES = FALSE
    )
  }
  rownames(collapsed) <- NULL
  collapsed
}


ccc_first_nonempty <- function(x, default = NA_character_) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) {
    default
  } else {
    x[1]
  }
}


ccc_semantic_long_table <- function(df, method = NULL) {
  out <- standardize_long_df(df)
  if (nrow(out) == 0L) {
    return(out)
  }
  if (!is.null(method)) {
    out$method <- method
  }
  if (!"method" %in% colnames(out)) {
    out$method <- NA_character_
  }
  for (nm in c("resource", "condition", "sample")) {
    if (!nm %in% colnames(out)) out[[nm]] <- NA_character_
  }
  for (nm in c("producer", "backend_version")) {
    if (!nm %in% colnames(out)) out[[nm]] <- NA_character_
  }
  if (!"score_type" %in% colnames(out)) {
    out$score_type <- "backend_score"
  }
  if (!"score_direction" %in% colnames(out)) {
    out$score_direction <- "higher_better"
  }
  if (!"pvalue_type" %in% colnames(out)) {
    out$pvalue_type <- ifelse(
      is.finite(suppressWarnings(as.numeric(out$pvalue))),
      "backend_support",
      "not_available"
    )
  }
  if (!"support_type" %in% colnames(out)) {
    out$support_type <- "method_specific"
  }
  if (!"priority_rank" %in% colnames(out)) {
    out$priority_rank <- NA_real_
  }
  if (!"priority_score" %in% colnames(out)) {
    out$priority_score <- NA_real_
  }

  methods <- as.character(out$method)
  for (method_value in unique(methods)) {
    idx <- which(methods == method_value)
    score <- suppressWarnings(as.numeric(out$score[idx]))
    finite <- is.finite(score)
    if (!any(finite)) {
      next
    }
    missing_rank <- !is.finite(out$priority_rank[idx])
    missing_score <- !is.finite(out$priority_score[idx])
    percentile <- numeric()
    if (any(missing_rank | missing_score)) {
      decreasing <- !identical(
        as.character(out$score_direction[idx])[1L],
        "lower_better"
      )
      percentile <- rep(NA_real_, length(idx))
      percentile[finite] <- rank(
        if (decreasing) -score[finite] else score[finite],
        ties.method = "average"
      ) /
        sum(finite)
    }
    out$priority_rank[idx[missing_rank]] <- percentile[missing_rank]
    out$priority_score[idx[missing_score]] <- 1 - percentile[missing_score]
  }
  out
}


ccc_bind_long_tables <- function(pieces) {
  pieces <- Filter(function(x) is.data.frame(x) && nrow(x) > 0L, pieces)
  if (length(pieces) == 0L) {
    return(data.frame())
  }
  common <- Reduce(union, lapply(pieces, colnames))
  pieces <- lapply(pieces, function(x) {
    missing <- setdiff(common, colnames(x))
    for (nm in missing) {
      x[[nm]] <- NA
    }
    x[, common, drop = FALSE]
  })
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  out
}
