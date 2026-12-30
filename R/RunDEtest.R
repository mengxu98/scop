NULL

run_pairwise_de <- function(
  method,
  count_matrix,
  condition,
  condition1 = NULL,
  condition2 = NULL,
  only.pos = FALSE,
  logfc.threshold = 0,
  p.adjust.method = "BH",
  sample_data = NULL,
  design = NULL,
  contrast = NULL
) {
  if (
    identical(method, "de_edgeR_qlf") && RunDEtestCheckDesign(design, contrast)
  ) {
    out <- RunDEtest_edgeR(
      count_matrix,
      condition,
      condition1,
      condition2,
      only.pos,
      logfc.threshold,
      p.adjust.method,
      sample_data,
      design,
      contrast
    )
    model <- attr(out, "edgeR_model")
    attr(out, "edgeR_model") <- NULL
    return(list(
      status = "success",
      reason = NULL,
      results = out,
      details = list(
        condition_pair = model$condition_pair,
        edgeR_model = model
      ),
      parameters = list(
        only.pos = only.pos,
        logfc.threshold = logfc.threshold,
        p.adjust.method = p.adjust.method,
        design = model$formula,
        contrast = model$contrast
      )
    ))
  }
  check_r(
    switch(
      method,
      de_limma_voom = c("limma", "edgeR"),
      de_edgeR_qlf = "edgeR",
      de_DESeq2 = "DESeq2"
    ),
    verbose = FALSE
  )
  test_fun <- switch(
    method,
    de_limma_voom = RunDEtest_limma,
    de_edgeR_qlf = RunDEtest_edgeR,
    de_DESeq2 = RunDEtest_DESeq2
  )

  pair <- tryCatch(
    resolve_condition_pair(
      condition = condition,
      condition1 = condition1,
      condition2 = condition2,
      strict_two_levels = TRUE
    ),
    error = function(e) e
  )
  if (inherits(pair, "error")) {
    return(list(
      status = "failed",
      reason = pair$message,
      results = data.frame(),
      details = list(),
      parameters = list()
    ))
  }

  if (identical(method, "de_DESeq2")) {
    cond <- as.character(condition)
    keep <- cond %in% c(pair$condition1, pair$condition2)
    count_use <- as.matrix(count_matrix[, keep, drop = FALSE])
    cond_use <- factor(cond[keep], levels = c(pair$condition1, pair$condition2))
    if (ncol(count_use) < 2 || any(table(cond_use) < 2)) {
      return(list(
        status = "failed",
        reason = "DESeq2 requires at least 2 samples per condition.",
        details = list(condition_pair = pair),
        results = data.frame(),
        parameters = list()
      ))
    }

    count_matrix <- count_use
    condition <- cond_use
  }

  out <- tryCatch(
    test_fun(
      count_matrix = count_matrix,
      condition = condition,
      condition1 = pair$condition1,
      condition2 = pair$condition2,
      only.pos = only.pos,
      logfc.threshold = logfc.threshold,
      p.adjust.method = p.adjust.method
    ),
    error = function(e) e
  )
  if (inherits(out, "error")) {
    return(list(
      status = "failed",
      reason = out$message,
      results = data.frame(),
      details = list(),
      parameters = list()
    ))
  }

  list(
    status = "success",
    reason = NULL,
    results = if (is.null(out) || nrow(out) == 0) data.frame() else out,
    details = list(condition_pair = pair),
    parameters = list(
      only.pos = only.pos,
      logfc.threshold = logfc.threshold,
      p.adjust.method = p.adjust.method
    )
  )
}

RunDream <- function(
  count_matrix,
  condition,
  sample_data = NULL,
  condition1 = NULL,
  condition2 = NULL,
  dream_formula = NULL,
  only.pos = FALSE,
  logfc.threshold = 0,
  p.adjust.method = "BH",
  verbose = TRUE
) {
  check_r(c("variancePartition", "limma", "edgeR"), verbose = FALSE)

  pair <- tryCatch(
    resolve_condition_pair(
      condition = condition,
      condition1 = condition1,
      condition2 = condition2,
      strict_two_levels = TRUE
    ),
    error = function(e) e
  )
  if (inherits(pair, "error")) {
    return(list(
      status = "failed",
      reason = pair$message,
      results = data.frame(),
      details = list(),
      parameters = list()
    ))
  }

  cond <- as.character(condition)
  keep <- cond %in% c(pair$condition1, pair$condition2)
  count_use <- as.matrix(count_matrix[, keep, drop = FALSE])
  cond_use <- factor(cond[keep], levels = c(pair$condition1, pair$condition2))
  if (ncol(count_use) < 2 || any(table(cond_use) < 2)) {
    return(list(
      status = "failed",
      reason = "dream requires at least 2 samples per condition.",
      details = list(condition_pair = pair),
      results = data.frame(),
      parameters = list()
    ))
  }

  if (!is.null(sample_data)) {
    if (is.null(rownames(sample_data)) || any(rownames(sample_data) == "")) {
      return(list(
        status = "failed",
        reason = "{.arg sample_data} must contain row names matching sample IDs.",
        results = data.frame(),
        details = list(),
        parameters = list()
      ))
    }
    if (!all(colnames(count_use) %in% rownames(sample_data))) {
      return(list(
        status = "failed",
        reason = "{.arg sample_data} row names must cover all bulk sample IDs.",
        results = data.frame(),
        details = list(),
        parameters = list()
      ))
    }
  }

  if (is.null(dream_formula)) {
    dream_formula <- stats::as.formula("~ condition")
  } else if (is.character(dream_formula) && length(dream_formula) == 1) {
    dream_formula <- stats::as.formula(dream_formula)
  }
  if (!inherits(dream_formula, "formula")) {
    return(list(
      status = "failed",
      reason = "{.arg dream_formula} must be a formula or a one-length character.",
      results = data.frame(),
      details = list(),
      parameters = list()
    ))
  }
  if (!"condition" %in% all.vars(dream_formula)) {
    return(list(
      status = "failed",
      reason = "{.arg dream_formula} must include the {.val condition} term.",
      results = data.frame(),
      details = list(),
      parameters = list()
    ))
  }

  out <- tryCatch(
    RunDEtest_dream(
      count_matrix = count_use,
      condition = cond_use,
      condition1 = pair$condition1,
      condition2 = pair$condition2,
      sample_data = sample_data,
      dream_formula = dream_formula,
      only.pos = only.pos,
      logfc.threshold = logfc.threshold,
      p.adjust.method = p.adjust.method
    ),
    error = function(e) e
  )
  if (inherits(out, "error")) {
    return(list(
      status = "failed",
      reason = out$message,
      results = data.frame(),
      details = list(),
      parameters = list()
    ))
  }
  if (is.null(out) || nrow(out) == 0) {
    return(list(
      status = "success",
      reason = NULL,
      results = data.frame(),
      details = list(condition_pair = pair),
      parameters = list(
        dream_formula = deparse(dream_formula),
        only.pos = only.pos,
        logfc.threshold = logfc.threshold,
        p.adjust.method = p.adjust.method
      )
    ))
  }

  list(
    status = "success",
    reason = NULL,
    results = out,
    details = list(condition_pair = pair),
    parameters = list(
      dream_formula = deparse(dream_formula),
      only.pos = only.pos,
      logfc.threshold = logfc.threshold,
      p.adjust.method = p.adjust.method
    )
  )
}

dispatch_de <- function(
  ctx,
  method_name,
  condition1 = NULL,
  condition2 = NULL,
  de_markers_type = "single",
  de_args = list(),
  verbose = TRUE
) {
  method_fun <- switch(
    method_name,
    de_limma_voom = run_pairwise_de,
    de_edgeR_qlf = run_pairwise_de,
    de_DESeq2 = run_pairwise_de,
    de_dream = RunDream
  )
  if (is.null(method_fun)) {
    log_message(
      paste0("Unsupported DE method: ", method_name),
      message_type = "error"
    )
  }

  explicit_design <- !is.null(de_args$design) || !is.null(de_args$contrast)
  if (explicit_design && !length(ctx$counts_by_group)) {
    log_message(
      "No bulk sample groups participate in the explicit edgeR comparison; check group.by metadata.",
      message_type = "error"
    )
  }
  per_group <- list()
  results_list <- list()
  fail_messages <- character(0)

  for (grp in names(ctx$counts_by_group)) {
    condition_vec <- ctx$condition_by_group[[grp]]
    comparison_specs <- tryCatch(
      prepare_de_comparisons(
        condition = condition_vec,
        condition1 = condition1,
        condition2 = condition2,
        markers_type = de_markers_type
      ),
      error = function(e) e
    )
    if (inherits(comparison_specs, "error")) {
      if (explicit_design) {
        stop(conditionMessage(comparison_specs), call. = FALSE)
      }
      fail_messages <- c(
        fail_messages,
        paste0(grp, ": ", comparison_specs$message)
      )
      next
    }

    group_bundles <- list()
    for (spec in comparison_specs) {
      args <- utils::modifyList(
        list(
          count_matrix = ctx$counts_by_group[[grp]],
          condition = spec$condition,
          sample_data = ctx$sample_meta_by_group[[grp]],
          condition1 = spec$condition1,
          condition2 = spec$condition2,
          verbose = verbose
        ),
        de_args
      )
      if (!identical(method_name, "de_dream")) {
        args$method <- method_name
        if (!identical(method_name, "de_edgeR_qlf")) {
          args[c("sample_data", "design", "contrast")] <- NULL
        }
      }
      bundle <- tryCatch(
        invoke_fun(
          method_fun,
          args[names(args) %in% names(formals(method_fun))]
        ),
        error = function(e) {
          if (explicit_design) {
            stop(conditionMessage(e), call. = FALSE)
          }
          list(
            status = "failed",
            reason = e$message,
            results = data.frame(),
            details = list(),
            parameters = list()
          )
        }
      )
      if (!is.list(bundle) || is.null(bundle$status)) {
        bundle <- list(
          status = "failed",
          reason = "Method did not return a valid bundle.",
          results = data.frame(),
          details = list(),
          parameters = list()
        )
      }
      group_bundles[[spec$label]] <- bundle

      if (identical(bundle$status, "success")) {
        df <- as.data.frame(bundle$results)
        if (nrow(df) > 0) {
          if (!"gene" %in% colnames(df)) {
            df$gene <- rownames(df)
          }
          df$group1 <- grp
          df$group2 <- if (explicit_design) {
            bundle$details$edgeR_model$positive_direction
          } else {
            spec$label
          }
          df$comparison <- compose_comparison_label(grp, unique(df$group2))
          df$method <- method_name
          results_list[[paste0(
            grp,
            "::",
            spec$label
          )]] <- coerce_de_schema(df)
        }
      } else {
        fail_messages <- c(
          fail_messages,
          paste0(grp, "[", spec$label, "]: ", bundle$reason %||% "failed")
        )
      }
    }

    per_group[[grp]] <- list(
      markers_type = de_markers_type,
      comparisons = group_bundles
    )
  }

  results <- if (length(results_list) == 0) {
    data.frame(
      gene = character(),
      group1 = character(),
      group2 = character(),
      avg_log2FC = numeric(),
      p_val = numeric(),
      p_val_adj = numeric(),
      method = character(),
      stringsAsFactors = FALSE
    )
  } else {
    out <- do.call(rbind, results_list)
    rownames(out) <- NULL
    out
  }

  success <- nrow(results) > 0 || (explicit_design && !length(fail_messages))
  bundle <- list(
    status = if (success) "success" else "failed",
    reason = if (success) NULL else paste(fail_messages, collapse = "; "),
    details = list(groups = per_group),
    parameters = list(method = method_name, de_markers_type = de_markers_type),
    results = results
  )
  if (success) {
    bundle[c("status", "reason", "results", "details", "parameters")]
  } else {
    bundle
  }
}

build_context <- function(
  mode = c("pure_bulk"),
  bulk_se,
  condition.by = NULL,
  group.by = NULL,
  bulk_assay = "counts"
) {
  mode <- match.arg(mode)
  if (!methods::is(bulk_se, "SummarizedExperiment")) {
    log_message(
      "{.arg bulk_se} must be a {.cls SummarizedExperiment}",
      message_type = "error"
    )
  }
  assay_names <- SummarizedExperiment::assayNames(bulk_se)
  if (!bulk_assay %in% assay_names) {
    log_message(
      "{.arg bulk_assay} must be one of {.val {assay_names}}",
      message_type = "error"
    )
  }

  counts <- SummarizedExperiment::assay(bulk_se, bulk_assay)
  if (!inherits(counts, c("matrix", "Matrix"))) {
    counts <- as.matrix(counts)
  }
  sample_meta <- as.data.frame(SummarizedExperiment::colData(bulk_se))
  if (is.null(rownames(sample_meta)) || any(!nzchar(rownames(sample_meta)))) {
    rownames(sample_meta) <- colnames(counts)
  }

  if (is.null(group.by)) {
    group_factor <- factor(rep("all", ncol(counts)), levels = "all")
  } else {
    if (!group.by %in% colnames(sample_meta)) {
      log_message(
        "{.arg group.by} must be present in {.arg colData(bulk_se)}",
        message_type = "error"
      )
    }
    group_factor <- factor(sample_meta[[group.by]])
  }

  condition <- NULL
  if (!is.null(condition.by)) {
    if (!condition.by %in% colnames(sample_meta)) {
      log_message(
        "{.arg condition.by} must be present in {.arg colData(bulk_se)}",
        message_type = "error"
      )
    }
    condition <- factor(sample_meta[[condition.by]])
  }

  group_levels <- levels(group_factor)
  counts_by_group <- stats::setNames(
    vector("list", length(group_levels)),
    group_levels
  )
  condition_by_group <- stats::setNames(
    vector("list", length(group_levels)),
    group_levels
  )
  sample_meta_by_group <- stats::setNames(
    vector("list", length(group_levels)),
    group_levels
  )

  for (grp in group_levels) {
    keep <- !is.na(group_factor) & group_factor == grp
    counts_by_group[[grp]] <- counts[, keep, drop = FALSE]
    sample_meta_by_group[[grp]] <- sample_meta[keep, , drop = FALSE]
    condition_by_group[[grp]] <- if (is.null(condition)) {
      NULL
    } else {
      condition[keep]
    }
  }

  list(
    mode = mode,
    counts_global = counts,
    sample_meta = sample_meta,
    condition_global = condition,
    group_global = group_factor,
    counts_by_group = counts_by_group,
    condition_by_group = condition_by_group,
    sample_meta_by_group = sample_meta_by_group
  )
}

resolve_condition_pair <- function(
  condition,
  condition1 = NULL,
  condition2 = NULL,
  strict_two_levels = FALSE
) {
  condition <- factor(condition)
  levels_use <- levels(droplevels(condition))
  if (length(levels_use) < 2L) {
    log_message(
      "At least two condition levels are required.",
      message_type = "error"
    )
  }
  if (
    isTRUE(strict_two_levels) &&
      length(levels_use) != 2L &&
      (is.null(condition1) || is.null(condition2))
  ) {
    log_message(
      "Exactly two condition levels are required unless condition1 and condition2 are provided.",
      message_type = "error"
    )
  }
  condition1 <- condition1 %||% levels_use[[1]]
  condition2 <- condition2 %||% levels_use[[2]]
  if (!all(c(condition1, condition2) %in% levels_use)) {
    log_message(
      "condition1 and condition2 must be present in condition.",
      message_type = "error"
    )
  }
  if (identical(condition1, condition2)) {
    log_message(
      "condition1 and condition2 must be different.",
      message_type = "error"
    )
  }
  list(condition1 = condition1, condition2 = condition2)
}

compose_comparison_label <- function(group, comparison) {
  if (identical(group, "all")) {
    return(as.character(comparison))
  }
  paste(group, comparison, sep = "_")
}

prepare_de_comparisons <- function(
  condition,
  condition1 = NULL,
  condition2 = NULL,
  markers_type = "single"
) {
  markers_type <- normalize_de_markers_type(markers_type)
  cond <- as.character(condition)
  cond_use <- cond[!is.na(cond)]
  levels_use <- unique(cond_use)

  if (identical(markers_type, "single")) {
    pair <- resolve_condition_pair(
      condition = cond,
      condition1 = condition1,
      condition2 = condition2,
      strict_two_levels = TRUE
    )
    return(list(list(
      condition = cond,
      condition1 = pair$condition1,
      condition2 = pair$condition2,
      label = paste0(pair$condition2, "_vs_", pair$condition1)
    )))
  }

  if (length(levels_use) < 2) {
    log_message(
      "At least two condition levels are required for DE comparison.",
      message_type = "error"
    )
  }

  if (identical(markers_type, "all")) {
    return(lapply(levels_use, function(lv) {
      cond_binary <- ifelse(!is.na(cond) & cond == lv, lv, "others")
      list(
        condition = cond_binary,
        condition1 = "others",
        condition2 = lv,
        label = paste0(lv, "_vs_others")
      )
    }))
  }

  pairs <- utils::combn(levels_use, 2, simplify = FALSE)
  lapply(pairs, function(pr) {
    list(
      condition = cond,
      condition1 = pr[[1]],
      condition2 = pr[[2]],
      label = paste0(pr[[2]], "_vs_", pr[[1]])
    )
  })
}

normalize_de_markers_type <- function(markers_type) {
  if (!is.character(markers_type) || length(markers_type) != 1) {
    log_message(
      "{.arg de_markers_type} must be a single string.",
      message_type = "error"
    )
  }
  key <- gsub("[^a-z]", "", tolower(markers_type))
  map <- c(
    single = "single",
    all = "all",
    onevsrest = "all",
    onevsall = "all",
    paired = "paired",
    pairwise = "paired"
  )
  out <- unname(map[[key]])
  if (is.null(out) || is.na(out)) {
    log_message(
      "Unsupported {.arg de_markers_type}. Use one of {.val single}, {.val all}, or {.val paired}.",
      message_type = "error"
    )
  }
  out
}

coerce_de_schema <- function(df) {
  if (is.null(df) || nrow(df) == 0) {
    return(data.frame(
      gene = character(),
      group1 = character(),
      group2 = character(),
      avg_log2FC = numeric(),
      p_val = numeric(),
      p_val_adj = numeric(),
      method = character(),
      stringsAsFactors = FALSE
    ))
  }
  if (!"gene" %in% colnames(df)) {
    df$gene <- rownames(df)
  }
  required <- c(
    "group1",
    "group2",
    "avg_log2FC",
    "p_val",
    "p_val_adj",
    "method"
  )
  missing <- setdiff(required, colnames(df))
  if (length(missing) > 0) {
    for (nm in missing) {
      if (nm %in% c("avg_log2FC", "p_val", "p_val_adj")) {
        df[[nm]] <- NA_real_
      } else {
        df[[nm]] <- NA_character_
      }
    }
  }
  keep <- c(
    "gene",
    "group1",
    "group2",
    "avg_log2FC",
    "p_val",
    "p_val_adj",
    "method"
  )
  optional <- intersect(
    c(
      "pct.1",
      "pct.2",
      "ave_expr",
      "comparison",
      "F",
      "p_val_BH",
      "feature",
      "feature_type",
      "chromosome",
      "start",
      "end",
      "genome",
      "coordinate_system"
    ),
    colnames(df)
  )
  out <- df[, c(keep, optional), drop = FALSE]
  rownames(out) <- NULL
  out
}

filter_de_results <- function(de_results, DE_threshold) {
  de_results <- detest_res(de_results)
  if (nrow(de_results) == 0) {
    return(de_results)
  }

  if ("pct.1" %in% colnames(de_results) && "pct.2" %in% colnames(de_results)) {
    de_results[["diff_pct"]] <- de_results[["pct.1"]] - de_results[["pct.2"]]
  }
  if ("p_val_adj" %in% colnames(de_results)) {
    de_results[["minus_log10padj"]] <- -log10(de_results[["p_val_adj"]])
    de_results[["-log10padj"]] <- de_results[["minus_log10padj"]]
  }

  keep <- tryCatch(
    with(de_results, eval(rlang::parse_expr(DE_threshold))),
    error = function(e) {
      log_message(
        paste0(
          "Failed to evaluate {.arg DE_threshold}: ",
          conditionMessage(e)
        ),
        message_type = "error"
      )
    }
  )
  keep <- keep %in% TRUE
  de_results[keep, , drop = FALSE]
}

prepare_de_for_pathway <- function(de_results, require_score = FALSE) {
  de_results <- detest_res(de_results)
  if (nrow(de_results) == 0) {
    return(de_results[0, , drop = FALSE])
  }
  if (!"gene" %in% colnames(de_results)) {
    log_message(
      "Cannot find {.field gene} in DEtest results.",
      message_type = "error"
    )
  }
  if (isTRUE(require_score) && !"avg_log2FC" %in% colnames(de_results)) {
    log_message(
      "Cannot find {.field avg_log2FC} in DEtest results for GSEA.",
      message_type = "error"
    )
  }

  comparison <- rep(NA_character_, nrow(de_results))
  if ("comparison" %in% colnames(de_results)) {
    comparison <- as.character(de_results[["comparison"]])
  }
  missing_comparison <- is.na(comparison) | !nzchar(comparison)
  if (any(missing_comparison) && "group1" %in% colnames(de_results)) {
    comparison[missing_comparison] <- as.character(de_results[["group1"]])[
      missing_comparison
    ]
  }
  missing_comparison <- is.na(comparison) | !nzchar(comparison)
  if (any(missing_comparison) && "cluster" %in% colnames(de_results)) {
    comparison[missing_comparison] <- as.character(de_results[["cluster"]])[
      missing_comparison
    ]
  }
  missing_comparison <- is.na(comparison) | !nzchar(comparison)
  if (any(missing_comparison)) {
    comparison[missing_comparison] <- "All"
  }

  de_results[["comparison"]] <- comparison
  de_results <- de_results[
    !is.na(de_results[["gene"]]) & nzchar(as.character(de_results[["gene"]])),
    ,
    drop = FALSE
  ]
  if (isTRUE(require_score)) {
    de_results <- de_results[
      !is.na(de_results[["avg_log2FC"]]),
      ,
      drop = FALSE
    ]
  }
  de_results
}

#' Calculate expression fold change
#'
#' @param object Object containing expression data.
#' @param ... Arguments passed to other functions.
#' @return A data frame of fold-change statistics.
#' @export
FoldChange <- function(object, ...) {
  UseMethod("FoldChange")
}

#' @export
FoldChange.Seurat <- function(object, ...) {
  run <- utils::getFromNamespace("FoldChange.Seurat", "Seurat")
  if (any(vapply(object@assays, disk_assay_has_disk, logical(1L)))) {
    environment(run) <- list2env(
      list(FoldChange = disk_assay_fold_change),
      parent = environment(run)
    )
  }
  run(object = object, ...)
}

disk_assay_fold_change <- function(
  object,
  cells.1,
  cells.2,
  features,
  slot,
  pseudocount.use,
  mean.fxn,
  base,
  fc.name,
  norm.method
) {
  if (!disk_assay_has_disk(object, layers = slot)) {
    return(Seurat::FoldChange(
      object,
      cells.1 = cells.1,
      cells.2 = cells.2,
      features = features,
      slot = slot,
      pseudocount.use = pseudocount.use,
      mean.fxn = mean.fxn,
      base = base,
      fc.name = fc.name,
      norm.method = norm.method
    ))
  }
  x <- SeuratObject::GetAssayData(object, layer = slot)
  features <- features %||% rownames(x)
  if (
    is.null(mean.fxn) &&
      slot %in% c("counts", "data") &&
      (is.null(norm.method) || identical(norm.method, "LogNormalize")) &&
      identical(x@dtype, "uint32") &&
      is.character(features)
  ) {
    result <- RunDEtestSparseFoldChange(
      x,
      cells.1,
      cells.2,
      features,
      slot,
      pseudocount.use,
      base
    )
    if (!is.null(fc.name)) {
      names(result)[1L] <- fc.name
    }
    return(result)
  }
  fc <- get_namespace_fun("Seurat", "FoldChange.StdAssay")
  environment(fc) <- list2env(
    list(FoldChange = FoldChange.default),
    parent = environment(fc)
  )
  fc(
    object,
    cells.1 = cells.1,
    cells.2 = cells.2,
    features = features,
    slot = slot,
    pseudocount.use = pseudocount.use,
    mean.fxn = mean.fxn,
    base = base,
    fc.name = fc.name,
    norm.method = norm.method
  )
}

#' @export
FoldChange.default <- function(
  object,
  cells.1,
  cells.2,
  mean.fxn,
  fc.name,
  features = NULL,
  ...
) {
  features <- features %||% rownames(x = object)
  if (is_disk_matrix(object)) {
    selected <- unique(c(cells.1, cells.2))
    x <- disk_ensure_dgc(object, features = features, cells = selected)
    return(FoldChange.default(
      x,
      match(cells.1, selected),
      match(cells.2, selected),
      mean.fxn,
      fc.name
    ))
  }
  thresh.min <- 0
  pct.1 <- round(
    x = Matrix::rowSums(
      x = object[features, cells.1, drop = FALSE] > thresh.min,
      na.rm = TRUE
    ) /
      length(cells.1),
    digits = 3
  )
  pct.2 <- round(
    x = Matrix::rowSums(
      x = object[features, cells.2, drop = FALSE] > thresh.min,
      na.rm = TRUE
    ) /
      length(cells.2),
    digits = 3
  )
  data.1 <- mean.fxn(object[features, cells.1, drop = FALSE])
  data.2 <- mean.fxn(object[features, cells.2, drop = FALSE])
  fc <- (data.1 - data.2)
  fc.results <- as.data.frame(x = cbind(fc, pct.1, pct.2))
  colnames(fc.results) <- c(fc.name, "pct.1", "pct.2")
  return(fc.results)
}

PerformDE <- function(
  object,
  cells.1,
  cells.2,
  features,
  test.use,
  verbose,
  min.cells.feature,
  latent.vars,
  min.expression = 0,
  ...
) {
  if (
    !(test.use %in% c("negbinom", "poisson", "MAST", "LR")) &&
      !is.null(latent.vars)
  ) {
    log_message(
      "'latent.vars' is only used for the following tests: ",
      paste(c("negbinom", "poisson", "MAST", "LR"), collapse = ", "),
      message_type = "warning",
      verbose = verbose
    )
  }
  data.use <- object[
    features,
    c(cells.1, cells.2),
    drop = FALSE
  ]
  dense_data_use <- function() {
    data.use_dense <- as_matrix(data.use)
    data.use_dense[data.use_dense <= min.expression] <- NA
    data.use_dense
  }

  de.results <- switch(
    EXPR = test.use,
    "wilcox" = WilcoxDETest(
      data.use = data.use,
      cells.1 = cells.1,
      cells.2 = cells.2,
      min.expression = min.expression,
      verbose = verbose,
      ...
    ),
    "bimod" = get_namespace_fun(
      "Seurat",
      "DiffExpTest"
    )(
      data.use = dense_data_use(),
      cells.1 = cells.1,
      cells.2 = cells.2,
      verbose = verbose
    ),
    "roc" = get_namespace_fun(
      "Seurat",
      "MarkerTest"
    )(
      data.use = dense_data_use(),
      cells.1 = cells.1,
      cells.2 = cells.2,
      verbose = verbose
    ),
    "t" = get_namespace_fun(
      "Seurat",
      "DiffTTest"
    )(
      data.use = dense_data_use(),
      cells.1 = cells.1,
      cells.2 = cells.2,
      verbose = verbose
    ),
    "negbinom" = get_namespace_fun(
      "Seurat",
      "GLMDETest"
    )(
      data.use = dense_data_use(),
      cells.1 = cells.1,
      cells.2 = cells.2,
      min.cells = min.cells.feature,
      latent.vars = latent.vars,
      test.use = test.use,
      verbose = verbose
    ),
    "poisson" = get_namespace_fun(
      "Seurat",
      "GLMDETest"
    )(
      data.use = dense_data_use(),
      cells.1 = cells.1,
      cells.2 = cells.2,
      min.cells = min.cells.feature,
      latent.vars = latent.vars,
      test.use = test.use,
      verbose = verbose
    ),
    "MAST" = get_namespace_fun(
      "Seurat",
      "MASTDETest"
    )(
      data.use = dense_data_use(),
      cells.1 = cells.1,
      cells.2 = cells.2,
      latent.vars = latent.vars,
      verbose = verbose,
      ...
    ),
    "DESeq2" = get_namespace_fun(
      "Seurat",
      "DESeq2DETest"
    )(
      data.use = dense_data_use(),
      cells.1 = cells.1,
      cells.2 = cells.2,
      verbose = verbose,
      ...
    ),
    "LR" = get_namespace_fun(
      "Seurat",
      "LRDETest"
    )(
      data.use = dense_data_use(),
      cells.1 = cells.1,
      cells.2 = cells.2,
      latent.vars = latent.vars,
      verbose = verbose
    ),
    log_message(
      "Unknown test: {.pkg {test.use}}",
      message_type = "error"
    )
  )
  de.results
}

WilcoxDETest <- function(
  data.use,
  cells.1,
  cells.2,
  min.expression = 0,
  verbose = TRUE,
  cores = NULL,
  ...
) {
  cells <- c(cells.1, cells.2)
  if (!identical(colnames(data.use), cells) || anyDuplicated(cells)) {
    data.use <- data.use[, cells, drop = FALSE]
  }
  if (
    inherits(data.use, "sparseMatrix") &&
      isTRUE(min.expression >= 0)
  ) {
    p_val <- run_sparse_wilcox(
      x = data.use,
      n_group1 = length(cells.1),
      min.expression = min.expression,
      cores = cores
    )
    return(data.frame(
      p_val = p_val,
      row.names = names(p_val)
    ))
  }

  data.use <- as_matrix(data.use)
  data.use[data.use <= min.expression] <- NA
  group1_index <- match(unique(cells.1), colnames(data.use))
  check_r("limma", verbose = FALSE)
  p_val <- parallelize_fun(
    seq_len(nrow(data.use)),
    fun = function(x) {
      keep <- !is.na(data.use[x, ])
      j <- seq_len(sum(keep[group1_index]))
      statistics <- data.use[x, keep]
      min(
        2 *
          min(
            limma::rankSumTestWithCorrelation(
              index = j,
              statistics = statistics
            )
          ),
        1
      )
    }
  ) |>
    purrr::list_c()
  data.frame(
    p_val,
    row.names = rownames(data.use)
  )
}

RunDEtestCanReuseSymmetricWilcox <- function(
  test.use,
  layer,
  latent.vars,
  mean.fxn,
  norm.method,
  features,
  min.cells.feature,
  min.cells.group,
  pseudocount.use,
  extra_args
) {
  identical(test.use, "wilcox") &&
    is.null(latent.vars) &&
    is.null(mean.fxn) &&
    layer %in% c("data", "counts") &&
    identical(norm.method, "LogNormalize") &&
    (is.null(features) || is.character(features)) &&
    is.numeric(min.cells.feature) &&
    length(min.cells.feature) == 1L &&
    is.finite(min.cells.feature) &&
    is.numeric(min.cells.group) &&
    length(min.cells.group) == 1L &&
    is.finite(min.cells.group) &&
    is.numeric(pseudocount.use) &&
    length(pseudocount.use) == 1L &&
    is.finite(pseudocount.use) &&
    pseudocount.use > 0 &&
    length(extra_args) == 0L
}

add_marker_group_summary <- function(markers, distinct = FALSE) {
  gene <- markers$gene
  group <- markers$group1
  if (
    !is.character(gene) ||
      anyNA(gene) ||
      any(!nzchar(gene)) ||
      !is.factor(group) ||
      anyNA(levels(group)) ||
      any(!nzchar(levels(group)))
  ) {
    mat <- as.data.frame.matrix(table(gene, group))
    labels <- apply(mat, 1L, function(x) {
      paste0(colnames(mat)[x > 0], collapse = ";")
    })
    count <- if (distinct) {
      table(unique(data.frame(gene, group))$gene)
    } else {
      table(gene)
    }
    markers$test_group_number <- as.integer(count[gene])
    markers$test_group <- labels[gene]
    return(markers)
  }
  if (!length(gene)) {
    return(markers)
  }
  genes <- unique(gene)
  gene_id <- match(gene, genes)
  group_id <- as.integer(group)
  ord <- order(gene_id, group_id, na.last = TRUE, method = "radix")
  gid <- gene_id[ord]
  level <- group_id[ord]
  group_key <- level
  group_key[is.na(group_key)] <- nlevels(group) + 1L
  keep <- c(
    TRUE,
    gid[-1L] != gid[-length(gid)] |
      group_key[-1L] != group_key[-length(group_key)]
  )
  group_rows <- keep & !is.na(level)
  members <- split(
    levels(group)[level[group_rows]],
    factor(gid[group_rows], levels = seq_along(genes))
  )
  tags <- vapply(
    members,
    paste0,
    character(1L),
    collapse = ";",
    USE.NAMES = FALSE
  )
  n <- if (distinct) {
    tabulate(gid[keep], length(genes))
  } else {
    tabulate(gene_id, length(genes))
  }
  markers$test_group_number <- n[gene_id]
  markers$test_group <- tags[gene_id]
  markers
}

RunDEtestFindAllMarkers <- function(
  srt,
  assay,
  layer,
  cell_group,
  features,
  test.use,
  logfc.threshold,
  base,
  min.pct,
  min.diff.pct,
  min.cells.feature,
  min.cells.group,
  latent.vars,
  only.pos,
  norm.method,
  pseudocount.use,
  mean.fxn,
  p.adjust.method,
  cores = 1L,
  data.use = NULL,
  max.cells.per.ident = Inf,
  ...
) {
  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  disk_layer <- tryCatch(
    marker_get_data(srt, srt[[assay]], layer),
    error = function(e) NULL
  )
  is_disk <- inherits(disk_layer, "DiskMatrix")
  supported <- !marker_assay_is_chromatin(srt, assay) &&
    (identical(test.use, "wilcox") || (is_disk && identical(test.use, "t"))) &&
    identical(layer, "data") &&
    is.null(latent.vars) &&
    is.null(mean.fxn) &&
    identical(norm.method, "LogNormalize") &&
    identical(min.diff.pct, -Inf) &&
    isTRUE(base == 2) &&
    isTRUE(pseudocount.use == 1) &&
    is.numeric(min.cells.feature) &&
    length(min.cells.feature) == 1L &&
    is.finite(min.cells.feature) &&
    identical(as.numeric(min.cells.feature), 3) &&
    is.numeric(min.cells.group) &&
    length(min.cells.group) == 1L &&
    is.finite(min.cells.group) &&
    (is.null(features) || is.character(features)) &&
    length(list(...)) == 0L
  if (!isTRUE(supported)) {
    return(NULL)
  }

  presto_ready <- isTRUE(check_r("presto", install = FALSE, verbose = FALSE)[[
    "presto"
  ]])
  presto_fun <- if (presto_ready) get_namespace_fun("presto", "wilcoxauc")
  if (is_disk) {
    ctx <- marker_context(
      object = srt,
      assay = assay,
      slot = layer,
      base = base,
      fc.name = NULL,
      features = features,
      groups = cell_group
    )
    if (is.null(ctx) || length(ctx$labels) < 2L) {
      return(NULL)
    }
    markers <- marker_all_from_context(
      ctx = ctx,
      presto_fun = if (identical(test.use, "wilcox") && presto_ready) {
        "native_presto"
      } else {
        NULL
      },
      min.cells.group = min.cells.group,
      min.pct = min.pct,
      min.diff.pct = min.diff.pct,
      logfc.threshold = logfc.threshold,
      only.pos = only.pos,
      return.thresh = Inf,
      base = base,
      p.adjust.method = p.adjust.method,
      p.adjust.n = if (identical(test.use, "wilcox") && presto_ready) {
        nrow(srt[[assay]])
      } else {
        NULL
      },
      test.use = test.use
    )
    if (nrow(markers) == 0L) {
      return(markers)
    }
    markers[["group1"]] <- factor(
      as.character(markers[["cluster"]]),
      levels = ctx$labels
    )
    markers[["group2"]] <- "others"
    markers[["cluster"]] <- NULL
    return(markers[,
      c(
        "p_val",
        paste0("avg_log", base, "FC"),
        "pct.1",
        "pct.2",
        "p_val_adj",
        "gene",
        "group1",
        "group2"
      ),
      drop = FALSE
    ])
  }
  if (
    is.null(presto_fun) &&
      (!isTRUE(cores == 1L) ||
        !is.null(features) ||
        !isTRUE(min.pct > 0 && min.pct <= 1) ||
        isTRUE(check_r("limma", install = FALSE, verbose = FALSE)[["limma"]]))
  ) {
    return(NULL)
  }

  if (
    is.null(presto_fun) &&
      isTRUE(is.finite(logfc.threshold) && logfc.threshold > 0) &&
      identical(only.pos, TRUE) &&
      isTRUE(min.cells.group == 3L) &&
      identical(max.cells.per.ident, Inf)
  ) {
    sizes <- as.integer(table(cell_group))
    if (
      length(sizes) < 2L ||
        length(sizes) > 32L ||
        any(sizes < min.cells.group) ||
        any(pmax(sizes, sum(sizes) - sizes) < 50L)
    ) {
      return(NULL)
    }
    data <- RunDEtestBaseWilcoxData(srt, assay, data = data.use)
    if (
      is.null(data) ||
        !setequal(names(cell_group), colnames(data)) ||
        !identical(colnames(data), colnames(srt)) ||
        anyNA(cell_group)
    ) {
      return(NULL)
    }
    labels <- as.integer(cell_group[colnames(data)])
    grouped <- thisutils::sparse_group_stats(
      data,
      labels,
      length(sizes),
      transform = "expm1"
    )
    transposed <- Matrix::t(data)
    rest <- sparse_rest_expm1_sums(transposed, labels, length(sizes))
    rest_sizes <- ncol(data) - sizes
    fc <- log2(sweep(grouped$sum + 1, 2L, sizes, "/")) -
      log2(sweep(rest + 1, 2L, rest_sizes, "/"))
    pct1 <- round(sweep(grouped$detected, 2L, sizes, "/"), digits = 3)
    pct2 <- round(
      sweep(rowSums(grouped$detected) - grouped$detected, 2L, rest_sizes, "/"),
      digits = 3
    )
    keep <- lapply(seq_along(sizes), function(i) {
      which(pmax(pct1[, i], pct2[, i]) >= min.pct & fc[, i] >= logfc.threshold)
    })
    if (any(lengths(keep) == 0L)) {
      return(NULL)
    }
    set.seed(1)
    p <- wilcox_rank_sum_by_group_sparse(
      transposed,
      labels,
      length(sizes),
      reference = marker_tail_reference(RunDEtestBaseWilcoxReference())
    )
    return(do.call(
      rbind,
      lapply(seq_along(sizes), function(i) {
        j <- keep[[i]]
        j <- j[order(p[j, i], -abs(pct1[j, i] - pct2[j, i]))]
        data.frame(
          p_val = marker_probabilities(p[j, i]),
          avg_log2FC = fc[j, i],
          pct.1 = pct1[j, i],
          pct.2 = pct2[j, i],
          p_val_adj = marker_adjust(p[j, i], method = p.adjust.method),
          gene = rownames(data)[j],
          group1 = levels(cell_group)[i],
          group2 = "others"
        )
      })
    ))
  }
  if (
    is.null(presto_fun) && (!isTRUE(logfc.threshold == 0) || isTRUE(only.pos))
  ) {
    return(NULL)
  }

  ctx <- marker_context(
    object = srt,
    assay = assay,
    slot = layer,
    base = base,
    fc.name = NULL,
    features = features,
    groups = cell_group
  )
  if (
    is.null(ctx) ||
      (is.null(presto_fun) &&
        (length(ctx$labels) < 2L ||
          any(ctx$sizes < max(50L, min.cells.group)) ||
          ctx$cells != ncol(srt[[assay]]) ||
          ctx$cells > 100000L ||
          any(ctx$data@x > log(.Machine$double.xmax) - log(ctx$cells))))
  ) {
    return(NULL)
  }

  markers <- marker_all_from_context(
    ctx = ctx,
    presto_fun = if (!is.null(presto_fun)) "native_presto",
    min.cells.group = min.cells.group,
    min.pct = min.pct,
    min.diff.pct = min.diff.pct,
    logfc.threshold = logfc.threshold,
    only.pos = only.pos,
    return.thresh = Inf,
    base = base,
    p.adjust.method = p.adjust.method,
    p.adjust.n = if (is.null(presto_fun)) NULL else nrow(srt[[assay]])
  )
  if (nrow(markers) == 0L) {
    return(markers)
  }
  markers[["group1"]] <- factor(
    as.character(markers[["cluster"]]),
    levels = ctx$labels
  )
  markers[["group2"]] <- "others"
  markers[["cluster"]] <- NULL
  markers[,
    c(
      "p_val",
      paste0("avg_log", base, "FC"),
      "pct.1",
      "pct.2",
      "p_val_adj",
      "gene",
      "group1",
      "group2"
    ),
    drop = FALSE
  ]
}

RunDEtestPairedWilcox <- function(
  args,
  pairs,
  cell_index,
  cores,
  verbose,
  data.use = NULL
) {
  if (
    !identical(class(args$object)[[1L]], "Seurat") ||
      !identical(args$layer, "data") ||
      !isTRUE(args$base == 2) ||
      !isTRUE(is.finite(args$logfc.threshold)) ||
      !identical(args$max.cells.per.ident, Inf) ||
      marker_assay_is_chromatin(args$object, args$assay)
  ) {
    return(NULL)
  }
  presto_ready <- isTRUE(check_r("presto", install = FALSE, verbose = FALSE)[[
    "presto"
  ]])
  presto_fun <- if (presto_ready) get_namespace_fun("presto", "wilcoxauc")
  disk_layer <- if (inherits(data.use, "DiskMatrix")) {
    data.use
  } else {
    tryCatch(
      marker_get_data(args$object, args$object[[args$assay]], args$layer),
      error = function(e) NULL
    )
  }
  if (inherits(disk_layer, "DiskMatrix")) {
    features <- args$features %||% rownames(disk_layer)
    if (!all(features %in% rownames(disk_layer))) {
      return(NULL)
    }
    data_sub <- if (identical(features, rownames(disk_layer))) {
      disk_layer
    } else {
      disk_layer[features, , drop = FALSE]
    }
    grp_names <- names(cell_index)
    all_cells <- unlist(cell_index, use.names = FALSE)
    grp_vec <- factor(
      rep(grp_names, lengths(cell_index)),
      levels = grp_names
    )
    gs_all <- thismatrix::disk_group_stats(
      data_sub[, all_cells, drop = FALSE],
      groups = grp_vec,
      compute_expm1 = TRUE
    )
    sizes <- as.numeric(gs_all$n_cells)
    means <- log(
      sweep(gs_all$sum_expm1 + args$pseudocount.use, 2L, pmax(sizes, 1), "/"),
      base = args$base
    )
    pct <- round(sweep(gs_all$nnz, 2L, pmax(sizes, 1), "/"), digits = 3)
    return(lapply(seq_len(ncol(pairs)), function(i) {
      g1 <- pairs[1L, i]
      g2 <- pairs[2L, i]
      cells1 <- cell_index[[g1]]
      cells2 <- cell_index[[g2]]
      if (
        length(cells1) < args$min.cells.group ||
          length(cells2) < args$min.cells.group
      ) {
        return(list(group1 = g1, group2 = g2, markers = NULL))
      }
      a <- match(g1, grp_names)
      b <- match(g2, grp_names)
      delta <- means[, a] - means[, b]
      pct1 <- pct[, a]
      pct2 <- pct[, b]
      alpha_min <- pmax(pct1, pct2)
      alpha_diff <- alpha_min - pmin(pct1, pct2)
      keep <- which(
        alpha_min >= args$min.pct &
          alpha_diff >= args$min.diff.pct &
          abs(delta) >= args$logfc.threshold
      )
      if (!length(keep)) {
        return(list(group1 = g1, group2 = g2, markers = NULL))
      }
      fc_res <- data.frame(
        avg_log2FC = delta[keep],
        pct.1 = pct1[keep],
        pct.2 = pct2[keep],
        row.names = features[keep]
      )
      pair_mat <- data_sub[keep, c(cells1, cells2), drop = FALSE]
      pair_grp <- factor(
        c(rep("Group1", length(cells1)), rep("Group2", length(cells2))),
        levels = c("Group1", "Group2")
      )
      ref_code <- if (is.null(presto_fun)) {
        RunDEtestDiskWilcoxReference(ncol(pair_mat))
      } else {
        RunDEtestPrestoReference()
      }
      p_val <- if (
        ref_code %in% c(1L, 2L) && max(length(cells1), length(cells2)) < 50L
      ) {
        m <- length(cells1)
        j <- seq_len(m)
        pair_dense <- as.matrix(pair_mat)
        apply(pair_dense, 1L, function(x) {
          stats::wilcox.test(x[j], x[-j])$p.value
        })
      } else {
        marker_disk_wilcox(pair_mat, groups = pair_grp, reference = ref_code)[,
          1L
        ]
      }
      names(p_val) <- features[keep]
      markers <- RunDEtestSparseWilcoxResult(
        p_val,
        fc_res,
        nrow(disk_layer),
        TRUE
      )
      list(group1 = g1, group2 = g2, markers = markers)
    }))
  }
  native <- is.null(presto_fun)
  if (native) {
    sizes <- lengths(cell_index)
    if (
      !isTRUE(cores == 1L) ||
        any(sizes < 50L) ||
        !is.null(args$features) ||
        !isTRUE(args$pseudocount.use == 1) ||
        !isTRUE(args$logfc.threshold > 0) ||
        !isTRUE(args$min.pct > 0 && args$min.pct <= 1) ||
        !identical(args$min.diff.pct, -Inf) ||
        !isTRUE(args$min.cells.group == 3L) ||
        !isTRUE(args$min.cells.feature == 3L) ||
        isTRUE(check_r("limma", install = FALSE, verbose = FALSE)[["limma"]])
    ) {
      return(NULL)
    }
    data <- RunDEtestBaseWilcoxData(args$object, args$assay, data = data.use)
    all_cells <- unlist(cell_index, use.names = FALSE)
    if (
      is.null(data) ||
        !identical(colnames(data), colnames(args$object)) ||
        anyDuplicated(all_cells) ||
        !setequal(all_cells, colnames(data))
    ) {
      return(NULL)
    }
    group_codes <- stats::setNames(rep(seq_along(sizes), sizes), all_cells)
    group_codes <- unname(group_codes[colnames(data)])
    grouped <- thisutils::sparse_group_stats(
      data,
      group_codes,
      length(sizes),
      transform = "expm1"
    )
    labels <- rownames(data)
    means <- log(
      sweep(grouped$sum + args$pseudocount.use, 2L, sizes, "/"),
      base = args$base
    )
    pct <- round(sweep(grouped$detected, 2L, sizes, "/"), digits = 3)
    pair_ids <- matrix(match(pairs, names(cell_index)), nrow = 2L)
    plans <- lapply(seq_len(ncol(pair_ids)), function(i) {
      a <- pair_ids[1L, i]
      b <- pair_ids[2L, i]
      delta <- means[, a] - means[, b]
      pct1 <- pct[, a]
      pct2 <- pct[, b]
      keep <- which(
        pmax(pct1, pct2) >= args$min.pct & abs(delta) >= args$logfc.threshold
      )
      if (!length(keep)) {
        return(NULL)
      }
      list(
        features = labels[keep],
        feature_ids = unname(keep),
        feature_count = length(labels),
        fc.results = data.frame(
          avg_log2FC = delta[keep],
          pct.1 = pct1[keep],
          pct.2 = pct2[keep],
          row.names = labels[keep]
        )
      )
    })
    set.seed(1)
    feature_ids <- lapply(plans, function(plan) as.integer(plan$feature_ids))
    p_values <- wilcox_rank_sum_by_pair_sparse(
      Matrix::t(data),
      group_codes,
      length(cell_index),
      pair_ids,
      feature_ids,
      reference = marker_tail_reference(RunDEtestBaseWilcoxReference())
    )
  } else {
    data <- GetAssayData5(args$object, assay = args$assay, layer = args$layer)
    features <- args$features %||% rownames(data)
    group_stats <- if (all(features %in% rownames(data))) {
      lapply(cell_index, function(cells) {
        if (length(cells) < 3L) {
          return(NULL)
        }
        RunDEtestSparseGroupStats(
          object = data,
          features = features,
          cells = cells,
          layer = args$layer,
          pseudocount.use = args$pseudocount.use,
          base = args$base
        )
      })
    }
    plan_args <- args[intersect(
      names(args),
      names(formals(RunDEtestSparseWilcoxMarkers))
    )]
    plan_args$srt <- args$object
    plan_args["presto_fun"] <- list(presto_fun)
    plan_args$random.seed <- 1
    plan_args$only.pos <- FALSE
    plan_args$defer <- TRUE
    plan_args$data.use <- data
    plans <- lapply(seq_len(ncol(pairs)), function(i) {
      cells1 <- cell_index[[pairs[1, i]]]
      cells2 <- cell_index[[pairs[2, i]]]
      if (length(cells1) < 3 || length(cells2) < 3) {
        return(NULL)
      }
      plan_args$cells.1 <- cells1
      plan_args$cells.2 <- cells2
      plan_args$group.stats <- unname(group_stats[pairs[, i]])
      do.call(RunDEtestSparseWilcoxMarkers, plan_args)
    })
    worker_plans <- lapply(plans, function(plan) {
      if (is.null(plan) || is.data.frame(plan)) {
        NULL
      } else {
        plan[c("features", "cells.1", "cells.2")]
      }
    })
    load_backend <- !isTRUE(cores == 1L)
    library_paths <- .libPaths()
    make_worker <- function(
      data,
      plans,
      nonnegative,
      native_pair,
      presto_fun,
      load_backend,
      library_paths
    ) {
      function(i) {
        plan <- plans[[i]]
        if (is.null(plan)) {
          return(NULL)
        }
        if (load_backend) {
          .libPaths(library_paths)
          presto_fun <- thisutils::get_namespace_fun("presto", "wilcoxauc")
        }
        data_use <- data[
          plan$features,
          c(plan$cells.1, plan$cells.2),
          drop = FALSE
        ]
        group <- factor(
          c(
            rep("Group1", length(plan$cells.1)),
            rep("Group2", length(plan$cells.2))
          ),
          levels = c("Group1", "Group2")
        )
        if (inherits(data_use, "dgCMatrix") && nonnegative(data_use@x)) {
          return(native_pair(data_use, group))
        }
        result <- presto_fun(X = data_use, y = group, verbose = FALSE)
        result <- result[result$group == "Group1", , drop = FALSE]
        p_val <- result$pval[match(plan$features, result$feature)]
        names(p_val) <- plan$features
        p_val
      }
    }
    environment(make_worker) <- baseenv()
    worker <- do.call(
      make_worker,
      list(
        data = data,
        plans = worker_plans,
        nonnegative = dgc_all_finite_nonneg_cpp,
        native_pair = marker_presto_pair,
        presto_fun = presto_fun,
        load_backend = load_backend,
        library_paths = library_paths
      )
    )
    p_values <- NULL
    if (
      isTRUE(cores == 1L) &&
        ncol(pairs) > 1L &&
        inherits(data, "dgCMatrix") &&
        ncol(data) <= 100000L &&
        identical(as.character(utils::packageVersion("presto")), "1.1.0")
    ) {
      all_cells <- unlist(cell_index, use.names = FALSE)
      if (!anyDuplicated(all_cells) && setequal(all_cells, colnames(data))) {
        group_idx <- match(colnames(data), all_cells)
        codes <- rep(seq_along(cell_index), lengths(cell_index))[group_idx]
        req <- lapply(worker_plans, function(plan) {
          if (is.null(plan)) integer() else match(plan$features, rownames(data))
        })
        pair_ids <- matrix(match(pairs, names(cell_index)), nrow = 2L)
        p_values <- wilcox_rank_sum_by_pair_sparse(
          Matrix::t(data),
          codes,
          length(cell_index),
          pair_ids,
          req,
          reference = marker_tail_reference(3L)
        )
        if (length(p_values) == ncol(pairs)) {
          p_values <- Map(
            function(p, plan) {
              if (is.null(plan)) NULL else stats::setNames(p, plan$features)
            },
            p_values,
            worker_plans
          )
        } else {
          p_values <- NULL
        }
      }
    }
    if (is.null(p_values)) {
      p_values <- parallelize_fun(
        seq_along(plans),
        worker,
        cores = cores,
        verbose = verbose
      )
      RunDEtestStopOnParallelErrors(
        p_values,
        context = "Paired differential testing"
      )
    }
  }
  lapply(seq_along(plans), function(i) {
    plan <- plans[[i]]
    markers <- if (is.null(plan) || is.data.frame(plan)) {
      plan
    } else {
      p <- if (native) {
        stats::setNames(p_values[[i]], plan$features)
      } else {
        p_values[[i]]
      }
      RunDEtestSparseWilcoxResult(p, plan$fc.results, plan$feature_count, TRUE)
    }
    list(group1 = pairs[1, i], group2 = pairs[2, i], markers = markers)
  })
}

RunDEtestSparseWilcoxMarkers <- function(
  srt,
  assay,
  layer,
  cells.1,
  cells.2,
  features,
  logfc.threshold,
  base,
  min.pct,
  min.diff.pct,
  max.cells.per.ident,
  min.cells.group,
  only.pos,
  pseudocount.use,
  random.seed,
  verbose,
  presto_fun,
  defer = FALSE,
  data.use = NULL,
  group.stats = NULL,
  p_values = NULL,
  retain_tail = FALSE
) {
  use_fused <- is.null(presto_fun) &&
    is.null(group.stats) &&
    inherits(data.use, "dgCMatrix") &&
    identical(layer, "data") &&
    identical(max.cells.per.ident, Inf)
  data.use <- data.use %||%
    GetAssayData5(
      object = srt,
      assay = assay,
      layer = layer
    )
  features <- features %||% rownames(data.use)
  missing_features <- setdiff(features, rownames(data.use))
  if (length(missing_features) > 0) {
    log_message(
      "{.arg features} contains features not present in the selected assay/layer",
      message_type = "error"
    )
  }

  ValidateCellGroups <- get_namespace_fun("Seurat", "ValidateCellGroups")
  ValidateCellGroups(
    object = data.use,
    cells.1 = cells.1,
    cells.2 = cells.2,
    min.cells.group = min.cells.group
  )

  contrast <- NULL
  if (inherits(data.use, "DiskMatrix") && is.null(group.stats)) {
    sizes <- c(length(cells.1), length(cells.2))
    disk_contrast <- data.use[features, c(cells.1, cells.2), drop = FALSE]
    if (!is.finite(max.cells.per.ident)) {
      contrast <- disk_contrast
    }
    grp2 <- factor(
      rep.int(c("Group1", "Group2"), sizes),
      levels = c("Group1", "Group2")
    )
    gs <- thismatrix::disk_group_stats(
      disk_contrast,
      groups = grp2,
      compute_expm1 = identical(layer, "data")
    )
    sum_use <- if (identical(layer, "data")) gs$sum_expm1 else gs$sum
    group.stats <- lapply(seq_along(sizes), function(i) {
      list(
        mean = stats::setNames(
          log((sum_use[, i] + pseudocount.use) / sizes[i], base = base),
          features
        ),
        pct = stats::setNames(
          round(gs$nnz[, i] / sizes[i], digits = 3),
          features
        )
      )
    })
  } else if (use_fused) {
    sizes <- c(length(cells.1), length(cells.2))
    contrast <- data.use[features, c(cells.1, cells.2), drop = FALSE]
    grouped <- thisutils::sparse_group_stats(
      contrast,
      rep.int(1:2, sizes),
      2L,
      transform = "expm1"
    )
    group.stats <- lapply(seq_along(sizes), function(i) {
      list(
        mean = log(
          (grouped$sum[, i] + pseudocount.use) / sizes[i],
          base = base
        ),
        pct = round(grouped$detected[, i] / sizes[i], digits = 3)
      )
    })
  }
  fc.results <- if (is.null(presto_fun) && is.null(group.stats)) {
    Seurat::FoldChange(
      Seurat::GetAssay(srt, assay),
      cells.1 = cells.1,
      cells.2 = cells.2,
      features = features,
      pseudocount.use = pseudocount.use,
      base = base
    )
  } else {
    RunDEtestSparseFoldChange(
      object = data.use,
      cells.1 = cells.1,
      cells.2 = cells.2,
      features = features,
      layer = layer,
      pseudocount.use = pseudocount.use,
      base = base,
      group.stats = group.stats
    )
  }

  alpha.min <- pmax(fc.results$pct.1, fc.results$pct.2)
  names(alpha.min) <- rownames(fc.results)
  features <- names(alpha.min)[alpha.min >= min.pct]
  if (length(features) == 0) {
    return(fc.results[features, , drop = FALSE])
  }
  alpha.diff <- alpha.min - pmin(fc.results$pct.1, fc.results$pct.2)
  features <- names(alpha.min)[
    alpha.min >= min.pct & alpha.diff >= min.diff.pct
  ]
  if (length(features) == 0) {
    return(fc.results[features, , drop = FALSE])
  }

  fc_col <- colnames(fc.results)[1]
  total.diff <- fc.results[[fc_col]]
  names(total.diff) <- rownames(fc.results)
  features.diff <- if (isTRUE(only.pos)) {
    names(total.diff)[total.diff >= logfc.threshold]
  } else {
    names(total.diff)[abs(total.diff) >= logfc.threshold]
  }
  features <- intersect(features, features.diff)
  if (length(features) == 0) {
    return(fc.results[features, , drop = FALSE])
  }

  if (max.cells.per.ident < Inf) {
    if (!is.null(random.seed)) {
      set.seed(random.seed)
    }
    if (length(cells.1) > max.cells.per.ident) {
      cells.1 <- sample(cells.1, size = max.cells.per.ident)
    }
    if (length(cells.2) > max.cells.per.ident) {
      cells.2 <- sample(cells.2, size = max.cells.per.ident)
    }
  }

  if (isTRUE(defer)) {
    return(list(
      features = features,
      cells.1 = cells.1,
      cells.2 = cells.2,
      fc.results = fc.results[features, , drop = FALSE],
      feature_count = nrow(data.use)
    ))
  }
  if (!is.null(p_values)) {
    return(RunDEtestSparseWilcoxResult(
      p_values[features],
      fc.results,
      nrow(data.use),
      retain_tail
    ))
  }
  data.de <- if (is.null(contrast)) {
    data.use[features, c(cells.1, cells.2), drop = FALSE]
  } else {
    contrast[features, , drop = FALSE]
  }
  if (inherits(data.de, "DiskMatrix")) {
    ref_code <- if (is.null(presto_fun)) {
      RunDEtestDiskWilcoxReference(ncol(data.de))
    } else {
      RunDEtestPrestoReference()
    }
    if (
      ref_code %in% c(1L, 2L) && max(length(cells.1), length(cells.2)) < 50L
    ) {
      m <- length(cells.1)
      j <- seq_len(m)
      data.de <- as.matrix(data.de)
      p_val <- apply(data.de, 1L, function(x) {
        stats::wilcox.test(x[j], x[-j])$p.value
      })
    } else {
      group <- factor(
        c(rep("Group1", length(cells.1)), rep("Group2", length(cells.2))),
        levels = c("Group1", "Group2")
      )
      p_val <- marker_disk_wilcox(
        data.de,
        groups = group,
        reference = ref_code
      )[, 1L]
      names(p_val) <- rownames(data.de)
    }
    return(RunDEtestSparseWilcoxResult(
      p_val,
      fc.results,
      nrow(data.use),
      retain_tail
    ))
  }
  if (is.null(presto_fun)) {
    if (max(length(cells.1), length(cells.2)) < 50L) {
      m <- length(cells.1)
      j <- seq_len(m)
      digits <- formals(utils::getS3method(
        "wilcox.test",
        "default",
        envir = asNamespace("stats")
      ))$digits.rank
      data.de <- as.matrix(data.de)
      cache <- new.env(parent = emptyenv())
      p_val <- apply(data.de, 1L, function(x) {
        ranks <- rank(if (is.finite(digits)) signif(x, digits) else x)
        key <- paste(
          sum(ranks[j]),
          paste(sort.int(ranks, method = "radix"), collapse = ","),
          sep = ":"
        )
        p <- cache[[key]]
        if (is.null(p)) {
          p <- stats::wilcox.test(x[j], x[-j])$p.value
          cache[[key]] <- p
        }
        p
      })
    } else {
      p_val <- run_sparse_wilcox(
        data.de,
        n_group1 = length(cells.1),
        cores = 1L,
        reference = marker_tail_reference(RunDEtestDiskWilcoxReference(ncol(
          data.de
        )))
      )
    }
    return(RunDEtestSparseWilcoxResult(
      p_val,
      fc.results,
      nrow(data.use),
      retain_tail
    ))
  }
  group <- factor(
    c(rep("Group1", length(cells.1)), rep("Group2", length(cells.2))),
    levels = c("Group1", "Group2")
  )
  if (
    inherits(data.de, "dgCMatrix") &&
      (!is.function(presto_fun) ||
        max(length(cells.1), length(cells.2)) >= 50L ||
        any(data.de@x == 0)) &&
      dgc_all_finite_nonneg_cpp(data.de@x)
  ) {
    p_val <- marker_presto_pair(data.de, group)
    return(RunDEtestSparseWilcoxResult(
      p_val,
      fc.results,
      nrow(data.use),
      retain_tail
    ))
  }
  presto.result <- presto_fun(X = data.de, y = group, verbose = FALSE)
  keep <- as.character(presto.result$group) == "Group1"
  p_val <- presto.result$pval[keep]
  names(p_val) <- presto.result$feature[keep]
  p_val <- p_val[rownames(data.de)]
  RunDEtestSparseWilcoxResult(p_val, fc.results, nrow(data.use), retain_tail)
}

RunDEtestPrestoReference <- function() {
  if (utils::packageVersion("presto") == "1.0.0") 4L else 3L
}

RunDEtestDiskWilcoxReference <- function(n_cells) {
  if (
    n_cells <= floor(sqrt(.Machine$integer.max)) &&
      isTRUE(check_r("limma", install = FALSE, verbose = FALSE)[["limma"]])
  ) {
    return(0L)
  }
  RunDEtestBaseWilcoxReference()
}

RunDEtestBaseWilcoxReference <- function() {
  1L
}

RunDEtestBaseWilcoxData <- function(object, assay, data = NULL) {
  if (
    !identical(class(object)[[1L]], "Seurat") ||
      marker_assay_is_chromatin(object, assay)
  ) {
    return(NULL)
  }
  assay <- assay %||% SeuratObject::DefaultAssay(object)
  assay_object <- object[[assay]]
  if (
    !class(assay_object)[[1L]] %in% c("Assay", "Assay5") ||
      !identical(SeuratObject::Layers(assay_object, search = "data"), "data")
  ) {
    return(NULL)
  }
  commands <- SeuratObject::Command(object)
  normalization <- paste0("NormalizeData.", assay)
  if (normalization %in% commands) {
    method <- SeuratObject::Command(
      object,
      normalization,
      value = "normalization.method"
    )
    if (!identical(method, "LogNormalize")) {
      return(NULL)
    }
  } else if (
    any(c("FindIntegrationAnchors", "FindTransferAnchors") %in% commands)
  ) {
    return(NULL)
  }
  data <- data %||% GetAssayData5(object, assay = assay, layer = "data")
  if (!inherits(data, "dgCMatrix") || ncol(data) > 100000L) {
    return(NULL)
  }
  if (length(data@x)) {
    bounds <- range(data@x)
    if (
      anyNA(bounds) ||
        bounds[[1L]] < 0 ||
        bounds[[2L]] > log(.Machine$double.xmax) - log(ncol(data))
    ) {
      return(NULL)
    }
  }
  data
}

RunDEtestConservedWilcox <- function(args, cell_group, grouping.var, cores) {
  allowed <- c(
    "object",
    "assay",
    "layer",
    "features",
    "test.use",
    "logfc.threshold",
    "base",
    "min.pct",
    "min.diff.pct",
    "max.cells.per.ident",
    "min.cells.feature",
    "min.cells.group",
    "latent.vars",
    "only.pos",
    "norm.method",
    "pseudocount.use",
    "mean.fxn",
    "verbose"
  )
  if (
    !identical(names(args), allowed) ||
      !isTRUE(cores == 1L) ||
      !identical(args$test.use, "wilcox") ||
      !identical(args$layer, "data") ||
      !is.null(args$features) ||
      !is.null(args$mean.fxn) ||
      !is.null(args$latent.vars) ||
      !identical(args$norm.method, "LogNormalize") ||
      !isTRUE(args$base == 2) ||
      !isTRUE(args$pseudocount.use == 1) ||
      !isTRUE(args$min.cells.group == 3L) ||
      !isTRUE(args$min.cells.feature == 3L) ||
      !identical(args$max.cells.per.ident, Inf) ||
      !is.logical(args$only.pos) ||
      length(args$only.pos) != 1L ||
      is.na(args$only.pos) ||
      !isTRUE(args$min.pct > 0 && args$min.pct <= 1) ||
      !identical(args$min.diff.pct, -Inf) ||
      !isTRUE(is.finite(args$logfc.threshold) && args$logfc.threshold > 0) ||
      isTRUE(check_r("presto", install = FALSE, verbose = FALSE)[["presto"]]) ||
      isTRUE(check_r("limma", install = FALSE, verbose = FALSE)[["limma"]])
  ) {
    return(FindMarkers)
  }

  data <- RunDEtestBaseWilcoxData(args$object, args$assay)
  if (
    is.null(data) ||
      !setequal(colnames(data), names(cell_group)) ||
      anyNA(cell_group)
  ) {
    return(FindMarkers)
  }
  batch_data <- tryCatch(
    SeuratObject::FetchData(args$object, vars = grouping.var),
    error = function(e) NULL
  )
  if (
    is.null(batch_data) ||
      ncol(batch_data) != 1L ||
      !all(colnames(data) %in% rownames(batch_data))
  ) {
    return(FindMarkers)
  }
  batch_labels <- stats::setNames(
    as.character(batch_data[colnames(data), 1L]),
    colnames(data)
  )
  if (anyNA(batch_labels) || any(!nzchar(batch_labels))) {
    return(FindMarkers)
  }
  batches <- split(colnames(data), batch_labels)
  groups_in_batch <- lapply(batches, function(cells) {
    droplevels(cell_group[cells])
  })
  if (nrow(data) * sum(vapply(groups_in_batch, nlevels, integer(1))) > 1e7) {
    return(FindMarkers)
  }
  reference <- marker_tail_reference(RunDEtestBaseWilcoxReference())
  ranks <- lapply(names(batches), function(batch) {
    groups <- groups_in_batch[[batch]]
    sizes <- table(groups)
    others <- length(groups) - sizes
    keep <- sizes >= 3L & others >= 3L & pmax(sizes, others) >= 50L
    if (!any(keep)) {
      return(NULL)
    }
    result <- wilcox_rank_sum_by_group_sparse(
      Matrix::t(data[, batches[[batch]], drop = FALSE]),
      as.integer(groups),
      nlevels(groups),
      reference
    )
    dimnames(result) <- list(rownames(data), levels(groups))
    result[, keep, drop = FALSE]
  })
  names(ranks) <- names(batches)

  function(object, cells.1, cells.2, ...) {
    batch <- batch_labels[[cells.1[[1L]]]]
    group <- as.character(cell_group[[cells.1[[1L]]]])
    batch_ranks <- ranks[[batch]]
    if (group %in% colnames(batch_ranks)) {
      set.seed(1)
      dots <- list(...)
      call <- dots[intersect(
        names(dots),
        names(formals(RunDEtestSparseWilcoxMarkers))
      )]
      result <- do.call(
        RunDEtestSparseWilcoxMarkers,
        c(
          call,
          list(
            srt = object,
            cells.1 = cells.1,
            cells.2 = cells.2,
            random.seed = 1,
            presto_fun = NULL,
            data.use = data,
            p_values = batch_ranks[, group]
          )
        )
      )
      if (nrow(result) > 0L) {
        return(result)
      }
    }
    FindMarkers(object, cells.1 = cells.1, cells.2 = cells.2, ...)
  }
}

RunDEtestSparseWilcoxResult <- function(
  p_val,
  fc.results,
  feature_count,
  retain_tail = FALSE
) {
  de.results <- data.frame(
    p_val = p_val,
    row.names = names(p_val)
  )
  de.results <- cbind(
    de.results,
    fc.results[rownames(de.results), , drop = FALSE]
  )
  de.results <- de.results[
    order(de.results$p_val, -abs(de.results$pct.1 - de.results$pct.2)),
  ]
  de.results$p_val_adj <- marker_adjust(
    p = de.results$p_val,
    method = "bonferroni",
    n = feature_count
  )
  if (!retain_tail) {
    de.results$p_val <- marker_probabilities(de.results$p_val)
  }
  de.results
}

RunDEtestSparseFoldChange <- function(
  object,
  cells.1,
  cells.2,
  features,
  layer,
  pseudocount.use,
  base,
  group.stats = NULL
) {
  base.text <- ifelse(base == exp(1), "", base)
  fc.name <- ifelse(
    layer == "scale.data",
    "avg_diff",
    paste0("avg_log", base.text, "FC")
  )
  group1 <- group.stats[[1L]] %||%
    RunDEtestSparseGroupStats(
      object = object,
      features = features,
      cells = cells.1,
      layer = layer,
      pseudocount.use = pseudocount.use,
      base = base
    )
  group2 <- group.stats[[2L]] %||%
    RunDEtestSparseGroupStats(
      object = object,
      features = features,
      cells = cells.2,
      layer = layer,
      pseudocount.use = pseudocount.use,
      base = base
    )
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

RunDEtestSparseGroupStats <- function(
  object,
  features,
  cells,
  layer,
  pseudocount.use,
  base
) {
  if (inherits(object, "DiskMatrix")) {
    sub <- object[features, cells, drop = FALSE]
    gs <- thismatrix::disk_group_stats(
      sub,
      groups = factor(rep.int("g", length(cells))),
      compute_expm1 = identical(layer, "data")
    )
    detected <- as.numeric(gs$nnz[, 1L])
    pct <- round(detected / length(cells), digits = 3)
    sum_vals <- if (identical(layer, "data")) {
      as.numeric(gs$sum_expm1[, 1L])
    } else {
      as.numeric(gs$sum[, 1L])
    }
    mean_vals <- log((sum_vals + pseudocount.use) / length(cells), base = base)
    names(mean_vals) <- features
    names(pct) <- features
    return(list(mean = mean_vals, pct = pct))
  }
  mat <- object[features, cells, drop = FALSE]
  mat <- methods::as(mat, "dgCMatrix")
  detected <- disk_row_nnz(mat)
  pct <- round(detected / length(cells), digits = 3)

  if (identical(layer, "data")) {
    mat_sum <- mat
    mat_sum@x <- expm1(mat_sum@x)
    sum_vals <- Matrix::rowSums(mat_sum)
    mean_vals <- log((sum_vals + pseudocount.use) / length(cells), base = base)
  } else {
    sum_vals <- Matrix::rowSums(mat)
    mean_vals <- log((sum_vals + pseudocount.use) / length(cells), base = base)
  }
  names(mean_vals) <- features
  names(pct) <- features
  list(mean = mean_vals, pct = pct)
}

aggregate_counts_by_group <- function(counts, groups) {
  groups <- as.character(groups)
  if (length(groups) != ncol(counts)) {
    log_message(
      "Sample labels must match count-matrix columns",
      message_type = "error"
    )
  }
  if (anyNA(groups)) {
    keep <- !is.na(groups)
    counts <- counts[, keep, drop = FALSE]
    groups <- groups[keep]
  }
  group_levels <- unique(groups)
  if (!length(group_levels)) {
    return(matrix(
      numeric(),
      nrow = nrow(counts),
      ncol = 0L,
      dimnames = list(rownames(counts), NULL)
    ))
  }
  if (inherits(counts, "DiskMatrix")) {
    gs <- disk_group_totals(
      counts,
      groups = factor(groups, levels = group_levels)
    )
    return(gs$sum)
  }
  if (inherits(counts, "dgCMatrix") && length(group_levels) > 1L) {
    codes <- match(groups, group_levels)
    bounds <- if (length(counts@x)) range(counts@x) else c(0, 0)
    if (
      all(is.finite(bounds)) &&
        max(abs(bounds)) <= .Machine$double.xmax / (2 * max(tabulate(codes)))
    ) {
      agg <- as_matrix(thisutils::sum_columns_by_group(counts, codes))
      colnames(agg) <- group_levels
      return(agg)
    }
  }
  agg <- lapply(group_levels, function(group) {
    Matrix::rowSums(counts[, groups == group, drop = FALSE])
  })
  agg <- do.call(cbind, agg)
  if (is.null(dim(agg))) {
    agg <- matrix(agg, ncol = 1)
  }
  rownames(agg) <- rownames(counts)
  colnames(agg) <- group_levels
  agg
}

RunDEtestCheckMinCellsSample <- function(min.cells.sample) {
  if (
    !is.numeric(min.cells.sample) ||
      length(min.cells.sample) != 1L ||
      is.na(min.cells.sample) ||
      !is.finite(min.cells.sample) ||
      min.cells.sample < 1
  ) {
    log_message(
      "{.arg min.cells.sample} must be a single finite number greater than or equal to 1",
      message_type = "error"
    )
  }
  min.cells.sample
}

RunDEtestSampleInventory <- function(
  meta_use,
  sample_col,
  condition_col,
  group,
  min.cells.sample
) {
  if (nrow(meta_use) == 0L) {
    return(RunDEtestEmptySampleInventory())
  }
  sample_ids <- as.character(meta_use[[sample_col]])
  n_by_sample <- c(table(sample_ids))
  cond_key <- unique(meta_use[, c(sample_col, condition_col), drop = FALSE])
  cond_map <- stats::setNames(
    as.character(cond_key[[condition_col]]),
    as.character(cond_key[[sample_col]])
  )
  data.frame(
    group = as.character(group),
    sample = names(n_by_sample),
    condition = unname(cond_map[names(n_by_sample)]),
    n_cells = as.integer(n_by_sample),
    kept = as.numeric(n_by_sample) >= min.cells.sample,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

RunDEtestEmptySampleInventory <- function() {
  data.frame(
    group = character(),
    sample = character(),
    condition = character(),
    n_cells = integer(),
    kept = logical(),
    stringsAsFactors = FALSE
  )
}

RunDEtestBindPseudobulkResults <- function(group_results) {
  marker_list <- lapply(group_results, function(result) {
    if (is.null(result) || !all(c("markers", "inventory") %in% names(result))) {
      return(NULL)
    }
    result$markers
  })
  inventory_list <- lapply(group_results, function(result) {
    if (is.null(result) || !all(c("markers", "inventory") %in% names(result))) {
      return(NULL)
    }
    result$inventory
  })
  marker_list <- Filter(
    function(x) !is.null(x) && NROW(x) > 0L,
    marker_list
  )
  inventory_list <- Filter(
    function(x) !is.null(x) && NROW(x) > 0L,
    inventory_list
  )
  all_markers <- if (length(marker_list) == 0L) {
    data.frame()
  } else {
    do.call(rbind.data.frame, marker_list)
  }
  sample_inventory <- if (length(inventory_list) == 0L) {
    RunDEtestEmptySampleInventory()
  } else {
    do.call(rbind.data.frame, inventory_list)
  }
  rownames(sample_inventory) <- NULL
  list(markers = all_markers, inventory = sample_inventory)
}

RunDEtestStopOnParallelErrors <- function(results, context) {
  if (is.null(results) || !is.list(results)) {
    return(invisible(results))
  }
  failed <- vapply(
    results,
    function(result) inherits(result, "parallelize_error"),
    logical(1)
  )
  if (!any(failed)) {
    return(invisible(results))
  }
  messages <- unique(vapply(
    results[failed],
    function(result) result$error %||% "Unknown worker error",
    character(1)
  ))
  log_message(
    "{.emph {context}} failed: {paste(messages, collapse = '; ')}",
    message_type = "error"
  )
}

peak_tfidf <- function(object, assay) {
  NormalizeData(
    object,
    assay = assay,
    normalization.method = "TFIDF",
    verbose = FALSE
  )
}

RunDEtestNormalizeDataLayer <- function(object, assay, reason, verbose) {
  if (is_peak_counts(object, assay)) {
    stop(
      "Peak counts cannot be auto-normalized as RNA. Set feature_type = 'peak' for TFIDF testing.",
      call. = FALSE
    )
  }
  if (inherits(object[[assay]], "ChromatinAssay")) {
    check_r("Signac", verbose = FALSE)
    log_message(
      paste0(reason, " Performing Signac::RunTFIDF()."),
      message_type = "warning",
      verbose = verbose
    )
    return(peak_tfidf(object, assay))
  }
  log_message(
    paste0(reason, " Performing NormalizeData(LogNormalize)."),
    message_type = "warning",
    verbose = verbose
  )
  NormalizeData(
    object = object,
    assay = assay,
    normalization.method = "LogNormalize",
    verbose = FALSE
  )
}

detest_two_group_samples <- function(
  count_matrix,
  condition,
  condition1,
  condition2,
  dense = FALSE
) {
  condition_all <- as.character(condition)
  if (is.null(condition1) || is.null(condition2)) {
    condition_levels <- unique(condition_all)
    if (length(condition_levels) < 2) {
      return(NULL)
    }
    condition1 <- condition1 %||% condition_levels[[1]]
    condition2 <- condition2 %||% condition_levels[[2]]
  }

  keep <- condition_all %in% c(condition1, condition2)
  count_matrix <- count_matrix[, keep, drop = FALSE]
  if (dense) {
    count_matrix <- as.matrix(count_matrix)
  }
  condition <- factor(condition_all[keep], levels = c(condition1, condition2))
  if (ncol(count_matrix) < 2 || any(table(condition) < 2)) {
    return(NULL)
  }
  list(
    counts = count_matrix,
    condition = condition,
    first = condition1,
    second = condition2
  )
}

detest_prepare_two_group <- function(
  count_matrix,
  condition,
  condition1,
  condition2
) {
  selected <- detest_two_group_samples(
    count_matrix,
    condition,
    condition1,
    condition2
  )
  if (is.null(selected)) {
    return(NULL)
  }
  count_matrix <- selected$counts
  condition <- selected$condition
  condition1 <- selected$first
  condition2 <- selected$second

  dge <- edgeR::DGEList(counts = count_matrix)
  keep_features <- edgeR::filterByExpr(dge, group = condition)
  if (!any(keep_features)) {
    return(list(dge = NULL))
  }
  dge <- dge[keep_features, , keep.lib.sizes = FALSE]
  dge <- edgeR::calcNormFactors(dge)
  design <- stats::model.matrix(~condition)
  list(
    dge = dge,
    design = design,
    condition = condition,
    condition1 = condition1,
    condition2 = condition2
  )
}

RunDEtest_limma <- function(
  count_matrix,
  condition,
  condition1 = NULL,
  condition2 = NULL,
  only.pos = TRUE,
  logfc.threshold = 0,
  p.adjust.method = "bonferroni"
) {
  check_r("limma", verbose = FALSE)
  check_r("edgeR", verbose = FALSE)

  prepared <- detest_prepare_two_group(
    count_matrix,
    condition,
    condition1,
    condition2
  )
  if (is.null(prepared)) {
    return(NULL)
  }
  if (is.null(prepared$dge)) {
    return(data.frame())
  }
  dge <- prepared$dge
  design <- prepared$design
  condition <- prepared$condition
  condition1 <- prepared$condition1
  condition2 <- prepared$condition2

  v <- limma::voom(dge, design, plot = FALSE)
  fit <- limma::lmFit(v, design)
  fit <- limma::eBayes(fit)
  tt <- limma::topTable(
    fit,
    coef = ncol(design),
    number = Inf,
    sort.by = "none"
  )
  if (is.null(tt) || nrow(tt) == 0) {
    return(data.frame())
  }

  detect <- dge$counts[rownames(tt), , drop = FALSE] > 0
  pct.1 <- round(rowMeans(detect[, condition == condition1, drop = FALSE]), 3)
  pct.2 <- round(rowMeans(detect[, condition == condition2, drop = FALSE]), 3)
  out <- data.frame(
    p_val = tt$P.Value,
    avg_log2FC = tt$logFC,
    ave_expr = tt$AveExpr,
    pct.1 = pct.1,
    pct.2 = pct.2,
    row.names = rownames(tt)
  )
  out$p_val_adj <- stats::p.adjust(out$p_val, method = p.adjust.method)
  if (isTRUE(only.pos)) {
    out <- out[out$avg_log2FC >= logfc.threshold, , drop = FALSE]
  } else {
    out <- out[abs(out$avg_log2FC) >= logfc.threshold, , drop = FALSE]
  }
  out
}

RunDEtest_edgeR <- function(
  count_matrix,
  condition,
  condition1 = NULL,
  condition2 = NULL,
  only.pos = TRUE,
  logfc.threshold = 0,
  p.adjust.method = "bonferroni",
  sample_data = NULL,
  design = NULL,
  contrast = NULL
) {
  if (RunDEtestCheckDesign(design, contrast)) {
    return(RunDEtestEdgeRModel(
      count_matrix,
      condition,
      condition1,
      condition2,
      sample_data,
      design,
      contrast,
      only.pos,
      logfc.threshold,
      p.adjust.method
    ))
  }
  check_r("edgeR", verbose = FALSE)

  prepared <- detest_prepare_two_group(
    count_matrix,
    condition,
    condition1,
    condition2
  )
  if (is.null(prepared)) {
    return(NULL)
  }
  if (is.null(prepared$dge)) {
    return(data.frame())
  }
  dge <- prepared$dge
  design <- prepared$design
  condition <- prepared$condition
  condition1 <- prepared$condition1
  condition2 <- prepared$condition2

  dge <- edgeR::estimateDisp(dge, design = design)
  fit <- edgeR::glmQLFit(dge, design = design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, coef = ncol(design))
  tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
  if (is.null(tt) || nrow(tt) == 0) {
    return(data.frame())
  }

  detect <- dge$counts[rownames(tt), , drop = FALSE] > 0
  pct.1 <- round(rowMeans(detect[, condition == condition1, drop = FALSE]), 3)
  pct.2 <- round(rowMeans(detect[, condition == condition2, drop = FALSE]), 3)
  out <- data.frame(
    p_val = tt$PValue,
    avg_log2FC = tt$logFC,
    ave_expr = tt$logCPM,
    pct.1 = pct.1,
    pct.2 = pct.2,
    row.names = rownames(tt)
  )
  out$p_val_adj <- stats::p.adjust(out$p_val, method = p.adjust.method)
  if (isTRUE(only.pos)) {
    out <- out[out$avg_log2FC >= logfc.threshold, , drop = FALSE]
  } else {
    out <- out[abs(out$avg_log2FC) >= logfc.threshold, , drop = FALSE]
  }
  out
}

RunDEtest_pseudobulk <- function(
  srt,
  group.by = NULL,
  group1 = NULL,
  group2 = NULL,
  features = NULL,
  feature_type = "gene",
  markers_type = "all",
  test.use = "limma",
  only.pos = TRUE,
  fc.threshold = 1.5,
  base = 2,
  sample_col = NULL,
  condition_col = NULL,
  min.cells.sample = 10,
  p.adjust.method = "bonferroni",
  layer = "counts",
  assay = NULL,
  verbose = TRUE,
  cores = 1,
  design = NULL,
  contrast = NULL,
  ...
) {
  explicit_design <- RunDEtestCheckDesign(design, contrast, test.use)
  if (is.null(assay)) {
    assay <- SeuratObject::DefaultAssay(srt)
  }
  if (!markers_type %in% c("all")) {
    log_message(
      "Sample-level differential testing currently supports only {.val all} markers.",
      message_type = "error"
    )
  }
  if (!test.use %in% detest_sample_methods()) {
    log_message(
      "Sample-level differential testing supports {.val limma}, {.val edgeR}, {.val DESeq2}, and {.val dream}.",
      message_type = "error"
    )
  }
  if (is.null(sample_col) || !sample_col %in% colnames(srt@meta.data)) {
    log_message(
      "{.arg sample_col} must be a metadata column in {.cls Seurat} for sample-level differential testing",
      message_type = "error"
    )
  }
  if (is.null(condition_col) || !condition_col %in% colnames(srt@meta.data)) {
    log_message(
      "{.arg condition_col} must be a metadata column in {.cls Seurat} for sample-level differential testing",
      message_type = "error"
    )
  }
  if (!is.null(group.by) && !group.by %in% colnames(srt@meta.data)) {
    log_message(
      "{.arg group.by} must be a metadata column in {.cls Seurat} for sample-level differential testing",
      message_type = "error"
    )
  }
  min.cells.sample <- RunDEtestCheckMinCellsSample(min.cells.sample)

  counts <- GetAssayData5(srt, layer = layer, assay = assay)
  features <- features %||% rownames(counts)
  features <- intersect(features, rownames(counts))
  if (length(features) == 0) {
    log_message(
      "No valid features available for sample-level differential testing",
      message_type = "error"
    )
  }
  counts <- counts[features, , drop = FALSE]
  coordinates <- if (explicit_design) {
    RunDEtestFeatureCoordinates(srt, assay, features, feature_type)
  } else {
    NULL
  }
  if (explicit_design) {
    missing <- setdiff(all.vars(design), colnames(srt@meta.data))
    if (length(missing)) {
      log_message(
        "{paste(\"Missing design metadata columns:\", paste(missing, collapse = \", \"))}",
        message_type = "error"
      )
    }
  }

  condition_levels_all <- unique(as.character(stats::na.omit(srt[[
    condition_col,
    drop = TRUE
  ]])))
  if (explicit_design) {
    participating <- srt@meta.data[colnames(counts), , drop = FALSE]
    if (!is.null(group.by)) {
      participating <- participating[
        !is.na(participating[[group.by]]),
        ,
        drop = FALSE
      ]
    }
    condition_levels_all <- unique(as.character(stats::na.omit(participating[[
      condition_col
    ]])))
    if (
      length(condition_levels_all) > 2L && (is.null(group1) || is.null(group2))
    ) {
      log_message(
        "Explicit edgeR models require one selected condition pair; set group1 and group2 for more than two conditions.",
        message_type = "error"
      )
    }
  }
  condition1 <- group1 %||% NULL
  condition2 <- group2 %||% NULL
  if (is.null(condition1) || is.null(condition2)) {
    if (length(condition_levels_all) < 2) {
      log_message(
        "Sample-level differential testing requires at least two condition levels",
        message_type = "error"
      )
    }
    condition1 <- condition1 %||% condition_levels_all[[1]]
    condition2 <- condition2 %||% condition_levels_all[[2]]
  }
  if (identical(condition1, condition2)) {
    log_message(
      "{.arg group1} and {.arg group2} must refer to two different condition labels in sample-level differential testing",
      message_type = "error"
    )
  }

  comparison_metadata <- NULL
  if (explicit_design) {
    comparison_metadata <- srt@meta.data[colnames(counts), , drop = FALSE]
    selected <- as.character(comparison_metadata[[condition_col]]) %in%
      c(condition1, condition2)
    if (!is.null(group.by)) {
      selected <- selected & !is.na(comparison_metadata[[group.by]])
    }
    comparison_metadata <- comparison_metadata[selected, , drop = FALSE]
    if (!nrow(comparison_metadata)) {
      log_message(
        "No selected-assay cells participate in the requested explicit comparison.",
        message_type = "error"
      )
    }
    RunDEtestModelSampleData(
      comparison_metadata,
      sample_col,
      condition_col,
      design
    )
  }
  target_groups <- if (is.null(group.by)) {
    "All"
  } else if (explicit_design) {
    unique(as.character(comparison_metadata[[group.by]]))
  } else {
    unique(as.character(stats::na.omit(srt[[group.by, drop = TRUE]])))
  }

  log_message(
    "Start sample-level differential testing",
    verbose = verbose
  )

  run_group_fun <- if (isTRUE(cores == 1)) {
    function(X, FUN) lapply(X, FUN)
  } else {
    function(X, FUN) parallelize_fun(X, FUN, cores = cores, verbose = verbose)
  }

  cells_pool <- if (explicit_design) {
    rownames(comparison_metadata)
  } else {
    colnames(srt)
  }
  cells_by_group <- if (is.null(group.by)) {
    list(cells_pool)
  } else {
    codes <- match(srt@meta.data[cells_pool, group.by], target_groups)
    split(cells_pool, factor(codes, levels = seq_along(target_groups)))
  }
  all_markers <- run_group_fun(
    target_groups,
    function(current_group) {
      cells_use <- cells_by_group[[match(current_group, target_groups)]]
      meta_use <- srt@meta.data[
        cells_use,
        unique(c(
          sample_col,
          condition_col,
          if (explicit_design) all.vars(design)
        )),
        drop = FALSE
      ]
      if (explicit_design) {
        RunDEtestModelSampleData(meta_use, sample_col, condition_col, design)
      } else {
        meta_use <- meta_use[stats::complete.cases(meta_use), , drop = FALSE]
      }
      cells_use <- rownames(meta_use)
      if (length(cells_use) == 0) {
        if (explicit_design) {
          log_message(
            "{paste(\"No observed samples for explicit design in\", current_group)}",
            message_type = "error"
          )
        }
        return(list(
          markers = NULL,
          inventory = RunDEtestEmptySampleInventory()
        ))
      }

      sample_condition <- unique(meta_use[,
        c(sample_col, condition_col),
        drop = FALSE
      ])
      sample_tab <- table(meta_use[[sample_col]], meta_use[[condition_col]])
      if (any(rowSums(sample_tab > 0) > 1)) {
        log_message(
          "Each sample must map to a single condition in sample-level differential testing",
          message_type = "error"
        )
      }

      inventory <- RunDEtestSampleInventory(
        meta_use = meta_use,
        sample_col = sample_col,
        condition_col = condition_col,
        group = current_group,
        min.cells.sample = min.cells.sample
      )
      dropped <- inventory$sample[!inventory$kept]
      if (length(dropped) > 0L) {
        log_message(
          "Drop samples with fewer than {.val {min.cells.sample}} cells in {.val {current_group}}: {.val {dropped}}",
          message_type = "warning",
          verbose = verbose
        )
      }
      keep_samples <- inventory$sample[inventory$kept]
      if (length(keep_samples) == 0L) {
        if (explicit_design) {
          log_message(
            "{paste(\"No samples remain after min.cells.sample filtering in\", current_group)}",
            message_type = "error"
          )
        }
        log_message(
          "No samples remain in {.val {current_group}} after requiring at least {.val {min.cells.sample}} cells per sample",
          message_type = "warning",
          verbose = verbose
        )
        return(list(markers = NULL, inventory = inventory))
      }
      meta_use <- meta_use[
        as.character(meta_use[[sample_col]]) %in% keep_samples,
        ,
        drop = FALSE
      ]
      cells_use <- rownames(meta_use)
      sample_condition <- unique(meta_use[,
        c(sample_col, condition_col),
        drop = FALSE
      ])

      counts_use <- counts[, cells_use, drop = FALSE]
      if (explicit_design) {
        values <- if (
          inherits(counts_use, "sparseMatrix") &&
            "x" %in% methods::slotNames(counts_use)
        ) {
          counts_use@x
        } else {
          as.vector(counts_use)
        }
        if (
          any(!is.finite(values)) || any(values < 0) || any(values %% 1 != 0)
        ) {
          log_message(
            "Explicit edgeR models require raw integer counts before pseudobulk aggregation.",
            message_type = "error"
          )
        }
      }
      count_matrix <- aggregate_counts_by_group(
        counts = counts_use,
        groups = meta_use[[sample_col]]
      )
      condition_map <- stats::setNames(
        as.character(sample_condition[[condition_col]]),
        sample_condition[[sample_col]]
      )
      condition_use <- condition_map[colnames(count_matrix)]
      n_condition1 <- sum(condition_use == condition1, na.rm = TRUE)
      n_condition2 <- sum(condition_use == condition2, na.rm = TRUE)
      if (n_condition1 < 2L || n_condition2 < 2L) {
        if (explicit_design) {
          log_message(
            "{paste(\"Explicit edgeR models need at least 2 biological samples per condition after min.cells.sample filtering in\", current_group)}",
            message_type = "error"
          )
        }
        log_message(
          "Skip {.val {current_group}}: need at least 2 samples per condition after {.arg min.cells.sample} filtering ({.val {condition1}} = {.val {n_condition1}}, {.val {condition2}} = {.val {n_condition2}})",
          message_type = "warning",
          verbose = verbose
        )
        return(list(markers = NULL, inventory = inventory))
      }
      sample_data <- if (explicit_design) {
        RunDEtestModelSampleData(meta_use, sample_col, condition_col, design)
      } else {
        NULL
      }
      markers <- switch(
        test.use,
        limma = RunDEtest_limma(
          count_matrix = count_matrix,
          condition = condition_use,
          condition1 = condition1,
          condition2 = condition2,
          only.pos = only.pos,
          logfc.threshold = log(fc.threshold, base = base),
          p.adjust.method = p.adjust.method
        ),
        edgeR = RunDEtest_edgeR(
          count_matrix = count_matrix,
          condition = condition_use,
          condition1 = condition1,
          condition2 = condition2,
          only.pos = only.pos,
          logfc.threshold = log(fc.threshold, base = base),
          p.adjust.method = p.adjust.method,
          sample_data = sample_data,
          design = design,
          contrast = contrast
        ),
        DESeq2 = RunDEtest_DESeq2(
          count_matrix = count_matrix,
          condition = condition_use,
          condition1 = condition1,
          condition2 = condition2,
          only.pos = only.pos,
          logfc.threshold = log(fc.threshold, base = base),
          p.adjust.method = p.adjust.method
        ),
        dream = RunDEtest_dream(
          count_matrix = count_matrix,
          condition = condition_use,
          condition1 = condition1,
          condition2 = condition2,
          only.pos = only.pos,
          logfc.threshold = log(fc.threshold, base = base),
          p.adjust.method = p.adjust.method
        )
      )
      model <- attr(markers, "edgeR_model")
      if (!is.null(model)) {
        model$full_results <- RunDEtestAnnotateModel(
          model$full_results,
          coordinates,
          feature_type
        )
        model$sample_inventory <- inventory
        model$sample_unit$source <- paste0(
          "user-declared aggregate IDs in sample_col = ",
          sample_col
        )
        model$cell_samples <- data.frame(
          cell = rownames(meta_use),
          sample = as.character(meta_use[[sample_col]])
        )
        model$input <- list(
          assay = assay,
          layer = layer,
          sample_col = sample_col,
          condition_col = condition_col,
          group.by = group.by,
          group = current_group,
          min.cells.sample = min.cells.sample
        )
        attr(markers, "edgeR_model") <- NULL
        markers <- RunDEtestAnnotateModel(markers, coordinates, feature_type)
      }
      if (is.null(markers) || nrow(markers) == 0) {
        return(list(markers = NULL, inventory = inventory, model = model))
      }
      markers[, "gene"] <- rownames(markers)
      markers[, "feature"] <- rownames(markers)
      markers[, "feature_type"] <- feature_type
      markers[, "group1"] <- current_group
      markers[, "group2"] <- if (explicit_design) {
        model$positive_direction
      } else {
        paste0(condition2, "_vs_", condition1)
      }
      markers[, "condition1"] <- condition1
      markers[, "condition2"] <- condition2
      markers[, "sample_number1"] <- n_condition1
      markers[, "sample_number2"] <- n_condition2
      list(markers = markers, inventory = inventory, model = model)
    }
  )
  RunDEtestStopOnParallelErrors(
    all_markers,
    context = "Sample-level differential testing"
  )
  all_markers_by_group <- all_markers
  bound <- RunDEtestBindPseudobulkResults(all_markers)
  all_markers <- bound$markers
  sample_inventory <- bound$inventory
  tool_name <- if (is.null(group.by)) {
    "DEtest_pseudobulk"
  } else {
    paste0("DEtest_", group.by)
  }
  if (is.null(srt@tools[[tool_name]])) {
    srt@tools[[tool_name]] <- list()
  }
  srt@tools[[tool_name]][["feature_type"]] <- feature_type
  srt@tools[[tool_name]][["sample_col"]] <- sample_col
  srt@tools[[tool_name]][["condition_col"]] <- condition_col
  srt@tools[[tool_name]][["min.cells.sample"]] <- min.cells.sample
  srt@tools[[tool_name]][["sample_inventory"]] <- sample_inventory
  srt@tools[[tool_name]][["condition1"]] <- condition1
  srt@tools[[tool_name]][["condition2"]] <- condition2
  srt@tools[[tool_name]][["test.use"]] <- test.use
  srt@tools[[tool_name]][["assay"]] <- assay
  srt@tools[[tool_name]][["layer"]] <- layer
  srt@tools[[tool_name]][["group.by"]] <- group.by
  srt@tools[[tool_name]][["groups_tested"]] <- target_groups
  if (explicit_design) {
    srt@tools[[tool_name]][["edgeR_models"]] <- stats::setNames(
      lapply(all_markers_by_group, `[[`, "model"),
      target_groups
    )
    srt@tools[[tool_name]][["feature_coordinates"]] <- coordinates
  } else {
    srt@tools[[tool_name]][["edgeR_models"]] <- NULL
    srt@tools[[tool_name]][["feature_coordinates"]] <- NULL
  }

  if (is.null(all_markers) || nrow(all_markers) == 0) {
    srt@tools[[tool_name]][[paste0("AllMarkers_", test.use)]] <- data.frame()
  } else {
    rownames(all_markers) <- NULL
    all_markers[, "group1"] <- factor(
      all_markers[, "group1"],
      levels = target_groups
    )
    all_markers <- add_marker_group_summary(all_markers)
    srt@tools[[tool_name]][[paste0("AllMarkers_", test.use)]] <- all_markers
  }

  log_message(
    "Sample-level differential testing completed",
    message_type = "success",
    verbose = verbose
  )
  srt
}

#' @title Differential gene test
#'
#' @description
#' Perform differential expression testing on a `Seurat` object or a
#' `SummarizedExperiment` bulk object.
#' Users have the flexibility to specify custom cell groups, marker types, and
#' various options for DE analysis.
#'
#' @md
#' @inheritParams thisutils::parallelize_fun
#' @inheritParams Seurat::FindMarkers
#' @inheritParams RunStandardWorkflow
#' @inheritParams FeatureDimPlot
#' @param object A `Seurat` object or a `SummarizedExperiment` object.
#' @param srt Deprecated alias for `object`; it will be removed in scop
#' 1.0.0.
#' @param group.by A grouping variable in the dataset to define the groups or conditions for the differential test.
#' If not provided, the function uses the "active.ident" variable in the Seurat object.
#' @param group1 A vector of cell IDs or a character vector specifying the cells that belong to the first group.
#' If both group.by and group1 are provided, group1 takes precedence.
#' For sample-level methods (`"edgeR"`, `"limma"`, `"DESeq2"`, and `"dream"`),
#' this parameter is interpreted as the first condition label.
#' @param group2 A vector of cell IDs or a character vector specifying the cells that belong to the second group.
#' This parameter is only used when group.by or group1 is provided.
#' For sample-level methods (`"edgeR"`, `"limma"`, `"DESeq2"`, and `"dream"`),
#' this parameter is interpreted as the second condition label.
#' @param ident.1,ident.2 Seurat-style aliases for `group1` and `group2`.
#' @param cells1 A vector of cell IDs specifying the cells that belong to group1. If provided, group1 is ignored.
#' @param cells2 A vector of cell IDs specifying the cells that belong to group2.
#' This parameter is only used when cells1 is provided.
#' @param cells.1,cells.2 Seurat-style aliases for `cells1` and `cells2`.
#' @param features A vector of feature names specifying the features to consider for the differential test.
#' If not provided, all features in the dataset are considered.
#' @param feature_type Feature type used for differential testing.
#' @param markers_type A character value specifying the type of markers to find.
#' Possible values are "all", "paired", "conserved", and "disturbed".
#' Sample-level methods (`"edgeR"`, `"limma"`, `"DESeq2"`, and `"dream"`)
#' currently support only `"all"`.
#' @param grouping.var A character value specifying the grouping variable for finding conserved or disturbed markers.
#' This parameter is only used when markers_type is "conserved" or "disturbed".
#' @param fc.threshold A numeric value used to filter genes for testing based on their average fold change between/among the two groups.
#' @param logfc.threshold Seurat-style log fold-change threshold. When provided,
#' it is converted to `fc.threshold = base^logfc.threshold`.
#' @param meta.method A character value specifying the method to use for combining p-values in the conserved markers test.
#' Possible values are "maximump", "minimump", "wilkinsonp", "meanp", "sump", and "votep".
#' @param norm.method Normalization method for fold change calculation when layer is 'data'.
#' For Assay5 peak counts, set feature_type to peak or cCRE for cell-level testing on the data layer. Missing data use method 1 TFIDF with scale factor 10000. Disk TFIDF uses a lazy float64 view of the original counts. Disk assays only reuse verified TFIDF layers. Raw counts remain available for count models. For a raw `ChromatinAssay`, `RunDEtest()` first applies
#' [Signac::RunTFIDF()]; other assays default to `"LogNormalize"`.
#' @param sample_col Metadata column storing biological sample IDs.
#' Required when `test.use` is a sample-level pseudobulk method on `Seurat`.
#' @param condition_col Metadata column storing condition labels.
#' Required when `test.use` is a sample-level pseudobulk method on `Seurat`, and
#' required for `SummarizedExperiment` input.
#' @param min.cells.sample Minimum number of cells required for a sample to be
#' kept in sample-level pseudobulk testing. Applied independently within each
#' `group.by` level (for example each cell type). Samples below the threshold
#' are dropped before aggregation. Default `10`. Set to `1` to keep every
#' sample that has at least one cell. Ignored for cell-level tests and for
#' `SummarizedExperiment` input.
#' @param design Optional one-sided formula for sample-level `test.use = "edgeR"`,
#' evaluated using cell metadata aggregated by `sample_col`, or bulk `colData`.
#' Supply together with `contrast`, using exact argument names. Available for
#' RNA/gene and ATAC peak/cCRE inputs; omitted arguments preserve legacy behavior.
#' Every formula variable must be constant
#' within an aggregate sample. For paired cell types, use distinct donor-by-cell-type
#' sample IDs and a donor block such as `~ donor + cell_type`. Missing combinations
#' are never zero-filled. The model must have full rank and positive residual
#' degrees of freedom, with at least two biological samples per selected condition.
#' Formula `offset()` terms are not supported and are rejected explicitly.
#' @param contrast Optional finite named numeric coefficient contrast for `design`.
#' Names must match every fitted model-matrix column exactly, including zero-weight
#' columns; order is aligned by name. Positive log-fold changes follow this vector,
#' not necessarily `group2` versus `group1`. Only one condition pair is fitted per
#' `group.by` level. Invalid explicit models fail rather than being skipped.
#' @param bulk_assay Assay name used as the bulk counts matrix for
#' `SummarizedExperiment` input.
#' @param p.adjust.method A character value specifying the method to use for adjusting p-values.
#' @param test.use Differential testing method.
#' `"edgeR"`, `"limma"`, `"DESeq2"`, and `"dream"` run sample-level
#' pseudobulk differential testing on `Seurat` input and bulk DE on
#' `SummarizedExperiment` input.
#' @param ... Arguments passed to other functions.
#' @details
#' Without `design` and `contrast`, existing defaults and comparison behavior are
#' unchanged. Explicit edgeR models use `filterByExpr(design = ...)`, TMM
#' normalization, dispersion estimation, `glmQLFit(robust = TRUE)`, and
#' `glmQLFTest(contrast = ...)`. Both `p_val_adj` (the requested adjustment) and
#' `p_val_BH` use the full tested feature universe before fold-change display
#' filtering. Set `p.adjust.method = "BH"` to also use BH for `p_val_adj`; its
#' default remains `"bonferroni"`. A fold-change display filter is not a
#' minimum-effect-size hypothesis test.
#'
#' Seurat results retain one receipt per group under
#' `object@tools[["DEtest_pseudobulk"]]$edgeR_models`, or
#' `object@tools[[paste0("DEtest_", group.by)]]$edgeR_models`. Each receipt contains
#' `full_results`, input/tested/filtered feature IDs, raw pseudobulk counts,
#' sample metadata and cell membership, cell counts, library sizes, normalization
#' factors, design matrix, contrast, direction, residual degrees of freedom and
#' dependency versions. Bulk receipts are under
#' `S4Vectors::metadata(object)$DEtest$methods$de_edgeR_qlf$details$groups`, in each
#' comparison's `details$edgeR_model` (without per-cell membership).
#' Explicit `peak`/`cCRE` models require a `ChromatinAssay` or
#' `RangedSummarizedExperiment`; full and displayed results include 1-based closed
#' coordinates and supplied genome labels. No coordinates or count units are
#' guessed from feature names. Cells and technical libraries must not be relabeled
#' as independent biological replicates; metadata cannot establish independence.
#'
#' @export
#'
#' @seealso
#' [VolcanoPlot], [RunEnrichment], [RunGSEA], [GroupHeatmap]
#'
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunDEtest(
#'   object = pancreas_sub,
#'   group.by = "SubCellType",
#'   only.pos = FALSE
#' )
#' AllMarkers <- dplyr::filter(
#'   pancreas_sub@tools$DEtest_SubCellType$AllMarkers_wilcox,
#'   p_val_adj < 0.05 & avg_log2FC > 1
#' )
#' ht1 <- GroupHeatmap(
#'   pancreas_sub,
#'   features = AllMarkers$gene,
#'   feature_split = AllMarkers$group1,
#'   group.by = "SubCellType"
#' )
#' ht1$plot
#'
#' TopMarkers <- AllMarkers |>
#'   dplyr::group_by(gene) |>
#'   dplyr::top_n(1, avg_log2FC) |>
#'   dplyr::group_by(group1) |>
#'   dplyr::top_n(3, avg_log2FC)
#' ht2 <- GroupHeatmap(
#'   pancreas_sub,
#'   features = TopMarkers$gene,
#'   feature_split = TopMarkers$group1,
#'   group.by = "SubCellType",
#'   show_row_names = TRUE
#' )
#' ht2$plot
#'
#' pancreas_sub <- RunDEtest(
#'   object = pancreas_sub,
#'   group.by = "SubCellType",
#'   markers_type = "paired",
#'   cores = 2
#' )
#' PairedMarkers <- dplyr::filter(
#'   pancreas_sub@tools$DEtest_SubCellType$PairedMarkers_wilcox,
#'   p_val_adj < 0.05 & avg_log2FC > 1
#' )
#' ht3 <- GroupHeatmap(
#'   pancreas_sub,
#'   features = PairedMarkers$gene,
#'   feature_split = PairedMarkers$group1,
#'   group.by = "SubCellType"
#' )
#' ht3$plot
#'
#' data(panc8_sub)
#' panc8_sub <- RunIntegration(
#'   panc8_sub,
#'   batch = "tech",
#'   integration_methods = "Uncorrected"
#' )
#' CellDimPlot(
#'   panc8_sub,
#'   group.by = c("celltype", "tech")
#' )
#'
#' panc8_sub <- RunDEtest(
#'   object = panc8_sub,
#'   group.by = "celltype",
#'   grouping.var = "tech",
#'   markers_type = "conserved",
#'   cores = 2
#' )
#' ConservedMarkers1 <- dplyr::filter(
#'   panc8_sub@tools$DEtest_celltype$ConservedMarkers_wilcox,
#'   p_val_adj < 0.05 & avg_log2FC > 1
#' )
#' ht4 <- GroupHeatmap(
#'   panc8_sub,
#'   layer = "data",
#'   features = ConservedMarkers1$gene,
#'   feature_split = ConservedMarkers1$group1,
#'   group.by = "tech",
#'   split.by = "celltype",
#'   within_groups = TRUE
#' )
#' ht4$plot
#'
#' panc8_sub <- RunDEtest(
#'   object = panc8_sub,
#'   group.by = "tech",
#'   grouping.var = "celltype",
#'   markers_type = "conserved",
#'   cores = 2
#' )
#' ConservedMarkers2 <- dplyr::filter(
#'   panc8_sub@tools$DEtest_tech$ConservedMarkers_wilcox,
#'   p_val_adj < 0.05 & avg_log2FC > 1
#' )
#' ht4 <- GroupHeatmap(
#'   object = panc8_sub,
#'   layer = "data",
#'   features = ConservedMarkers2$gene,
#'   feature_split = ConservedMarkers2$group1,
#'   group.by = "tech",
#'   split.by = "celltype"
#' )
#' ht4$plot
#'
#' panc8_sub <- RunDEtest(
#'   object = panc8_sub,
#'   group.by = "celltype",
#'   grouping.var = "tech",
#'   markers_type = "disturbed",
#'   cores = 2
#' )
#' DisturbedMarkers <- dplyr::filter(
#'   panc8_sub@tools$DEtest_celltype$DisturbedMarkers_wilcox,
#'   p_val_adj < 0.05 & avg_log2FC > 1 & var1 == "smartseq2"
#' )
#' ht5 <- GroupHeatmap(
#'   object = panc8_sub,
#'   layer = "data",
#'   features = DisturbedMarkers$gene,
#'   feature_split = DisturbedMarkers$group1,
#'   group.by = "celltype",
#'   split.by = "tech"
#' )
#' ht5$plot
#'
#' gene_specific <- names(which(table(DisturbedMarkers$gene) == 1))
#' DisturbedMarkers_specific <- DisturbedMarkers[
#'   DisturbedMarkers$gene %in% gene_specific,
#' ]
#' ht6 <- GroupHeatmap(
#'   object = panc8_sub,
#'   layer = "data",
#'   features = DisturbedMarkers_specific$gene,
#'   feature_split = DisturbedMarkers_specific$group1,
#'   group.by = "celltype",
#'   split.by = "tech"
#' )
#' ht6$plot
#'
#' ht7 <- GroupHeatmap(
#'   object = panc8_sub,
#'   layer = "data",
#'   aggregate_fun = function(x) mean(expm1(x)) + 1,
#'   features = DisturbedMarkers_specific$gene,
#'   feature_split = DisturbedMarkers_specific$group1,
#'   group.by = "celltype",
#'   grouping.var = "tech",
#'   numerator = "smartseq2"
#' )
#' ht7$plot
#'
#' cell_index <- ave(
#'   seq_along(pancreas_sub$CellType),
#'   pancreas_sub$CellType,
#'   FUN = seq_along
#' )
#' pancreas_sub[["sample"]] <- paste0(
#'   "S",
#'   (cell_index - 1) %% 4 + 1
#' )
#' pancreas_sub[["condition"]] <- ifelse(
#'   pancreas_sub$sample %in% c("S1", "S2"),
#'   "ctrl",
#'   "case"
#' )
#' pancreas_sub <- RunDEtest(
#'   object = pancreas_sub,
#'   group.by = "CellType",
#'   sample_col = "sample",
#'   condition_col = "condition",
#'   test.use = "limma",
#'   fc.threshold = 1,
#'   layer = "counts",
#'   only.pos = FALSE
#' )
#' DEtestPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   test.use = "limma",
#'   group_use = "Ductal",
#'   plot_type = "volcano",
#'   x_metric = "avg_log2FC",
#'   y_metric = "p_val"
#' )
#'
#' pancreas_sub <- RunDEtest(
#'   object = pancreas_sub,
#'   group.by = "CellType",
#'   sample_col = "sample",
#'   condition_col = "condition",
#'   test.use = "edgeR",
#'   layer = "counts",
#'   fc.threshold = 1,
#'   min.cells.sample = 10,
#'   only.pos = FALSE
#' )
#' DEtestPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   test.use = "edgeR",
#'   group_use = "Ductal",
#'   plot_type = "volcano",
#'   x_metric = "avg_log2FC",
#'   y_metric = "p_val",
#'   DE_threshold = "abs(avg_log2FC) > log2(1.5) & p_val < 0.05"
#' )
#'
#' data(islet_bulk)
#' bulk_out <- RunDEtest(
#'   object = islet_bulk,
#'   condition_col = "condition",
#'   group1 = "control",
#'   group2 = "bfa",
#'   test.use = "edgeR",
#'   only.pos = FALSE,
#'   fc.threshold = 1
#' )
#' DEtestPlot(
#'   bulk_out,
#'   test.use = "edgeR",
#'   plot_type = "volcano",
#'   x_metric = "avg_log2FC",
#'   y_metric = "p_val"
#' )
#'
#' # Explicit paired sample-level model (synthetic biological-sample counts).
#' local({
#'   withr::local_preserve_seed()
#'   set.seed(11)
#'   samples <- data.frame(
#'     donor = factor(rep(paste0("D", 1:4), each = 2)),
#'     condition = factor(rep(c("control", "treated"), 4)),
#'     row.names = paste0("sample", 1:8)
#'   )
#'   counts <- matrix(rnbinom(200 * 8, mu = 60, size = 12),
#'     nrow = 200,
#'     dimnames = list(paste0("gene", 1:200), rownames(samples))
#'   )
#'   bulk <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(counts = counts), colData = samples
#'   )
#'   columns <- colnames(model.matrix(~ donor + condition, samples))
#'   contrast <- setNames(rep(0, length(columns)), columns)
#'   contrast["conditiontreated"] <- 1
#'   fitted <- RunDEtest(bulk,
#'     condition_col = "condition",
#'     group1 = "control", group2 = "treated", test.use = "edgeR",
#'     design = ~ donor + condition, contrast = contrast,
#'     only.pos = FALSE, fc.threshold = 1, p.adjust.method = "BH", verbose = FALSE
#'   )
#'   results <- S4Vectors::metadata(fitted)$DEtest$results
#'   stopifnot(all(results$p_val_BH >= 0 & results$p_val_BH <= 1))
#' })
#' # End explicit paired sample-level model.
RunDEtest <- function(
  object = NULL,
  ...
) {
  object_missing <- missing(object)
  dots <- as.list(match.call(expand.dots = FALSE)[["..."]])
  srt <- if ("srt" %in% names(dots)) ...elt(match("srt", names(dots))) else NULL
  object <- resolve_deprecated_srt(object, srt, object_missing)
  dots[["srt"]] <- NULL
  if (methods::is(object, "SummarizedExperiment")) {
    return(do.call(
      RunDEtest.SummarizedExperiment,
      c(list(object = object), dots),
      envir = parent.frame()
    ))
  }
  if (object_missing && methods::is(object, "Seurat")) {
    return(do.call(
      RunDEtest.Seurat,
      c(list(object = object), dots),
      envir = parent.frame()
    ))
  }
  UseMethod(generic = "RunDEtest", object = object)
}

#' @rdname RunDEtest
#' @export
RunDEtest.Seurat <- function(
  object,
  group.by = NULL,
  group1 = NULL,
  group2 = NULL,
  ident.1 = NULL,
  ident.2 = NULL,
  cells1 = NULL,
  cells2 = NULL,
  cells.1 = NULL,
  cells.2 = NULL,
  features = NULL,
  feature_type = c("gene", "peak", "cCRE"),
  markers_type = c(
    "all",
    "paired",
    "conserved",
    "disturbed"
  ),
  grouping.var = NULL,
  meta.method = c(
    "maximump",
    "minimump",
    "wilkinsonp",
    "meanp",
    "sump",
    "votep"
  ),
  test.use = "wilcox",
  only.pos = TRUE,
  fc.threshold = 1.5,
  logfc.threshold = NULL,
  base = 2,
  pseudocount.use = 1,
  mean.fxn = NULL,
  min.pct = 0.1,
  min.diff.pct = -Inf,
  max.cells.per.ident = Inf,
  latent.vars = NULL,
  min.cells.feature = 3,
  min.cells.group = 3,
  norm.method = "LogNormalize",
  sample_col = NULL,
  condition_col = NULL,
  min.cells.sample = 10,
  bulk_assay = "counts",
  p.adjust.method = "bonferroni",
  layer = "data",
  assay = NULL,
  seed = 11,
  verbose = TRUE,
  cores = 1,
  design = NULL,
  contrast = NULL,
  srt = NULL,
  ...
) {
  RunDEtestCheckDesign(design, contrast, test.use)
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  set.seed(seed)
  feature_type <- match.arg(feature_type)
  markers_type <- match.arg(markers_type)
  meta.method <- match.arg(meta.method)
  min_cells_sample_specified <- !missing(min.cells.sample)
  min.cells.sample <- RunDEtestCheckMinCellsSample(min.cells.sample)
  if (is.null(assay)) {
    assay <- SeuratObject::DefaultAssay(srt)
  }
  if (!is.null(ident.1)) {
    if (
      !is.null(group1) &&
        !identical(as.character(group1), as.character(ident.1))
    ) {
      log_message(
        "Both {.arg group1} and Seurat-style {.arg ident.1} were provided; using {.arg ident.1}.",
        message_type = "warning",
        verbose = verbose
      )
    }
    group1 <- ident.1
  }
  if (!is.null(ident.2)) {
    if (
      !is.null(group2) &&
        !identical(as.character(group2), as.character(ident.2))
    ) {
      log_message(
        "Both {.arg group2} and Seurat-style {.arg ident.2} were provided; using {.arg ident.2}.",
        message_type = "warning",
        verbose = verbose
      )
    }
    group2 <- ident.2
  }
  if (!is.null(cells.1)) {
    if (
      !is.null(cells1) &&
        !identical(as.character(cells1), as.character(cells.1))
    ) {
      log_message(
        "Both {.arg cells1} and Seurat-style {.arg cells.1} were provided; using {.arg cells.1}.",
        message_type = "warning",
        verbose = verbose
      )
    }
    cells1 <- cells.1
  }
  if (!is.null(cells.2)) {
    if (
      !is.null(cells2) &&
        !identical(as.character(cells2), as.character(cells.2))
    ) {
      log_message(
        "Both {.arg cells2} and Seurat-style {.arg cells.2} were provided; using {.arg cells.2}.",
        message_type = "warning",
        verbose = verbose
      )
    }
    cells2 <- cells.2
  }
  if (!is.null(logfc.threshold)) {
    if (!missing(fc.threshold)) {
      log_message(
        "Both {.arg fc.threshold} and Seurat-style {.arg logfc.threshold} were provided; using {.arg logfc.threshold}.",
        message_type = "warning",
        verbose = verbose
      )
    }
    fc.threshold <- base^logfc.threshold
  }

  sample_level_methods <- detest_sample_methods()
  is_sample_level <- test.use %in% sample_level_methods
  if (is_sample_level) {
    if (markers_type != "all") {
      log_message(
        "Sample-level differential testing currently supports only {.val all} markers.",
        message_type = "error"
      )
    }
    if (!is.null(cells1) || !is.null(cells2)) {
      log_message(
        "{.arg cells1} and {.arg cells2} are not supported for sample-level differential testing. Use {.arg group1} and {.arg group2} to specify condition labels.",
        message_type = "error"
      )
    }
    if (!is.null(grouping.var)) {
      log_message(
        "{.arg grouping.var} is not supported for sample-level differential testing.",
        message_type = "error"
      )
    }
    if (!identical(layer, "counts")) {
      log_message(
        "Sample-level differential testing uses the {.arg counts} layer. Reset {.arg layer = 'counts'}.",
        message_type = "warning",
        verbose = verbose
      )
      layer <- "counts"
    }
    return(RunDEtest_pseudobulk(
      srt = srt,
      group.by = group.by,
      group1 = group1,
      group2 = group2,
      features = features,
      feature_type = feature_type,
      markers_type = markers_type,
      test.use = test.use,
      only.pos = only.pos,
      fc.threshold = fc.threshold,
      base = base,
      sample_col = sample_col,
      condition_col = condition_col,
      min.cells.sample = min.cells.sample,
      design = design,
      contrast = contrast,
      p.adjust.method = p.adjust.method,
      layer = layer,
      assay = assay,
      verbose = verbose,
      cores = cores,
      ...
    ))
  }

  if (!is.null(sample_col) || !is.null(condition_col)) {
    log_message(
      "{.arg sample_col} and {.arg condition_col} are only used by sample-level methods. Ignoring them for cell-level differential testing.",
      message_type = "warning",
      verbose = verbose
    )
    sample_col <- NULL
    condition_col <- NULL
  }
  if (isTRUE(min_cells_sample_specified)) {
    log_message(
      "{.arg min.cells.sample} is only used by sample-level methods. Ignoring it for cell-level differential testing.",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (markers_type %in% c("conserved", "disturbed")) {
    if (is.null(grouping.var)) {
      log_message(
        "'grouping.var' must be provided when finding conserved or disturbed markers",
        message_type = "error"
      )
    }
  }

  peak_request <- feature_type %in% c("peak", "cCRE")
  peak_counts <- is_peak_counts(srt, assay)
  if (
    identical(layer, "data") &&
      inherits(srt[[assay]], "Assay5") &&
      (peak_counts || peak_request)
  ) {
    if (!peak_request) {
      stop(
        "Peak counts cannot be auto-normalized as RNA. Set feature_type = 'peak' or use raw counts.",
        call. = FALSE
      )
    }
    if (
      identical(srt[[assay]]@misc[["scop_modality"]], "RNA") ||
        identical(
          unique(attr(
            GetAssayData5(srt, assay = assay, layer = "counts"),
            "feature_type"
          )),
          "Gene Expression"
        )
    ) {
      stop(
        "Peak testing conflicts with the recorded RNA modality.",
        call. = FALSE
      )
    }
    data_names <- grep("^data([.]|$)", names(srt[[assay]]@layers), value = TRUE)
    if (!length(data_names)) {
      srt <- peak_tfidf(srt, assay)
    } else if (
      length(data_names) != 1L ||
        (disk_assay_has_disk(srt, assay) &&
          !isTRUE(attr(srt[[assay]]@layers[[data_names]], "scop_tfidf")))
    ) {
      stop(
        "Existing peak data are not verified TFIDF. Use raw counts or a counts-only assay.",
        call. = FALSE
      )
    }
  }
  data_layer <- suppressWarnings(tryCatch(
    GetAssayData5(srt, layer = layer, assay = assay),
    error = function(e) NULL
  ))
  if (
    identical(layer, "data") &&
      (is.null(data_layer) || any(dim(data_layer) == 0L))
  ) {
    srt <- RunDEtestNormalizeDataLayer(
      object = srt,
      assay = assay,
      reason = "The data layer is missing.",
      verbose = verbose
    )
    data_layer <- NULL
  }

  sparse_data <- NULL
  if (
    markers_type %in%
      c("all", "paired") &&
      identical(layer, "data") &&
      identical(class(srt)[[1L]], "Seurat") &&
      inherits(data_layer, "dgCMatrix")
  ) {
    assay_object <- srt[[assay]]
    if (
      class(assay_object)[[1L]] %in%
        c("Assay", "Assay5") &&
        identical(SeuratObject::Layers(assay_object, search = "data"), "data")
    ) {
      sparse_data <- data_layer
    }
  }
  status <- if (isTRUE(attr(data_layer, "scop_tfidf"))) {
    "log_normalized_counts"
  } else if (is.null(sparse_data)) {
    CheckDataType(srt, layer = layer, assay = assay)
  } else {
    CheckDataType(sparse_data)
  }
  if (layer == "counts" && status != "raw_counts") {
    log_message(
      "Data in the {.arg counts} layer is not raw counts",
      message_type = "error"
    )
  }
  if (layer == "data" && status != "log_normalized_counts") {
    sparse_data <- NULL
    if (status == "raw_counts") {
      srt <- RunDEtestNormalizeDataLayer(
        object = srt,
        assay = assay,
        reason = "Data in the data layer contains raw counts.",
        verbose = verbose
      )
    }
    if (status == "raw_normalized_counts") {
      srt <- RunDEtestNormalizeDataLayer(
        object = srt,
        assay = assay,
        reason = "Data in the data layer contains raw normalized counts.",
        verbose = verbose
      )
    }
    if (status == "unknown") {
      log_message(
        "Data in the 'data' layer is unknown. Please check the data type",
        message_type = "warning",
        verbose = verbose
      )
    }
  }

  log_message(
    "Start differential expression test",
    verbose = verbose
  )
  if (fc.threshold < 1) {
    log_message(
      "{.arg fc.threshold} must be greater than or equal to 1",
      message_type = "error"
    )
  }

  if (!is.null(cells1) || !is.null(group1)) {
    if (is.null(cells1)) {
      if (is.null(group.by)) {
        log_message(
          "{.arg group.by} must be provided when {.arg group1} specified",
          message_type = "error"
        )
      }
      cells1 <- colnames(srt)[srt[[group.by, drop = TRUE]] %in% group1]
    }
    if (is.null(cells2) && !is.null(group2)) {
      cells2 <- colnames(srt)[srt[[group.by, drop = TRUE]] %in% group2]
    }
    if (!all(cells1 %in% colnames(srt))) {
      log_message(
        "{.arg cells1} has some cells not in {.cls Seurat}",
        message_type = "error"
      )
    }
    if (is.null(cells2)) {
      cells2 <- colnames(srt)[!colnames(srt) %in% cells1]
      group2 <- "others"
    }
    if (!all(cells2 %in% colnames(srt))) {
      log_message(
        "{.arg cells2} has some cells not in {.cls Seurat}",
        message_type = "error"
      )
    }
    if (length(cells1) < 3 || length(cells2) < 3) {
      log_message(
        "Cell groups must have more than 3 cells",
        message_type = "error"
      )
    }

    log_message(
      "Find ",
      markers_type,
      " markers(",
      test.use,
      ") for custom cell groups...",
      verbose = verbose
    )

    if (markers_type == "all") {
      markers <- marker_find_pair(
        object = srt,
        assay = assay,
        layer = layer,
        cells.1 = cells1,
        cells.2 = cells2,
        features = features,
        test.use = test.use,
        logfc.threshold = log(fc.threshold, base = base),
        base = base,
        min.pct = min.pct,
        min.diff.pct = min.diff.pct,
        max.cells.per.ident = max.cells.per.ident,
        min.cells.feature = min.cells.feature,
        min.cells.group = min.cells.group,
        latent.vars = latent.vars,
        only.pos = only.pos,
        norm.method = norm.method,
        pseudocount.use = pseudocount.use,
        mean.fxn = mean.fxn,
        verbose = FALSE,
        ...
      )

      if (!is.null(markers) && nrow(markers) > 0) {
        markers[, "gene"] <- rownames(markers)
        group1_str <- if (is.null(group1)) {
          "group1"
        } else if (length(group1) > 1) {
          paste(group1, collapse = ";")
        } else {
          as.character(group1)
        }
        group2_str <- if (is.null(group2)) {
          "group2"
        } else if (length(group2) > 1) {
          paste(group2, collapse = ";")
        } else {
          as.character(group2)
        }
        markers[, "group1"] <- group1_str
        markers[, "group2"] <- group2_str
        rownames(markers) <- NULL
        markers[, "group1"] <- factor(
          markers[, "group1"],
          levels = unique(markers[, "group1"])
        )
        if ("p_val" %in% colnames(markers)) {
          markers$p_val_adj <- marker_adjust(markers$p_val, p.adjust.method)
          markers$p_val <- marker_probabilities(markers$p_val)
        }
        markers[, "test_group_number"] <- 1L
        markers[, "test_group"] <- as.character(markers[, "group1"])
        srt@tools[["DEtest_custom"]][[paste0(
          "AllMarkers_",
          test.use
        )]] <- markers
        srt@tools[["DEtest_custom"]][["cells1"]] <- cells1
        srt@tools[["DEtest_custom"]][["cells2"]] <- cells2
      } else {
        log_message(
          "No markers found.",
          message_type = "warning",
          verbose = verbose
        )
      }
    }

    if (markers_type == "conserved") {
      markers <- FindConservedMarkers2(
        object = srt,
        assay = assay,
        layer = layer,
        cells.1 = cells1,
        cells.2 = cells2,
        features = features,
        grouping.var = grouping.var,
        test.use = test.use,
        logfc.threshold = log(fc.threshold, base = base),
        base = base,
        min.pct = min.pct,
        min.diff.pct = min.diff.pct,
        max.cells.per.ident = max.cells.per.ident,
        min.cells.feature = min.cells.feature,
        min.cells.group = min.cells.group,
        latent.vars = latent.vars,
        only.pos = only.pos,
        norm.method = norm.method,
        meta.method = meta.method,
        pseudocount.use = pseudocount.use,
        mean.fxn = mean.fxn,
        verbose = FALSE,
        ...
      )
      if (!is.null(markers) && nrow(markers) > 0) {
        markers[, "gene"] <- rownames(markers)
        group1_str <- if (is.null(group1)) {
          "group1"
        } else if (length(group1) > 1) {
          paste(group1, collapse = ";")
        } else {
          as.character(group1)
        }
        group2_str <- if (is.null(group2)) {
          "group2"
        } else if (length(group2) > 1) {
          paste(group2, collapse = ";")
        } else {
          as.character(group2)
        }
        markers[, "group1"] <- group1_str
        markers[, "group2"] <- group2_str
        rownames(markers) <- NULL
        markers[, "group1"] <- factor(
          markers[, "group1"],
          levels = unique(markers[, "group1"])
        )
        if ("p_val" %in% colnames(markers)) {
          markers[, "p_val_adj"] <- stats::p.adjust(
            markers[, "p_val"],
            method = p.adjust.method
          )
        }
        markers <- add_marker_group_summary(markers)
        srt@tools[["DEtest_custom"]][[paste0(
          "ConservedMarkers_",
          test.use
        )]] <- markers
        srt@tools[["DEtest_custom"]][["cells1"]] <- cells1
        srt@tools[["DEtest_custom"]][["cells2"]] <- cells2
      } else {
        log_message(
          "No markers found.",
          message_type = "warning",
          verbose = verbose
        )
      }
    }
    if (markers_type == "disturbed") {
      srt_tmp <- srt
      srt_tmp[[grouping.var, drop = TRUE]][setdiff(
        colnames(srt_tmp),
        cells1
      )] <- NA
      srt_tmp <- RunDEtest(
        object = srt_tmp,
        assay = assay,
        layer = layer,
        group.by = grouping.var,
        markers_type = "all",
        features = features,
        test.use = test.use,
        fc.threshold = fc.threshold,
        base = base,
        min.pct = min.pct,
        min.diff.pct = min.diff.pct,
        max.cells.per.ident = max.cells.per.ident,
        min.cells.feature = min.cells.feature,
        min.cells.group = min.cells.group,
        latent.vars = latent.vars,
        only.pos = only.pos,
        norm.method = norm.method,
        p.adjust.method = p.adjust.method,
        pseudocount.use = pseudocount.use,
        mean.fxn = mean.fxn,
        cores = cores,
        seed = seed,
        verbose = FALSE,
        ...
      )
      markers <- srt_tmp@tools[[paste0("DEtest_", grouping.var)]][[paste0(
        "AllMarkers_",
        test.use
      )]]
      if (!is.null(markers) && nrow(markers) > 0) {
        colnames(markers) <- gsub("group", "var", colnames(markers))
        markers[["group1"]] <- group1 %||% "group1"
        srt@tools[["DEtest_custom"]][[paste0(
          "DisturbedMarkers_",
          test.use
        )]] <- markers
        srt@tools[["DEtest_custom"]][["cells1"]] <- cells1
      } else {
        log_message(
          "No markers found",
          message_type = "warning",
          verbose = verbose
        )
      }
    }
  } else {
    if (is.null(group.by)) {
      cell_group <- Seurat::Idents(srt)
      group.by <- "active.ident"
    } else {
      cell_group <- srt[[group.by, drop = TRUE]]
    }
    if (!is.factor(cell_group)) {
      cell_group <- factor(cell_group, levels = unique(cell_group))
    }
    cell_group <- lapply(levels(cell_group), function(x) {
      cell <- cell_group[cell_group == x]
      out <- sample(
        cell,
        size = min(max.cells.per.ident, length(cell)),
        replace = FALSE
      )
      return(out)
    })
    cell_group <- stats::setNames(
      unlist(
        lapply(cell_group, function(x) x),
        use.names = FALSE
      ),
      unlist(lapply(cell_group, names))
    )

    args1 <- list(
      object = srt,
      assay = assay,
      layer = layer,
      features = features,
      test.use = test.use,
      logfc.threshold = log(fc.threshold, base = base),
      base = base,
      min.pct = min.pct,
      min.diff.pct = min.diff.pct,
      max.cells.per.ident = max.cells.per.ident,
      min.cells.feature = min.cells.feature,
      min.cells.group = min.cells.group,
      latent.vars = latent.vars,
      only.pos = only.pos,
      norm.method = norm.method,
      pseudocount.use = pseudocount.use,
      mean.fxn = mean.fxn,
      verbose = FALSE,
      ...
    )

    log_message(
      "Find ",
      markers_type,
      " markers(",
      test.use,
      ") among ",
      nlevels(cell_group),
      " groups..."
    )

    find_markers_fun <- marker_find_pair
    find_conserved_markers_fun <- FindConservedMarkers2
    run_detest_fun <- RunDEtest

    if (markers_type == "all") {
      AllMarkers <- RunDEtestFindAllMarkers(
        srt = srt,
        assay = assay,
        layer = layer,
        cell_group = cell_group,
        features = features,
        test.use = test.use,
        logfc.threshold = log(fc.threshold, base = base),
        base = base,
        min.pct = min.pct,
        min.diff.pct = min.diff.pct,
        min.cells.feature = min.cells.feature,
        min.cells.group = min.cells.group,
        latent.vars = latent.vars,
        only.pos = only.pos,
        norm.method = norm.method,
        pseudocount.use = pseudocount.use,
        mean.fxn = mean.fxn,
        p.adjust.method = p.adjust.method,
        cores = cores,
        data.use = sparse_data,
        max.cells.per.ident = max.cells.per.ident,
        ...
      )
      if (is.null(AllMarkers)) {
        retained <- names(cell_group)[!is.na(cell_group)]
        if (
          length(retained) &&
            length(retained) < ncol(srt) &&
            length(list(...)) == 0L &&
            identical(test.use, "wilcox") &&
            identical(layer, "data") &&
            identical(status, "log_normalized_counts") &&
            identical(norm.method, "LogNormalize") &&
            is.null(latent.vars) &&
            is.null(mean.fxn) &&
            is.null(features) &&
            identical(max.cells.per.ident, Inf) &&
            isTRUE(cores == 1L) &&
            !isTRUE(check_r("presto", install = FALSE, verbose = FALSE)[[
              "presto"
            ]]) &&
            !isTRUE(check_r("limma", install = FALSE, verbose = FALSE)[[
              "limma"
            ]])
        ) {
          data <- RunDEtestBaseWilcoxData(srt, assay, data = sparse_data)
          if (
            !is.null(data) &&
              identical(colnames(data), colnames(srt)) &&
              all(retained %in% colnames(data))
          ) {
            selected <- colnames(data)[colnames(data) %in% retained]
            restore_seed <- rng_seed_restorer()
            candidate <- tryCatch(
              {
                subset_object <- srt[, selected]
                subset_data <- GetAssayData5(
                  subset_object,
                  assay = assay,
                  layer = layer
                )
                if (
                  inherits(subset_data, "dgCMatrix") &&
                    identical(rownames(subset_data), rownames(data)) &&
                    identical(colnames(subset_data), selected)
                ) {
                  subset_object
                }
              },
              error = function(e) NULL,
              finally = restore_seed()
            )
            if (!is.null(candidate)) {
              args1$object <- candidate
            }
          }
        }
        AllMarkers <- parallelize_fun(
          levels(cell_group),
          function(group) {
            cells.1 <- names(cell_group)[which(cell_group == group)]
            cells.2 <- names(cell_group)[which(cell_group != group)]
            if (length(cells.1) < 3 || length(cells.2) < 3) {
              return(NULL)
            } else {
              args1[["cells.1"]] <- cells.1
              args1[["cells.2"]] <- cells.2
              markers <- do.call(find_markers_fun, args1)
              if (!is.null(markers) && nrow(markers) > 0) {
                markers[, "gene"] <- rownames(markers)
                markers[, "group1"] <- as.character(group)
                markers[, "group2"] <- "others"
                if ("p_val" %in% colnames(markers)) {
                  markers$p_val_adj <- marker_adjust(
                    markers$p_val,
                    p.adjust.method
                  )
                  markers$p_val <- marker_probabilities(markers$p_val)
                }
                return(markers)
              } else {
                return(NULL)
              }
            }
          },
          cores = cores,
          verbose = verbose
        )
        RunDEtestStopOnParallelErrors(
          AllMarkers,
          context = "All-marker differential testing"
        )
        AllMarkers <- do.call(rbind.data.frame, AllMarkers)
      }
      if (!is.null(AllMarkers) && nrow(AllMarkers) > 0) {
        rownames(AllMarkers) <- NULL
        AllMarkers[, "group1"] <- factor(
          AllMarkers[, "group1"],
          levels = levels(cell_group)
        )
        AllMarkers <- add_marker_group_summary(AllMarkers)
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "AllMarkers_",
          test.use
        )]] <- AllMarkers
      } else {
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "AllMarkers_",
          test.use
        )]] <- data.frame()
      }
    }

    if (markers_type == "paired") {
      pair <- expand.grid(x = levels(cell_group), y = levels(cell_group))
      pair <- pair[pair[, 1] != pair[, 2], , drop = FALSE]
      cell_index <- split(names(cell_group), cell_group)
      format_pair_markers <- function(markers, group1, group2) {
        if (is.null(markers) || nrow(markers) == 0L) {
          return(NULL)
        }
        if (isTRUE(only.pos)) {
          fc_col <- paste0("avg_log", base, "FC")
          markers <- markers[markers[[fc_col]] > 0, , drop = FALSE]
          if (nrow(markers) == 0L) {
            return(NULL)
          }
        }
        markers[, "gene"] <- rownames(markers)
        markers[, "group1"] <- group1
        markers[, "group2"] <- group2
        if ("p_val" %in% colnames(markers)) {
          markers$p_val_adj <- marker_adjust(markers$p_val, p.adjust.method)
          markers$p_val <- marker_probabilities(markers$p_val)
        }
        markers
      }
      symmetric_wilcox <- RunDEtestCanReuseSymmetricWilcox(
        test.use = test.use,
        layer = layer,
        latent.vars = latent.vars,
        mean.fxn = mean.fxn,
        norm.method = norm.method,
        features = features,
        min.cells.feature = min.cells.feature,
        min.cells.group = min.cells.group,
        pseudocount.use = pseudocount.use,
        extra_args = list(...)
      )
      if (isTRUE(symmetric_wilcox)) {
        unordered_pair <- utils::combn(levels(cell_group), 2)
        pair_results <- RunDEtestPairedWilcox(
          args1,
          unordered_pair,
          cell_index,
          cores,
          verbose,
          data.use = sparse_data
        )
        if (is.null(pair_results)) {
          pair_results <- parallelize_fun(
            seq_len(ncol(unordered_pair)),
            function(i) {
              group1 <- unordered_pair[1, i]
              group2 <- unordered_pair[2, i]
              if (
                length(cell_index[[group1]]) < 3 ||
                  length(cell_index[[group2]]) < 3
              ) {
                return(list(group1 = group1, group2 = group2, markers = NULL))
              }
              pair_args <- args1
              pair_args[["cells.1"]] <- cell_index[[group1]]
              pair_args[["cells.2"]] <- cell_index[[group2]]
              pair_args[["only.pos"]] <- FALSE
              list(
                group1 = group1,
                group2 = group2,
                markers = do.call(find_markers_fun, pair_args)
              )
            },
            cores = cores,
            verbose = verbose
          )
        }
        RunDEtestStopOnParallelErrors(
          pair_results,
          context = "Paired differential testing"
        )
        marker_lookup <- list()
        fc_col <- paste0("avg_log", base, "FC")
        for (result in pair_results) {
          forward <- result$markers
          if (is.null(forward) || nrow(forward) == 0L) {
            next
          }
          reverse <- forward
          reverse[[fc_col]] <- -reverse[[fc_col]]
          reverse_pct <- reverse[["pct.1"]]
          reverse[["pct.1"]] <- reverse[["pct.2"]]
          reverse[["pct.2"]] <- reverse_pct
          marker_lookup[[result$group1]][[result$group2]] <- forward
          marker_lookup[[result$group2]][[result$group1]] <- reverse
        }
        PairedMarkers <- lapply(seq_len(nrow(pair)), function(i) {
          group1 <- as.character(pair[i, 1])
          group2 <- as.character(pair[i, 2])
          format_pair_markers(marker_lookup[[group1]][[group2]], group1, group2)
        })
      } else {
        PairedMarkers <- parallelize_fun(
          seq_len(nrow(pair)),
          function(i) {
            cells.1 <- cell_index[[as.character(pair[i, 1])]]
            cells.2 <- cell_index[[as.character(pair[i, 2])]]
            if (length(cells.1) < 3 || length(cells.2) < 3) {
              return(NULL)
            }
            args1[["cells.1"]] <- cells.1
            args1[["cells.2"]] <- cells.2
            markers <- do.call(find_markers_fun, args1)
            format_pair_markers(
              markers,
              as.character(pair[i, 1]),
              as.character(pair[i, 2])
            )
          },
          cores = cores,
          verbose = verbose
        )
      }
      RunDEtestStopOnParallelErrors(
        PairedMarkers,
        context = "Paired differential testing"
      )
      PairedMarkers <- do.call(rbind.data.frame, PairedMarkers)
      if (!is.null(PairedMarkers) && nrow(PairedMarkers) > 0) {
        rownames(PairedMarkers) <- NULL
        PairedMarkers[, "group1"] <- factor(
          PairedMarkers[, "group1"],
          levels = levels(cell_group)
        )
        PairedMarkers[, "test_group_number"] <- as.integer(
          table(PairedMarkers[["gene"]])[PairedMarkers[, "gene"]]
        )
        PairedMarkersMatrix <- as.data.frame.matrix(
          table(
            PairedMarkers[, c("gene", "group1")]
          )
        )
        PairedMarkers[, "test_group"] <- apply(
          PairedMarkersMatrix,
          1,
          function(x) {
            paste0(colnames(PairedMarkersMatrix)[x > 0], collapse = ";")
          }
        )[PairedMarkers[, "gene"]]
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "PairedMarkers_",
          test.use
        )]] <- PairedMarkers
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "PairedMarkersMatrix_",
          test.use
        )]] <- PairedMarkersMatrix
      } else {
        log_message(
          "No markers found",
          message_type = "warning",
          verbose = verbose
        )
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "PairedMarkers_",
          test.use
        )]] <- data.frame()
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "PairedMarkersMatrix_",
          test.use
        )]] <- NULL
      }
    }

    if (markers_type == "conserved") {
      conserved_find_markers <- RunDEtestConservedWilcox(
        args1,
        cell_group,
        grouping.var,
        cores
      )
      conserved_worker <- function(group) {
        cells.1 <- names(cell_group)[which(cell_group == group)]
        cells.2 <- names(cell_group)[which(cell_group != group)]
        if (length(cells.1) < 3 || length(cells.2) < 3) {
          return(NULL)
        } else {
          conserved_args <- args1
          conserved_args[["cells.1"]] <- cells.1
          conserved_args[["cells.2"]] <- cells.2
          conserved_args[["grouping.var"]] <- grouping.var
          conserved_args[["meta.method"]] <- meta.method
          conserved_args[["find_markers"]] <- conserved_find_markers
          markers <- do.call(find_conserved_markers_fun, conserved_args)
          if (!is.null(markers) && nrow(markers) > 0) {
            markers[, "gene"] <- rownames(markers)
            markers[, "group1"] <- as.character(group)
            markers[, "group2"] <- "others"
            if ("p_val" %in% colnames(markers)) {
              markers[, "p_val_adj"] <- stats::p.adjust(
                markers[, "p_val"],
                method = p.adjust.method
              )
            }
            return(markers)
          } else {
            return(NULL)
          }
        }
      }
      environment(conserved_worker) <- list2env(
        list(
          cell_group = cell_group,
          args1 = args1,
          grouping.var = grouping.var,
          meta.method = meta.method,
          find_conserved_markers_fun = find_conserved_markers_fun,
          conserved_find_markers = conserved_find_markers,
          p.adjust.method = p.adjust.method
        ),
        parent = baseenv()
      )
      ConservedMarkers <- parallelize_fun(
        levels(cell_group),
        conserved_worker,
        cores = cores,
        verbose = verbose
      )
      RunDEtestStopOnParallelErrors(
        ConservedMarkers,
        context = "Conserved-marker differential testing"
      )
      ConservedMarkers <- do.call(
        rbind.data.frame,
        lapply(
          ConservedMarkers,
          function(x) {
            x[, c(
              "avg_log2FC",
              "pct.1",
              "pct.2",
              "max_pval",
              "p_val",
              "p_val_adj",
              "gene",
              "group1",
              "group2"
            )]
          }
        )
      )
      if (!is.null(ConservedMarkers) && nrow(ConservedMarkers) > 0) {
        rownames(ConservedMarkers) <- NULL
        ConservedMarkers[, "group1"] <- factor(
          ConservedMarkers[, "group1"],
          levels = levels(cell_group)
        )
        ConservedMarkers <- add_marker_group_summary(ConservedMarkers)
        ConservedMarkers <- ConservedMarkers[, c(
          "avg_log2FC",
          "pct.1",
          "pct.2",
          "max_pval",
          "p_val",
          "p_val_adj",
          "gene",
          "group1",
          "group2",
          "test_group_number",
          "test_group"
        )]
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "ConservedMarkers_",
          test.use
        )]] <- ConservedMarkers
      } else {
        log_message(
          "No markers found",
          message_type = "warning",
          verbose = verbose
        )
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "ConservedMarkers_",
          test.use
        )]] <- data.frame()
      }
    }

    if (markers_type == "disturbed") {
      DisturbedMarkers <- parallelize_fun(
        levels(cell_group),
        function(group) {
          cells.1 <- names(cell_group)[which(cell_group == group)]
          srt_tmp <- srt
          srt_tmp[[grouping.var, drop = TRUE]][setdiff(
            colnames(srt_tmp),
            cells.1
          )] <- NA
          if (
            length(stats::na.omit(unique(srt_tmp[[
              grouping.var,
              drop = TRUE
            ]]))) <
              2
          ) {
            return(NULL)
          } else {
            srt_tmp <- run_detest_fun(
              object = srt_tmp,
              assay = assay,
              layer = layer,
              group.by = grouping.var,
              markers_type = "all",
              features = features,
              test.use = test.use,
              fc.threshold = fc.threshold,
              base = base,
              min.pct = min.pct,
              min.diff.pct = min.diff.pct,
              max.cells.per.ident = max.cells.per.ident,
              min.cells.feature = min.cells.feature,
              min.cells.group = min.cells.group,
              latent.vars = latent.vars,
              only.pos = only.pos,
              norm.method = norm.method,
              p.adjust.method = p.adjust.method,
              pseudocount.use = pseudocount.use,
              mean.fxn = mean.fxn,
              cores = cores,
              seed = seed,
              verbose = FALSE,
              ...
            )
            markers <- srt_tmp@tools[[paste0("DEtest_", grouping.var)]][[paste0(
              "AllMarkers_",
              test.use
            )]]
            if (!is.null(markers) && nrow(markers) > 0) {
              colnames(markers) <- gsub("group", "var", colnames(markers))
              markers[["group1"]] <- as.character(group)
              return(markers)
            } else {
              return(NULL)
            }
          }
        },
        cores = cores,
        verbose = verbose
      )

      RunDEtestStopOnParallelErrors(
        DisturbedMarkers,
        context = "Disturbed-marker differential testing"
      )
      DisturbedMarkers <- do.call(rbind.data.frame, DisturbedMarkers)
      if (!is.null(DisturbedMarkers) && nrow(DisturbedMarkers) > 0) {
        rownames(DisturbedMarkers) <- NULL
        DisturbedMarkers[, "group1"] <- factor(
          DisturbedMarkers[, "group1"],
          levels = levels(cell_group)
        )
        DisturbedMarkers <- add_marker_group_summary(
          DisturbedMarkers,
          distinct = TRUE
        )
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "DisturbedMarkers_",
          test.use
        )]] <- DisturbedMarkers
      } else {
        log_message(
          "No markers found.",
          message_type = "warning",
          verbose = verbose
        )
        srt@tools[[paste0("DEtest_", group.by)]][[paste0(
          "DisturbedMarkers_",
          test.use
        )]] <- data.frame()
      }
    }
  }

  log_message(
    "Differential expression test completed",
    message_type = "success",
    verbose = verbose
  )

  return(srt)
}

#' @rdname RunDEtest
#' @export
RunDEtest.SummarizedExperiment <- function(
  object,
  group.by = NULL,
  group1 = NULL,
  group2 = NULL,
  cells1 = NULL,
  cells2 = NULL,
  features = NULL,
  feature_type = c("gene", "peak", "cCRE"),
  markers_type = c(
    "all",
    "paired",
    "conserved",
    "disturbed"
  ),
  grouping.var = NULL,
  meta.method = c(
    "maximump",
    "minimump",
    "wilkinsonp",
    "meanp",
    "sump",
    "votep"
  ),
  test.use = "edgeR",
  only.pos = TRUE,
  fc.threshold = 1.5,
  base = 2,
  pseudocount.use = 1,
  mean.fxn = NULL,
  min.pct = 0.1,
  min.diff.pct = -Inf,
  max.cells.per.ident = Inf,
  latent.vars = NULL,
  min.cells.feature = 3,
  min.cells.group = 3,
  norm.method = "LogNormalize",
  sample_col = NULL,
  condition_col = NULL,
  min.cells.sample = 10,
  bulk_assay = "counts",
  p.adjust.method = "bonferroni",
  layer = "counts",
  assay = NULL,
  seed = 11,
  verbose = TRUE,
  cores = 1,
  design = NULL,
  contrast = NULL,
  srt = NULL,
  ...
) {
  explicit_design <- RunDEtestCheckDesign(design, contrast, test.use)
  set.seed(seed)
  feature_type <- match.arg(feature_type)
  markers_type <- match.arg(markers_type)
  meta.method <- match.arg(meta.method)
  bulk_se <- resolve_deprecated_srt(object, srt, missing(object))

  if (!identical(feature_type, "gene") && !explicit_design) {
    log_message(
      "{.arg feature_type} currently supports only {.val gene} for {.cls SummarizedExperiment} input.",
      message_type = "error"
    )
  }
  if (markers_type %in% c("conserved", "disturbed")) {
    log_message(
      "{.arg markers_type} values {.val conserved} and {.val disturbed} are not supported for {.cls SummarizedExperiment} input.",
      message_type = "error"
    )
  }
  if (!is.null(cells1) || !is.null(cells2)) {
    log_message(
      "{.arg cells1} and {.arg cells2} are not supported for {.cls SummarizedExperiment} input.",
      message_type = "error"
    )
  }
  if (!is.null(sample_col)) {
    log_message(
      "{.arg sample_col} is ignored for {.cls SummarizedExperiment} input because bulk sample IDs are taken from column names.",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (!missing(min.cells.sample)) {
    log_message(
      "{.arg min.cells.sample} is ignored for {.cls SummarizedExperiment} input because bulk samples have no per-sample cell counts.",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (!identical(layer, "counts")) {
    log_message(
      "{.arg layer} is ignored for {.cls SummarizedExperiment} input. Use {.arg bulk_assay} instead.",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (!is.null(assay)) {
    log_message(
      "{.arg assay} is ignored for {.cls SummarizedExperiment} input. Use {.arg bulk_assay} instead.",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (!is.null(grouping.var)) {
    log_message(
      "{.arg grouping.var} is not supported for {.cls SummarizedExperiment} input.",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (
    !is.null(latent.vars) ||
      !isTRUE(identical(norm.method, "LogNormalize")) ||
      !isTRUE(identical(pseudocount.use, 1)) ||
      !isTRUE(identical(min.pct, 0.1)) ||
      !isTRUE(identical(min.diff.pct, -Inf)) ||
      !isTRUE(identical(max.cells.per.ident, Inf)) ||
      !isTRUE(identical(min.cells.group, 3)) ||
      !isTRUE(identical(meta.method, "maximump")) ||
      !is.null(mean.fxn)
  ) {
    log_message(
      "Several cell-level specific DE arguments are ignored for {.cls SummarizedExperiment} input.",
      message_type = "warning",
      verbose = verbose
    )
  }
  if (is.null(condition_col) || !nzchar(condition_col)) {
    log_message(
      "{.arg condition_col} is required for {.cls SummarizedExperiment} input.",
      message_type = "error"
    )
  }
  if (!test.use %in% detest_sample_methods()) {
    log_message(
      paste0(
        "{.arg test.use} must be one of ",
        paste(detest_sample_methods(), collapse = ", "),
        " for {.cls SummarizedExperiment} input."
      ),
      message_type = "error"
    )
  }
  if (fc.threshold < 1) {
    log_message(
      "{.arg fc.threshold} must be greater than or equal to 1",
      message_type = "error"
    )
  }

  ctx <- build_context(
    mode = "pure_bulk",
    bulk_se = bulk_se,
    condition.by = condition_col,
    group.by = group.by,
    bulk_assay = bulk_assay
  )
  if (!is.null(features)) {
    features <- intersect(as.character(features), rownames(ctx$counts_global))
    if (length(features) == 0) {
      log_message(
        "No requested {.arg features} were found in the bulk assay.",
        message_type = "error"
      )
    }
    ctx$counts_global <- ctx$counts_global[features, , drop = FALSE]
    ctx$counts_by_group <- lapply(
      ctx$counts_by_group,
      function(x) x[features, , drop = FALSE]
    )
  }

  if (
    explicit_design &&
      (!identical(markers_type, "all") ||
        (length(unique(as.character(ctx$condition_global))) > 2L &&
          (is.null(group1) || is.null(group2))))
  ) {
    log_message(
      "Explicit edgeR models require markers_type = 'all' and one selected condition pair; set group1 and group2 for more than two conditions.",
      message_type = "error"
    )
  }
  coordinates <- if (explicit_design) {
    RunDEtestFeatureCoordinates(
      bulk_se,
      NULL,
      rownames(ctx$counts_global),
      feature_type
    )
  } else {
    NULL
  }
  de_markers_type <- if (identical(markers_type, "paired")) {
    "paired"
  } else {
    unique_condition <- unique(as.character(ctx$condition_global))
    if (!is.null(group1) || !is.null(group2) || length(unique_condition) <= 2) {
      "single"
    } else {
      "all"
    }
  }
  method_name <- detest_method_key(test.use)
  bundle <- dispatch_de(
    ctx = ctx,
    method_name = method_name,
    condition1 = group1,
    condition2 = group2,
    de_markers_type = de_markers_type,
    de_args = utils::modifyList(
      list(
        only.pos = only.pos,
        logfc.threshold = log(fc.threshold, base = base),
        p.adjust.method = p.adjust.method,
        design = design,
        contrast = contrast
      ),
      list(...)
    ),
    verbose = verbose
  )
  if (explicit_design) {
    for (grp in names(bundle$details$groups)) {
      for (comparison in names(bundle$details$groups[[grp]]$comparisons)) {
        model <- bundle$details$groups[[grp]]$comparisons[[
          comparison
        ]]$details$edgeR_model
        model$full_results <- RunDEtestAnnotateModel(
          model$full_results,
          coordinates,
          feature_type
        )
        model$input <- list(
          bulk_assay = bulk_assay,
          condition_col = condition_col,
          group.by = group.by,
          group = grp
        )
        bundle$details$groups[[grp]]$comparisons[[
          comparison
        ]]$details$edgeR_model <- model
      }
    }
    if (nrow(bundle$results)) {
      bundle$results$feature <- bundle$results$gene
      bundle$results$feature_type <- feature_type
      if (!is.null(coordinates)) {
        bundle$results <- cbind(
          bundle$results,
          coordinates[
            bundle$results$gene,
            setdiff(colnames(coordinates), "feature"),
            drop = FALSE
          ]
        )
      }
    }
  }
  bundle$results <- coerce_de_schema(bundle$results)
  store <- list(
    input = list(
      condition_col = condition_col,
      group.by = group.by,
      bulk_assay = bulk_assay,
      features = features
    ),
    active_method = method_name,
    test.use = test.use,
    methods = stats::setNames(list(bundle), method_name),
    results = bundle$results,
    parameters = utils::modifyList(
      bundle$parameters %||% list(),
      list(
        test.use = test.use,
        condition1 = group1,
        condition2 = group2,
        markers_type = de_markers_type
      )
    ),
    status = list(
      method = method_name,
      status = bundle$status %||% "failed",
      reason = bundle$reason %||% NULL
    )
  )
  store_meta(bulk_se, "DEtest", store)
}

RunDEtest_DESeq2 <- function(
  count_matrix,
  condition,
  condition1 = NULL,
  condition2 = NULL,
  only.pos = TRUE,
  logfc.threshold = 0,
  p.adjust.method = "bonferroni"
) {
  check_r("DESeq2", verbose = FALSE)
  DESeqDataSetFromMatrix <- get_namespace_fun(
    "DESeq2",
    "DESeqDataSetFromMatrix"
  )
  DESeq <- get_namespace_fun("DESeq2", "DESeq")
  DESeq_results <- get_namespace_fun("DESeq2", "results")

  selected <- detest_two_group_samples(
    count_matrix,
    condition,
    condition1,
    condition2,
    dense = TRUE
  )
  if (is.null(selected)) {
    return(NULL)
  }
  count_use <- selected$counts
  cond_use <- selected$condition
  condition1 <- selected$first
  condition2 <- selected$second
  count_use <- count_use[rowSums(count_use) > 0, , drop = FALSE]
  if (nrow(count_use) == 0L) {
    return(data.frame())
  }
  size_factor_type <- if (all(rowSums(count_use == 0) > 0L)) {
    "poscounts"
  } else {
    "ratio"
  }

  out <- tryCatch(
    {
      col_data <- data.frame(
        condition = cond_use,
        row.names = colnames(count_use),
        stringsAsFactors = FALSE
      )
      dds <- DESeqDataSetFromMatrix(
        countData = round(count_use),
        colData = col_data,
        design = ~condition
      )
      dds <- DESeq(dds, quiet = TRUE, sfType = size_factor_type)
      res <- DESeq_results(
        dds,
        contrast = c("condition", condition2, condition1)
      )
      res_df <- as.data.frame(res)
      if (nrow(res_df) == 0) {
        return(data.frame())
      }
      detect <- count_use[rownames(res_df), , drop = FALSE] > 0
      pct.1 <- round(
        rowMeans(detect[, cond_use == condition1, drop = FALSE]),
        3
      )
      pct.2 <- round(
        rowMeans(detect[, cond_use == condition2, drop = FALSE]),
        3
      )
      out_df <- data.frame(
        p_val = res_df$pvalue,
        avg_log2FC = res_df$log2FoldChange,
        ave_expr = log10(res_df$baseMean + 1),
        pct.1 = pct.1,
        pct.2 = pct.2,
        p_val_adj = res_df$padj,
        row.names = rownames(res_df)
      )
      out_df <- out_df[!is.na(out_df$p_val), , drop = FALSE]
      out_df$p_val_adj <- stats::p.adjust(
        out_df$p_val,
        method = p.adjust.method
      )
      if (isTRUE(only.pos)) {
        out_df <- out_df[out_df$avg_log2FC >= logfc.threshold, , drop = FALSE]
      } else {
        out_df <- out_df[
          abs(out_df$avg_log2FC) >= logfc.threshold,
          ,
          drop = FALSE
        ]
      }
      out_df
    },
    error = function(e) stop(conditionMessage(e), call. = FALSE)
  )
  out
}

RunDEtest_dream <- function(
  count_matrix,
  condition,
  condition1 = NULL,
  condition2 = NULL,
  sample_data = NULL,
  dream_formula = NULL,
  only.pos = TRUE,
  logfc.threshold = 0,
  p.adjust.method = "bonferroni"
) {
  check_r(c("variancePartition", "limma", "edgeR"), verbose = FALSE)
  DGEList <- get_namespace_fun("edgeR", "DGEList")
  filterByExpr <- get_namespace_fun("edgeR", "filterByExpr")
  calcNormFactors <- get_namespace_fun("edgeR", "calcNormFactors")
  voomWithDreamWeights <- get_namespace_fun(
    "variancePartition",
    "voomWithDreamWeights"
  )
  dream <- get_namespace_fun("variancePartition", "dream")
  eBayes <- get_namespace_fun("limma", "eBayes")
  topTable <- get_namespace_fun("limma", "topTable")

  selected <- detest_two_group_samples(
    count_matrix,
    condition,
    condition1,
    condition2,
    dense = TRUE
  )
  if (is.null(selected)) {
    return(NULL)
  }
  count_use <- selected$counts
  cond_use <- selected$condition
  condition1 <- selected$first
  condition2 <- selected$second

  sample_df <- if (is.null(sample_data)) {
    data.frame(row.names = colnames(count_use))
  } else {
    if (!all(colnames(count_use) %in% rownames(sample_data))) {
      return(NULL)
    }
    sample_data[colnames(count_use), , drop = FALSE]
  }
  sample_df$condition <- cond_use
  sample_df$sample <- rownames(sample_df)

  if (is.null(dream_formula)) {
    dream_formula <- stats::as.formula("~ condition")
  } else if (is.character(dream_formula) && length(dream_formula) == 1) {
    dream_formula <- stats::as.formula(dream_formula)
  }
  if (
    !inherits(dream_formula, "formula") ||
      !"condition" %in% all.vars(dream_formula)
  ) {
    return(NULL)
  }

  out <- tryCatch(
    {
      dge <- DGEList(counts = count_use)
      keep_features <- filterByExpr(dge, group = sample_df$condition)
      if (!any(keep_features)) {
        return(data.frame())
      }
      dge <- dge[keep_features, , keep.lib.sizes = FALSE]
      dge <- calcNormFactors(dge)
      vobj <- voomWithDreamWeights(
        dge,
        formula = dream_formula,
        data = sample_df
      )
      fit <- dream(exprObj = vobj, formula = dream_formula, data = sample_df)
      fit <- eBayes(fit)
      coef_names <- colnames(fit$coefficients)
      coef_use <- grep(
        pattern = paste0("^condition", make.names(condition2), "$"),
        x = coef_names,
        value = TRUE
      )
      if (length(coef_use) == 0) {
        coef_use <- grep("^condition", coef_names, value = TRUE)
      }
      if (length(coef_use) == 0) {
        log_message(
          "Cannot find condition coefficient in dream model.",
          message_type = "error"
        )
      }
      tt <- topTable(
        fit = fit,
        coef = coef_use[[1]],
        number = Inf,
        sort.by = "none"
      )
      if (nrow(tt) == 0) {
        return(data.frame())
      }
      detect <- dge$counts[rownames(tt), , drop = FALSE] > 0
      pct.1 <- round(
        rowMeans(detect[, sample_df$condition == condition1, drop = FALSE]),
        3
      )
      pct.2 <- round(
        rowMeans(detect[, sample_df$condition == condition2, drop = FALSE]),
        3
      )
      out_df <- data.frame(
        p_val = tt$P.Value,
        avg_log2FC = tt$logFC,
        ave_expr = tt$AveExpr,
        pct.1 = pct.1,
        pct.2 = pct.2,
        row.names = rownames(tt)
      )
      out_df$p_val_adj <- stats::p.adjust(
        out_df$p_val,
        method = p.adjust.method
      )
      if (isTRUE(only.pos)) {
        out_df <- out_df[out_df$avg_log2FC >= logfc.threshold, , drop = FALSE]
      } else {
        out_df <- out_df[
          abs(out_df$avg_log2FC) >= logfc.threshold,
          ,
          drop = FALSE
        ]
      }
      out_df
    },
    error = function(e) stop(conditionMessage(e), call. = FALSE)
  )
  out
}

detest_sample_methods <- function() {
  c("edgeR", "limma", "DESeq2", "dream")
}

detest_method_key <- function(test.use) {
  key <- tolower(as.character(test.use) %||% "")
  method_map <- c(
    limma = "de_limma_voom",
    edger = "de_edgeR_qlf",
    deseq2 = "de_DESeq2",
    dream = "de_dream"
  )
  out <- unname(method_map[[key]])
  if (is.null(out) || is.na(out)) {
    log_message(
      paste0(
        "Unsupported bulk DE {.arg test.use}: ",
        test.use,
        ". Use one of limma, edgeR, DESeq2, or dream."
      ),
      message_type = "error"
    )
  }
  out
}

store_meta <- function(object, name, value) {
  meta <- S4Vectors::metadata(object)
  meta[[name]] <- value
  S4Vectors::metadata(object) <- meta
  object
}

detest_res <- function(res) {
  if (is.null(res)) {
    return(coerce_de_schema(data.frame()))
  }
  out <- as.data.frame(res, stringsAsFactors = FALSE)
  if (!"gene" %in% colnames(out) && nrow(out) > 0 && !is.null(rownames(out))) {
    out$gene <- rownames(out)
  }
  coerce_de_schema(out)
}

resolve_detest_result <- function(
  object = NULL,
  group.by = NULL,
  test.use = "wilcox",
  res = NULL
) {
  if (!is.null(res)) {
    return(detest_res(res))
  }

  if (inherits(object, "Seurat")) {
    group.by <- group.by %||% "custom"
    layer <- paste0("DEtest_", group.by)
    if (
      !layer %in% names(object@tools) ||
        length(grep(pattern = "AllMarkers", names(object@tools[[layer]]))) == 0
    ) {
      rgg <- object@misc[["rank_genes_groups"]]
      if (!is.null(rgg) && is.list(rgg)) {
        log_message(
          "Using the {.val rank_genes_groups} result converted from an AnnData object",
          message_type = "warning"
        )
        extract_field <- function(field) {
          v <- rgg[[field]]
          if (is.null(v)) {
            return(NULL)
          }
          if (is.data.frame(v)) {
            v <- as.matrix(v)
          }
          if (is.list(v)) {
            v <- do.call(cbind, v)
          }
          v
        }
        rgg_groups <- as.character(rgg[["groups"]])
        if (is.null(rgg_groups)) {
          rgg_groups <- colnames(extract_field("names"))
        }
        if (length(rgg_groups) == 0) {
          log_message(
            "Cannot find the group names in the {.val rank_genes_groups} result",
            message_type = "error"
          )
        }
        names_mat <- extract_field("names")
        if (is.null(names_mat) || ncol(names_mat) != length(rgg_groups)) {
          log_message(
            "The shape of {.val rank_genes_groups} does not match the group names",
            message_type = "error"
          )
        }
        rgg_res <- data.frame(
          gene = as.vector(names_mat),
          group1 = rep(rgg_groups, each = nrow(names_mat)),
          stringsAsFactors = FALSE
        )
        for (field in c("logfoldchanges", "pvals", "pvals_adj")) {
          mat <- extract_field(field)
          if (!is.null(mat) && ncol(mat) == length(rgg_groups)) {
            rgg_res[[field]] <- as.vector(mat)
          }
        }
        colnames(rgg_res)[colnames(rgg_res) == "logfoldchanges"] <- "avg_log2FC"
        colnames(rgg_res)[colnames(rgg_res) == "pvals"] <- "p_val"
        colnames(rgg_res)[colnames(rgg_res) == "pvals_adj"] <- "p_val_adj"
        group2 <- rgg[["params"]][["reference"]] %||% "rest"
        rgg_res[["group2"]] <- ifelse(
          grepl(" vs ", rgg_res[["group1"]], fixed = TRUE),
          sub(".* vs ", "", rgg_res[["group1"]]),
          group2
        )
        if (any(grepl(" vs ", rgg_res[["group1"]], fixed = TRUE))) {
          rgg_res[["group1"]] <- sub(" vs .*", "", rgg_res[["group1"]])
        }
        rgg_res[["method"]] <- rgg[["params"]][["method"]] %||% "wilcoxon"
        return(detest_res(rgg_res))
      }
      log_message(
        "Cannot find the DEtest result for the group {.val {group.by}}. Perform {.fn RunDEtest} first",
        message_type = "error"
      )
    }
    index <- grep(
      pattern = paste0("AllMarkers_", test.use),
      names(object@tools[[layer]])
    )[1]
    if (is.na(index)) {
      log_message(
        "Cannot find the {.val AllMarkers_{test.use}} in the DEtest result",
        message_type = "error"
      )
    }
    return(detest_res(object@tools[[layer]][[index]]))
  }

  if (inherits(object, "SummarizedExperiment")) {
    bundle <- S4Vectors::metadata(object)[["DEtest"]]
    if (is.null(bundle)) {
      log_message(
        "Cannot find bulk DEtest results in {.fn S4Vectors::metadata(object)[['DEtest']]}",
        message_type = "error"
      )
    }
    if (!is.null(bundle$results) && nrow(bundle$results) > 0) {
      return(detest_res(bundle$results))
    }
    if (!is.null(bundle$methods) && length(bundle$methods) > 0) {
      methods <- bundle$methods
      method_use <- detest_method_key(test.use)
      if (!method_use %in% names(methods)) {
        method_use <- names(methods)[1]
      }
      return(detest_res(methods[[method_use]][["results"]]))
    }
    return(detest_res(data.frame()))
  }

  log_message(
    "{.arg object} must be a {.cls Seurat} or {.cls SummarizedExperiment} object when {.arg res} is NULL.",
    message_type = "error"
  )
}

resolve_deconvolution_result <- function(object = NULL, res = NULL) {
  if (!is.null(res)) {
    return(deconv_schema(as.data.frame(res, stringsAsFactors = FALSE)))
  }
  if (!inherits(object, "SummarizedExperiment")) {
    log_message(
      "{.arg object} must be a {.cls SummarizedExperiment} object when {.arg res} is NULL.",
      message_type = "error"
    )
  }
  bundle <- S4Vectors::metadata(object)[["Deconvolution"]]
  if (is.null(bundle)) {
    log_message(
      "Cannot find deconvolution results in {.fn S4Vectors::metadata(object)[['Deconvolution']]}",
      message_type = "error"
    )
  }
  deconv_schema(bundle$results %||% data.frame())
}
