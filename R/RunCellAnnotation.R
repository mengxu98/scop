#' @title Annotate cell types using reference or pretrained models
#'
#' @description
#' Unified single-method entry point for automated cell-type annotation on a
#' query `Seurat` object. Dispatches to [RunSingleR()], [RunSciBet()],
#' [RunScmap()], [RunKNNPredict()], or [RunCellTypist()], retains each
#' backend's native metadata columns, and writes standardized prediction and
#' confidence columns (`label_col` and `score_col`) alongside provenance in
#' `object@tools[[tool_name]]`. To compare multiple annotation methods against
#' ground-truth labels, use [RunBenchmark()] with `task = "annotation"`.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param object A query `Seurat` object.
#' @param method Annotation backend. One of `"SingleR"`, `"SciBet"`, `"Scmap"`,
#'   `"KNNPredict"`, or `"CellTypist"` (case insensitive).
#' @param reference Reference `Seurat` object. Required for `"SingleR"`,
#'   `"SciBet"`, and `"Scmap"`, optional for `"KNNPredict"` when `bulk_ref` is
#'   supplied, and not used by pretrained `"CellTypist"` models.
#' @param reference_label Metadata column in `reference` defining reference
#'   cell-type labels.
#' @param query_assay Assay name in `object`. `NULL` uses the backend default.
#' @param ref_assay Assay name in `reference`. `NULL` uses the backend default.
#' @param label_col Standardized metadata column name to store predicted labels.
#'   Default is `"annotation_label"`. Set to `NULL` to keep only native backend
#'   columns.
#' @param score_col Standardized metadata column name to store prediction
#'   confidence or similarity scores. Default is `"annotation_score"`. Set to
#'   `NULL` to skip writing a standardized score column.
#' @param tool_name Name of the `object@tools` entry recording annotation
#'   provenance and column locators.
#' @param ... Method-specific arguments forwarded to the selected backend.
#'
#' @return A `Seurat` object with native and standardized annotation columns
#'   plus metadata in `object@tools[[tool_name]]`.
#'
#' @seealso [RunSingleR], [RunSciBet], [RunScmap], [RunKNNPredict],
#'   [RunCellTypist], [RunBenchmark], [BenchmarkPlot], [CellTreePlot]
#' @export
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' query <- RunCellAnnotation(
#'   object = pancreas_sub,
#'   method = "KNNPredict",
#'   reference = pancreas_sub,
#'   reference_label = "CellType"
#' )
#' CellDimPlot(query, group.by = "annotation_label")
#' }
RunCellAnnotation <- function(
  object,
  method = c("SingleR", "SciBet", "Scmap", "KNNPredict", "CellTypist"),
  reference = NULL,
  reference_label = NULL,
  query_assay = NULL,
  ref_assay = NULL,
  label_col = "annotation_label",
  score_col = "annotation_score",
  tool_name = "CellAnnotation",
  verbose = TRUE,
  ...
) {
  check_removed_arguments(...names())
  srt <- object
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  if (!missing(method)) {
    validate_scalar_string(method, "method")
  }
  method_use <- cell_annotation_resolve_method(method)
  validate_scalar_string(tool_name, "tool_name")
  if (!is.null(label_col)) {
    validate_scalar_string(label_col, "label_col")
  }
  if (!is.null(score_col)) {
    validate_scalar_string(score_col, "score_col")
  }
  if (!is.null(label_col) && identical(label_col, score_col)) {
    stop("label_col and score_col must be distinct.", call. = FALSE)
  }
  occupied <- intersect(c(label_col, score_col), colnames(srt@meta.data))
  if (length(occupied)) {
    owned <- unlist(
      lapply(srt@tools, function(entry) {
        if (
          is.list(entry) &&
            (identical(entry[["task"]], "annotation") ||
              "native_label_col" %in% names(entry))
        ) {
          c(entry[["label_col"]], entry[["score_col"]])
        }
      }),
      use.names = FALSE
    )
    conflict <- setdiff(occupied, owned)
    if (length(conflict)) {
      stop(
        "Annotation output columns already contain unrelated data: ",
        paste(conflict, collapse = ", "),
        call. = FALSE
      )
    }
  }
  previous <- srt@tools[[tool_name]]
  if (
    !is.null(previous) &&
      !(is.list(previous) &&
        (identical(previous[["task"]], "annotation") ||
          "native_label_col" %in% names(previous)))
  ) {
    stop(
      "tool_name is occupied by a different analysis: ",
      tool_name,
      call. = FALSE
    )
  }
  dots <- list(...)
  validate_method_arguments(dots)
  protected <- intersect(
    names(dots),
    c("srt_query", "srt_ref", "ref_group", "return_seurat", "return_object")
  )
  if (length(protected)) {
    stop(
      "Reserved annotation arguments: ",
      paste(protected, collapse = ", "),
      call. = FALSE
    )
  }

  if (identical(method_use, "CellTypist")) {
    if (!is.null(reference)) {
      log_message(
        "{.val CellTypist} uses a pretrained {.arg model} and does not accept {.arg reference}; train a custom model with {.fn TrainCellTypist}",
        message_type = "error"
      )
    }
    if (!is.null(query_assay) && "assay" %in% names(dots)) {
      stop("Specify only one of query_assay and assay.", call. = FALSE)
    }
    prefix <- dots$prefix %||% "celltypist_"
    args <- c(
      list(
        object = srt,
        assay = query_assay %||%
          dots[["assay"]] %||%
          SeuratObject::DefaultAssay(srt),
        return_seurat = TRUE,
        verbose = verbose
      ),
      dots[setdiff(names(dots), "assay")]
    )
    if (isFALSE(args[["insert_labels"]])) {
      stop("RunCellAnnotation requires CellTypist labels.", call. = FALSE)
    }
    validate_method_arguments(args, RunCellTypist)
    out <- do.call(RunCellTypist, args)
    native_label <- if (
      isTRUE(args$majority_voting) &&
        paste0(prefix, "majority_voting") %in% colnames(out@meta.data)
    ) {
      paste0(prefix, "majority_voting")
    } else {
      paste0(prefix, "predicted_labels")
    }
    native_score <- if (isFALSE(args[["insert_conf"]])) {
      NA_character_
    } else {
      paste0(prefix, "conf_score")
    }
  } else if (identical(method_use, "KNNPredict")) {
    has_bulk <- "bulk_ref" %in% names(dots) && !is.null(dots$bulk_ref)
    if (is.null(reference) && !has_bulk) {
      log_message(
        "{.val KNNPredict} requires either {.arg reference} or {.arg bulk_ref}",
        message_type = "error"
      )
    }
    if (!is.null(reference)) {
      cell_annotation_validate_reference(reference, reference_label, method_use)
    }
    prefix <- dots$prefix %||% "KNNPredict"
    args <- c(
      list(
        srt_query = srt,
        srt_ref = reference,
        ref_group = reference_label,
        query_assay = query_assay,
        ref_assay = ref_assay,
        verbose = verbose
      ),
      dots
    )
    validate_method_arguments(args, RunKNNPredict)
    out <- do.call(RunKNNPredict, args)
    native_label <- paste0(prefix, "_classification")
    native_score <- out@tools[[native_label]][["outputs"]][["score"]]
    if (is.null(native_score)) {
      candidates <- paste0(prefix, c("_prob", "_simil", "_dist"))
      fresh <- intersect(
        candidates,
        setdiff(colnames(out[[]]), colnames(srt[[]]))
      )
      if (length(fresh) != 1L) {
        stop(
          "KNNPredict did not identify a unique current score column.",
          call. = FALSE
        )
      }
      native_score <- fresh[[1L]]
    }
  } else {
    cell_annotation_validate_reference(reference, reference_label, method_use)
    if (identical(method_use, "SingleR")) {
      args <- c(
        list(
          srt_query = srt,
          srt_ref = reference,
          ref_group = reference_label,
          query_assay = query_assay %||% SeuratObject::DefaultAssay(srt),
          ref_assay = ref_assay %||% SeuratObject::DefaultAssay(reference),
          verbose = verbose
        ),
        dots
      )
      validate_method_arguments(args, RunSingleR)
      out <- do.call(RunSingleR, args)
      native_label <- "singler_annotation"
      native_score <- "singler_score"
    } else if (identical(method_use, "SciBet")) {
      prefix <- dots$prefix %||% "scibet"
      args <- c(
        list(
          srt_query = srt,
          srt_ref = reference,
          ref_group = reference_label,
          query_assay = query_assay,
          ref_assay = ref_assay,
          return_object = TRUE,
          verbose = verbose
        ),
        dots
      )
      validate_method_arguments(args, RunSciBet)
      out <- do.call(RunSciBet, args)
      native_label <- paste0(prefix, "_annotation")
      native_score <- paste0(prefix, "_score")
    } else {
      args <- c(
        list(
          srt_query = srt,
          srt_ref = reference,
          ref_group = reference_label,
          query_assay = query_assay %||% SeuratObject::DefaultAssay(srt),
          ref_assay = ref_assay %||% SeuratObject::DefaultAssay(reference),
          verbose = verbose
        ),
        dots
      )
      if ("scmap_method" %in% names(args)) {
        args$method <- match.arg(
          args$scmap_method,
          c("scmapCluster", "scmapCell")
        )
        args$scmap_method <- NULL
      }
      validate_method_arguments(args, RunScmap)
      out <- do.call(RunScmap, args)
      native_label <- "scmap_annotation"
      native_score <- "scmap_score"
    }
  }

  if (!native_label %in% colnames(out[[]])) {
    stop("Missing current annotation labels from ", method_use, call. = FALSE)
  }
  if (identical(tool_name, native_label) && method_use == "KNNPredict") {
    stop(
      "tool_name must be distinct from the native KNNPredict result key.",
      call. = FALSE
    )
  }
  if (
    identical(score_col, native_label) || identical(label_col, native_score)
  ) {
    stop(
      "Standardized annotation columns cannot overwrite the opposite native output.",
      call. = FALSE
    )
  }
  labels <- as.character(out[[native_label, drop = TRUE]])
  has_score <- !is.na(native_score) && native_score %in% colnames(out[[]])
  if (!is.null(label_col)) {
    out[[label_col]] <- labels
  }
  if (has_score && !is.null(score_col)) {
    out[[score_col]] <- as.numeric(out[[native_score, drop = TRUE]])
  }
  if (!has_score) {
    score_col <- NULL
  }
  score_type <- if (!has_score) {
    "none"
  } else {
    switch(
      method_use,
      KNNPredict = if (endsWith(native_score, "_prob")) {
        "probability"
      } else if (endsWith(native_score, "_simil")) {
        "similarity"
      } else {
        "distance"
      },
      Scmap = "similarity",
      CellTypist = "confidence",
      SciBet = "probability",
      "score"
    )
  }
  native_key <- switch(
    method_use,
    KNNPredict = native_label,
    SciBet = if (!isFALSE(args[["store_model"]])) "SciBet" else native_label,
    Scmap = paste0(args[["method"]] %||% "scmapCluster", "_results"),
    SingleR = "SingleR",
    CellTypist = paste0(prefix, "predicted_labels")
  )
  if (is.null(out@tools[[native_key]])) {
    native_key <- NULL
  }
  outputs <- list(
    label = label_col %||% native_label,
    score = if (has_score) score_col %||% native_score,
    score_type = score_type,
    native_tool = native_key
  )
  assigned <- if (!is.null(native_key)) out@tools[[native_key]]$assigned
  if (!is.null(names(assigned))) {
    assigned <- assigned[colnames(out)]
  }
  assigned <- assigned %||% annotation_assigned(labels)
  names(assigned) <- colnames(out)
  cols <- unique(c(outputs$label, outputs$score))
  if (
    !is.null(outputs$native_tool) && identical(tool_name, outputs$native_tool)
  ) {
    stop("tool_name must differ from the native result key.", call. = FALSE)
  }
  if (
    is.null(score_col) &&
      !has_score &&
      is.list(previous) &&
      is.character(previous[["score_col"]]) &&
      !is.na(previous[["score_col"]]) &&
      previous[["score_col"]] %in% colnames(out[[]]) &&
      !identical(previous[["score_col"]], outputs$label) &&
      !is.null(previous$provenance$output_hash) &&
      identical(result_reference_problem(srt, previous, "annotation"), "")
  ) {
    out[[previous[["score_col"]]]] <- NULL
  }
  reference_classes <- if (
    method_use != "CellTypist" &&
      inherits(reference, "Seurat") &&
      length(reference_label) == 1L &&
      reference_label %in% names(reference[[]])
  ) {
    sort(
      unique(as.character(reference[[reference_label, drop = TRUE]])),
      method = "radix",
      na.last = NA
    )
  }
  effective <- if (method_use == "KNNPredict" && !is.null(native_key)) {
    native <- out@tools[[native_key]]
    result_parameters(c(
      native[c("nn_method", "distance_metric", "k")],
      native$other_params[c(
        "ref_collapsing",
        "query_collapsing",
        "feature_source",
        "features_type",
        "filter_lowfreq",
        "query_assay",
        "ref_assay"
      )]
    ))
  }
  out@tools[[tool_name]] <- list(
    task = "annotation",
    effective_parameters = effective,
    reference_classes = reference_classes,
    method = method_use,
    tool_name = tool_name,
    native_label_col = native_label,
    native_score_col = if (has_score) native_score else NA_character_,
    label_col = label_col %||% NA_character_,
    score_col = score_col %||% NA_character_,
    score_type = score_type,
    assigned = assigned,
    reference_label = reference_label,
    outputs = outputs,
    parameters = result_parameters(
      args,
      exclude = c("object", "srt_ref", "srt_query", "bulk_ref")
    ),
    provenance = list(
      producer = "RunCellAnnotation",
      assignment_hash = rlang::hash(assigned),
      class_hash = rlang::hash(reference_classes),
      native_hash = if (!is.null(native_key)) {
        out@tools[[native_key]]$provenance$output_hash
      },
      native_retained = !is.null(outputs$native_tool) &&
        !is.null(out@tools[[outputs$native_tool]]),
      output_hash = result_column_hash(out, cols)
    )
  )
  out
}

annotation_prepare_output <- function(object, method, key, columns) {
  existing <- object@tools[[key]]
  valid <- is.list(existing) &&
    identical(existing[["task"]], "annotation") &&
    identical(existing[["method"]], method) &&
    !identical(existing$provenance$producer, "RunCellAnnotation")
  legacy <- is.list(existing) &&
    is.null(existing[["task"]]) &&
    switch(
      method,
      SciBet = all(
        c("model", "classes", "features", "parameters") %in% names(existing)
      ),
      Scmap = any(
        c("scmap_cluster_labs", "scmapCell2Cluster") %in% names(existing)
      ),
      KNNPredict = all(
        c("match_best", "match_k_distance", "match_k_cell") %in% names(existing)
      ),
      FALSE
    )
  if (!is.null(existing) && !valid && !legacy) {
    stop(
      "Native ",
      method,
      " result key is already occupied: ",
      key,
      ". Choose another prefix.",
      call. = FALSE
    )
  }
  owned <- if (valid) {
    existing$provenance$owned_columns %||%
      c(existing$outputs$label, existing$outputs$score)
  }
  if (legacy) {
    owned <- switch(
      method,
      SciBet = paste0(existing$parameters$prefix, c("_annotation", "_score")),
      Scmap = c("scmap_annotation", "scmap_score"),
      KNNPredict = c(
        key,
        sub(
          "_classification$",
          if (!is.null(existing$match_prob)) "_prob" else "_simil",
          key
        )
      )
    )
  }
  for (nm in names(object@tools)) {
    previous <- object@tools[[nm]]
    if (
      !is.list(previous) ||
        !identical(previous[["task"]], "annotation") ||
        !identical(previous[["method"]], method)
    ) {
      next
    }
    if (!identical(previous$provenance$producer, "RunCellAnnotation")) {
      owned <- union(owned, previous$provenance$owned_columns)
      next
    }
    owned <- union(
      owned,
      c(previous$native_label_col, previous$native_score_col)
    )
    if (
      !identical(previous$outputs$native_tool, key) &&
        !any(
          columns %in% c(previous$native_label_col, previous$native_score_col)
        )
    ) {
      next
    }
    previous$outputs$native_tool <- NULL
    previous$native_label_col <- NA_character_
    previous$native_score_col <- NA_character_
    previous$provenance$native_retained <- FALSE
    previous$provenance$native_hash <- NULL
    object@tools[[nm]] <- previous
  }
  occupied <- setdiff(intersect(columns, colnames(object[[]])), owned)
  if (length(occupied)) {
    stop(
      "Native ",
      method,
      " columns already contain unrelated data: ",
      paste(occupied, collapse = ", "),
      ". Choose another prefix.",
      call. = FALSE
    )
  }
  object
}

annotation_native_result <- function(
  object,
  method,
  key,
  label,
  score,
  score_type,
  payload = list(),
  owned = NULL,
  assigned = NULL
) {
  data <- if (is.data.frame(object)) object else object@meta.data
  assigned <- assigned %||% annotation_assigned(data[[label]])
  if (!is.null(names(assigned))) {
    assigned <- assigned[rownames(data)]
  }
  if (
    !is.logical(assigned) || length(assigned) != nrow(data) || anyNA(assigned)
  ) {
    stop("Invalid assignment status.", call. = FALSE)
  }
  payload$assigned <- stats::setNames(assigned, rownames(data))
  payload$task <- "annotation"
  payload$method <- method
  payload$tool_name <- key
  payload$outputs <- list(label = label, score = score, score_type = score_type)
  payload$provenance <- list(
    producer = paste0("Run", method),
    owned_columns = unique(c(owned, label, score)),
    assignment_hash = rlang::hash(payload$assigned),
    output_hash = result_column_hash(object, c(label, score))
  )
  payload
}

annotation_assigned <- function(labels) {
  !is.na(labels) & nzchar(trimws(as.character(labels)))
}

cell_annotation_resolve_method <- function(method) {
  supported <- c("SingleR", "SciBet", "Scmap", "KNNPredict", "CellTypist")
  if (!is.character(method) || length(method) == 0L || is.na(method[[1L]])) {
    log_message(
      "{.arg method} must be one of {.val {supported}}",
      message_type = "error"
    )
  }
  aliases <- c(
    singler = "SingleR",
    runsingler = "SingleR",
    scibet = "SciBet",
    runscibet = "SciBet",
    scmap = "Scmap",
    runscmap = "Scmap",
    knnpredict = "KNNPredict",
    runknnpredict = "KNNPredict",
    knn = "KNNPredict",
    celltypist = "CellTypist",
    runcelltypist = "CellTypist"
  )
  key <- tolower(trimws(method[[1L]]))
  if (!key %in% names(aliases)) {
    log_message(
      "Unknown cell annotation method {.val {method[[1L]]}}. Supported methods are {.val {supported}}",
      message_type = "error"
    )
  }
  unname(aliases[[key]])
}

cell_annotation_validate_reference <- function(
  reference,
  reference_label,
  method
) {
  if (is.null(reference) || !inherits(reference, "Seurat")) {
    log_message(
      "{.arg reference} must be a {.cls Seurat} object when {.arg method = {.val {method}}}",
      message_type = "error"
    )
  }
  if (
    is.null(reference_label) ||
      !is.character(reference_label) ||
      length(reference_label) != 1L ||
      !reference_label %in% colnames(reference@meta.data)
  ) {
    log_message(
      "{.arg reference_label} must be a valid metadata column in {.arg reference} when {.arg method = {.val {method}}}",
      message_type = "error"
    )
  }
}
