#' @title Run common cell-cell communication analyses
#'
#' @md
#' @inheritParams RunCellChat
#' @param methods Supported cell-cell communication methods to run. The
#' default core methods are `"CellChat"`, `"CellphoneDB"`, and `"LIANA"`.
#' NicheNet, MultiNicheNet, SpatialCellChat, SpatialDM, and MDIC3 can be selected when
#' their design-specific arguments are supplied through `method_params`.
#' LIANA's default internal method set includes its CellPhoneDB scorer, so
#' standalone CellphoneDB and LIANA consensus results are not statistically
#' independent evidence.
#' @param method_params Named list of method-specific arguments passed to the
#' corresponding wrapper. For example, use `method_params$CellphoneDB$pvalue`
#' for CellphoneDB-specific parameters.
#' @param backend `"auto"` runs each original engine and uses C++ aggregation
#' where available. `"cpp"` does not allow Python inference. `"r"` uses R
#' aggregation without changing the selected inference engines.
#' @param skip_failed Whether to keep running remaining methods if one method
#' fails.
#' @param rebuild_unified Whether to rebuild `srt@tools[["CCC"]]` from the
#' completed methods after all requested methods finish.
#' @param thresh Significance threshold used when rebuilding unified CCC tables
#' and passed to `RunCellChat()` unless overridden in `method_params$CellChat`.
#'
#' @details Choose a named method in `methods` and keep method-specific
#'   inference arguments in `method_params`. For example, select CellChat
#'   with `methods = "CellChat"` and pass `species` in
#'   `method_params$CellChat`. Choose sender/receiver, top records, colors,
#'   and legend position in the plotting function after inference; these do
#'   not rerun the engine. Save the Seurat object with [saveRDS()] to preserve
#'   native and unified results. Use [ccc_to_liana()] for ligand–receptor
#'   records, not for association-only methods such as MDIC3. Those methods
#'   may have nonempty group-pair tables even when there are no
#'   ligand–receptor rows.
#' @seealso [CCCHeatmap()], [CCCNetworkPlot()], [CCCStatPlot()]
#' @return A `Seurat` object with method-specific results and a unified
#' `srt@tools[["CCC"]]` bundle.
#' @export
RunCCC <- function(
  object,
  group.by = NULL,
  methods = c("CellChat", "CellphoneDB", "LIANA"),
  method_params = list(),
  backend = c("auto", "cpp", "r"),
  skip_failed = FALSE,
  rebuild_unified = TRUE,
  thresh = 0.05,
  verbose = TRUE,
  srt = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  backend <- match.arg(backend)
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  methods <- unique(vapply(methods, normalize_ccc_method, character(1)))
  requires_group <- any(vapply(
    methods,
    function(method) {
      isTRUE(ccc_method_spec(method)$requires_group)
    },
    logical(1)
  ))
  if (
    isTRUE(requires_group) &&
      (!is.character(group.by) ||
        length(group.by) != 1L ||
        !group.by %in% colnames(srt[[]]))
  ) {
    log_message(
      "{.arg group.by} must be a valid metadata column in {.cls Seurat}",
      message_type = "error"
    )
  }

  invisible(lapply(methods, ccc_method_runner))

  method_params <- ccc_normalize_run_params(method_params)
  status <- list()
  completed_methods <- character(0)
  started_at <- Sys.time()

  for (method in methods) {
    log_message(
      "Running CCC method: {.val {method}}",
      verbose = verbose
    )
    preflight <- tryCatch(
      {
        ccc_preflight_method(
          method = method,
          srt = srt,
          params = method_params[[method]] %||% list(),
          backend = backend
        )
        NULL
      },
      error = function(e) e
    )
    if (inherits(preflight, "error")) {
      status[[method]] <- list(
        method = method,
        status = "failed",
        elapsed = 0,
        message = conditionMessage(preflight)
      )
      if (!isTRUE(skip_failed)) {
        stop(preflight)
      }
      log_message(
        "CCC method {.val {method}} failed preflight and was skipped: {conditionMessage(preflight)}",
        message_type = "warning",
        verbose = verbose
      )
      next
    }
    args <- ccc_run_method_args(
      method = method,
      srt = srt,
      group.by = group.by,
      backend = backend,
      verbose = verbose,
      thresh = thresh,
      params = method_params[[method]] %||% list()
    )
    fun <- ccc_method_runner(method)

    start <- proc.time()[["elapsed"]]
    result <- tryCatch(
      do.call(fun, args),
      error = function(e) e
    )
    elapsed <- proc.time()[["elapsed"]] - start

    if (inherits(result, "error")) {
      status[[method]] <- list(
        method = method,
        status = "failed",
        elapsed = elapsed,
        message = conditionMessage(result)
      )
      if (!isTRUE(skip_failed)) {
        stop(result)
      }
      log_message(
        "CCC method {.val {method}} failed and was skipped: {conditionMessage(result)}",
        message_type = "warning",
        verbose = verbose
      )
      next
    }

    srt <- result
    completed_methods <- c(completed_methods, method)
    status[[method]] <- list(
      method = method,
      status = "completed",
      elapsed = elapsed,
      message = NA_character_
    )
  }

  if (isTRUE(rebuild_unified) && length(completed_methods) > 0L) {
    srt@tools[["CCC"]] <- ccc_build_unified_bundle(
      srt = srt,
      methods = completed_methods,
      thresh = thresh,
      backend = if (backend == "r") "r" else "cpp"
    )
  }

  status_df <- ccc_run_status_df(status)
  run_record <- list(
    method = "RunCCC",
    methods = methods,
    completed_methods = completed_methods,
    failed_methods = setdiff(methods, completed_methods),
    status = status_df,
    parameters = list(
      group.by = group.by,
      methods = methods,
      method_params = method_params,
      backend = backend,
      backend_scope = "inference engine policy and unified-table aggregation",
      skip_failed = skip_failed,
      rebuild_unified = rebuild_unified,
      thresh = thresh
    ),
    started_at = as.character(started_at),
    updated_at = as.character(Sys.time())
  )
  srt@tools[["RunCCC"]] <- run_record
  if (!is.null(srt@tools[["CCC"]])) {
    srt@tools[["CCC"]]$metadata$runccc <- run_record
  }

  log_message(
    "CCC analysis completed for methods: {.val {completed_methods}}",
    message_type = "success",
    verbose = verbose
  )
  srt
}

ccc_normalize_run_params <- function(method_params) {
  if (is.null(method_params)) {
    return(list())
  }
  if (!is.list(method_params) || is.data.frame(method_params)) {
    log_message(
      "{.arg method_params} must be a named list",
      message_type = "error"
    )
  }
  if (length(method_params) == 0L) {
    return(list())
  }
  nms <- names(method_params)
  if (is.null(nms) || any(!nzchar(nms))) {
    log_message(
      "{.arg method_params} must be named by CCC method",
      message_type = "error"
    )
  }
  out <- list()
  for (nm in nms) {
    method <- normalize_ccc_method(nm)
    params <- method_params[[nm]] %||% list()
    if (!is.list(params) || is.data.frame(params)) {
      log_message(
        "Each {.arg method_params} entry must be a list",
        message_type = "error"
      )
    }
    out[[method]] <- utils::modifyList(
      out[[method]] %||% list(),
      params,
      keep.null = TRUE
    )
  }
  out
}

ccc_run_method_args <- function(
  method,
  srt,
  group.by,
  backend,
  verbose,
  thresh,
  params = list()
) {
  spec <- ccc_method_spec(method)
  protected <- intersect(c("srt", "object", "group.by"), names(params))
  if (length(protected) > 0L) {
    log_message(
      "Ignoring protected {.arg method_params} entries for {.val {method}}: {.val {protected}}",
      message_type = "warning",
      verbose = verbose
    )
    params[protected] <- NULL
  }

  base <- list(verbose = verbose)
  if (isTRUE(spec$requires_group)) {
    base$group.by <- group.by
  }
  base[[spec$object_arg]] <- srt
  if (isTRUE(spec$pass_backend) && !"backend" %in% names(params)) {
    base$backend <- if (backend != "auto") {
      backend
    } else if (isTRUE(spec$python_inference)) {
      "python"
    } else {
      "cpp"
    }
  }
  if (isTRUE(spec$pass_thresh) && !"thresh" %in% names(params)) {
    base$thresh <- thresh
  }
  utils::modifyList(base, params, keep.null = TRUE)
}

ccc_preflight_method <- function(
  method,
  srt,
  params = list(),
  backend = "auto"
) {
  spec <- ccc_method_spec(method)
  override <- params$backend
  if (
    identical(backend, "cpp") &&
      (isTRUE(spec$python_inference) ||
        (!is.null(override) &&
          !identical(override, "cpp") &&
          !identical(override, "r")))
  ) {
    log_message(
      "CCC method {.val {method}} requires Python and cannot run with {.arg backend = 'cpp'}; use {.arg backend = 'auto'} to allow it.",
      message_type = "error"
    )
  }
  required <- spec$required_params
  missing <- required[
    !required %in% names(params) |
      vapply(
        required,
        function(nm) {
          value <- params[[nm]]
          is.null(value) ||
            length(value) == 0L ||
            (is.character(value) && all(is.na(value) | !nzchar(value)))
        },
        logical(1)
      )
  ]
  if (length(missing) > 0L) {
    log_message(
      "CCC method {.val {method}} requires method_params fields: {.val {missing}}",
      message_type = "error"
    )
  }
  if (identical(method, "Nichenetr")) {
    mode <- params$mode %||% "aggregate"
    if (!identical(mode, "custom")) {
      design_required <- c(
        "condition.by",
        "condition_oi",
        "condition_reference"
      )
      design_missing <- design_required[
        !design_required %in% names(params) |
          vapply(
            design_required,
            function(nm) {
              value <- params[[nm]]
              is.null(value) ||
                length(value) == 0L ||
                (is.character(value) && all(is.na(value) | !nzchar(value)))
            },
            logical(1)
          )
      ]
      if (length(design_missing) > 0L) {
        log_message(
          "CCC method {.val Nichenetr} in {.val {mode}} mode requires method_params fields: {.val {design_missing}}",
          message_type = "error"
        )
      }
    }
  }
  if (identical(method, "SpaTalk")) {
    mode <- params$mode %||% "auto"
    spot_mode <- identical(mode, "spot") ||
      (identical(mode, "auto") && !is.null(params$reference))
    if (
      isTRUE(spot_mode) &&
        (is.null(params$reference) || is.null(params$reference.group.by))
    ) {
      log_message(
        "CCC method {.val SpaTalk} in spot mode requires {.arg reference} and {.arg reference.group.by}",
        message_type = "error"
      )
    }
  }
  if (
    identical(method, "MDIC3") &&
      is.null(params$grn) &&
      is.null(params$grn_method)
  ) {
    log_message(
      "{.val MDIC3} requires an explicit {.arg grn} or {.arg grn_method} in {.arg method_params$MDIC3}",
      message_type = "error"
    )
  }
  if (isTRUE(spec$requires_spatial)) {
    coord_cols <- params$coord.cols %||% c("col", "row")
    has_coords <- all(coord_cols %in% colnames(srt[[]]))
    has_images <- length(srt@images) > 0L
    if (!has_coords && !has_images) {
      log_message(
        "{.val {method}} requires a spatial image or metadata coordinate columns supplied through {.arg coord.cols}",
        message_type = "error"
      )
    }
  }
  invisible(TRUE)
}

ccc_run_status_df <- function(status) {
  if (length(status) == 0L) {
    return(data.frame())
  }
  rows <- lapply(status, function(x) {
    data.frame(
      method = as.character(x$method %||% NA_character_),
      status = as.character(x$status %||% NA_character_),
      elapsed = as.numeric(x$elapsed %||% NA_real_),
      message = as.character(x$message %||% NA_character_),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


ccc_method_runner <- function(method) {
  spec <- ccc_method_spec(method)
  get(spec$runner, mode = "function", inherits = TRUE)
}


ccc_method_specs <- function() {
  list(
    CellChat = list(
      runner = "RunCellChat",
      aliases = "cellchat",
      required_params = character(),
      object_arg = "object",
      pass_backend = TRUE,
      pass_thresh = TRUE,
      requires_spatial = FALSE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    ),
    CellphoneDB = list(
      runner = "RunCellphoneDB",
      python_inference = TRUE,
      aliases = c("cellphonedb", "cellphone_db", "cellphone db"),
      required_params = character(),
      object_arg = "object",
      pass_backend = TRUE,
      pass_thresh = FALSE,
      requires_spatial = FALSE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    ),
    LIANA = list(
      runner = "RunLIANA",
      aliases = "liana",
      required_params = character(),
      object_arg = "object",
      pass_backend = TRUE,
      pass_thresh = FALSE,
      requires_spatial = FALSE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    ),
    Nichenetr = list(
      runner = "RunNichenetr",
      aliases = c("nichenet", "nichenetr"),
      required_params = "receiver",
      object_arg = "object",
      pass_backend = TRUE,
      pass_thresh = FALSE,
      requires_spatial = FALSE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    ),
    MultiNichenetr = list(
      runner = "RunMultiNichenetr",
      aliases = c("multinichenet", "multinichenetr"),
      required_params = c(
        "sample.by",
        "condition.by",
        "condition_oi",
        "condition_reference",
        "receiver_celltypes"
      ),
      object_arg = "object",
      pass_backend = TRUE,
      pass_thresh = FALSE,
      requires_spatial = FALSE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    ),
    SpatialCellChat = list(
      runner = "RunSpatialCellChat",
      aliases = c("spatialcellchat", "spatial_cellchat", "spatial cellchat"),
      required_params = character(),
      object_arg = "object",
      pass_backend = TRUE,
      pass_thresh = FALSE,
      requires_spatial = TRUE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    ),
    SpaTalk = list(
      runner = "RunSpaTalk",
      aliases = "spatalk",
      required_params = character(),
      object_arg = "object",
      pass_backend = TRUE,
      pass_thresh = FALSE,
      requires_spatial = TRUE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    ),
    COMMOT = list(
      runner = "RunCOMMOT",
      python_inference = TRUE,
      aliases = "commot",
      required_params = character(),
      object_arg = "object",
      pass_backend = TRUE,
      pass_thresh = FALSE,
      requires_spatial = TRUE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    ),
    SpatialDM = list(
      runner = "RunSpatialDM",
      python_inference = TRUE,
      aliases = c("spatialdm", "spatial dm"),
      required_params = character(),
      object_arg = "object",
      pass_backend = FALSE,
      pass_thresh = FALSE,
      requires_spatial = TRUE,
      requires_group = FALSE,
      supports_unified_edges = FALSE
    ),
    MDIC3 = list(
      runner = "RunMDIC3",
      aliases = "mdic3",
      required_params = character(),
      object_arg = "object",
      pass_backend = FALSE,
      pass_thresh = FALSE,
      requires_spatial = FALSE,
      requires_group = TRUE,
      supports_unified_edges = TRUE
    )
  )
}

ccc_method_spec <- function(method, error = TRUE) {
  method <- normalize_ccc_method(method)
  spec <- ccc_method_specs()[[method]]
  if (is.null(spec) && isTRUE(error)) {
    log_message(
      "Unsupported CCC method {.val {method}}",
      message_type = "error"
    )
  }
  spec
}

ccc_registered_methods <- function() {
  names(ccc_method_specs())
}

normalize_ccc_method <- function(method) {
  method_chr <- as.character(method)[1]
  if (is.na(method_chr) || !nzchar(method_chr)) {
    log_message(
      "{.arg method} must be a non-empty string or NULL to auto-detect",
      message_type = "error"
    )
  }
  method_chr <- trimws(method_chr)
  key <- tolower(method_chr)
  if (key %in% c("ccc", "unified")) {
    return("CCC")
  }
  specs <- ccc_method_specs()
  for (canonical in names(specs)) {
    aliases <- unique(tolower(c(canonical, specs[[canonical]]$aliases)))
    if (key %in% aliases) {
      return(canonical)
    }
  }
  method_chr
}

ccc_expression_matrix <- function(object, assay, layer) {
  assay <- assay %||% SeuratObject::DefaultAssay(object)
  layers <- SeuratObject::Layers(object[[assay]])
  if (!any(layers == layer | startsWith(layers, paste0(layer, ".")))) {
    stop(
      "Missing expression layer '",
      layer,
      "' in assay '",
      assay,
      "'. ",
      if (identical(layer, "data")) "Run NormalizeData() on count-only inputs.",
      call. = FALSE
    )
  }
  x <- GetAssayData5(object, assay = assay, layer = layer)
  if (
    !nrow(x) ||
      anyDuplicated(colnames(x)) ||
      !setequal(colnames(x), colnames(object))
  ) {
    stop(
      "The expression layer must cover every input cell exactly once.",
      call. = FALSE
    )
  }
  if (!identical(colnames(x), colnames(object))) {
    x <- x[, colnames(object), drop = FALSE]
  }
  x
}
