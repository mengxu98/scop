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
  verbose = TRUE
) {
  srt <- object
  backend <- match.arg(backend)
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  methods <- unique(vapply(
    methods,
    normalize_ccc_method,
    character(1),
    USE.NAMES = FALSE
  ))
  if (!length(methods)) {
    stop("Choose at least one CCC method.", call. = FALSE)
  }
  invisible(lapply(methods, ccc_method_runner))
  requires_group <- any(methods != "SpatialDM")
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

  method_params <- normalize_method_params(
    method_params %||% list(),
    methods,
    normalize_ccc_method
  )
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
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
    rng <- ccc_method_seed(method, method_params[[method]])
    if (!is.null(rng$seed)) {
      set.seed(rng$seed)
    }
    method_params[[method]] <- rng$params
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

  failed <- setdiff(methods, completed_methods)
  for (method in failed) {
    if (!is.null(srt@tools[[method]])) {
      attr(srt@tools[[method]], "scop_last_failure") <- status[[method]]$message
    }
  }
  if (
    !length(completed_methods) && length(failed) && !is.null(srt@tools[["CCC"]])
  ) {
    attr(srt@tools[["CCC"]], "scop_last_failure") <- failed
  }
  status_df <- ccc_run_status_df(status)
  run_record <- list(
    method = "RunCCC",
    per_result_status = TRUE,
    methods = methods,
    completed_methods = completed_methods,
    failed_methods = setdiff(methods, completed_methods),
    status = status_df,
    parameters = list(
      group.by = group.by,
      methods = methods,
      method_params = result_parameters(method_params),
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

ccc_method_seed <- function(method, params, seed = NULL) {
  if (method == "MDIC3" && !is.null(params[["grn_method"]])) {
    choices <- eval(formals(RunMDIC3.default)$grn_method, envir = baseenv())
    params$grn_method <- match.arg(params[["grn_method"]], choices)
  }
  arg <- switch(
    method,
    CellphoneDB = "debug_seed",
    CellChat = ,
    SpatialCellChat = "seed.use",
    MDIC3 = if (
      is.null(params[["grn"]]) && identical(params[["grn_method"]], "grnboost2")
    ) {
      "seed"
    },
    NULL
  )
  native <- if (!is.null(arg)) params[[arg]]
  if (!is.null(native)) {
    benchmark_assert_number(
      native,
      arg,
      lower = 0,
      upper = .Machine$integer.max,
      integer = TRUE
    )
    if (!is.null(params[["seed"]]) && native != params[["seed"]]) {
      stop("Conflicting method seed and ", arg, " for ", method, call. = FALSE)
    }
  }
  override <- native %||% params[["seed"]]
  effective <- override %||% seed
  source <- if (!is.null(override)) {
    "method_params"
  } else if (!is.null(seed)) {
    "benchmark"
  } else {
    "none"
  }
  params[["seed"]] <- NULL
  if (!is.null(arg)) {
    if (is.null(effective)) {
      fun <- if (method == "MDIC3") {
        RunGRNBoost2.default
      } else {
        ccc_method_runner(method)
      }
      effective <- eval(formals(fun)[[arg]], envir = baseenv())
      if (!is.null(effective)) source <- "backend_default"
    }
    if (!is.null(effective)) params[[arg]] <- as.integer(effective)
  }
  list(seed = effective, source = source, params = params, argument = arg)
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
  method <- normalize_ccc_method(method)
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
  if (method != "SpatialDM") {
    base$group.by <- group.by
  }
  base$object <- srt
  if (!method %in% c("SpatialDM", "MDIC3") && !"backend" %in% names(params)) {
    base$backend <- if (backend != "auto") {
      backend
    } else if (method %in% c("CellphoneDB", "COMMOT", "SpatialDM")) {
      "python"
    } else {
      "cpp"
    }
  }
  if (method == "CellChat" && !"thresh" %in% names(params)) {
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
  method <- normalize_ccc_method(method)
  override <- params[["backend"]]
  if (
    identical(backend, "cpp") &&
      (method %in%
        c("CellphoneDB", "COMMOT", "SpatialDM") ||
        (!is.null(override) &&
          !identical(override, "cpp") &&
          !identical(override, "r")))
  ) {
    log_message(
      "CCC method {.val {method}} requires Python and cannot run with {.arg backend = 'cpp'}; use {.arg backend = 'auto'} to allow it.",
      message_type = "error"
    )
  }
  required <- switch(
    method,
    Nichenetr = "receiver",
    MultiNichenetr = c(
      "sample.by",
      "condition.by",
      "condition_oi",
      "condition_reference",
      "receiver_celltypes"
    ),
    character()
  )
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
      is.null(params[["grn"]]) &&
      is.null(params[["grn_method"]])
  ) {
    log_message(
      "{.val MDIC3} requires an explicit {.arg grn} or {.arg grn_method} in {.arg method_params$MDIC3}",
      message_type = "error"
    )
  }
  if (method %in% c("SpatialCellChat", "SpaTalk", "COMMOT", "SpatialDM")) {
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
  switch(
    normalize_ccc_method(method),
    CellChat = RunCellChat,
    CellphoneDB = RunCellphoneDB,
    LIANA = RunLIANA,
    Nichenetr = RunNichenetr,
    MultiNichenetr = RunMultiNichenetr,
    SpatialCellChat = RunSpatialCellChat,
    SpaTalk = RunSpaTalk,
    COMMOT = RunCOMMOT,
    SpatialDM = RunSpatialDM,
    MDIC3 = RunMDIC3,
    log_message(
      "Unsupported CCC method {.val {method}}",
      message_type = "error"
    )
  )
}

ccc_supported_methods <- function() {
  c(
    "CellChat",
    "CellphoneDB",
    "LIANA",
    "Nichenetr",
    "MultiNichenetr",
    "SpatialCellChat",
    "SpaTalk",
    "COMMOT",
    "SpatialDM",
    "MDIC3"
  )
}

normalize_ccc_method <- function(method) {
  validate_scalar_string(method, "method")
  method <- trimws(method)
  key <- tolower(gsub("[ _-]", "", method))
  if (key %in% c("ccc", "unified")) {
    return("CCC")
  }
  if (key %in% c("nichenet", "multinichenet")) {
    key <- paste0(key, "r")
  }
  choices <- ccc_supported_methods()
  idx <- match(key, tolower(choices))
  if (is.na(idx)) method else choices[[idx]]
}
