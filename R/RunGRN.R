#' @title Infer gene regulatory networks
#'
#' @md
#' @inheritParams RunGRNBoost2
#' @inheritParams RunGNIPLR
#' @param targets Candidate target genes. `NULL` uses all genes for most methods;
#'   Pando selects variable genes.
#' @param methods One method name (case insensitive): `GENIE3`,
#'   `GRNBoost2`, `GNIPLR`, `PPCOR`, `PIDC`, `SCORPION`, `SCSGL`, `LEAP`,
#'   `SCODE`, `SINCERITIES`, `Pando`, `LINGER`, `SCENIC+`, `RegDiffusion`, or `SCENIC`.
#' @param backend Method-specific implementation. `NULL` uses the method default.
#'   For SCENIC+, `"python"` runs the official workflow. `"cpp"` uses
#'   [RunSCENICPlus()] on paired assays. Pass its priors and search space in
#'   `method_args`. Target selection filters the returned network after fitting.
#' @param return_type `"seurat"`, `"edges"`, or `"result"`. The default is
#'   `"seurat"` for Seurat input and `"edges"` for matrix input.
#' @param resources Named backend resources. For SCSGL, SCODE, and Python
#'   GNIPLR, set `source_dir` to the corresponding upstream checkout. For PIDC,
#'   use the installed package or explicitly select a trusted local directory
#'   containing `PIDC.R` or `R/PIDC.R`. The selected source is executed as R code.
#' @param output_file Optional adjacency file for `return_type = "edges"`.
#' @param work_dir Directory for method outputs and logs.
#' @param prefix Prefix for run directories.
#' @param max_edges_per_target Maximum incoming edges per target for methods that support it.
#' @param envname Python environment. `NULL` uses the method default.
#' @param cores Number of workers for methods that support parallel execution.
#' @param force Overwrite an existing `output_file`. Otherwise read it back.
#' @param input_mode `"rna"` or `"multiome"`. Multiome input requires a Seurat object.
#' @param atac_assay,atac_layer Chromatin assay and exact layer. Join split layers first.
#' @param group.by Metadata column or cell-named vector defining separate networks.
#' @param groups Group labels to fit, in the requested order.
#' @param pseudotime Metadata column, cell-named numeric vector, or cell-by-trajectory matrix.
#' @param method_args Named backend arguments. `runtime` accepts `python` and
#'   `timeout` for subprocesses. `resume_dir` resumes one LINGER or SCENIC+ group. LINGER exports DiskMatrix counts in cell blocks.
#' @param tool_name,overwrite Name and replacement policy for the Seurat tools entry.
#' @param ... Additional parameters to other functions.
#' @return A Seurat object with the network in `tools`, an edge table (`TF`,
#'   `target`, `importance`), or a `GRNResult`. Multiple groups require `"seurat"` or `"result"`.
#' @references
#' \url{https://github.com/zyllluck/GNIPLR}
#'
#' \url{https://github.com/Wanglabsmu/metaTF/releases/tag/v0.1.9}
#'
#' \url{https://github.com/Single-Cell-Graph-Learning/scSGL}
#'
#' \url{https://github.com/hmatsu1226/SCODE}
#'
#' \url{https://github.com/CABSEL/SINCERITIES}
#'
#' @seealso [GetGRN()], [GRNPlot()]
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
#'
#' gniplr_grn <- RunGRN(
#'   expr,
#'   genes_in = "rows",
#'   methods = "gniplr",
#'   backend = "cpp",
#'   correlation_threshold = 0,
#'   lasso_degree = 1,
#'   max_lag = 1,
#'   max_edges_per_target = 2,
#'   verbose = FALSE
#' )
RunGRN <- function(object, ...) {
  argument_names <- as.character(names(as.list(
    match.call(expand.dots = FALSE)$...
  )))
  allowed <- c("methods", if ("methods" %in% argument_names) "method")
  prefixes <- setdiff(argument_names[nzchar(argument_names)], allowed)
  if (
    any(startsWith("methods", prefixes) | startsWith("grn_method", prefixes))
  ) {
    stop("Use 'methods' to select a GRN method.", call. = FALSE)
  }
  output_args <- setdiff(prefixes, "return_type")
  if (
    any(
      startsWith("return_type", output_args) |
        startsWith("return_data", output_args) |
        startsWith("return_seurat", output_args)
    )
  ) {
    stop("Use 'return_type' to select the GRN output.", call. = FALSE)
  }
  if ("method" %in% argument_names) {
    args <- list(...)
    method <- args[names(args) %in% "method"]
    args$method <- NULL
    if (!is.null(args$method_args) && !is.list(args$method_args)) {
      stop("method_args must be a named list.", call. = FALSE)
    }
    args$method_args <- c(method, args$method_args)
    return(do.call(RunGRN, c(list(object = object), args)))
  }
  UseMethod("RunGRN", object)
}

#' @rdname RunGRN
#' @export
RunGRN.Seurat <- function(
  object,
  assay = NULL,
  layer = "counts",
  regulators = NULL,
  targets = NULL,
  methods = "grnboost2",
  backend = c("cpp", "python"),
  ...
) {
  RunGRN.default(
    object,
    regulators = regulators,
    targets = targets,
    genes_in = "rows",
    methods = methods,
    backend = if (missing(backend)) NULL else backend,
    assay = assay,
    layer = layer,
    ...
  )
}

#' @rdname RunGRN
#' @export
RunGRN.default <- function(
  object,
  regulators = NULL,
  targets = NULL,
  genes_in = c("rows", "columns"),
  methods = "grnboost2",
  backend = c("cpp", "python"),
  output_file = NULL,
  work_dir = tempdir(),
  prefix = "grn",
  max_edges_per_target = Inf,
  n_rounds = 5000,
  learning_rate = 0.01,
  max_depth = 3,
  max_features = 0.1,
  subsample = 0.9,
  early_stop_window_length = 25,
  exclude_self = TRUE,
  correlation_threshold = 0.3,
  lasso_degree = 30,
  lasso_alpha = 0.1,
  max_lag = 3,
  envname = NULL,
  conda = "auto",
  cores = 1,
  seed = 1234,
  force = FALSE,
  verbose = TRUE,
  return_type = NULL,
  input_mode = NULL,
  assay = NULL,
  layer = "counts",
  atac_assay = NULL,
  atac_layer = NULL,
  group.by = NULL,
  groups = NULL,
  pseudotime = NULL,
  resources = list(),
  method_args = list(),
  tool_name = NULL,
  overwrite = FALSE,
  ...
) {
  dots <- list(...)
  if (length(methods) != 1L || is.na(methods)) {
    stop("Choose exactly one GRN method.", call. = FALSE)
  }
  is_seurat <- inherits(object, "Seurat")
  return_type <- return_type %||% if (is_seurat) "seurat" else "edges"
  if (
    !is.character(return_type) ||
      length(return_type) != 1L ||
      !return_type %in% c("seurat", "edges", "result")
  ) {
    stop(
      "return_type must be one of 'seurat', 'edges', or 'result'.",
      call. = FALSE
    )
  }
  if (return_type == "seurat" && !is_seurat) {
    stop("return_type = 'seurat' requires a Seurat object.", call. = FALSE)
  }
  if (return_type != "edges" && !is.null(output_file)) {
    stop("output_file requires return_type = 'edges'.", call. = FALSE)
  }
  method <- grn_normalize_method_key(methods)
  if (!method %in% grn_supported_methods()) {
    stop(
      "Unknown GRN method. Choose one of: ",
      paste(grn_supported_methods(), collapse = ", "),
      call. = FALSE
    )
  }
  backends <- switch(
    method,
    grnboost2 = ,
    gniplr = c("cpp", "python", "native", "official"),
    regdiffusion = ,
    scsgl = ,
    linger = c("python", "native"),
    scenicplus = c("python", "cpp"),
    scenic = c("python", "cpp"),
    c("r", "native")
  )
  if (missing(backend) || is.null(backend)) {
    backend <- backends[[1L]]
  }
  if (length(backend) != 1L || !backend %in% backends) {
    stop(
      "Unsupported backend for ",
      method,
      ". Choose: ",
      paste(backends, collapse = ", "),
      call. = FALSE
    )
  }
  direct <- method == "genie3" ||
    (method %in% c("grnboost2", "gniplr") && backend == "cpp")
  modes <- if (method %in% c("pando", "linger", "scenicplus")) {
    "multiome"
  } else {
    "rna"
  }
  scientific <- list(
    max_edges_per_target = max_edges_per_target,
    n_rounds = n_rounds,
    learning_rate = learning_rate,
    max_depth = max_depth,
    max_features = max_features,
    subsample = subsample,
    early_stop_window_length = early_stop_window_length,
    exclude_self = exclude_self,
    correlation_threshold = correlation_threshold,
    lasso_degree = lasso_degree,
    lasso_alpha = lasso_alpha,
    max_lag = max_lag
  )
  assay <- if (is_seurat) {
    assay %||% SeuratObject::DefaultAssay(object)
  } else {
    assay
  }
  for (x in list(method_args, resources)) {
    if (
      !is.list(x) ||
        is.data.frame(x) ||
        (length(x) &&
          (is.null(names(x)) ||
            anyNA(names(x)) ||
            any(!nzchar(trimws(names(x)))) ||
            anyDuplicated(names(x))))
    ) {
      stop(
        "method_args and resources must be uniquely named lists.",
        call. = FALSE
      )
    }
  }
  if (method == "pidc" && length(setdiff(names(resources), "source_dir"))) {
    stop("PIDC only accepts source_dir in resources.", call. = FALSE)
  }
  explicit <- intersect(
    names(match.call(expand.dots = FALSE)),
    names(scientific)
  )
  arguments <- c(scientific[explicit], dots, method_args)
  if (anyDuplicated(names(arguments))) {
    stop(
      "Method arguments repeat an explicit top-level argument.",
      call. = FALSE
    )
  }
  runtime <- arguments$runtime %||% list()
  arguments$runtime <- NULL
  if (
    length(runtime) &&
      (!is.list(runtime) ||
        is.null(names(runtime)) ||
        anyDuplicated(names(runtime)) ||
        any(!names(runtime) %in% c("python", "timeout")))
  ) {
    stop(
      "method_args$runtime accepts only python and timeout for Python subprocesses.",
      call. = FALSE
    )
  }
  python_methods <- c(
    "grnboost2",
    "gniplr",
    "scsgl",
    "regdiffusion",
    "linger",
    "scenicplus"
  )
  if (
    length(runtime) &&
      (!method %in% python_methods || backend == "cpp")
  ) {
    stop(
      "method_args$runtime is only used by Python subprocesses.",
      call. = FALSE
    )
  }
  unknown <- setdiff(names(arguments), grn_method_arguments(method, backend))
  if (length(unknown)) {
    stop(
      "Unknown argument(s) for ",
      method,
      ": ",
      paste(unknown, collapse = ", "),
      call. = FALSE
    )
  }
  tool_name <- tool_name %||% paste0("GRN_", method)
  if (return_type == "seurat") {
    if (
      !is.character(tool_name) ||
        length(tool_name) != 1L ||
        is.na(tool_name) ||
        !nzchar(tool_name)
    ) {
      stop("tool_name must be one non-empty name.", call. = FALSE)
    }
    if (tool_name %in% names(object@tools) && !isTRUE(overwrite)) {
      stop(
        "The GRN tool_name already exists. Choose another name or use overwrite = TRUE.",
        call. = FALSE
      )
    }
  }
  input_mode <- input_mode %||%
    if (length(modes) == 1L) modes else "rna"
  if (length(input_mode) != 1L || !input_mode %in% modes) {
    stop("Unsupported input_mode for ", method, ".", call. = FALSE)
  }
  if (input_mode == "multiome" && !is_seurat) {
    stop("Multiome inference requires a Seurat object.", call. = FALSE)
  }
  if (is_seurat) {
    if (!assay %in% SeuratObject::Assays(object)) {
      stop("Unknown RNA assay.", call. = FALSE)
    }
    rna_layers <- SeuratObject::Layers(object[[assay]], search = layer)
    if (length(rna_layers) != 1L || !identical(rna_layers, layer)) {
      stop(
        "Select one exact RNA layer. Use SeuratObject::JoinLayers() to combine split layers first.",
        call. = FALSE
      )
    }
  }
  if (input_mode == "multiome") {
    candidates <- SeuratObject::Assays(object)[vapply(
      SeuratObject::Assays(object),
      function(name) {
        if (method == "scenicplus" && backend == "cpp") {
          is_peak_assay(object, name)
        } else {
          inherits(object[[name]], "ChromatinAssay")
        }
      },
      logical(1)
    )]
    if (is.null(atac_assay)) {
      if (length(candidates) != 1L) {
        stop("Specify atac_assay for multiome inference.", call. = FALSE)
      }
      atac_assay <- candidates[[1L]]
    }
    if (!atac_assay %in% SeuratObject::Assays(object)) {
      stop("Unknown ATAC assay.", call. = FALSE)
    }
    atac_layer <- atac_layer %||% "counts"
    atac_layers <- SeuratObject::Layers(
      object[[atac_assay]],
      search = atac_layer
    )
    if (length(atac_layers) != 1L || !identical(atac_layers, atac_layer)) {
      stop(
        "Select one exact ATAC layer. Use SeuratObject::JoinLayers() to combine split layers first.",
        call. = FALSE
      )
    }
  }
  req_features <- if (
    !is.null(regulators) &&
      !is.null(targets) &&
      !identical(method, "scenic") &&
      !identical(method, "pando") &&
      !identical(method, "scenicplus")
  ) {
    unique(as.character(c(regulators, targets)))
  } else {
    NULL
  }
  expression <- if (is_seurat) {
    GetAssayData5(object, assay = assay, layer = layer, features = req_features)
  } else {
    object
  }
  keep_disk <- method %in%
    c("genie3", "scenic", "grnboost2", "scenicplus", "regdiffusion", "scsgl") ||
    (method == "gniplr" && backend != "cpp")
  if (keep_disk && is_disk_matrix(expression)) {
    genes_in <- match.arg(genes_in)
  }
  if (identical(genes_in, "rows")) {
    if (
      !inherits(expression, "Matrix") &&
        !is_disk_matrix(expression) &&
        !is.matrix(expression) &&
        !is.data.frame(expression)
    ) {
      log_message(
        "{.arg object} must be a matrix-like expression object or a {.cls Seurat} object",
        message_type = "error"
      )
    }
    if (!is_disk_matrix(expression) && !inherits(expression, "Matrix")) {
      expression <- as.matrix(expression)
    }
    if (is.null(rownames(expression)) || is.null(colnames(expression))) {
      log_message(
        "{.arg object} must have row and column names for GRN inference",
        message_type = "error"
      )
    }
    if (!is.null(req_features)) {
      f_idx <- match(req_features, rownames(expression), nomatch = 0L)
      f_idx <- f_idx[f_idx > 0L]
      if (length(f_idx) >= 2L) {
        expression <- if (is_disk_matrix(expression)) {
          expression[f_idx, , drop = FALSE]
        } else {
          fast_subset_rows_dgc(expression, f_idx, rownames(expression)[f_idx])
        }
      }
    }
    if (!keep_disk) {
      expression <- disk_backend_matrix(expression, "GRN inference")
    }
    if (
      inherits(expression, "sparseMatrix") && !inherits(expression, "dgCMatrix")
    ) {
      expression <- methods::as(expression, "dgCMatrix")
    }
    if (nrow(expression) < 2L || ncol(expression) < 2L) {
      log_message(
        "GRN inference requires at least two samples and two genes",
        message_type = "error"
      )
    }
  } else {
    expression <- Matrix::t(grn_matrix_from_object(
      expression,
      genes_in = genes_in,
      features = req_features
    ))
  }
  cells <- colnames(expression)
  genes <- rownames(expression)
  if (
    anyNA(cells) ||
      anyNA(genes) ||
      any(!nzchar(cells)) ||
      any(!nzchar(genes)) ||
      anyDuplicated(cells) ||
      anyDuplicated(genes)
  ) {
    stop(
      "GRN input requires unique, complete gene and cell identifiers.",
      call. = FALSE
    )
  }
  values <- if (is_disk_matrix(expression)) {
    validate_in_fit <- method == "genie3" &&
      is.null(group.by) &&
      is.null(output_file)
    if (
      !validate_in_fit && matrix_value_issue(expression, nonnegative = FALSE)
    ) {
      stop("GRN expression values must be finite numbers.", call. = FALSE)
    }
    numeric()
  } else if (inherits(expression, "sparseMatrix")) {
    expression@x
  } else {
    as.vector(expression)
  }
  if (!is.numeric(values) || any(!is.finite(values))) {
    stop("GRN expression values must be finite numbers.", call. = FALSE)
  }
  if (is.null(group.by)) {
    group_cells <- list(all = cells)
  } else {
    labels <- if (
      is_seurat && is.character(group.by) && length(group.by) == 1L
    ) {
      if (!group.by %in% colnames(object[[]])) {
        stop("Unknown group.by metadata column.", call. = FALSE)
      }
      stats::setNames(as.character(object[[]][cells, group.by]), cells)
    } else {
      group.by
    }
    if (
      is.null(names(labels)) ||
        anyDuplicated(names(labels)) ||
        !all(cells %in% names(labels))
    ) {
      stop("Matrix group.by must be named by cell ID.", call. = FALSE)
    }
    labels <- as.character(labels[cells])
    if (anyNA(labels) || any(!nzchar(labels))) {
      stop("GRN group labels must be complete.", call. = FALSE)
    }
    group_cells <- stats::setNames(
      lapply(unique(labels), function(label) cells[labels == label]),
      unique(labels)
    )
  }
  if (!is.null(groups)) {
    if (
      !length(groups) ||
        anyDuplicated(groups) ||
        !all(groups %in% names(group_cells))
    ) {
      stop("groups must select existing unique group names.", call. = FALSE)
    }
    group_cells <- group_cells[groups]
  }
  if (return_type == "edges" && length(group_cells) != 1L) {
    stop(
      "Use return_type = 'result' or 'seurat' for multiple groups.",
      call. = FALSE
    )
  }
  if (!is.null(output_file) && file.exists(output_file) && isFALSE(force)) {
    return(write_grn_adjacency(NULL, output_file))
  }
  if (
    method %in%
      c("scenicplus", "linger") &&
      length(group_cells) != 1L &&
      !is.null(arguments$resume_dir)
  ) {
    stop(
      if (method == "scenicplus") "SCENIC+ " else "LINGER ",
      "resume_dir requires exactly one selected group.",
      call. = FALSE
    )
  }
  cells <- cells[cells %in% unlist(group_cells, use.names = FALSE)]
  if (!identical(cells, colnames(expression))) {
    expression <- expression[, cells, drop = FALSE]
  }
  if (is.character(pseudotime) && length(pseudotime) == 1L && is_seurat) {
    if (!pseudotime %in% colnames(object[[]])) {
      stop("Unknown pseudotime metadata column.", call. = FALSE)
    }
    pseudotime <- stats::setNames(object[[]][cells, pseudotime], cells)
  }
  if (!is.null(pseudotime)) {
    if (is.null(dim(pseudotime))) {
      pseudotime <- matrix(
        pseudotime,
        ncol = 1L,
        dimnames = list(names(pseudotime), "trajectory")
      )
    }
    pseudotime <- as.matrix(pseudotime)
    if (
      !is.numeric(pseudotime) ||
        is.null(rownames(pseudotime)) ||
        anyDuplicated(rownames(pseudotime)) ||
        !all(cells %in% rownames(pseudotime))
    ) {
      stop(
        "pseudotime must have numeric values and unique cell IDs.",
        call. = FALSE
      )
    }
    pseudotime <- pseudotime[cells, , drop = FALSE]
    if (
      any(!is.finite(pseudotime) & !is.na(pseudotime)) ||
        any(rowSums(is.finite(pseudotime)) == 0L)
    ) {
      stop(
        "Each cell needs a finite pseudotime on at least one trajectory.",
        call. = FALSE
      )
    }
  } else if (method %in% c("leap", "scode", "sincerities")) {
    stop("This method requires named pseudotime values.", call. = FALSE)
  }
  regulators_supplied <- !is.null(regulators)
  if (method != "scenic" || length(regulators)) {
    regulators <- intersect(as.character(regulators %||% genes), genes)
  } else {
    regulators <- NULL
  }
  select_pando_targets <- method == "pando" && is.null(targets)
  targets <- intersect(as.character(targets %||% genes), genes)
  if ((!is.null(regulators) && !length(regulators)) || !length(targets)) {
    stop(
      "No candidate regulators or targets occur in the input.",
      call. = FALSE
    )
  }
  edge_limit <- arguments$max_edges_per_target
  if (
    !is.null(edge_limit) &&
      (!is.numeric(edge_limit) ||
        length(edge_limit) != 1L ||
        is.na(edge_limit) ||
        edge_limit < 1 ||
        (is.finite(edge_limit) && edge_limit != floor(edge_limit)))
  ) {
    stop(
      "max_edges_per_target must be a positive integer or Inf.",
      call. = FALSE
    )
  }
  if (
    length(cores) != 1L ||
      !is.finite(cores) ||
      cores < 1 ||
      cores != as.integer(cores)
  ) {
    stop("cores must be a positive integer.", call. = FALSE)
  }
  if (length(seed) != 1L || !is.finite(seed)) {
    stop("seed must be a finite number.", call. = FALSE)
  }
  config <- list(
    method = method,
    backend = backend,
    method_args = arguments,
    resources = resources,
    runtime = runtime,
    assay = assay,
    layer = layer,
    atac_assay = atac_assay,
    atac_layer = atac_layer,
    cores = as.integer(cores),
    seed = as.integer(seed),
    work_dir = work_dir,
    envname = envname,
    conda = conda,
    verbose = verbose
  )
  input <- list(
    object = if (is_seurat) object else NULL,
    expression = expression,
    cells = cells,
    groups = group_cells,
    group = NULL,
    pseudotime = pseudotime,
    regulators = regulators,
    regulators_supplied = regulators_supplied,
    targets = if (select_pando_targets) NULL else targets,
    input_mode = input_mode
  )
  config$external_sources <- if (backend != "cpp") {
    grn_external_sources(method, resources)
  }
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  attempt <- tempfile(paste0(prefix, "-"), tmpdir = work_dir)
  dir.create(attempt, recursive = TRUE, showWarnings = FALSE)
  attempt <- normalizePath(attempt, winslash = "/", mustWork = TRUE)
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  fitted <- lapply(seq_along(group_cells), function(index) {
    group_input <- input
    group_input$group <- names(group_cells)[[index]]
    group_input$cells <- group_cells[[index]]
    if (!identical(group_input$cells, cells)) {
      group_input$expression <- expression[, group_input$cells, drop = FALSE]
    }
    group_input$pseudotime <- if (is.null(pseudotime)) {
      NULL
    } else {
      pseudotime[group_input$cells, , drop = FALSE]
    }
    group_config <- config
    group_config$work_dir <- file.path(attempt, sprintf("group-%04d", index))
    dir.create(group_config$work_dir, recursive = TRUE, showWarnings = FALSE)
    set.seed(config$seed)
    value <- if (direct) {
      grn_run_direct(group_input, group_config)
    } else {
      switch(
        method,
        pando = infer_pando(group_input, group_config),
        linger = infer_linger(group_input, group_config),
        scenicplus = grn_run_scenicplus(group_input, group_config),
        scenic = grn_run_scenic(group_input, group_config),
        leap = ,
        scode = ,
        sincerities = grn_run_time(group_input, group_config),
        grn_run_rna(group_input, group_config)
      )
    }
    value$chains <- value$chains %||% list(status = "not_supported")
    value$gene_sets <- value$gene_sets %||% list(status = "not_supported")
    if (method == "linger") {
      if (
        anyDuplicated(value$cells) ||
          !length(value$cells) ||
          !all(value$cells %in% group_input$cells)
      ) {
        stop("The GRN backend returned invalid retained cells.", call. = FALSE)
      }
      value$input_cells <- group_input$cells
    } else if (
      !identical(as.character(value$cells), as.character(group_input$cells))
    ) {
      stop(
        "The GRN backend returned cells from a different group.",
        call. = FALSE
      )
    }
    value
  })
  names(fitted) <- names(group_cells)
  artifacts <- unname(do.call(
    c,
    lapply(fitted, function(value) value$execution$artifacts %||% list())
  ))
  result <- structure(
    list(
      schema_version = "1.0",
      task = "grn",
      tool_name = tool_name,
      provenance = list(producer = "RunGRN"),
      method = method,
      implementation = unique(vapply(
        fitted,
        `[[`,
        character(1),
        "implementation"
      )),
      package_versions = lapply(fitted, `[[`, "package_versions"),
      parameters = list(
        method_args = arguments,
        backend = backend,
        seed = config$seed,
        cores = config$cores
      ),
      input_summary = list(
        cells = cells,
        features = genes,
        groups = group_cells
      ),
      resources = c(
        resources[setdiff(names(resources), "genome")],
        if (is.character(resources[["genome"]])) {
          list(genome = resources[["genome"]])
        }
      ),
      execution = list(
        status = "completed",
        artifacts = artifacts,
        work_dir = attempt
      ),
      groups = fitted
    ),
    class = c("GRNResult", "list")
  )
  if (return_type == "result") {
    return(result)
  }
  if (return_type == "seurat") {
    object@tools[[tool_name]] <- result
    return(object)
  }
  native <- fitted[[1L]]$native
  if (direct) {
    adjacency <- native
  } else {
    edges <- GetGRN(result)
    adjacency <- data.frame(
      TF = edges$source,
      target = edges$target,
      importance = edges$raw_score,
      stringsAsFactors = FALSE
    )
  }
  write_grn_adjacency(adjacency, output_file = output_file, force = force)
}

grn_run_scenic <- function(input, config) {
  if (is.null(input$object)) {
    object <- SeuratObject::CreateSeuratObject(counts = input$expression)
    assay <- SeuratObject::DefaultAssay(object)
    layer <- "counts"
  } else {
    object <- input$object[, input$cells]
    assay <- config$assay
    layer <- config$layer
  }
  native <- do.call(
    RunSCENIC,
    c(
      list(
        object = object,
        assay = assay,
        layer = layer,
        regulators = input$regulators,
        targets = input$targets,
        ranking_dbs = config$resources$ranking_dbs,
        motif_annotations = config$resources$motif_annotation,
        work_dir = config$work_dir,
        backend = config$backend,
        cores = config$cores,
        seed = config$seed,
        return_seurat = FALSE,
        envname = config$envname,
        conda = config$conda,
        verbose = config$verbose
      ),
      config$method_args
    )
  )
  list(
    cells = input$cells,
    native = native,
    layer_specs = list(
      tf_gene = list(
        status = "computed",
        table_path = "adjacency",
        source = "TF",
        target = "target",
        score = "importance",
        source_type = "TF",
        target_type = "gene",
        score_type = "feature_importance",
        directed = TRUE,
        sign_column = NULL,
        sign_basis = "unknown",
        rank_by = "score"
      )
    ),
    gene_sets = list(status = "computed", table_path = "regulon_list"),
    parameters = native$parameters,
    implementation = paste0("SCENIC/", config$backend),
    package_versions = c(scop = as.character(utils::packageVersion("scop"))),
    execution = list(status = "completed", artifacts = list())
  )
}

grn_run_direct <- function(input, config) {
  args <- config$method_args
  method <- config$method
  common <- list(
    object = input$expression,
    targets = input$targets,
    genes_in = "rows",
    verbose = config$verbose
  )
  if (method == "gniplr") {
    limit <- args$max_edges_per_target %||% Inf
    args$max_edges_per_target <- NULL
    native <- do.call(RunGNIPLR, c(common, list(backend = "cpp"), args))
    network <- attr(native, "grn_matrix")
    native <- cap_grn_edges_per_target(
      native[native$TF %in% input$regulators, , drop = FALSE],
      limit
    )
    attr(native, "grn_matrix") <- network
    parameters <- utils::modifyList(
      list(
        correlation_threshold = 0.3,
        lasso_degree = 30,
        lasso_alpha = 0.1,
        max_lag = 3,
        max_edges_per_target = limit,
        candidate_filter = "postfit_view"
      ),
      args
    )
  } else {
    common$regulators <- input$regulators
    common$cores <- config$cores
    if (method == "grnboost2") {
      fit <- RunGRNBoost2
      common$backend <- "cpp"
      common$seed <- config$seed
    } else {
      fit <- RunGENIE3
    }
    native <- do.call(fit, c(common, args))
    defaults <- if (method == "grnboost2") {
      formals(RunGRNBoost2.default)[c(
        "max_edges_per_target",
        "n_rounds",
        "learning_rate",
        "max_depth",
        "max_features",
        "subsample",
        "early_stop_window_length",
        "exclude_self",
        "importance_norm_power",
        "correlation_fill",
        "boost_weight",
        "correlation_weight",
        "covariance_weight",
        "correlation_method"
      )]
    } else {
      c(
        formals(RunGENIE3.default)["max_edges_per_target"],
        formals(GENIE3::GENIE3)[c("treeMethod", "K", "nTrees")]
      )
    }
    parameters <- utils::modifyList(
      lapply(defaults, eval, envir = baseenv()),
      args
    )
  }
  parameters$cores <- config$cores
  parameters$seed <- config$seed
  spec <- list(
    status = "computed",
    table_path = character(),
    source = "TF",
    target = "target",
    score = "importance",
    source_type = if (isTRUE(input$regulators_supplied)) "TF" else "gene",
    target_type = "gene",
    score_type = "importance",
    directed = TRUE,
    sign_column = NULL,
    sign_basis = "unknown",
    rank_by = "score"
  )
  list(
    cells = input$cells,
    native = native,
    layer_specs = list(tf_gene = spec),
    parameters = parameters,
    implementation = if (method == "genie3") {
      "GENIE3::GENIE3"
    } else {
      paste0("scop::", method, "/", config$backend)
    },
    package_versions = if (method == "genie3") {
      c(GENIE3 = as.character(utils::packageVersion("GENIE3")))
    } else {
      c(scop = as.character(utils::packageVersion("scop")))
    },
    execution = list(status = "completed", artifacts = list())
  )
}

grn_matrix_from_object <- function(
  object,
  genes_in = c("rows", "columns"),
  features = NULL
) {
  genes_in <- match.arg(genes_in)
  if (
    !is_disk_matrix(object) &&
      !inherits(object, "Matrix") &&
      !is.matrix(object) &&
      !is.data.frame(object)
  ) {
    log_message(
      "{.arg object} must be a matrix-like expression object or a {.cls Seurat} object",
      message_type = "error"
    )
  }
  mat <- if (is_disk_matrix(object) || inherits(object, "Matrix")) {
    object
  } else {
    as.matrix(object)
  }
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    log_message(
      "{.arg object} must have row and column names for GRN inference",
      message_type = "error"
    )
  }
  if (!is.null(features)) {
    if (identical(genes_in, "rows")) {
      f_idx <- match(features, rownames(mat), nomatch = 0L)
      f_idx <- f_idx[f_idx > 0L]
      if (length(f_idx) >= 2L && length(f_idx) < nrow(mat)) {
        mat <- if (is_disk_matrix(mat)) {
          mat[f_idx, , drop = FALSE]
        } else {
          fast_subset_rows_dgc(mat, f_idx, rownames(mat)[f_idx])
        }
      }
    } else {
      f_idx <- match(features, colnames(mat), nomatch = 0L)
      f_idx <- f_idx[f_idx > 0L]
      if (length(f_idx) >= 2L && length(f_idx) < ncol(mat)) {
        mat <- mat[, f_idx, drop = FALSE]
      }
    }
  }
  mat <- disk_backend_matrix(mat, "GRN inference")
  if (identical(genes_in, "rows")) {
    mat <- if (inherits(mat, "Matrix")) Matrix::t(mat) else t(mat)
  }
  if (inherits(mat, "sparseMatrix") && !inherits(mat, "dgCMatrix")) {
    mat <- methods::as(mat, "dgCMatrix")
  }
  if (nrow(mat) < 2L || ncol(mat) < 2L) {
    log_message(
      "GRN inference requires at least two samples and two genes",
      message_type = "error"
    )
  }
  mat
}

normalize_grn_inputs <- function(
  grn_matrix,
  regulators = NULL,
  targets = NULL
) {
  genes <- if (is_disk_matrix(grn_matrix)) {
    rownames(grn_matrix)
  } else {
    colnames(grn_matrix)
  }
  regulators <- unique(as.character(regulators %||% genes))
  targets <- unique(as.character(targets %||% genes))
  regulators <- intersect(regulators, genes)
  targets <- intersect(genes, targets)
  if (length(regulators) == 0L) {
    log_message(
      "No candidate regulators are present in the expression matrix",
      message_type = "error"
    )
  }
  if (length(targets) == 0L) {
    log_message(
      "No target genes are present in the expression matrix",
      message_type = "error"
    )
  }
  list(regulators = regulators, targets = targets)
}

write_grn_adjacency <- function(
  adjacency,
  output_file = NULL,
  force = FALSE
) {
  if (is.null(output_file)) {
    return(adjacency)
  }
  if (file.exists(output_file) && isFALSE(force)) {
    return(utils::read.delim(
      output_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ))
  }
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(
    adjacency,
    file = output_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  adjacency
}

grn_python_packages <- function() {
  c(
    "pyscenic==0.12.1",
    "arboreto==0.1.6",
    "ctxcore==0.2.0",
    "numpy==1.23.5",
    "dask==2024.2.1",
    "distributed==2024.2.1",
    "pyarrow"
  )
}

cap_grn_edges_per_target <- function(adjacency, max_edges_per_target = Inf) {
  max_edges_per_target <- suppressWarnings(as.numeric(max_edges_per_target))
  adjacency <- adjacency[
    is.finite(adjacency[["importance"]]) & adjacency[["importance"]] > 0,
    ,
    drop = FALSE
  ]
  if (nrow(adjacency) == 0L) {
    return(adjacency)
  }
  adjacency <- adjacency[
    order(adjacency[["target"]], -adjacency[["importance"]], adjacency[["TF"]]),
    ,
    drop = FALSE
  ]
  if (
    length(max_edges_per_target) == 1L &&
      is.finite(max_edges_per_target) &&
      max_edges_per_target > 0
  ) {
    target <- adjacency[["target"]]
    ranks <- seq_len(nrow(adjacency))
    first <- !duplicated(target)
    ranks <- ranks - cummax(ifelse(first, ranks, 0L)) + 1L
    adjacency <- adjacency[
      !is.na(target) & ranks <= trunc(max_edges_per_target),
      ,
      drop = FALSE
    ]
  }
  rownames(adjacency) <- NULL
  adjacency[
    order(-adjacency[["importance"]], adjacency[["TF"]], adjacency[["target"]]),
    ,
    drop = FALSE
  ]
}

grn_supported_methods <- function() {
  c(
    "grnboost2",
    "regdiffusion",
    "genie3",
    "gniplr",
    "ppcor",
    "pidc",
    "scorpion",
    "scsgl",
    "leap",
    "scode",
    "sincerities",
    "pando",
    "linger",
    "scenicplus",
    "scenic"
  )
}

grn_display_method <- function(method) {
  key <- grn_normalize_method_key(method)
  switch(
    key,
    grnboost2 = "GRNBoost2",
    regdiffusion = "RegDiffusion",
    scsgl = "scSGL",
    pando = "Pando",
    scenicplus = "SCENIC+",
    if (key %in% grn_supported_methods()) toupper(key) else method
  )
}

grn_method_arguments <- function(method, backend) {
  if (method == "scenicplus" && backend == "cpp") {
    return(setdiff(
      names(formals(RunSCENICPlus)),
      c(
        "object",
        "rna_assay",
        "atac_assay",
        "rna_layer",
        "atac_layer",
        "backend",
        "regulators",
        "group.by",
        "seed",
        "cores",
        "assay_name",
        "tool_name",
        "python_result_dir",
        "scplus_object",
        "auto_prepare",
        "work_dir",
        "envname",
        "conda",
        "verbose"
      )
    ))
  }
  boost_cpp_args <- c(
    "exclude_self",
    "importance_norm_power",
    "correlation_fill",
    "boost_weight",
    "correlation_weight",
    "covariance_weight",
    "correlation_method"
  )
  boost_args <- c(
    "max_edges_per_target",
    "n_rounds",
    "learning_rate",
    "max_depth",
    "max_features",
    "subsample",
    "early_stop_window_length"
  )
  allowed <- switch(
    method,
    grnboost2 = boost_args,
    regdiffusion = c(
      "T",
      "start_noise",
      "end_noise",
      "time_dim",
      "celltype_dim",
      "hidden_dims",
      "init_coef",
      "lr_nn",
      "lr_adj",
      "weight_decay_nn",
      "weight_decay_adj",
      "sparse_loss_coef",
      "adj_dropout",
      "batch_size",
      "n_steps",
      "train_split",
      "train_split_seed",
      "device",
      "compile",
      "eval_on_n_steps",
      "gradient_accumulation",
      "use_amp",
      "memory_efficient",
      "top_gene_percentile",
      "workers"
    ),
    genie3 = c("nTrees", "treeMethod", "K", "max_edges_per_target"),
    gniplr = c("lasso_degree", "lasso_alpha", "max_edges_per_target"),
    ppcor = "method",
    pidc = "log_scale",
    scorpion = c(
      "n_pc",
      "gamma_value",
      "tf_motifs",
      "ppi_network",
      "pad_small_input"
    ),
    scsgl = c("pos_density", "neg_density"),
    leap = c("max_lag_prop", "MAC_cutoff", "method"),
    scode = c("trajectory", "latent_dim", "n_iter", "n_runs"),
    sincerities = c(
      "trajectory",
      "max_time_points",
      "method",
      "noDIAG",
      "SIGN",
      "normalize"
    ),
    pando = names(grn_pando_defaults()),
    linger = c(
      "sample.by",
      "label.by",
      "min_genes",
      "min_cells",
      "genome",
      "activation",
      "patch_missing_keys",
      "resume_dir"
    ),
    scenicplus = c(
      "gsea_n_perm",
      "min_target_genes",
      "data_preparation",
      "motif_enrichment",
      "inference",
      "resume_dir"
    ),
    scenic = setdiff(
      names(formals(RunSCENIC)),
      c(
        "object",
        "srt",
        "assay",
        "layer",
        "regulators",
        "targets",
        "work_dir",
        "backend",
        "cores",
        "seed",
        "return_seurat",
        "envname",
        "conda",
        "verbose",
        "ranking_dbs",
        "motif_annotations"
      )
    )
  )
  if (backend == "cpp" && method == "grnboost2") {
    allowed <- c(allowed, boost_cpp_args)
  }
  if (backend == "cpp" && method == "gniplr") {
    allowed <- c(allowed, "correlation_threshold", "max_lag")
  }
  allowed
}

grn_external_sources <- function(method, resources) {
  entry <- switch(
    method,
    gniplr = "gniplr.py",
    scode = "SCODE.R",
    pidc = if ("source_dir" %in% names(resources)) "PIDC.R",
    scsgl = "pysrc/graphlearning/__init__.py"
  )
  if (is.null(entry)) {
    return(NULL)
  }
  source_dir <- resources[["source_dir"]]
  if (
    !is.character(source_dir) ||
      length(source_dir) != 1L ||
      is.na(source_dir) ||
      !nzchar(trimws(source_dir))
  ) {
    stop(
      "Set resources$source_dir to the ",
      method,
      " upstream checkout. See ?RunGRN.",
      call. = FALSE
    )
  }
  path <- file.path(source_dir, entry)
  if (method == "pidc" && !utils::file_test("-f", path)) {
    path <- file.path(source_dir, "R", entry)
  }
  if (!utils::file_test("-f", path)) {
    stop("Missing ", method, " source: ", path, call. = FALSE)
  }
  c(entry = normalizePath(path, winslash = "/", mustWork = TRUE))
}

grn_rna_matrix_edges <- function(matrix) {
  index <- which(!is.na(matrix), arr.ind = TRUE)
  data.frame(
    regulator = rownames(matrix)[index[, 1L]],
    target = colnames(matrix)[index[, 2L]],
    weight = as.numeric(matrix[index]),
    stringsAsFactors = FALSE
  )
}

grn_run_rna <- function(input, config) {
  method <- config$method
  arguments <- config$method_args
  expression <- input$expression
  genes <- rownames(expression)
  regulators <- input$regulators
  targets <- input$targets
  keep <- union(regulators, targets)
  expression <- expression[genes %in% keep, , drop = FALSE]
  if (nrow(expression) < 2L) {
    stop("RNA inference needs at least two candidate genes.", call. = FALSE)
  }
  execution <- list(
    status = "completed",
    artifacts = list(),
    fit_genes = rownames(expression),
    candidate_policy = "fit_union_then_filter"
  )
  if (method %in% c("ppcor", "pidc", "scorpion")) {
    expression <- as.matrix(expression)
    fit <- switch(
      method,
      ppcor = infer_ppcor(
        expression,
        arguments,
        regulators,
        targets,
        config$backend
      ),
      pidc = infer_pidc(expression, regulators, targets, arguments, config),
      scorpion = infer_scorpion(
        expression,
        arguments,
        config$cores,
        config$verbose
      )
    )
    edges <- fit$edges
    extra <- fit$extra %||% list()
    arguments <- fit$parameters
    implementation <- fit$implementation
    versions <- fit$package_versions
    if (method != "ppcor") {
      edges <- edges[
        edges$regulator != edges$target &
          edges$regulator %in% regulators &
          edges$target %in% targets,
        ,
        drop = FALSE
      ]
    }
    edges <- edges[
      order(
        if (method == "ppcor") -abs(edges$weight) else -edges$weight,
        method = "radix"
      ),
      ,
      drop = FALSE
    ]
    rownames(edges) <- NULL
  } else {
    limit <- arguments$max_edges_per_target
    arguments$max_edges_per_target <- NULL
    python <- config$runtime$python %||%
      conda_python(
        envname = config$envname %||% env_module_environment(method),
        conda = config$conda %||% "auto"
      )
    dir.create(config$work_dir, recursive = TRUE, showWarnings = FALSE)
    expression_path <- file.path(config$work_dir, "expression.tsv")
    output_path <- file.path(config$work_dir, "edges.tsv")
    receipt_path <- file.path(config$work_dir, "native-receipt.json")
    request_path <- file.path(config$work_dir, "request.json")
    grn_write_rna_table(expression, expression_path)
    request <- list(
      method = method,
      expression = normalizePath(expression_path),
      output = output_path,
      receipt = receipt_path,
      work_dir = config$work_dir,
      regulators = I(regulators),
      targets = I(targets),
      method_args = arguments,
      seed = config$seed,
      cores = config$cores,
      verbose = config$verbose
    )
    if (method %in% c("gniplr", "scsgl")) {
      request$upstream_source <- config$external_sources[["entry"]]
    }
    jsonlite::write_json(
      request,
      request_path,
      auto_unbox = TRUE,
      null = "null",
      pretty = TRUE
    )
    script <- system.file(
      "python",
      paste0(method, "_runner.py"),
      package = "scop",
      mustWork = TRUE
    )
    process <- runner_run_process(
      python,
      c(script, normalizePath(request_path)),
      work_dir = config$work_dir,
      timeout = config$runtime$timeout %||% Inf,
      env = c(
        OMP_NUM_THREADS = as.character(config$cores),
        OPENBLAS_NUM_THREADS = "1",
        PYTHONHASHSEED = as.character(config$seed),
        PYTHONDONTWRITEBYTECODE = "1"
      )
    )
    edges <- utils::read.delim(
      output_path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      colClasses = c(
        regulator = "character",
        target = "character",
        weight = "numeric"
      ),
      na.strings = character()
    )
    receipt <- jsonlite::read_json(receipt_path, simplifyVector = TRUE)
    extra <- list()
    implementation <- receipt$implementation
    versions <- unlist(receipt$package_versions)
    arguments <- receipt$parameters
    if (!is.null(limit)) {
      arguments$max_edges_per_target <- limit
      if (is.finite(limit)) {
        names(edges) <- c("TF", "target", "importance")
        edges <- cap_grn_edges_per_target(edges, limit)
        names(edges) <- c("regulator", "target", "weight")
      }
    }
    execution <- list(
      status = "completed",
      artifacts = list(receipt = receipt_path, edges = output_path),
      process = process,
      fit_genes = rownames(expression),
      candidate_policy = "fit_union_then_filter"
    )
  }
  if (any(!is.finite(edges$weight))) {
    stop("Native RNA inference returned non-finite edge scores.", call. = FALSE)
  }
  signed <- method %in% c("ppcor", "scsgl")
  directed <- !method %in% c("ppcor", "pidc", "scsgl")
  annotated <- isTRUE(input$regulators_supplied) ||
    (method == "scorpion" && !is.null(arguments$tf_motifs))
  specification <- list(
    status = "computed",
    table_path = "edges",
    source = "regulator",
    target = "target",
    score = "weight",
    source_type = if (directed && annotated) "TF" else "gene",
    target_type = "gene",
    directed = directed,
    score_type = switch(
      method,
      ppcor = "partial_correlation",
      pidc = "context_information",
      scorpion = "scorpion_score",
      scsgl = "signed_graph_weight",
      gniplr = "negative_log10_p",
      grnboost2 = "feature_importance",
      regdiffusion = "diffusion_importance"
    ),
    sign_column = if (signed) "weight" else NULL,
    sign_basis = if (signed) "association" else "unknown",
    rank_by = if (signed) "absolute_score" else "score"
  )
  list(
    cells = input$cells,
    native = c(list(edges = edges), extra),
    layer_specs = list(tf_gene = specification),
    chains = list(status = "not_supported"),
    gene_sets = list(status = "not_computed"),
    parameters = arguments,
    implementation = implementation,
    package_versions = versions,
    execution = execution
  )
}

grn_time_data <- function(input, config) {
  expression <- input$expression
  time <- input$pseudotime
  all_genes <- rownames(expression)
  genes <- all_genes
  regulators <- input$regulators
  targets <- input$targets
  if (!is.null(regulators)) {
    genes <- intersect(genes, regulators)
  }
  if (!is.null(targets)) {
    genes <- union(genes, intersect(all_genes, targets))
  }
  if (length(genes) < 2L || ncol(expression) < 3L) {
    stop(
      "Time methods require at least two candidate genes and three cells.",
      call. = FALSE
    )
  }
  cells <- seq_len(ncol(expression))
  cell_order <- cells
  if (config$method != "leap") {
    trajectory <- config$method_args$trajectory
    if (is.null(trajectory) && ncol(time) != 1L) {
      stop(
        "Select one trajectory with method_args$trajectory for SCODE or SINCERITIES.",
        call. = FALSE
      )
    }
    if (!is.null(trajectory)) {
      if (
        !is.character(trajectory) ||
          length(trajectory) != 1L ||
          is.null(colnames(time)) ||
          !trajectory %in% colnames(time)
      ) {
        stop(
          "method_args$trajectory must name a pseudotime column.",
          call. = FALSE
        )
      }
      time <- time[, trajectory, drop = FALSE]
    }
    if (any(!is.finite(time))) {
      stop(
        "The selected trajectory must provide a finite time for every selected cell.",
        call. = FALSE
      )
    }
    if (length(unique(as.numeric(time))) < 2L) {
      stop(
        "The selected trajectory needs at least two distinct times.",
        call. = FALSE
      )
    }
    cell_order <- order(time[, 1L], colnames(expression), method = "radix")
    time <- time[cell_order, , drop = FALSE]
  }
  if (!identical(genes, all_genes) || !identical(cell_order, cells)) {
    expression <- expression[genes, cell_order, drop = FALSE]
  }
  list(
    expression = as.matrix(expression),
    pseudotime = time,
    regulators = regulators,
    targets = targets
  )
}

grn_run_time <- function(input, config) {
  data <- grn_time_data(input, config)
  fit <- switch(
    config$method,
    leap = infer_leap,
    scode = infer_scode,
    sincerities = infer_sincerities
  )
  inputs <- list(expression = data$expression, pseudotime = data$pseudotime)
  inputs <- c(
    inputs,
    switch(
      config$method,
      scode = list(
        source = config$external_sources[["entry"]],
        work_dir = config$work_dir,
        seed = config$seed
      ),
      sincerities = list(cores = config$cores, verbose = config$verbose)
    )
  )
  arguments <- config$method_args
  arguments$trajectory <- NULL
  rng_kind <- RNGkind()
  had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_rng) {
    rng_state <- get(".Random.seed", envir = .GlobalEnv)
  }
  on.exit(
    {
      do.call(RNGkind, as.list(rng_kind))
      if (had_rng) {
        assign(".Random.seed", rng_state, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    },
    add = TRUE
  )
  set.seed(
    config$seed,
    kind = "Mersenne-Twister",
    normal.kind = "Inversion",
    sample.kind = "Rejection"
  )
  native <- do.call(fit, c(inputs, arguments))
  edges <- native$edges
  if (!is.null(data$regulators)) {
    edges <- edges[edges$regulator %in% data$regulators, , drop = FALSE]
  }
  if (!is.null(data$targets)) {
    edges <- edges[edges$target %in% data$targets, , drop = FALSE]
  }
  edges <- edges[
    order(-abs(edges$weight), edges$regulator, edges$target, method = "radix"),
    ,
    drop = FALSE
  ]
  rownames(edges) <- NULL
  native$edges <- edges
  sign_column <- if (
    config$method == "sincerities" && native$parameters$SIGN == 0L
  ) {
    NULL
  } else {
    "signed_weight"
  }
  score_type <- switch(
    config$method,
    leap = "lagged_correlation",
    scode = "dynamic_coefficient",
    sincerities = "normalized_distribution_regression_weight"
  )
  if (config$method == "sincerities" && !isTRUE(native$parameters$normalize)) {
    score_type <- "distribution_regression_weight"
  }
  sign_basis <- switch(
    config$method,
    leap = "lagged_correlation",
    scode = "dynamic_coefficient",
    sincerities = if (is.null(sign_column)) {
      "unknown"
    } else {
      "partial_spearman_correlation"
    }
  )
  list(
    cells = input$cells,
    native = native,
    layer_specs = list(
      tf_gene = list(
        status = "computed",
        table_path = "edges",
        source = "regulator",
        target = "target",
        score = "weight",
        source_type = if (isTRUE(input$regulators_supplied)) "TF" else "gene",
        target_type = "gene",
        score_type = score_type,
        directed = TRUE,
        sign_column = sign_column,
        sign_basis = sign_basis,
        rank_by = "absolute_score"
      )
    ),
    chains = list(status = "not_supported"),
    gene_sets = list(status = "not_supported"),
    parameters = native$parameters,
    implementation = native$implementation,
    package_versions = native$package_versions,
    execution = list(status = "completed", artifacts = list())
  )
}

grn_normalize_method_key <- function(x) {
  tolower(gsub("[^A-Za-z0-9]", "", gsub("\\+", "plus", as.character(x))))
}

grn_write_rna_table <- function(expression, path) {
  blocks <- disk_analysis_blocks(
    nrow(expression),
    ncol(expression),
    cap = 4096L
  )
  for (index in blocks) {
    block <- disk_ensure_dense(expression, features = index)
    first <- index[1L] == 1L
    utils::write.table(
      data.frame(gene = rownames(block), block, check.names = FALSE),
      path,
      sep = "\t",
      row.names = FALSE,
      quote = TRUE,
      append = !first,
      col.names = first
    )
  }
  invisible(path)
}
