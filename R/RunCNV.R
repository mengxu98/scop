#' @title Run copy-number alteration inference
#'
#' @md
#' @inheritParams RunStandardWorkflow
#' @inheritParams thisutils::log_message
#' @param object A `Seurat` object.
#' @param method CNA/CNV method. Supported methods are `"copykat"`,
#' `"fastCNV"`, `"scevan"`, `"infercnv"`, and `"numbat"`.
#' When a graphics device is open, SCEVAN runs in a separate R process
#' using `callr` so its plots cannot close the caller's device.
#' @param layer Expression layer. fastCNV reads `"counts"` from the selected
#' assay directly and requires that layer.
#' @param group.by Optional grouping column recorded with the run parameters.
#' @param reference.by Metadata column identifying reference/normal cells.
#' Required for `"infercnv"` and `"fastCNV"`. For fastCNV, label every cell
#' to avoid shifting reference indices when missing annotations are dropped.
#' @param reference Reference labels in `reference.by`.
#' @param genome Reference genome label. CopyKAT uses its human `hg20` profile
#' for `"hg38"` and its mouse profile for `"mm10"`. It does not support `"hg19"`.
#' @param gene_order Gene coordinate table or a path to one. The table should
#' contain gene, chromosome, start, and end columns. If `NULL`, SCOP tries to
#' resolve these columns from assay feature metadata.
#' @param sample.by Optional sample metadata column. For fastCNV, combine
#'   sample-specific genomic windows in input cell order. Windows absent from
#'   a sample have `NA` values for its cells. Supply one nonempty sample ID
#'   per cell. With `pooledReference = FALSE`, the same window label can cover
#'   different genes across samples. Use a pooled reference to compare windows.
#' @param allele_counts Allele count table for `"numbat"`. This is forwarded
#' to `numbat::run_numbat()` as `df_allele`.
#' @param reference_counts Reference expression profile for `"numbat"`. This
#' is forwarded to `numbat::run_numbat()` as `lambdas_ref`.
#' @param output_dir Optional output directory.
#' @param prefix Prefix for metadata columns.
#' @param tool_name Name used for `srt@tools`.
#' @param store_matrix Whether to store the normalized CNV matrix in
#' `srt@tools[[tool_name]]`. With `FALSE`, retain the dimensions, window
#' annotations and cell summaries without storing the matrix. Multi-sample
#' fastCNV scores are summarized per sample. Backends may still allocate their
#' own matrices. Heatmaps and trees require `store_matrix = TRUE`.
#' @param backend `"auto"` selects a verified fast path for compatible inputs.
#'   `"original"` uses the upstream entry point. `"accelerated"` requires
#'   a supported optimization. `"cpp"` requests the compiled fastCNV or inferCNV
#'   profile. See Details for the supported configurations.
#' @param cores Optional positive integer limiting Numbat expression-posterior
#'   workers. For Numbat 1.5.2, the default uses up to four available workers
#'   for at least 128 cells, otherwise one. Use `1` to avoid worker processes.
#'   Supplying native `ncores` instead disables the socket pool.
#' @param ... Method-specific options passed to the selected backend.
#'
#' @return A `Seurat` object with CNV metadata columns and a result bundle in
#' `srt@tools[[tool_name]]`.
#'
#' @details
#' The result's `parameters$backend` records the inference path used. Numbat
#' also records `workers` and `reader`. When using custom workflows or requiring
#' all native output files, select `backend = "original"`.
#'
#' * CopyKAT 1.2.5 uses indexed genomic windows for the standard single-worker
#'   human analysis with `output_dir = NULL`. It avoids temporary native plots
#'   and tables. A requested output directory uses the native workflow.
#' * SCEVAN 1.0.3 with yaGST 2017.8.25 shares gene ranks across signatures
#'   during automatic human reference selection. Manual references and
#'   custom signatures use the native path.
#' * inferCNV 1.23.0 uses native filtering, normalization and sample clustering
#'   with compiled triangular smoothing. The default sample workflow allows
#'   `cutoff`, `min_cells_per_gene`, an odd `window_length` of at least 3 and
#'   `num_threads`. HMM, denoising and custom workflows use the native path.
#' * fastCNV 1.1.10 and 1.2.1 reuse window indices for reference-scaled
#'   counts with at least five cells per requested reference label per sample.
#'   The accelerated path reads raw uint32 DiskMatrix counts in blocks.
#'   Other backends may require in-memory counts.
#'   The standard profile requires enough annotated genes for `topNGenes`,
#'   an even window size and no upstream plotting or forced regions.
#'   The pooled single-label case requires 1.2.1 for acceleration.
#' * Numbat 1.5.2 can distribute independent per-cell expression posteriors
#'   across socket workers. Segmentation, allele scoring and tree fitting
#'   remain in the native workflow. Worker processes require additional memory.
#'   Selected-column result reading is also available with one worker.
#'
#' SCOP retains native scores and predictions when available. When no score
#' is supplied, it computes the mean absolute window value per cell, ignoring
#' missing values and counting implicit zeros. This is independent of the
#' heatmap midpoint. If all predictions are absent, a heuristic labels cells
#' above the nonnegative 99th percentile of finite reference scores as
#' aneuploid. Without finite reference scores the cutoff is zero. Reference
#' cells with finite scores are labeled diploid. These labels alone cannot
#' establish malignancy.
#'
#' @source The example uses expression and cell annotations from
#' [GSE70630](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70630).
#'
#' @seealso [CNVPlot]
#' @export
#'
#' @examplesIf interactive()
#' deps <- thisutils::check_r(
#'   c("navinlabcode/copykat", "infercnv", "ComplexHeatmap", "circlize"),
#'   install = FALSE, verbose = FALSE
#' )
#' if (all(unlist(deps))) {
#'   ext <- system.file("extdata", package = "infercnv")
#'   counts <- utils::read.delim(
#'     file.path(ext, "oligodendroglioma_expression_downsampled.counts.matrix.gz"),
#'     row.names = 1, check.names = FALSE
#'   )
#'   labels <- utils::read.delim(
#'     file.path(ext, "oligodendroglioma_annotations_downsampled.txt"),
#'     header = FALSE, row.names = 1
#'   )
#'   cohort <- labels[colnames(counts), 1]
#'   colnames(counts) <- paste0("cell_", colnames(counts))
#'   srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(as.matrix(counts), sparse = TRUE))
#'   srt$group <- factor(
#'     ifelse(startsWith(cohort, "malignant_"), sub("^malignant_", "Tumor ", cohort), "Reference"),
#'     levels = c("Reference", "Tumor 93", "Tumor 97", "Tumor MGH36", "Tumor MGH53")
#'   )
#'   srt <- RunCNV(srt, method = "copykat", reference.by = "group", reference = "Reference")
#'   CNVPlot(srt, group.by = "group", heatmap_limits = "auto")
#'   CNVPlot(srt, aggregate_by = "group")
#'   CNVPlot(srt, sample_by = "group", max_cells = 100)
#' }
RunCNV <- function(
  object,
  method = c("copykat", "fastCNV", "scevan", "infercnv", "numbat"),
  assay = NULL,
  layer = "counts",
  group.by = NULL,
  reference.by = NULL,
  reference = NULL,
  genome = c("hg38", "hg19", "mm10"),
  gene_order = NULL,
  sample.by = NULL,
  allele_counts = NULL,
  reference_counts = NULL,
  output_dir = NULL,
  prefix = "CNV",
  tool_name = "CNV",
  store_matrix = TRUE,
  verbose = TRUE,
  ...,
  backend = c("auto", "original", "accelerated", "cpp"),
  cores = NULL
) {
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  check_removed_arguments(...names())
  srt <- object
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg object} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  method <- cnv_match_method(method)
  backend <- match.arg(backend)
  if (
    !is.null(cores) &&
      (!is.numeric(cores) ||
        length(cores) != 1L ||
        !is.finite(cores) ||
        cores < 1 ||
        cores != floor(cores) ||
        cores > .Machine$integer.max)
  ) {
    log_message(
      "{.arg cores} must be a positive integer or NULL",
      message_type = "error"
    )
  }
  if (!is.null(cores) && (method != "numbat" || backend == "original")) {
    log_message(
      "{.arg cores} controls accelerated Numbat cell workers only",
      message_type = "error"
    )
  }
  if (!is.null(cores) && "ncores" %in% names(list(...))) {
    log_message(
      "Use either {.arg cores} or native {.arg ncores}",
      message_type = "error"
    )
  }
  if (backend == "cpp" && !method %in% c("infercnv", "fastCNV")) {
    log_message(
      "{.arg backend = 'cpp'} requires fastCNV or infercnv",
      message_type = "error"
    )
  }
  genome <- match.arg(genome)
  if (method == "copykat" && genome == "hg19") {
    log_message(
      "CopyKAT supports {.val hg38} (hg20 profile) or {.val mm10}, not hg19",
      message_type = "error"
    )
  }
  if (method == "fastCNV" && !identical(layer, "counts")) {
    log_message("fastCNV reads only the counts layer", message_type = "error")
  }
  validate_scalar_string(prefix, "prefix", require_character = FALSE)
  validate_scalar_string(tool_name, "tool_name", require_character = FALSE)

  assay <- assay %||% SeuratObject::DefaultAssay(srt)
  if (!assay %in% names(srt@assays)) {
    log_message(
      "{.arg assay} {.val {assay}} is not present in {.arg object}",
      message_type = "error"
    )
  }
  cnv_validate_metadata(srt, group.by, "group.by")
  cnv_validate_metadata(srt, reference.by, "reference.by")
  cnv_validate_metadata(srt, sample.by, "sample.by")
  reference_cells <- cnv_reference_cells(
    srt = srt,
    method = method,
    reference.by = reference.by,
    reference = reference
  )
  gene_order_tbl <- cnv_resolve_gene_order(
    gene_order = gene_order,
    srt = srt,
    assay = assay,
    method = method,
    required = method %in% c("infercnv")
  )
  cnv_validate_inputs(
    method = method,
    allele_counts = allele_counts,
    reference_counts = reference_counts,
    gene_order = gene_order_tbl
  )
  counts <- cnv_get_counts(
    view_only = method == "fastCNV",
    srt = srt,
    assay = assay,
    layer = layer
  )

  if (method %in% c("infercnv", "fastCNV")) {
    reference_cells <- intersect(colnames(counts), reference_cells)
    if (!length(reference_cells)) {
      log_message(
        "No reference cells in the selected assay layer",
        message_type = "error"
      )
    }
    if (method == "infercnv" && length(reference_cells) == ncol(counts)) {
      log_message(
        "inferCNV needs observation cells in the selected layer",
        message_type = "error"
      )
    }
  }

  if (!is.null(output_dir)) {
    output_dir <- normalizePath(
      path.expand(output_dir),
      mustWork = FALSE,
      winslash = "/"
    )
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    }
  }

  log_message(
    "Run {.pkg {method}} CNV backend with {.val {nrow(counts)}} features and {.val {ncol(counts)}} cells",
    verbose = verbose
  )
  backend_result <- cnv_run_model(
    cores = cores,
    backend = backend,
    method = method,
    store_matrix = isTRUE(store_matrix),
    srt = srt,
    counts = counts,
    assay = assay,
    layer = layer,
    group.by = group.by,
    reference.by = reference.by,
    reference = reference,
    reference_cells = reference_cells,
    genome = genome,
    gene_order = gene_order_tbl,
    sample.by = sample.by,
    allele_counts = allele_counts,
    reference_counts = reference_counts,
    output_dir = output_dir,
    verbose = verbose,
    ...
  )
  method_bundle <- cnv_standardize_result(
    result = backend_result,
    method = method,
    cells = colnames(srt),
    features = rownames(counts),
    reference_cells = reference_cells,
    store_matrix = store_matrix,
    parameters = list(
      method = method,
      assay = assay,
      layer = layer,
      group.by = group.by,
      reference.by = reference.by,
      reference = reference,
      genome = genome,
      sample.by = sample.by,
      allele_counts = !is.null(allele_counts),
      reference_counts = !is.null(reference_counts),
      output_dir = output_dir,
      prefix = prefix,
      tool_name = tool_name
    )
  )

  method_bundle$parameters$backend <- backend_result$actual_backend %||%
    "original"
  if (!is.null(backend_result$actual_reader)) {
    method_bundle$parameters$reader <- backend_result$actual_reader
    method_bundle$parameters$workers <- backend_result$workers
  }
  if (method == "fastCNV") {
    method_bundle$parameters$pooledReference <- list(...)[[
      "pooledReference"
    ]] %||%
      TRUE
  }
  srt <- cnv_add_metadata(
    srt = srt,
    bundle = method_bundle,
    method = method,
    prefix = prefix,
    tool_name = tool_name
  )

  old_store <- srt@tools[[tool_name]] %||% list()
  methods_store <- old_store$methods %||% list()
  methods_store[[method]] <- method_bundle
  srt@tools[[tool_name]] <- list(
    task = "cnv",
    tool_name = tool_name,
    provenance = list(producer = "RunCNV"),
    active_method = method,
    methods = methods_store
  )
  # A programmatic call may contain the whole Seurat object and reference
  # tables as literals. Deparsing those can cost more than the analysis.
  call <- match.call()
  if (
    isS4(call$object) ||
      is.function(call[[1L]]) ||
      is.list(call$allele_counts) ||
      is.list(call$gene_order) ||
      is.matrix(call$reference_counts) ||
      is.list(call$geneMetadata)
  ) {
    call[[1L]] <- quote(RunCNV)
    for (key in names(call)[-1L]) {
      arg <- call[[key]]
      if (isS4(arg) || is.list(arg) || (is.atomic(arg) && length(arg) > 32L)) {
        call[[key]] <- as.name(key)
      }
    }
    params <- mget(
      setdiff(names(formals(RunCNV)), c("object", "...")),
      envir = environment(),
      inherits = FALSE
    )
    name <- paste0("RunCNV.", assay)
    srt[[name]] <- methods::new(
      "SeuratCommand",
      name = name,
      time.stamp = Sys.time(),
      assay.used = assay,
      call.string = deparse(call),
      params = params[!vapply(params, is.null, logical(1))]
    )
  } else {
    srt <- Seurat::LogSeuratCommand(srt)
  }

  log_message(
    "{.pkg {method}} CNV results stored in {.code srt@tools[[{tool_name}]]}",
    message_type = "success",
    verbose = verbose
  )
  srt
}

cnv_run_model <- function(
  cores,
  method,
  backend,
  srt,
  counts,
  assay,
  layer,
  group.by,
  reference.by,
  reference,
  reference_cells,
  genome,
  gene_order,
  sample.by,
  allele_counts,
  reference_counts,
  output_dir,
  verbose,
  store_matrix = TRUE,
  ...
) {
  switch(
    method,
    copykat = cnv_run_copykat(
      backend = backend,
      counts = counts,
      group.by = group.by,
      reference_cells = reference_cells,
      genome = genome,
      sample.by = sample.by,
      output_dir = output_dir,
      verbose = verbose,
      ...
    ),
    fastCNV = cnv_run_fastcnv(
      backend = backend,
      store_matrix = store_matrix,
      srt = srt,
      assay = assay,
      layer = layer,
      group.by = group.by,
      reference.by = reference.by,
      reference = reference,
      genome = genome,
      sample.by = sample.by,
      output_dir = output_dir,
      verbose = verbose,
      ...
    ),
    scevan = cnv_run_scevan(
      backend = backend,
      counts = counts,
      reference_cells = reference_cells,
      genome = genome,
      output_dir = output_dir,
      verbose = verbose,
      ...
    ),
    infercnv = cnv_run_infercnv(
      backend = backend,
      counts = counts,
      reference.by = reference.by,
      reference = reference,
      reference_cells = reference_cells,
      gene_order = gene_order,
      output_dir = output_dir,
      verbose = verbose,
      ...
    ),
    numbat = cnv_run_numbat(
      cores = cores,
      backend = backend,
      store_matrix = store_matrix,
      counts = counts,
      allele_counts = allele_counts,
      reference_counts = reference_counts,
      genome = genome,
      output_dir = output_dir,
      verbose = verbose,
      ...
    )
  )
}


cnv_run_copykat <- function(
  counts,
  group.by = NULL,
  reference_cells = NULL,
  genome = "hg38",
  sample.by = NULL,
  output_dir = NULL,
  verbose = TRUE,
  backend = "original",
  ...
) {
  check_r("navinlabcode/copykat", verbose = FALSE)
  copykat_fun <- get_namespace_fun("copykat", "copykat")
  attached_copykat <- cnv_attach_package_data("copykat")
  on.exit(
    if (isTRUE(attached_copykat)) {
      detach("package:copykat", character.only = TRUE)
    },
    add = TRUE
  )
  genome_use <- switch(
    genome,
    hg38 = "hg20",
    mm10 = "mm10",
    genome
  )
  dots <- list(...)
  # CopyKAT writes several large tables and a heatmap. Only the native path
  # owns these files when the caller requests an output directory.
  accelerated <- backend != "original" &&
    is.null(output_dir) &&
    genome_use == "hg20" &&
    isNamespace(environment(copykat_fun)) &&
    getNamespaceName(environment(copykat_fun)) == "copykat" &&
    inherits(counts, "dgCMatrix") &&
    as.character(utils::packageVersion("copykat")) == "1.2.5" &&
    cnv_copykat_default_args(dots) &&
    all(vapply(
      check_r(
        c("dlm", "parallelDist", "matrixStats", "transport"),
        install = FALSE,
        verbose = FALSE
      ),
      isTRUE,
      logical(1)
    ))
  if (accelerated) {
    result <- cnv_extract_copykat(cnv_copykat_accelerated(
      counts,
      reference_cells
    ))
    result$actual_backend <- "accelerated"
    return(result)
  }
  if (identical(backend, "accelerated")) {
    log_message(
      "Accelerated CopyKAT requires copykat 1.2.5, hg38, a single worker, ",
      "default analysis settings, matrixStats and {.code output_dir = NULL}. ",
      "Use {.code backend = 'original'} for other settings.",
      message_type = "error"
    )
  }
  # CopyKAT joins the filtered matrix to a data frame. Drop only rows
  # guaranteed to be discarded, without changing any per-cell gene counts.
  low <- dots[["LOW.DR"]] %||% formals(copykat_fun)[["LOW.DR"]]
  minimum <- dots[["min.gene.per.cell"]] %||%
    formals(copykat_fun)[["min.gene.per.cell"]]
  if (
    inherits(counts, "dgCMatrix") &&
      is.numeric(low) &&
      length(low) == 1L &&
      is.finite(low) &&
      low >= 0 &&
      is.numeric(minimum) &&
      length(minimum) == 1L &&
      is.finite(minimum)
  ) {
    detected <- tabulate(counts@i + 1L, nbins = nrow(counts))
    empty <- detected == 0L
    if (any(empty) && sum(!empty) > 1L) {
      # Even in the worst case at least one gene passes LOW.DR after cell filtering.
      removed <- sum(diff(counts@p) < minimum)
      if (max(detected) - removed > low * (ncol(counts) - removed)) {
        counts <- counts[!empty, , drop = FALSE]
      }
    }
  }
  args <- utils::modifyList(
    list(
      rawmat = as.matrix(counts),
      id.type = "S",
      sam.name = sample.by %||% "scop_cnv",
      genome = genome_use,
      n.cores = 1,
      norm.cell.names = reference_cells %||% "",
      plot.genes = FALSE,
      output.seg = FALSE
    ),
    dots
  )
  run_dir <- output_dir %||% tempfile("scop_copykat_")
  if (!dir.exists(run_dir)) {
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  }
  oldwd <- getwd()
  on.exit(setwd(oldwd), add = TRUE, after = FALSE)
  setwd(run_dir)
  result <- cnv_call_fun(copykat_fun, args)
  extracted <- cnv_extract_copykat(result)
  extracted$actual_backend <- "original"
  extracted
}

cnv_attach_package_data <- function(package) {
  package_env <- paste0("package:", package)
  if (package_env %in% search()) {
    return(invisible(FALSE))
  }
  attached <- tryCatch(
    {
      suppressPackageStartupMessages(attachNamespace(package))
      TRUE
    },
    error = function(e) FALSE
  )
  if (isTRUE(attached)) {
    log_message(
      "Attached {.pkg {package}} to the search path so its lazy data objects are resolvable by the backend",
      message_type = "info"
    )
  }
  invisible(attached)
}

cnv_run_fastcnv <- function(
  srt,
  assay,
  layer,
  group.by = NULL,
  reference.by = NULL,
  reference = NULL,
  genome = "hg38",
  sample.by = NULL,
  output_dir = NULL,
  verbose = TRUE,
  store_matrix = TRUE,
  backend = "original",
  ...
) {
  if (identical(genome, "mm10")) {
    log_message(
      "{.pkg fastCNV} currently supports human data only; use {.arg genome = 'hg38'} or {.arg genome = 'hg19'}",
      message_type = "error"
    )
  }
  sample_input <- cnv_fastcnv_sample_input(srt = srt, sample.by = sample.by)
  check_seurat_wrappers()
  check_r("must-bioinfo/fastCNV", verbose = FALSE)
  fastcnv_fun <- get_namespace_fun("fastCNV", "fastCNV")
  attached_fastcnv <- cnv_attach_package_data("fastCNV")
  on.exit(
    if (isTRUE(attached_fastcnv)) {
      detach("package:fastCNV", character.only = TRUE)
    },
    add = TRUE
  )
  args <- utils::modifyList(
    list(
      seuratObj = sample_input$seuratObj,
      sampleName = sample_input$sampleName,
      referenceVar = reference.by,
      referenceLabel = reference,
      assay = assay,
      prepareCounts = FALSE,
      doPlot = FALSE,
      savePath = output_dir
    ),
    list(...)
  )
  # fastCNV changes this process-wide option even when plotting is off.
  old <- options("future.globals.maxSize")
  on.exit(options(old), add = TRUE)
  plan <- if (backend != "original") cnv_fastcnv_plan(fastcnv_fun, args)
  if (is.null(plan) && backend %in% c("cpp", "accelerated")) {
    log_message(
      "Unsupported fastCNV profile, sample or reference group. Use {.arg backend = 'original'} for the complete native workflow.",
      message_type = "error"
    )
  }
  result <- if (is.null(plan)) {
    cnv_call_fun(fastcnv_fun, args)
  } else {
    cnv_fastcnv_compute(plan, args)
  }
  extracted <- cnv_extract_fastcnv(
    result = result,
    store_matrix = store_matrix,
    cells = colnames(srt),
    reference.by = reference.by,
    reference = reference
  )
  extracted$actual_backend <- if (is.null(plan)) "original" else "cpp"
  if (isFALSE(args$getCNVClusters)) {
    extracted$cell_info$cluster <- NULL
  }
  extracted
}

cnv_run_scevan <- function(
  counts,
  genome = "hg38",
  output_dir = NULL,
  verbose = TRUE,
  reference_cells = NULL,
  backend = "original",
  ...
) {
  check_r(c("Yunuuuu/yaGST", "AntonioDeFalco/SCEVAN"), verbose = FALSE)
  sample_name <- "scop_cnv"
  scevan_fun <- get_namespace_fun("SCEVAN", "pipelineCNA")
  if (!is.function(scevan_fun)) {
    scevan_fun <- get_namespace_fun("SCEVAN", "SCEVAN")
  }
  if (!is.function(scevan_fun)) {
    log_message(
      "{.pkg SCEVAN} does not expose {.fn pipelineCNA} or {.fn SCEVAN}",
      message_type = "error"
    )
  }
  defaults <- list(
    count_mtx = counts,
    sample = sample_name,
    par_cores = 1,
    SUBCLONES = TRUE,
    plotTree = FALSE,
    organism = if (identical(genome, "mm10")) "mouse" else "human"
  )
  if (length(reference_cells)) {
    defaults$norm_cell <- reference_cells
  }
  args <- utils::modifyList(defaults, list(...))
  run_dir <- output_dir %||% tempfile("scop_scevan_")
  if (!dir.exists(run_dir)) {
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
  }
  oldwd <- getwd()
  on.exit(setwd(oldwd), add = TRUE, after = FALSE)
  setwd(run_dir)
  # On Windows SCEVAN's nested genesDE() omits par_cores and otherwise
  # starts 20 workers per region. Honor its existing explicit worker option.
  if (
    is_windows() && is.null(getOption("cl.cores")) && !is.null(args$par_cores)
  ) {
    old <- options(cl.cores = args$par_cores)
    on.exit(options(old), add = TRUE)
  }
  actual_backend <- "original"
  if (backend != "original") {
    references <- scevan_reference_cells(scevan_fun, args)
    if (length(references)) {
      args$norm_cell <- references
      actual_backend <- "accelerated"
    } else if (backend == "accelerated") {
      log_message(
        "Accelerated SCEVAN requires SCEVAN 1.0.3, yaGST 2017.8.25 and supported human automatic reference detection with qualifying normal cells",
        message_type = "error"
      )
    }
  }
  devices <- grDevices::dev.list()
  active <- grDevices::dev.cur()
  on.exit(
    {
      for (id in rev(setdiff(grDevices::dev.list(), devices))) {
        grDevices::dev.off(id)
      }
      if (active %in% grDevices::dev.list() && active != grDevices::dev.cur()) {
        grDevices::dev.set(active)
      }
    },
    add = TRUE,
    after = FALSE
  )
  result <- if (length(devices) && isNamespace(environment(scevan_fun))) {
    cnv_scevan_isolated(scevan_fun, args, verbose)
  } else {
    cnv_call_fun(scevan_fun, args)
  }
  extracted <- cnv_extract_scevan(
    result = result,
    cells = colnames(counts),
    sample = args$sample,
    output_dir = run_dir
  )
  extracted$actual_backend <- actual_backend
  extracted
}

cnv_scevan_isolated <- function(fun, args, verbose) {
  check_r("callr", verbose = FALSE)
  run <- get_namespace_fun("callr", "r")
  state <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  fit <- run(
    function(backend, params, rng) {
      if (.Platform$OS.type == "windows" && !is.null(params$par_cores)) {
        options(cl.cores = params$par_cores)
      }
      if (!is.null(rng)) {
        assign(".Random.seed", rng, envir = .GlobalEnv)
      }
      notes <- character()
      value <- withCallingHandlers(
        do.call(backend, params),
        warning = function(w) {
          notes <<- c(notes, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      list(value = value, warnings = notes)
    },
    args = list(backend = fun, params = cnv_call_args(fun, args), rng = state),
    libpath = .libPaths(),
    wd = getwd(),
    show = verbose,
    user_profile = FALSE,
    system_profile = FALSE
  )
  for (note in fit$warnings) {
    warning(note, call. = FALSE)
  }
  fit$value
}

cnv_run_infercnv <- function(
  counts,
  reference.by,
  reference,
  reference_cells,
  gene_order,
  output_dir = NULL,
  verbose = TRUE,
  backend = "original",
  ...
) {
  check_r("broadinstitute/infercnv", verbose = FALSE)
  log_message(
    "{.pkg infercnv} upstream README states the project is no longer supported; consider {.pkg copykat}, {.pkg fastCNV}, or {.pkg Numbat} for new analyses",
    message_type = "warning",
    verbose = verbose
  )
  if (is.null(gene_order) || nrow(gene_order) == 0L) {
    log_message(
      "{.arg gene_order} is required for {.arg method = 'infercnv'}",
      message_type = "error"
    )
  }
  out_dir <- output_dir %||% tempfile("scop_infercnv_")
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  annotations <- data.frame(
    cell = colnames(counts),
    group = ifelse(
      colnames(counts) %in% reference_cells,
      "reference",
      "observation"
    ),
    stringsAsFactors = FALSE
  )
  ann_file <- tempfile("infercnv_annotations_", fileext = ".txt")
  gene_file <- tempfile("infercnv_gene_order_", fileext = ".txt")
  on.exit(unlink(c(ann_file, gene_file)), add = TRUE)
  utils::write.table(
    annotations,
    ann_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  utils::write.table(
    gene_order[, c("gene", "chr", "start", "end"), drop = FALSE],
    gene_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  create_obj <- get_namespace_fun("infercnv", "CreateInfercnvObject")
  run_fun <- get_namespace_fun("infercnv", "run")
  infer_obj <- create_obj(
    raw_counts_matrix = counts,
    annotations_file = ann_file,
    delim = "\t",
    gene_order_file = gene_file,
    ref_group_names = "reference"
  )
  args <- utils::modifyList(
    list(
      infercnv_obj = infer_obj,
      cutoff = 0.1,
      out_dir = out_dir,
      cluster_by_groups = FALSE,
      cluster_references = FALSE,
      denoise = FALSE,
      HMM = FALSE,
      analysis_mode = "samples",
      tumor_subcluster_partition_method = "qnorm",
      plot_steps = FALSE,
      resume_mode = FALSE,
      no_plot = TRUE,
      no_prelim_plot = TRUE,
      save_rds = FALSE,
      save_final_rds = FALSE,
      plot_probabilities = FALSE,
      write_expr_matrix = FALSE,
      write_phylo = FALSE,
      inspect_subclusters = FALSE,
      num_threads = thisutils::detect_cores(max_threads = 4L)
    ),
    list(...)
  )
  use_cpp <- backend != "original" && cnv_infercnv_supported(run_fun, list(...))
  if (!use_cpp && backend %in% c("cpp", "accelerated")) {
    log_message(
      "Accelerated inferCNV requires infercnv 1.23.0 and the standard sample workflow. For other profiles use {.arg backend = 'original'}.",
      message_type = "error"
    )
  }
  result <- if (use_cpp) {
    cnv_infercnv_profiles(run_fun, args)
  } else {
    cnv_call_fun(run_fun, args)
  }
  extracted <- cnv_extract_generic_result(
    result,
    method = "infercnv",
    cells = colnames(counts)
  )
  extracted$actual_backend <- if (use_cpp) "cpp" else "original"
  gene_index <- match(rownames(extracted$cnv_matrix), gene_order$gene)
  coord_cols <- c("chr", "start", "end")
  extracted$bin_info[coord_cols] <- gene_order[
    gene_index,
    coord_cols,
    drop = FALSE
  ]
  extracted
}

cnv_run_numbat <- function(
  counts,
  cores = NULL,
  allele_counts,
  reference_counts,
  genome = "hg38",
  output_dir = NULL,
  verbose = TRUE,
  store_matrix = TRUE,
  backend = "original",
  ...
) {
  check_r("numbat", verbose = FALSE)
  out_dir <- output_dir %||% tempfile("scop_numbat_")
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  run_fun <- get_namespace_fun("numbat", "run_numbat")
  attached_numbat <- cnv_attach_package_data("numbat")
  on.exit(
    if (isTRUE(attached_numbat)) {
      detach("package:numbat", character.only = TRUE)
    },
    add = TRUE
  )
  args <- utils::modifyList(
    list(
      count_mat = counts,
      lambdas_ref = reference_counts,
      df_allele = allele_counts,
      genome = genome,
      out_dir = out_dir,
      ncores = 1,
      plot = FALSE,
      verbose = verbose
    ),
    list(...)
  )
  workers <- 1L
  if (
    backend != "original" &&
      isNamespace(environment(run_fun)) &&
      getNamespaceName(environment(run_fun)) == "numbat" &&
      as.character(getNamespaceVersion("numbat")) == "1.5.2" &&
      !("ncores" %in% names(list(...))) &&
      ncol(counts) >= 2L
  ) {
    limit <- cores %||% if (ncol(counts) >= 128L) 4L else 1L
    workers <- min(ncol(counts), thisutils::detect_cores(max_threads = limit))
  }
  if (workers > 1L) {
    log_message(
      "Computing Numbat expression posteriors with {.val {workers}} workers",
      verbose = verbose
    )
    pool <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(pool), add = TRUE)
    init <- cnv_numbat_worker_init
    environment(init) <- baseenv()
    parallel::clusterCall(pool, init, .libPaths())
    run_fun <- cnv_numbat_parallel(run_fun, pool)
  }
  result <- cnv_call_fun(run_fun, args)
  if (
    is.character(result) &&
      length(result) == 1L &&
      !identical(result, "Success")
  ) {
    log_message(
      "Numbat stopped before completing inference: {result}",
      message_type = "error"
    )
  }
  selected <- !identical(backend, "original")
  out <- cnv_extract_numbat(
    store_matrix = store_matrix,
    result = result,
    cells = colnames(counts),
    output_dir = args$out_dir,
    selected = selected
  )
  out$actual_backend <- if (workers > 1L) "accelerated" else "original"
  out$workers <- workers
  out$actual_reader <- if (selected) "selected" else "original"
  out
}

cnv_extract_copykat <- function(result) {
  cnv_matrix <- result$CNAmat %||% result$CNA %||% result$cnv_matrix
  if (is.null(cnv_matrix)) {
    log_message(
      "{.pkg copykat} did not return {.field CNAmat}",
      message_type = "error"
    )
  }
  cnv_matrix <- as.data.frame(cnv_matrix, check.names = FALSE)
  # The mm10 output includes seven annotation columns before the cells.
  mouse <- c(
    "abspos",
    "chromosome_name",
    "start_position",
    "end_position",
    "ensembl_gene_id",
    "mgi_symbol",
    "band"
  )
  if (all(mouse %in% names(cnv_matrix))) {
    cnv_matrix[c("band", "ensembl_gene_id")] <- NULL
    names(cnv_matrix)[match(mouse[c(2:4, 6)], names(cnv_matrix))] <- c(
      "chr",
      "start",
      "end",
      "gene"
    )
  }
  coord_cols <- intersect(
    c(
      "chrom",
      "chr",
      "chromosome",
      "Chromosome",
      "start",
      "end",
      "abspos",
      "chrompos",
      "cytoband",
      "gene",
      "genes"
    ),
    colnames(cnv_matrix)
  )
  bin_info <- cnv_bin_info_from_matrix(cnv_matrix, coord_cols = coord_cols)
  value <- cnv_matrix[, setdiff(colnames(cnv_matrix), coord_cols), drop = FALSE]

  pred <- result$prediction %||% result$pred
  cell_info <- NULL
  if (!is.null(pred)) {
    pred <- as.data.frame(pred, check.names = FALSE)
    cell_col <- cnv_first_col(pred, c("cell.names", "cell", "barcode", "Cell"))
    pred_col <- cnv_first_col(
      pred,
      c("copykat.pred", "prediction", "pred", "status")
    )
    if (!is.null(cell_col) && !is.null(pred_col)) {
      cell_info <- data.frame(
        cell = as.character(pred[[cell_col]]),
        prediction = as.character(pred[[pred_col]]),
        stringsAsFactors = FALSE
      )
      rownames(cell_info) <- cell_info$cell
    }
  }

  list(
    cnv_matrix = value,
    bin_info = bin_info,
    cell_info = cell_info,
    raw = list(
      class = class(result),
      names = names(result),
      prediction = pred
    )
  )
}

cnv_extract_generic_result <- function(result, method, cells) {
  if (inherits(result, "Seurat")) {
    return(cnv_extract_from_seurat_result(
      result,
      method = method,
      cells = cells
    ))
  }
  candidates <- cnv_find_matrix_candidates(result, cells = cells)
  mat <- candidates$matrix
  if (is.null(mat)) {
    log_message(
      "{.pkg {method}} did not return a detectable CNV matrix",
      message_type = "error"
    )
  }
  bin_info <- cnv_bin_info_from_matrix(mat)
  mat <- cnv_drop_coordinate_columns(mat)
  cell_info <- cnv_find_cell_info(result, cells = cells)
  list(
    cnv_matrix = mat,
    bin_info = bin_info,
    cell_info = cell_info,
    raw = cnv_light_raw(result)
  )
}

cnv_extract_numbat <- function(
  result,
  cells,
  output_dir = NULL,
  store_matrix = TRUE,
  selected = FALSE
) {
  # An in-memory posterior should not inherit fields from a previous run
  # in the same directory. modifyList() would merge data frames by column.
  merged <- if (isS4(result) || inherits(result, "R6")) {
    cnv_object_fields(result)
  } else if (is.list(result)) {
    result
  } else {
    list()
  }
  if (is.null(merged$joint_post) && is.null(merged$joint.post)) {
    loaded <- cnv_read_numbat_output(output_dir, selected = selected)
    merged <- c(merged, loaded[setdiff(names(loaded), names(merged))])
  }

  cell_info <- cnv_cell_info_from_numbat_clone_post(
    merged$clone_post %||% merged$clone.post,
    cells = cells
  )
  if (is.null(cell_info)) {
    # Joint posteriors have multiple rows per cell, not one metadata row.
    cell_info <- cnv_find_cell_info(
      merged[setdiff(names(merged), c("joint_post", "joint.post"))],
      cells = cells
    )
  }
  mat <- NULL
  bin_info <- NULL
  joint_post <- merged$joint_post %||% merged$joint.post
  if (!is.null(joint_post)) {
    from_post <- cnv_matrix_from_numbat_joint_post(
      joint_post,
      cells = cells,
      store_matrix = store_matrix,
      need_score = !"score" %in% names(cell_info)
    )
    mat <- from_post$matrix
    bin_info <- from_post$bin_info
    if (!is.null(from_post$score)) {
      if (is.null(cell_info)) {
        cell_info <- data.frame(cell = cells)
      } else {
        cell_info <- cell_info[match(cells, cell_info$cell), , drop = FALSE]
        cell_info$cell <- cells
      }
      cell_info$score <- from_post$score
    }
  }
  if (is.null(bin_info)) {
    mat <- cnv_find_matrix_candidates(merged, cells = cells)$matrix
    if (is.null(mat)) {
      log_message(
        "{.pkg numbat} did not return a detectable CNV matrix. Check {.arg output_dir} for joint_post_*.tsv files.",
        message_type = "error"
      )
    }
  }
  list(
    cnv_matrix = mat,
    bin_info = bin_info %||% cnv_bin_info_from_matrix(mat),
    cell_info = cell_info,
    raw = cnv_light_raw(merged)
  )
}

cnv_extract_fastcnv <- function(
  result,
  cells,
  reference.by = NULL,
  reference = NULL,
  store_matrix = TRUE
) {
  if (inherits(result, "Seurat")) {
    return(cnv_extract_from_seurat_result(
      result,
      method = "fastCNV",
      cells = cells,
      reference.by = reference.by,
      reference = reference
    ))
  }
  if (
    is.list(result) &&
      length(result) > 0L &&
      all(vapply(result, inherits, logical(1), what = "Seurat"))
  ) {
    parts <- lapply(
      result,
      cnv_extract_from_seurat_result,
      method = "fastCNV",
      cells = cells,
      reference.by = reference.by,
      reference = reference
    )
    return(cnv_combine_extracted_results(
      parts,
      store_matrix = store_matrix,
      cells = cells,
      method = "fastCNV"
    ))
  }
  cnv_extract_generic_result(result, method = "fastCNV", cells = cells)
}

cnv_extract_scevan <- function(
  result,
  cells,
  sample = "scop_cnv",
  output_dir = getwd()
) {
  candidates <- cnv_find_matrix_candidates(result, cells = cells)
  mat <- candidates$matrix
  bin_info <- NULL
  raw <- cnv_light_raw(result)

  if (is.null(mat)) {
    rdata <- cnv_read_scevan_output(
      output_dir = output_dir,
      sample = sample,
      cells = cells
    )
    mat <- rdata$matrix
    bin_info <- rdata$bin_info
    raw$scevan_files <- rdata$files
  }

  if (is.null(mat)) {
    log_message(
      "{.pkg SCEVAN} did not return a detectable CNV matrix. Check the backend output directory for a *_CNAmtx.RData file.",
      message_type = "error"
    )
  }

  bin_info <- bin_info %||% cnv_bin_info_from_matrix(mat)
  mat <- cnv_drop_coordinate_columns(mat)
  cell_info <- cnv_find_cell_info(result, cells = cells)
  list(
    cnv_matrix = mat,
    bin_info = bin_info,
    cell_info = cell_info,
    raw = raw
  )
}

cnv_extract_from_seurat_result <- function(
  result,
  method,
  cells,
  reference.by = NULL,
  reference = NULL
) {
  meta <- result@meta.data
  method_key <- gsub("[^A-Za-z0-9]+", "_", method)
  score_col <- cnv_first_col(
    meta,
    c(
      paste0("CNV_", method_key, "_score"),
      paste0("CNV_", method_key, "_scores"),
      paste0("CNV_", method_key, "_fraction"),
      paste0("CNV_", method_key, "_fractions"),
      paste0(method_key, "_score"),
      paste0(method_key, "_scores"),
      paste0(method_key, "_fraction"),
      paste0(method_key, "_fractions"),
      "cnv_fraction",
      "cnv_fractions",
      "CNV_fraction",
      "CNV_fractions",
      "cnv_score",
      "CNV_score"
    )
  )
  pred_col <- cnv_first_col(
    meta,
    c(
      paste0("CNV_", method_key, "_prediction"),
      paste0("CNV_", method_key, "_predictions"),
      paste0(method_key, "_prediction"),
      paste0(method_key, "_predictions"),
      "cnv_prediction",
      "CNV_prediction",
      "prediction",
      "pred",
      "malignant",
      "cell.assignment",
      "cell_assignment"
    )
  )
  cluster_col <- cnv_first_col(
    meta,
    c(
      paste0("CNV_", method_key, "_cluster"),
      paste0("CNV_", method_key, "_clusters"),
      paste0(method_key, "_cluster"),
      paste0(method_key, "_clusters"),
      "cnv_clusters",
      "cnv_cluster",
      "CNV_cluster",
      "subclone",
      "subclones",
      "Subclone",
      "Clone"
    )
  )
  # The returned object also carries columns from previous SCOP runs.
  if (identical(method, "fastCNV") && "cnv_fraction" %in% names(meta)) {
    score_col <- "cnv_fraction"
    pred_col <- NULL
    cluster_col <- cnv_first_col(meta, "cnv_clusters")
  }
  cell_info <- data.frame(cell = rownames(meta), stringsAsFactors = FALSE)
  if (!is.null(score_col)) {
    cell_info$score <- suppressWarnings(as.numeric(meta[[score_col]]))
  }
  if (!is.null(pred_col)) {
    cell_info$prediction <- as.character(meta[[pred_col]])
  }
  if (
    identical(method, "fastCNV") &&
      "score" %in% colnames(cell_info) &&
      (!"prediction" %in% colnames(cell_info) ||
        all(is.na(cell_info$prediction) | !nzchar(cell_info$prediction)))
  ) {
    cell_info$prediction <- cnv_fastcnv_prediction_from_score(
      score = cell_info$score,
      meta = meta,
      reference.by = reference.by,
      reference = reference
    )
  }
  if (!is.null(cluster_col)) {
    cell_info$cluster <- as.character(meta[[cluster_col]])
  }
  rownames(cell_info) <- cell_info$cell
  if (identical(method, "fastCNV")) {
    candidates <- cnv_find_seurat_assay_matrix(
      result,
      cells = cells,
      assay_names = "genomicScores"
    )
    if (is.null(candidates$matrix)) {
      log_message(
        "{.pkg fastCNV} did not return a detectable CNV matrix in the {.val genomicScores} assay",
        message_type = "error"
      )
    }
  } else {
    candidates <- cnv_find_matrix_candidates(result@tools, cells = cells)
    if (is.null(candidates$matrix)) {
      candidates <- cnv_find_seurat_assay_matrix(result, cells = cells)
    }
  }
  list(
    cnv_matrix = candidates$matrix,
    bin_info = if (!is.null(candidates$matrix)) {
      cnv_bin_info_from_matrix(candidates$matrix)
    } else {
      NULL
    },
    cell_info = cell_info,
    raw = list(
      class = class(result),
      meta_cols = colnames(meta),
      tool_names = names(result@tools)
    )
  )
}

cnv_combine_extracted_results <- function(
  parts,
  cells,
  method,
  store_matrix = TRUE
) {
  matrices <- lapply(parts, `[[`, "cnv_matrix")
  matrices <- matrices[!vapply(matrices, is.null, logical(1))]
  mat <- NULL
  bin_info <- NULL
  if (length(matrices) > 0L) {
    bins <- unique(unlist(lapply(matrices, rownames), use.names = FALSE))
    if (store_matrix) {
      mat <- matrix(
        NA_real_,
        nrow = length(bins),
        ncol = length(cells),
        dimnames = list(bins, cells)
      )
    }
    need_scores <- !store_matrix &&
      !any(vapply(
        parts,
        function(part) {
          "score" %in% names(part$cell_info)
        },
        logical(1)
      ))
    if (need_scores) {
      scores <- stats::setNames(rep(NA_real_, length(cells)), cells)
    }
    for (x in matrices) {
      # Each genomicScores assay contains only the cells of one sample.
      # Padding it to all cells would overwrite earlier samples with NAs.
      common <- intersect(colnames(x), cells)
      if (!length(common)) {
        log_message(
          "CNV matrix columns could not be aligned to cells",
          message_type = "error"
        )
      }
      if (length(common) != ncol(x)) {
        x <- x[, common, drop = FALSE]
      }
      if (store_matrix) {
        mat[rownames(x), common] <- as.matrix(x)
      } else if (need_scores) {
        scores[common] <- cnv_mean_abs(x)
      }
    }
    bin_info_parts <- lapply(parts, `[[`, "bin_info")
    bin_info_parts <- bin_info_parts[
      !vapply(bin_info_parts, is.null, logical(1))
    ]
    if (length(bin_info_parts) > 0L) {
      bin_info <- do.call(rbind, bin_info_parts)
      bin_info <- bin_info[!duplicated(bin_info$bin_id), , drop = FALSE]
      rownames(bin_info) <- bin_info$bin_id
      bin_info <- bin_info[
        intersect(bins, rownames(bin_info)),
        ,
        drop = FALSE
      ]
    }
  }
  cell_info <- do.call(rbind, lapply(parts, `[[`, "cell_info"))
  if (length(matrices) && need_scores) {
    cell_info$score <- scores[cell_info$cell]
  }
  if (!is.null(cell_info) && nrow(cell_info) > 0L) {
    cell_info <- cell_info[!duplicated(cell_info$cell), , drop = FALSE]
    rownames(cell_info) <- cell_info$cell
  }
  list(
    cnv_matrix = mat,
    bin_info = bin_info,
    cell_info = cell_info,
    raw = list(class = "list", method = method, n_results = length(parts))
  )
}

cnv_read_numbat_output <- function(output_dir = NULL, selected = FALSE) {
  if (is.null(output_dir) || !dir.exists(output_dir)) {
    return(list())
  }
  kinds <- c("joint_post", "clone_post", "segs_consensus")
  pattern <- "^(joint_post|clone_post|segs_consensus)_([0-9]+)[.]tsv([.]gz)?$"
  files <- list.files(output_dir, pattern = pattern, full.names = TRUE)
  if (!length(files)) {
    return(list())
  }
  labels <- basename(files)
  kind <- sub(pattern, "\\1", labels)
  iteration <- as.numeric(sub(pattern, "\\2", labels))
  written <- file.info(files)$mtime
  joint <- iteration[kind == "joint_post"]
  complete <- kind == "clone_post" & iteration %in% joint
  anchor <- if (any(complete)) {
    which(complete)
  } else if (length(joint)) {
    which(kind == "joint_post")
  } else {
    seq_along(files)
  }
  latest <- anchor[order(
    written[anchor],
    iteration[anchor],
    decreasing = TRUE
  )[[1L]]]
  indices <- which(iteration == iteration[[latest]])
  indices <- indices[order(
    match(kind[indices], kinds),
    -as.numeric(written[indices])
  )]
  indices <- indices[!duplicated(kind[indices])]
  chosen <- stats::setNames(files[indices], kind[indices])
  out <- lapply(chosen, cnv_read_table, selected = selected)
  out$files <- chosen
  out
}

# Resolve aliases before reading the much wider joint posterior table.
cnv_numbat_fields <- list(
  cell = c("cell", "barcode", "cell_id", "Cell"),
  seg = c("seg", "seg_label", "seg_cons", "component", "CNV"),
  state = c("cnv_state_post", "cnv_state", "state_post", "state", "cnv_states"),
  prob = c("p_cnv", "p_cnv_x", "p_cnv_y", "posterior", "prob", "p"),
  chr = c("CHROM", "chrom", "chr", "chromosome"),
  start = c("seg_start", "start", "Start"),
  end = c("seg_end", "end", "End")
)

cnv_read_table <- function(path, selected = FALSE) {
  classes <- NA_character_
  joint <- startsWith(basename(path), "joint_post_")
  if (joint || startsWith(basename(path), "clone_post_")) {
    header <- names(utils::read.delim(path, nrows = 1L, check.names = FALSE))
    ids <- intersect(header, c(cnv_numbat_fields$cell, cnv_numbat_fields$seg))
    # Do not turn numeric-looking barcodes like 001 into cell 1.
    classes <- rep(NA_character_, length(header))
    classes[header %in% ids] <- "character"
  }
  if (joint && selected) {
    fields <- lapply(cnv_numbat_fields, function(aliases) {
      cnv_first_name(header, aliases)
    })
    if (!is.null(fields$cell) && !is.null(fields$seg)) {
      keep <- header %in% unlist(fields, use.names = FALSE)
      # For small tables the optional reader's setup costs more than
      # parsing a few columns directly. Both paths project the same fields.
      if (
        !endsWith(path, ".gz") &&
          file.size(path) >= 1024^2 &&
          isTRUE(check_r("data.table", install = FALSE, verbose = FALSE)[[
            "data.table"
          ]])
      ) {
        fread <- get_namespace_fun("data.table", "fread")
        return(fread(
          file = path,
          sep = "\t",
          select = header[keep],
          colClasses = list(character = intersect(ids, header[keep])),
          na.strings = "NA",
          data.table = FALSE,
          showProgress = FALSE
        ))
      }
      classes[!keep] <- "NULL"
    }
  }
  utils::read.delim(
    path,
    colClasses = classes,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

cnv_object_fields <- function(x) {
  fields <- c(
    "joint_post",
    "exp_post",
    "allele_post",
    "clone_post",
    "segs_consensus",
    "gexp_roll_wide",
    "P"
  )
  out <- list()
  for (field in fields) {
    value <- tryCatch(x[[field]], error = function(e) NULL)
    if (!is.null(value)) {
      out[[field]] <- value
    }
  }
  out
}

cnv_matrix_from_numbat_joint_post <- function(
  joint_post,
  cells,
  store_matrix = TRUE,
  need_score = TRUE
) {
  df <- as.data.frame(joint_post, check.names = FALSE)
  cell_col <- cnv_first_col(df, cnv_numbat_fields$cell)
  seg_col <- cnv_first_col(df, cnv_numbat_fields$seg)
  state_col <- cnv_first_col(df, cnv_numbat_fields$state)
  if (is.null(cell_col) || is.null(seg_col)) {
    return(list(matrix = NULL, bin_info = NULL))
  }
  col_idx <- match(as.character(df[[cell_col]]), cells)
  if (anyNA(col_idx)) {
    keep <- !is.na(col_idx)
    df <- df[keep, , drop = FALSE]
    col_idx <- col_idx[keep]
  }
  if (!length(col_idx)) {
    return(list(matrix = NULL, bin_info = NULL))
  }
  seg_ids <- as.character(df[[seg_col]])
  segs <- unique(seg_ids)
  row_idx <- match(seg_ids, segs)
  bin_info <- cnv_numbat_bin_info(df, row_idx, segs)
  if (!store_matrix && !need_score) {
    return(list(matrix = NULL, bin_info = bin_info))
  }
  score <- if (!is.null(state_col)) {
    states <- unique(df[[state_col]])
    cnv_state_to_numeric(states)[match(df[[state_col]], states)]
  } else {
    rep(NA_real_, nrow(df))
  }
  prob_col <- cnv_first_col(df, cnv_numbat_fields$prob)
  if (!is.null(prob_col)) {
    prob <- suppressWarnings(as.numeric(df[[prob_col]]))
    if (any(!is.finite(prob))) {
      prob[!is.finite(prob)] <- 1
    }
    score <- score * prob
  }
  if (all(!is.finite(score))) {
    score <- rep(0, nrow(df))
  }
  # Numeric column-major offsets avoid constructing a string for every pair.
  index <- row_idx + (col_idx - 1) * length(segs)
  if (anyDuplicated(index)) {
    repeated <- duplicated(index) | duplicated(index, fromLast = TRUE)
    groups <- split(which(repeated), index[repeated])
    for (rows in groups) {
      score[rows[1L]] <- mean(score[rows], na.rm = TRUE)
    }
    keep <- !duplicated(index)
    index <- index[keep]
    col_idx <- col_idx[keep]
    score <- score[keep]
  }
  if (!store_matrix) {
    idx <- order(index)
    grouped <- split(abs(score[idx]), col_idx[idx])
    means <- rep(NA_real_, length(cells))
    means[as.integer(names(grouped))] <- vapply(
      grouped,
      function(x) colMeans(matrix(x, ncol = 1L), na.rm = TRUE)[[1L]],
      numeric(1)
    )
    return(list(matrix = NULL, bin_info = bin_info, score = means))
  }
  mat <- matrix(
    NA_real_,
    nrow = length(segs),
    ncol = length(cells),
    dimnames = list(segs, cells)
  )
  mat[index] <- score
  list(matrix = mat, bin_info = bin_info)
}

cnv_state_to_numeric <- function(x) {
  state <- tolower(as.character(x))
  out <- rep(0, length(state))
  out[grepl("del|loss|bdel", state)] <- -1
  out[grepl("amp|gain|bamp", state)] <- 1
  out[grepl("loh|neu|normal|diploid", state)] <- 0
  out[is.na(state) | !nzchar(state)] <- NA_real_
  out
}

cnv_numbat_bin_info <- function(df, row_idx, segs) {
  chr_col <- cnv_first_col(df, cnv_numbat_fields$chr)
  start_col <- cnv_first_col(df, cnv_numbat_fields$start)
  end_col <- cnv_first_col(df, cnv_numbat_fields$end)
  # row_idx is in first-appearance order, the same order as the score matrix.
  first <- !duplicated(row_idx)
  bounds <- function(column, fun) {
    if (is.null(column)) {
      return(rep(NA_real_, length(segs)))
    }
    values <- df[[column]]
    if (is.factor(values)) {
      values <- as.character(values)
    }
    values <- suppressWarnings(as.numeric(values))
    out <- values[first]
    if (!identical(values, out[row_idx])) {
      out <- suppressWarnings(vapply(
        split(values, row_idx),
        fun,
        numeric(1),
        na.rm = TRUE,
        USE.NAMES = FALSE
      ))
    }
    out[!is.finite(out)] <- NA_real_
    out
  }
  data.frame(
    bin_id = segs,
    chr = if (is.null(chr_col)) {
      NA_character_
    } else {
      as.character(df[[chr_col]][first])
    },
    start = bounds(start_col, min),
    end = bounds(end_col, max),
    gene = segs,
    stringsAsFactors = FALSE,
    row.names = segs
  )
}

cnv_cell_info_from_numbat_clone_post <- function(clone_post, cells) {
  if (is.null(clone_post)) {
    return(NULL)
  }
  df <- as.data.frame(clone_post, check.names = FALSE)
  cell_col <- cnv_first_col(df, c("cell", "barcode", "cell_id", "Cell"))
  if (is.null(cell_col) || !any(as.character(df[[cell_col]]) %in% cells)) {
    return(NULL)
  }
  score_col <- cnv_first_col(
    df,
    c("p_cnv", "p_cnv_x", "p_cnv_y", "prob", "posterior")
  )
  pred_col <- cnv_first_col(
    df,
    c("compartment_opt", "compartment", "prediction", "classification")
  )
  cluster_col <- cnv_first_col(
    df,
    c("clone_opt", "clone", "GT_opt", "cluster", "subclone")
  )
  out <- data.frame(
    cell = as.character(df[[cell_col]]),
    stringsAsFactors = FALSE
  )
  if (!is.null(score_col)) {
    out$score <- suppressWarnings(as.numeric(df[[score_col]]))
  }
  if (!is.null(pred_col)) {
    out$prediction <- as.character(df[[pred_col]])
  }
  if (!is.null(cluster_col)) {
    out$cluster <- as.character(df[[cluster_col]])
  }
  rownames(out) <- out$cell
  out
}

cnv_standardize_result <- function(
  result,
  method,
  cells,
  features,
  reference_cells = NULL,
  store_matrix = TRUE,
  parameters = list()
) {
  mat <- result$cnv_matrix
  if (is.null(mat) && !isTRUE(store_matrix) && !is.null(result$bin_info)) {
    bins <- result$bin_info$bin_id
  } else {
    mat <- cnv_orient_matrix(mat, cells = cells, align = isTRUE(store_matrix))
    bins <- rownames(mat)
  }
  cell_info <- cnv_standardize_cell_info(
    result$cell_info,
    mat = mat,
    cells = cells,
    method = method,
    reference_cells = reference_cells
  )
  bin_info <- cnv_standardize_bin_info(result$bin_info, bins)
  list(
    method = method,
    cnv_matrix = if (isTRUE(store_matrix)) mat else NULL,
    matrix_dim = c(length(bins), length(cells)),
    bin_info = bin_info,
    cell_info = cell_info,
    reference_cells = reference_cells,
    parameters = parameters,
    raw = result$raw %||% list()
  )
}

cnv_add_metadata <- function(srt, bundle, method, prefix, tool_name) {
  cell_info <- bundle$cell_info
  rownames(cell_info) <- cell_info$cell
  cell_info <- cell_info[colnames(srt), , drop = FALSE]
  score <- cell_info$score
  prediction <- cell_info$prediction
  cluster <- cell_info$cluster
  meta <- data.frame(row.names = colnames(srt))
  meta[[paste0(prefix, "_score")]] <- score
  meta[[paste0(prefix, "_prediction")]] <- prediction
  meta[[paste0(prefix, "_cluster")]] <- cluster
  method_prefix <- paste0(prefix, "_", method)
  meta[[paste0(method_prefix, "_score")]] <- score
  meta[[paste0(method_prefix, "_prediction")]] <- prediction
  meta[[paste0(method_prefix, "_cluster")]] <- cluster
  Seurat::AddMetaData(srt, metadata = meta)
}

cnv_match_method <- function(method) {
  if (is.null(method) || length(method) == 0L) {
    method <- "copykat"
  }
  method <- method[[1L]]
  validate_scalar_string(method, "method", require_character = FALSE)
  method_map <- c(
    copykat = "copykat",
    fastcnv = "fastCNV",
    scevan = "scevan",
    infercnv = "infercnv",
    numbat = "numbat"
  )
  method_key <- tolower(method)
  if (!method_key %in% names(method_map)) {
    log_message(
      "{.arg method} must be one of {.val copykat}, {.val fastCNV}, {.val scevan}, {.val infercnv}, or {.val numbat}",
      message_type = "error"
    )
  }
  unname(method_map[[method_key]])
}


cnv_validate_metadata <- function(srt, column, arg) {
  if (!is.null(column) && !column %in% colnames(srt@meta.data)) {
    log_message(
      "{.arg {arg}} {.val {column}} is not present in {.arg srt@meta.data}",
      message_type = "error"
    )
  }
  invisible(TRUE)
}

cnv_get_counts <- function(srt, assay, layer, view_only = FALSE) {
  mat <- tryCatch(
    GetAssayData5(srt, assay = assay, layer = layer),
    error = function(e) e
  )
  if (inherits(mat, "error")) {
    log_message(
      "Unable to read {.arg layer} {.val {layer}} from assay {.val {assay}}: {.val {conditionMessage(mat)}}",
      message_type = "error"
    )
  }
  if (is.null(rownames(mat)) || is.null(colnames(mat))) {
    log_message(
      "CNV input matrix must contain feature and cell names",
      message_type = "error"
    )
  }
  if (view_only && is_disk_matrix(mat)) {
    return(mat)
  }
  disk_backend_notice(mat, "CNV")
  mat <- disk_ensure_dgc(mat)
  if (!length(mat@x) || (isTRUE(min(mat@x) > 0) && is.finite(max(mat@x)))) {
    return(mat)
  }
  mat@x[!is.finite(mat@x) | mat@x < 0] <- 0
  Matrix::drop0(mat)
}

cnv_reference_cells <- function(srt, method, reference.by, reference) {
  if (
    method %in%
      c("infercnv", "fastCNV") &&
      (is.null(reference.by) || is.null(reference))
  ) {
    log_message(
      "{.arg reference.by} and {.arg reference} are required for {.arg method = {method}}",
      message_type = "error"
    )
  }
  if (is.null(reference.by) || is.null(reference)) {
    return(NULL)
  }
  ref_values <- as.character(srt@meta.data[[reference.by]])
  # Native fastCNV indexes all cells by positions in FetchData(), which
  # drops rows with missing annotations and can shift reference identities.
  if (method == "fastCNV" && (anyNA(ref_values) || anyNA(reference))) {
    log_message(
      "fastCNV needs non-missing labels in {.arg reference.by} and {.arg reference}. Label unannotated cells before running CNV.",
      message_type = "error"
    )
  }
  cells <- colnames(srt)[ref_values %in% as.character(reference)]
  if (length(cells) == 0L) {
    log_message(
      "No reference cells matched {.arg reference.by} and {.arg reference}",
      message_type = "error"
    )
  }
  attr(reference, "cells") <- cells
  cells
}

cnv_validate_inputs <- function(
  method,
  allele_counts = NULL,
  reference_counts = NULL,
  gene_order = NULL
) {
  if (identical(method, "numbat")) {
    if (is.null(allele_counts)) {
      log_message(
        "{.arg allele_counts} is required for {.arg method = 'numbat'}",
        message_type = "error"
      )
    }
    if (is.null(reference_counts)) {
      log_message(
        "{.arg reference_counts} is required for {.arg method = 'numbat'}",
        message_type = "error"
      )
    }
  }
  invisible(TRUE)
}

cnv_fastcnv_sample_input <- function(srt, sample.by = NULL) {
  if (is.null(sample.by)) {
    return(list(seuratObj = srt, sampleName = "scop_cnv"))
  }
  samples <- as.character(srt@meta.data[[sample.by]])
  if (anyNA(samples) || any(!nzchar(trimws(samples)))) {
    log_message(
      "{.arg sample.by} must have a nonempty sample ID for every cell",
      message_type = "error"
    )
  }
  sample_levels <- unique(samples)
  if (length(sample_levels) == 1L) {
    return(list(seuratObj = srt, sampleName = sample_levels))
  }
  split_obj <- Seurat::SplitObject(srt, split.by = sample.by)
  split_obj <- split_obj[names(split_obj) %in% sample_levels]
  list(
    seuratObj = split_obj,
    sampleName = names(split_obj)
  )
}

cnv_fastcnv_prediction_from_score <- function(
  score,
  meta,
  reference.by = NULL,
  reference = NULL
) {
  reference_cells <- NULL
  if (
    !is.null(reference.by) &&
      reference.by %in% colnames(meta) &&
      !is.null(reference)
  ) {
    reference_cells <- rownames(meta)[
      as.character(meta[[reference.by]]) %in% as.character(reference)
    ]
  }
  cnv_prediction_from_score(
    score = score,
    cells = rownames(meta),
    reference_cells = reference_cells
  )
}


cnv_resolve_gene_order <- function(
  gene_order,
  srt,
  assay,
  method,
  required = FALSE
) {
  if (!is.null(gene_order)) {
    if (is.character(gene_order) && length(gene_order) == 1L) {
      path <- normalizePath(
        path.expand(gene_order),
        mustWork = TRUE,
        winslash = "/"
      )
      gene_order <- if (grepl("\\.csv$", path, ignore.case = TRUE)) {
        utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
      } else {
        utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
      }
    }
    return(cnv_normalize_gene_order(gene_order, required = TRUE))
  }

  feature_meta <- tryCatch(
    GetFeaturesData(srt, assay = assay),
    error = function(e) NULL
  )
  if (!is.null(feature_meta) && ncol(feature_meta) > 0L) {
    feature_meta <- as.data.frame(feature_meta, check.names = FALSE)
    feature_meta$feature <- rownames(feature_meta)
    out <- tryCatch(
      cnv_normalize_gene_order(feature_meta, required = FALSE),
      error = function(e) NULL
    )
    if (!is.null(out) && nrow(out) > 0L) {
      return(out)
    }
  }

  if (isTRUE(required)) {
    log_message(
      paste(
        "{.arg gene_order} is required for {.arg method = {method}}.",
        "Provide a table/path with gene, chromosome, start, and end columns,",
        "or add those columns to assay feature metadata."
      ),
      message_type = "error"
    )
  }
  NULL
}

cnv_normalize_gene_order <- function(gene_order, required = TRUE) {
  if (!is.data.frame(gene_order)) {
    log_message(
      "{.arg gene_order} must be a data frame or readable file path",
      message_type = "error"
    )
  }
  nm <- colnames(gene_order)
  gene_col <- cnv_first_name(
    nm,
    c(
      "gene",
      "Gene",
      "symbol",
      "features",
      "feature",
      "gene_name",
      "GeneSymbol"
    )
  )
  chr_col <- cnv_first_name(
    nm,
    c("chr", "chrom", "chromosome", "Chromosome", "seqnames")
  )
  start_col <- cnv_first_name(nm, c("start", "Start", "txStart", "begin"))
  end_col <- cnv_first_name(nm, c("end", "End", "txEnd", "stop"))
  if (
    any(vapply(
      list(gene_col, chr_col, start_col, end_col),
      is.null,
      logical(1)
    ))
  ) {
    if (isTRUE(required)) {
      log_message(
        "{.arg gene_order} must contain gene, chromosome, start, and end columns",
        message_type = "error"
      )
    }
    return(NULL)
  }
  out <- data.frame(
    gene = as.character(gene_order[[gene_col]]),
    chr = as.character(gene_order[[chr_col]]),
    start = suppressWarnings(as.numeric(as.character(gene_order[[start_col]]))),
    end = suppressWarnings(as.numeric(as.character(gene_order[[end_col]]))),
    stringsAsFactors = FALSE
  )
  keep <- !is.na(out$gene) &
    nzchar(trimws(out$gene)) &
    !is.na(out$chr) &
    nzchar(trimws(out$chr)) &
    is.finite(out$start) &
    is.finite(out$end) &
    out$start <= out$end
  out <- out[keep, , drop = FALSE]
  rownames(out) <- NULL
  if (nrow(out) == 0L && isTRUE(required)) {
    log_message(
      "{.arg gene_order} contains no valid rows after parsing",
      message_type = "error"
    )
  }
  out
}

cnv_orient_matrix <- function(mat, cells, align = TRUE) {
  if (is.null(mat)) {
    return(matrix(NA_real_, 0L, length(cells), dimnames = list(NULL, cells)))
  }
  if (align) {
    mat <- as.matrix(mat)
    if (!is.double(mat)) {
      storage.mode(mat) <- "double"
    }
  }
  if (sum(rownames(mat) %in% cells) > sum(colnames(mat) %in% cells)) {
    mat <- if (inherits(mat, "Matrix")) Matrix::t(mat) else t(mat)
  }
  if (is.null(rownames(mat))) {
    rownames(mat) <- paste0("bin_", seq_len(nrow(mat)))
  }
  if (is.null(colnames(mat)) && ncol(mat) == length(cells)) {
    colnames(mat) <- cells
  }
  if (!any(colnames(mat) %in% cells) || anyDuplicated(colnames(mat))) {
    log_message(
      "CNV matrix columns could not be aligned to unique cell IDs",
      message_type = "error"
    )
  }
  if (!align) {
    return(mat)
  }
  # Reuse a plain matrix only when it already has the exact output attributes.
  if (
    identical(
      attributes(mat),
      list(
        dim = dim(mat),
        dimnames = list(rownames(mat), cells)
      )
    )
  ) {
    return(mat)
  }
  index <- match(cells, colnames(mat))
  out <- mat[, index, drop = FALSE]
  dimnames(out) <- list(rownames(mat), cells)
  out
}

# Bound temporary dense values, including implicit zeros in the denominator.
cnv_mean_abs <- function(mat) {
  if (!nrow(mat) || !ncol(mat)) {
    return(rep(NA_real_, ncol(mat)))
  }
  if (inherits(mat, "dgCMatrix")) {
    return(cnv_abs_scores_cpp(mat@x, nrow(mat), ncol(mat), mat@p))
  }
  if (is.matrix(mat) && is.double(mat)) {
    return(cnv_abs_scores_cpp(mat, nrow(mat), ncol(mat)))
  }
  width <- max(1L, 1048576L %/% nrow(mat))
  scores <- numeric(ncol(mat))
  for (start in seq.int(1L, ncol(mat), by = width)) {
    cols <- seq.int(start, min(start + width - 1L, ncol(mat)))
    block <- as.matrix(mat[, cols, drop = FALSE])
    if (!is.numeric(block)) {
      storage.mode(block) <- "double"
    }
    scores[cols] <- colMeans(abs(block), na.rm = TRUE)
  }
  scores
}

cnv_standardize_cell_info <- function(
  cell_info,
  mat,
  cells,
  method = NULL,
  reference_cells = NULL
) {
  if (is.null(cell_info)) {
    cell_info <- data.frame(cell = cells, stringsAsFactors = FALSE)
  } else {
    cell_info <- as.data.frame(cell_info, check.names = FALSE)
    if (!"cell" %in% colnames(cell_info)) {
      cell_info$cell <- rownames(cell_info) %||% cells[seq_len(nrow(cell_info))]
    }
    cell_info$cell <- as.character(cell_info$cell)
  }
  rownames(cell_info) <- cell_info$cell
  out <- data.frame(cell = cells, stringsAsFactors = FALSE)
  rownames(out) <- out$cell
  common <- intersect(cells, rownames(cell_info))
  if (length(common) > 0L) {
    for (nm in setdiff(colnames(cell_info), "cell")) {
      out[common, nm] <- cell_info[common, nm]
    }
  }
  if (!"score" %in% colnames(out)) {
    out$score <- cnv_mean_abs(mat)[match(cells, colnames(mat))]
  }
  out$score <- suppressWarnings(as.numeric(out$score))
  out$score[!is.finite(out$score)] <- NA_real_
  if (!"prediction" %in% colnames(out)) {
    out$prediction <- NA_character_
  }
  if (!"cluster" %in% colnames(out)) {
    out$cluster <- NA_character_
  }
  out$prediction <- as.character(out$prediction)
  missing_prediction <- is.na(out$prediction) | !nzchar(out$prediction)
  if (all(missing_prediction) && any(is.finite(out$score))) {
    out$prediction <- cnv_prediction_from_score(
      score = out$score,
      cells = out$cell,
      reference_cells = reference_cells
    )
  }
  out$cluster <- as.character(out$cluster)
  out[, c("cell", "score", "prediction", "cluster"), drop = FALSE]
}

cnv_prediction_from_score <- function(
  score,
  cells = NULL,
  reference_cells = NULL
) {
  score <- suppressWarnings(as.numeric(score))
  out <- rep(NA_character_, length(score))
  finite <- is.finite(score)
  if (!any(finite)) {
    return(out)
  }

  reference_idx <- rep(FALSE, length(score))
  if (
    !is.null(cells) && !is.null(reference_cells) && length(reference_cells) > 0L
  ) {
    reference_idx <- as.character(cells) %in% as.character(reference_cells)
  }

  cutoff <- 0
  reference_score <- score[reference_idx & finite]
  if (length(reference_score) > 0L) {
    cutoff <- stats::quantile(
      reference_score,
      probs = 0.99,
      na.rm = TRUE,
      names = FALSE
    )
    if (!is.finite(cutoff)) {
      cutoff <- 0
    }
    cutoff <- max(cutoff, 0)
  }

  out[finite] <- ifelse(score[finite] > cutoff, "aneuploid", "diploid")
  out[reference_idx & finite] <- "diploid"
  out
}

cnv_standardize_bin_info <- function(bin_info, bins) {
  if (is.null(bin_info)) {
    bin_info <- data.frame(bin_id = bins, stringsAsFactors = FALSE)
  } else {
    bin_info <- as.data.frame(bin_info, check.names = FALSE)
  }
  if (!"bin_id" %in% colnames(bin_info)) {
    bin_info$bin_id <- bins[seq_len(nrow(bin_info))] %||%
      paste0("bin_", seq_len(nrow(bin_info)))
  }
  for (nm in c("chr", "start", "end", "gene")) {
    if (!nm %in% colnames(bin_info)) {
      bin_info[[nm]] <- if (nm %in% c("start", "end")) {
        NA_real_
      } else {
        NA_character_
      }
    }
  }
  if (nrow(bin_info) != length(bins)) {
    bin_info <- data.frame(
      bin_id = bins,
      chr = NA_character_,
      start = NA_real_,
      end = NA_real_,
      gene = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  rownames(bin_info) <- bins
  bin_info[, c("bin_id", "chr", "start", "end", "gene"), drop = FALSE]
}

cnv_coordinate_columns <- function(mat) {
  intersect(
    c(
      "bin_id",
      "chrom",
      "chr",
      "chromosome",
      "Chromosome",
      "start",
      "Start",
      "end",
      "End",
      "abspos",
      "chrompos",
      "cytoband",
      "gene",
      "genes"
    ),
    colnames(mat)
  )
}

cnv_bin_info_from_matrix <- function(mat, coord_cols = NULL) {
  coord_cols <- coord_cols %||% cnv_coordinate_columns(mat)
  bin_id <- rownames(mat) %||% as.character(seq_len(nrow(mat)))
  if (!length(coord_cols) && !anyNA(bin_id) && !anyDuplicated(bin_id)) {
    return(data.frame(
      bin_id = bin_id,
      chr = NA_character_,
      start = NA_real_,
      end = NA_real_,
      gene = bin_id,
      stringsAsFactors = FALSE
    ))
  }
  df <- as.data.frame(mat, check.names = FALSE)
  bin_id <- rownames(df)
  chr_col <- cnv_first_col(df, c("chr", "chrom", "chromosome", "Chromosome"))
  start_col <- cnv_first_col(df, c("start", "Start", "chrompos", "abspos"))
  end_col <- cnv_first_col(df, c("end", "End"))
  gene_col <- cnv_first_col(df, c("gene", "genes", "Gene"))
  data.frame(
    bin_id = bin_id,
    chr = if (!is.null(chr_col)) as.character(df[[chr_col]]) else NA_character_,
    start = if (!is.null(start_col)) {
      suppressWarnings(as.numeric(df[[start_col]]))
    } else {
      NA_real_
    },
    end = if (!is.null(end_col)) {
      suppressWarnings(as.numeric(df[[end_col]]))
    } else {
      NA_real_
    },
    gene = if (!is.null(gene_col)) as.character(df[[gene_col]]) else bin_id,
    stringsAsFactors = FALSE
  )
}

cnv_drop_coordinate_columns <- function(mat) {
  coord_cols <- cnv_coordinate_columns(mat)
  if (
    !length(coord_cols) &&
      !anyNA(rownames(mat)) &&
      !anyDuplicated(rownames(mat)) &&
      !is.null(colnames(mat)) &&
      all(nzchar(colnames(mat))) &&
      !anyDuplicated(colnames(mat))
  ) {
    return(mat)
  }
  df <- as.data.frame(mat, check.names = FALSE)
  df[, setdiff(colnames(df), coord_cols), drop = FALSE]
}

cnv_find_matrix_candidates <- function(x, cells) {
  if (is.data.frame(x)) {
    cell_info <- cnv_parse_cell_info_df(x, cells = cells)
    if (
      !is.null(cell_info) &&
        ncol(cell_info) > 1L &&
        !any(colnames(x) %in% cells)
    ) {
      return(list(matrix = NULL))
    }
  }
  if (inherits(x, c("matrix", "data.frame", "Matrix"))) {
    if (cnv_matrix_has_cells(x, cells)) {
      return(list(matrix = x))
    }
  }
  if (isS4(x) && !inherits(x, "Seurat")) {
    preferred_slots <- intersect(
      c(
        "expr.data",
        "count.data",
        "cnv_matrix",
        "CNAmat",
        "CNA",
        "CNA_profile"
      ),
      methods::slotNames(x)
    )
    for (nm in preferred_slots) {
      candidate <- methods::slot(x, nm)
      if (
        inherits(candidate, c("matrix", "data.frame", "Matrix")) &&
          cnv_matrix_has_cells(candidate, cells)
      ) {
        return(list(matrix = candidate))
      }
    }
  }
  if (!is.list(x)) {
    return(list(matrix = NULL))
  }
  preferred <- c(
    "cnv_matrix",
    "CNAmat",
    "CNA",
    "CNA_profile",
    "cnv",
    "cnv_mat",
    "CNV",
    "expr.data",
    "cnv_profile",
    "cna_mat"
  )
  for (nm in intersect(preferred, names(x))) {
    candidate <- x[[nm]]
    if (
      inherits(candidate, c("matrix", "data.frame", "Matrix")) &&
        cnv_matrix_has_cells(candidate, cells)
    ) {
      return(list(matrix = candidate))
    }
  }
  for (nm in names(x)) {
    candidate <- x[[nm]]
    if (
      inherits(candidate, c("matrix", "data.frame", "Matrix")) &&
        cnv_matrix_has_cells(candidate, cells)
    ) {
      return(list(matrix = candidate))
    }
  }
  for (nm in names(x)) {
    if (is.list(x[[nm]])) {
      found <- cnv_find_matrix_candidates(x[[nm]], cells = cells)
      if (!is.null(found$matrix)) {
        return(found)
      }
    }
  }
  list(matrix = NULL)
}

cnv_matrix_has_cells <- function(mat, cells) {
  rn <- rownames(mat) %||% character(0)
  cn <- colnames(mat) %||% character(0)
  sum(rn %in% cells) > 0L ||
    sum(cn %in% cells) > 0L ||
    (is.null(colnames(mat)) && ncol(mat) == length(cells))
}

cnv_find_cell_info <- function(x, cells) {
  if (is.null(x)) {
    return(NULL)
  }
  if (is.data.frame(x)) {
    return(cnv_parse_cell_info_df(x, cells))
  }
  if (!is.list(x)) {
    return(NULL)
  }
  preferred <- c(
    "cell_info",
    "prediction",
    "predictions",
    "classification",
    "classifications",
    "cell_annotation"
  )
  for (nm in intersect(preferred, names(x))) {
    info <- cnv_find_cell_info(x[[nm]], cells = cells)
    if (!is.null(info)) {
      return(info)
    }
  }
  for (nm in names(x)) {
    info <- cnv_find_cell_info(x[[nm]], cells = cells)
    if (!is.null(info)) {
      return(info)
    }
  }
  NULL
}

cnv_parse_cell_info_df <- function(df, cells) {
  df <- as.data.frame(df, check.names = FALSE)
  cell_col <- cnv_first_col(
    df,
    c("cell", "cells", "cell.names", "barcode", "Cell", "cell_id")
  )
  if (
    is.null(cell_col) && !is.null(rownames(df)) && any(rownames(df) %in% cells)
  ) {
    df$cell <- rownames(df)
    cell_col <- "cell"
  }
  if (is.null(cell_col) || !any(as.character(df[[cell_col]]) %in% cells)) {
    return(NULL)
  }
  out <- data.frame(
    cell = as.character(df[[cell_col]]),
    stringsAsFactors = FALSE
  )
  score_col <- cnv_first_col(
    df,
    c("score", "cnv_score", "CNV_score", "cnv_fraction", "CNV_fraction")
  )
  pred_col <- cnv_first_col(
    df,
    c(
      "prediction",
      "pred",
      "copykat.pred",
      "classification",
      "class",
      "malignant",
      "status",
      "cell.assignment",
      "cell_assignment"
    )
  )
  cluster_col <- cnv_first_col(
    df,
    c(
      "cluster",
      "cnv_cluster",
      "CNV_cluster",
      "cnv_clusters",
      "subclone",
      "subclones",
      "Subclone",
      "Clone"
    )
  )
  if (!is.null(score_col)) {
    out$score <- suppressWarnings(as.numeric(df[[score_col]]))
  }
  if (!is.null(pred_col)) {
    out$prediction <- as.character(df[[pred_col]])
  }
  if (!is.null(cluster_col)) {
    out$cluster <- as.character(df[[cluster_col]])
  }
  rownames(out) <- out$cell
  out
}

cnv_light_raw <- function(x) {
  if (inherits(x, "Seurat")) {
    return(list(
      class = class(x),
      meta_cols = colnames(x@meta.data),
      tool_names = names(x@tools)
    ))
  }
  if (isS4(x)) {
    return(list(class = class(x), slots = methods::slotNames(x)))
  }
  if (is.list(x)) {
    return(list(class = class(x), names = names(x)))
  }
  list(class = class(x))
}

cnv_first_col <- function(df, candidates) {
  cnv_first_name(colnames(df), candidates)
}

cnv_first_name <- function(names, candidates) {
  hit <- candidates[candidates %in% names]
  if (length(hit) == 0L) {
    return(NULL)
  }
  hit[[1L]]
}

cnv_call_args <- function(fun, args) {
  formal_names <- names(formals(fun))
  if (is.null(formal_names)) {
    return(args)
  }
  allowed <- setdiff(formal_names, "...")
  args[names(args) %in% allowed]
}

cnv_call_fun <- function(fun, args) {
  do.call(fun, cnv_call_args(fun, args))
}

cnv_find_seurat_assay_matrix <- function(
  result,
  cells,
  assay_names = c(
    "genomicScores",
    "rawGenomicScores",
    "CNV",
    "CNA",
    "cnv",
    "cna"
  )
) {
  for (assay in intersect(assay_names, names(result@assays))) {
    for (layer in c("data", "counts", "scale.data")) {
      mat <- tryCatch(
        GetAssayData5(result, assay = assay, layer = layer),
        error = function(e) NULL
      )
      if (!is.null(mat) && cnv_matrix_has_cells(mat, cells)) {
        return(list(matrix = mat))
      }
    }
  }
  list(matrix = NULL)
}

cnv_read_scevan_output <- function(output_dir, sample, cells) {
  # Never substitute another sample or a subclone file from a reused directory.
  dirs <- c(file.path(output_dir, "output"), output_dir)
  paths <- file.path(dirs, paste0(sample, "_CNAmtx.RData"))
  found <- paths[file.exists(paths)]
  if (!length(found)) {
    return(list(matrix = NULL, bin_info = NULL, files = character()))
  }
  matrix_file <- found[[1L]]
  mat <- cnv_load_rdata_matrix(matrix_file, cells = cells)
  annot_file <- file.path(
    dirname(matrix_file),
    paste0(sample, "_count_mtx_annot.RData")
  )
  bin_info <- NULL
  files <- matrix_file
  if (file.exists(annot_file)) {
    annot <- cnv_load_rdata_data_frame(annot_file)
    bin_info <- cnv_scevan_bin_info(annot, mat = mat)
    files <- c(files, annot_file)
  }
  list(matrix = mat, bin_info = bin_info, files = files)
}

cnv_load_rdata_matrix <- function(path, cells) {
  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  objects <- mget(ls(env), envir = env)
  preferred <- intersect(
    c("CNA_mtx_relat", "CNA_mtx", "CNAmtx", "cnv_matrix"),
    names(objects)
  )
  for (nm in c(preferred, setdiff(names(objects), preferred))) {
    x <- objects[[nm]]
    # SCEVAN stores cells in columns. Gene symbols such as C2 and C3
    # can also be cell IDs and must not qualify a different sample.
    if (!inherits(x, c("matrix", "data.frame", "Matrix"))) {
      next
    }
    ids <- colnames(x)
    if ((is.null(ids) && ncol(x) == length(cells)) || any(ids %in% cells)) {
      return(x)
    }
  }
  NULL
}

cnv_load_rdata_data_frame <- function(path) {
  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  objects <- mget(ls(env), envir = env)
  for (x in objects) {
    if (is.data.frame(x)) {
      return(x)
    }
  }
  NULL
}

cnv_scevan_bin_info <- function(annot, mat) {
  if (is.null(annot) || is.null(mat)) {
    return(NULL)
  }
  annot <- as.data.frame(annot, check.names = FALSE)
  chr_col <- cnv_first_col(
    annot,
    c("seqnames", "chr", "chrom", "chromosome", "Chromosome")
  )
  start_col <- cnv_first_col(annot, c("start", "Start", "txStart", "begin"))
  end_col <- cnv_first_col(annot, c("end", "End", "txEnd", "stop"))
  gene_col <- cnv_first_col(
    annot,
    c("gene", "genes", "Gene", "symbol", "gene_name")
  )
  ids <- rownames(mat)
  if (!is.null(ids)) {
    # The native matrix uses symbols, but annotation row names can be Ensembl IDs.
    keys <- list(
      if (!is.null(gene_col)) annot[[gene_col]],
      annot[["gene_id"]],
      rownames(annot)
    )
    aligned <- FALSE
    for (key in keys) {
      if (is.null(key) || anyDuplicated(key)) {
        next
      }
      index <- match(ids, key)
      if (!anyNA(index)) {
        annot <- annot[index, , drop = FALSE]
        aligned <- TRUE
        break
      }
    }
    if (!aligned) {
      log_message(
        "SCEVAN annotation IDs do not match the CNV matrix",
        message_type = "error"
      )
    }
  } else if (nrow(annot) != nrow(mat)) {
    log_message(
      "SCEVAN annotation and matrix sizes differ",
      message_type = "error"
    )
  }
  data.frame(
    bin_id = rownames(mat) %||% paste0("bin_", seq_len(nrow(mat))),
    chr = if (!is.null(chr_col)) {
      as.character(annot[[chr_col]])
    } else {
      NA_character_
    },
    start = if (!is.null(start_col)) {
      suppressWarnings(as.numeric(annot[[start_col]]))
    } else {
      NA_real_
    },
    end = if (!is.null(end_col)) {
      suppressWarnings(as.numeric(annot[[end_col]]))
    } else {
      NA_real_
    },
    gene = if (!is.null(gene_col)) {
      as.character(annot[[gene_col]])
    } else {
      rownames(mat) %||% NA_character_
    },
    stringsAsFactors = FALSE
  )
}
