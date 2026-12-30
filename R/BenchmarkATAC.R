benchmark_atac_scenario <- function(x) {
  validate_scalar_string(x, "scenario")
  switch(
    tolower(gsub("[^A-Za-z0-9]", "", x)),
    peaks = ,
    peakcalling = ,
    peaksupport = ,
    callatacpeaks = ,
    macs2 = "peak_calling",
    recount = ,
    recountatac = ,
    quantification = ,
    peakquantification = "quantification",
    reduction = ,
    lsi = ,
    streaminglsi = ,
    runlsi = ,
    runstreaminglsi = ,
    dimensionalreduction = "reduction",
    geneactivity = ,
    rungeneactivity = "gene_activity",
    dar = ,
    edger = ,
    rundetest = "dar",
    motif = ,
    motifenrichment = ,
    runmotifenrichment = "motif",
    footprint = ,
    footprinting = ,
    runatacfootprint = "footprint",
    cicero = ,
    coaccessibility = ,
    runataccoaccessibility = "coaccessibility",
    stop("Unsupported ATAC scenario or method: ", x, ".", call. = FALSE)
  )
}

benchmark_atac_assay <- function(object, assay, genome, sample.by = NULL) {
  if (!inherits(object, "Seurat")) {
    stop("ATAC analysis requires a Seurat object.", call. = FALSE)
  }
  if (is.null(assay)) {
    candidates <- Filter(
      function(a) inherits(object[[a]], "ChromatinAssay"),
      SeuratObject::Assays(object)
    )
    if (length(candidates) != 1L) {
      stop("Select a unique chromatin assay.", call. = FALSE)
    }
    assay <- candidates[[1L]]
  }
  report <- CheckATACData(object, assay, sample.by = sample.by)
  if (!report$valid) {
    stop(paste(report$errors, collapse = " "), call. = FALSE)
  }
  if (length(report$genome) == 1L) {
    if (
      !is.null(genome) &&
        benchmark_genome(genome) != benchmark_genome(report$genome)
    ) {
      stop("Genome build mismatch.", call. = FALSE)
    }
    genome <- report$genome
  }
  if (is.null(genome)) {
    stop(
      "Supply a verified genome build for the chromatin assay.",
      call. = FALSE
    )
  }
  counts <- GetAssayData5(object, assay = assay, layer = "counts")
  source <- object[[assay]]
  fragments <- methods::slot(source, "fragments")
  if (is.null(sample.by) && "sample" %in% names(object[[]])) {
    sample.by <- "sample"
  }
  sample <- if (!is.null(sample.by)) {
    benchmark_unit_vector(sample.by, colnames(counts), "sample.by", object)
  }
  list(
    assay = assay,
    genome = genome,
    coordinate_system = "1-based-closed",
    cells = colnames(counts),
    sample = sample,
    chromosome_style = unique(ifelse(
      startsWith(rownames(counts), "chr"),
      "chr",
      "bare"
    )),
    source = list(
      matrix_hash = rlang::hash(counts),
      peak_hash = rlang::hash(rownames(counts)),
      input = SeuratObject::Misc(source, "scop_atac_input"),
      recount = SeuratObject::Misc(source, "scop_atac_recount"),
      fragments = lapply(fragments, function(f) {
        list(
          path = methods::slot(f, "path"),
          hash = methods::slot(f, "hash"),
          barcode_hash = rlang::hash(methods::slot(f, "cells"))
        )
      })
    )
  )
}

benchmark_atac_build <- function(x, genome) {
  benchmark_check_complete(x)
  if (!is.null(attr(x, "genome", exact = TRUE))) {
    native <- attr(x, "genome", exact = TRUE)
    if (
      !is.null(genome) && benchmark_genome(genome) != benchmark_genome(native)
    ) {
      stop("Genome build mismatch.", call. = FALSE)
    }
    genome <- native
  }
  if (inherits(x, "GRanges")) {
    g <- benchmark_range_genome(x)
    if (!length(g)) g <- NULL
  } else if (is.list(x) && !is.data.frame(x)) {
    receipt <- x[["receipt"]]
    if (!is.null(receipt) && !is.list(receipt)) {
      stop("Invalid ATAC receipt.", call. = FALSE)
    }
    g <- x[["genome"]] %||% receipt[["genome"]]
    if (
      length(g) &&
        length(receipt[["genome"]]) &&
        benchmark_genome(g) != benchmark_genome(receipt[["genome"]])
    ) {
      stop("Genome build mismatch in ATAC receipt.", call. = FALSE)
    }
  } else if (is.data.frame(x) && "genome" %in% names(x)) {
    g <- unique(as.character(x$genome))
  } else {
    g <- attr(x, "genome", exact = TRUE)
  }
  if (length(g)) {
    if (
      length(g) != 1L ||
        (!is.null(genome) && benchmark_genome(g) != benchmark_genome(genome))
    ) {
      stop("Genome build mismatch.", call. = FALSE)
    }
    genome <- g
  }
  if (is.null(genome)) {
    stop("Specify the genome build for ATAC evaluation.", call. = FALSE)
  }
  genome <- benchmark_genome(genome)
  if (is.list(x) && !is.data.frame(x)) {
    for (key in intersect(
      names(x),
      c(
        "results",
        "counts",
        "activity",
        "rna",
        "ranges",
        "edges",
        "connections",
        "links",
        "embedding",
        "graph",
        "profiles",
        "peaks",
        "binding"
      )
    )) {
      if (!is.null(x[[key]])) benchmark_atac_build(x[[key]], genome)
    }
  }
  genome
}

benchmark_atac_ranges <- function(x, genome, coordinate_system) {
  genome <- benchmark_atac_build(x, genome)
  if (is.list(x) && !is.data.frame(x)) {
    coordinate_system <- benchmark_coordinate_system(
      x,
      x[["peaks"]],
      x[["ranges"]],
      fallback = coordinate_system
    )
    x <- x[["peaks"]] %||% x[["ranges"]]
  }
  if (
    is.list(x) &&
      !is.data.frame(x) &&
      length(x) &&
      all(vapply(x, inherits, logical(1), "GRanges"))
  ) {
    for (a in x) {
      benchmark_atac_build(a, genome)
    }
    x <- if (length(x) == 1L) {
      x[[1L]]
    } else if (!sum(lengths(x))) {
      GenomicRanges::GRanges()
    } else {
      CombineATACPeaks(x, genome = genome)$ranges
    }
  }
  benchmark_interval_frame(x, genome, coordinate_system)
}

benchmark_peak_ids <- function(x, genome, coordinate_system) {
  if (is.null(coordinate_system)) {
    stop("Specify the peak coordinate_system.", call. = FALSE)
  }
  if (!length(x)) {
    return(character())
  }
  unique_ids <- unique(as.character(x))
  intervals <- benchmark_interval_frame(unique_ids, genome, coordinate_system)
  keys <- paste(intervals$chr, intervals$start, intervals$end, sep = "-")
  keys[match(x, intervals$peak)]
}

benchmark_atac_counts <- function(x, genome, coordinate_system) {
  genome <- benchmark_atac_build(x, genome)
  if (is.list(x) && !is.data.frame(x)) {
    coordinate_system <- benchmark_coordinate_system(
      x,
      x[["counts"]],
      x[["ranges"]],
      fallback = coordinate_system
    )
    if (inherits(x[["ranges"]], "GRanges")) {
      benchmark_atac_build(x[["ranges"]], genome)
      if (
        !identical(
          as.vector(rownames(x[["counts"]])),
          as.vector(atac_range_ids(x[["ranges"]]))
        )
      ) {
        stop("Recount matrix and intervals are not aligned.", call. = FALSE)
      }
    }
    x <- x[["counts"]]
  }
  coordinate_system <- benchmark_coordinate_system(
    x,
    fallback = coordinate_system
  )
  x <- benchmark_numeric_matrix(x, "peak counts", TRUE)
  rownames(x) <- benchmark_peak_ids(rownames(x), genome, coordinate_system)
  x
}

benchmark_atac_footprint <- function(profiles, cells) {
  if (
    !length(profiles) ||
      is.null(names(profiles)) ||
      anyDuplicated(names(profiles))
  ) {
    stop("Expected per-motif footprint profiles.", call. = FALSE)
  }
  long <- lapply(names(profiles), function(key) {
    mat <- profiles[[key]]
    if (!all(c(cells, "expected") %in% rownames(mat))) {
      stop("Missing cells or expected footprint signal.", call. = FALSE)
    }
    y <- as.numeric(Matrix::colSums(mat[cells, , drop = FALSE]))
    expected <- as.numeric(mat["expected", ])
    if (length(y) < 101L) {
      stop("Insufficient footprint flanks.", call. = FALSE)
    }
    flank <- c(seq_len(50), length(y) - seq_len(50) + 1L)
    position <- suppressWarnings(as.numeric(colnames(mat)))
    if (
      length(position) != length(y) ||
        any(!is.finite(position)) ||
        anyDuplicated(position) ||
        !all(-50:50 %in% position) ||
        any(diff(sort(position)) != 1)
    ) {
      stop("Missing footprint offsets.", call. = FALSE)
    }
    ord <- order(position)
    y <- y[ord]
    expected <- expected[ord]
    position <- position[ord]
    scale <- mean(y[flank])
    bias <- mean(expected[flank])
    signal <- if (
      is.finite(scale) && scale > 0 && is.finite(bias) && bias > 0
    ) {
      y / scale - expected / bias
    } else {
      rep(NA_real_, length(y))
    }
    data.frame(
      feature = key,
      position = position,
      signal = signal,
      observed = y,
      expected = expected
    )
  })
  scores <- vapply(
    long,
    function(z) -benchmark_mean_defined(z$signal[abs(z$position) <= 5]),
    numeric(1)
  )
  list(
    results = data.frame(feature = names(profiles), score = scores),
    profiles = do.call(rbind, long)
  )
}

benchmark_atac_dar <- function(entry, group = NULL) {
  models <- entry[["edgeR_models"]]
  if (is.null(group) && length(models) == 1L) {
    group <- names(models)[1L]
  }
  if (is.null(group) || !group %in% names(models)) {
    stop("Choose one fitted biological group with dar_group.", call. = FALSE)
  }
  model <- models[[group]]
  if (
    is.null(model$full_results) ||
      is.null(model$design) ||
      is.null(model$sample_inventory)
  ) {
    stop("A complete sample-level edgeR model is required.", call. = FALSE)
  }
  list(
    results = model$full_results,
    coordinate_system = "1-based-closed",
    receipt = list(
      group = group,
      sample_inventory = model$sample_inventory,
      design = model$design,
      contrast = model$contrast,
      n_samples = nrow(model$design),
      sample_col = entry$sample_col,
      condition_col = entry$condition_col
    )
  )
}

benchmark_atac_output <- function(object, method, assay, key, group = NULL) {
  switch(
    method,
    StreamingLSI = ,
    LSI = list(embedding = SeuratObject::Embeddings(object[[key]])),
    GeneActivity = {
      x <- object[[key]]
      receipt <- SeuratObject::Misc(x, "scop_gene_activity")
      list(
        activity = GetAssayData5(
          x,
          layer = if (is.null(receipt$normalization)) "counts" else "data"
        ),
        receipt = receipt
      )
    },
    edgeR = benchmark_atac_dar(object@tools[[key]], group),
    Footprint = {
      source <- object[[assay]]
      profiles <- methods::slot(source, "positionEnrichment")[key]
      benchmark_atac_footprint(profiles, colnames(source))
    },
    Cicero = ,
    Coaccessibility = SeuratObject::Misc(object[[assay]], key),
    Recount = ,
    Peaks = {
      if (inherits(object, "Seurat")) {
        source <- object[[assay]]
        list(
          counts = GetAssayData5(source, layer = "counts"),
          ranges = getExportedValue("Signac", "granges")(source),
          receipt = SeuratObject::Misc(source, key)
        )
      } else {
        object
      }
    },
    object
  )
}

benchmark_atac_execute <- function(
  object,
  method,
  assay,
  genome,
  params,
  dar_group,
  verbose,
  seed
) {
  key <- NULL
  base <- list(object = object, assay = assay, verbose = verbose)
  if (method == "PeakSupport") {
    validate_method_arguments(params, function(min_cells = 1L) NULL)
    cutoff <- params[["min_cells"]] %||% 1L
    benchmark_assert_number(cutoff, "min_cells", lower = 1, integer = TRUE)
    counts <- GetAssayData5(object, assay = assay, layer = "counts")
    ids <- rownames(counts)[disk_row_nnz(counts) >= cutoff]
    return(list(
      peaks = ids,
      genome = genome,
      coordinate_system = "1-based-closed"
    ))
  }
  if (method == "StreamingLSI") {
    key <- params$reduction.name %||% "benchmarkLSI"
    base$seed <- seed
    params$reduction.name <- key
    params$reduction.key <- params$reduction.key %||% "benchLSI_"
    params$n <- params$n %||%
      min(30L, ncol(object[[assay]]) - 1L, nrow(object[[assay]]) - 1L)
    out <- do.call(RunLSI, benchmark_method_args(base, params))
  } else if (method == "LSI") {
    key <- params$reduction.name %||% "benchmarkLSI"
    params$reduction.name <- key
    params$reduction.key <- params$reduction.key %||% "benchLSI_"
    params$n <- params$n %||%
      min(30L, ncol(object[[assay]]) - 1L, nrow(object[[assay]]) - 1L)
    run_tfidf <- get_namespace_fun("Signac", "RunTFIDF")
    run_svd <- get_namespace_fun("Signac", "RunSVD")
    base$object <- run_tfidf(object, assay = assay, verbose = verbose)
    params$features <- params$features %||% rownames(object[[assay]])
    out <- do.call(run_svd, benchmark_method_args(base, params))
  } else if (method == "MACS2") {
    params$outdir <- params$outdir %||% tempfile("scop-peak-call-")
    out <- do.call(CallATACPeaks, benchmark_method_args(base, params))
  } else if (method == "Recount") {
    if (!is.null(params$new.assay)) {
      stop(
        "Benchmark recount returns the matrix directly. Omit new.assay.",
        call. = FALSE
      )
    }
    out <- do.call(RecountATAC, benchmark_method_args(base, params))
  } else if (method == "GeneActivity") {
    key <- params$new.assay %||% "ACTIVITY"
    out <- do.call(RunGeneActivity, benchmark_method_args(base, params))
  } else if (method == "edgeR") {
    if (is.null(params$sample_col) || is.null(params$condition_col)) {
      stop(
        "DAR requires biological sample_col and condition_col.",
        call. = FALSE
      )
    }
    key <- if (is.null(params$group.by)) {
      "DEtest_pseudobulk"
    } else {
      paste0("DEtest_", params$group.by)
    }
    base$test.use <- "edgeR"
    base$feature_type <- "peak"
    base$layer <- "counts"
    out <- do.call(RunDEtest, benchmark_method_args(base, params))
  } else if (method == "MotifEnrichment") {
    base$seed <- seed
    out <- do.call(RunMotifEnrichment, benchmark_method_args(base, params))
  } else if (method == "Footprint") {
    key <- params$motifs
    base$genome.id <- genome
    out <- do.call(RunATACFootprint, benchmark_method_args(base, params))
  } else if (method == "Cicero") {
    key <- params$result.name %||% "scop_coaccessibility"
    base$seed <- seed
    base$genome.id <- genome
    out <- do.call(RunATACCoaccessibility, benchmark_method_args(base, params))
  } else {
    stop("Unknown ATAC method.", call. = FALSE)
  }
  result <- benchmark_atac_output(out, method, assay, key, dar_group)
  result$genome <- genome
  result$coordinate_system <- "1-based-closed"
  result
}

benchmark_run_atac_core <- function(
  srt,
  ...,
  gold_standard,
  methods = NULL,
  method_params = list(),
  scenario = NULL,
  assay = NULL,
  genome = NULL,
  coordinate_system = NULL,
  sample.by = NULL,
  min_overlap = .5,
  alpha = .05,
  top_k = 10L,
  k_graph = 15L,
  rare_threshold = .05,
  batch = NULL,
  original = NULL,
  sample_map = NULL,
  strata = NULL,
  feature_map = NULL,
  replicates = NULL,
  score_threshold = NULL,
  candidate_edges = NULL,
  negative_edges = NULL,
  binding = NULL,
  prior_edges = NULL,
  dar_group = NULL,
  retain_predictions = TRUE,
  skip_failed = TRUE,
  execution = "in_process",
  seed = NULL,
  timeout = 3600,
  poll_interval = .05,
  verbose = TRUE,
  .method_defaults = list()
) {
  scenario <- benchmark_atac_scenario(
    scenario %||% methods[[1L]] %||% "reduction"
  )
  method <- switch(
    scenario,
    peak_calling = "MACS2",
    quantification = "Recount",
    reduction = "StreamingLSI",
    gene_activity = "GeneActivity",
    dar = "edgeR",
    motif = "MotifEnrichment",
    footprint = "Footprint",
    coaccessibility = "Cicero"
  )
  normalize <- function(x) {
    if (!identical(benchmark_atac_scenario(x), scenario)) {
      stop("Choose methods from one ATAC scenario.", call. = FALSE)
    }
    switch(
      tolower(gsub("[^A-Za-z0-9]", "", x)),
      lsi = "LSI",
      peaksupport = "PeakSupport",
      method
    )
  }
  methods <- unique(vapply(
    methods %||% method,
    normalize,
    character(1),
    USE.NAMES = FALSE
  ))
  by_method <- normalize_method_params(
    method_params,
    methods,
    normalize,
    defaults = .method_defaults
  )
  source <- benchmark_atac_assay(srt, assay, genome, sample.by)
  genome <- source$genome
  assay <- source$assay
  benchmark_atac_build(gold_standard, genome)
  if (scenario == "reduction") {
    meta <- benchmark_representation_truth(
      gold_standard,
      srt,
      batch,
      original
    )$meta
    hidden <- meta
  } else {
    hidden <- NULL
  }
  input <- if (scenario == "gene_activity") {
    minimal <- SeuratObject::CreateSeuratObject(
      counts = srt[[assay]],
      assay = assay
    )
    minimal@active.ident <- stats::setNames(
      factor(rep("query", ncol(minimal))),
      colnames(minimal)
    )
    minimal@meta.data <- data.frame(row.names = colnames(minimal))
    list(
      object = minimal,
      removed = c(names(srt[[]]), setdiff(SeuratObject::Assays(srt), assay))
    )
  } else {
    benchmark_model_input(srt, hidden, task = "atac")
  }
  context <- benchmark_evaluation_context(
    srt,
    gold_standard,
    execution,
    seed,
    timeout,
    poll_interval,
    retain_predictions,
    withheld = input$removed
  )
  context$source_object <- srt
  context$input$chromatin <- source
  if (!is.null(sample_map)) {
    sample_map <- benchmark_unit_vector(
      sample_map,
      source$cells,
      "sample_map",
      srt
    )
  }
  fits <- list()
  for (m in methods) {
    params <- benchmark_method_args(
      list(),
      by_method[[m]] %||% list(),
      list(...)
    )
    if (m == "MACS2") {
      params$sample.by <- sample.by %||% params$sample.by
    }
    native_seed <- params$seed
    params$seed <- NULL
    args <- list(
      object = input$object,
      method = m,
      assay = assay,
      genome = genome,
      params = params,
      dar_group = dar_group,
      verbose = verbose,
      seed = native_seed
    )
    fit <- benchmark_fit_method(
      "benchmark_atac_execute",
      m,
      args,
      context,
      "raw",
      default_seed = if (m == "StreamingLSI") 42L else 1L,
      pass_seed = TRUE
    )
    if (is.list(fit$value)) {
      fit$value$sample <- source$sample
      fit$value$scenario <- scenario
    }
    fit$function_name <- switch(
      m,
      PeakSupport = "benchmark_atac_execute",
      MACS2 = "CallATACPeaks",
      Recount = "RecountATAC",
      StreamingLSI = "RunLSI",
      LSI = "Signac::RunSVD",
      GeneActivity = "RunGeneActivity",
      edgeR = "RunDEtest",
      MotifEnrichment = "RunMotifEnrichment",
      Footprint = "RunATACFootprint",
      Cicero = "RunATACCoaccessibility"
    )
    fits[[m]] <- fit
  }
  benchmark_atac_evaluate(
    fits,
    gold_standard,
    context,
    scenario,
    genome,
    coordinate_system,
    min_overlap,
    alpha,
    top_k,
    k_graph,
    rare_threshold,
    batch,
    original,
    sample_map,
    strata,
    feature_map,
    replicates,
    score_threshold,
    candidate_edges,
    negative_edges,
    binding,
    prior_edges,
    dar_group,
    skip_failed
  )
}
