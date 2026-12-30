atac_scdblfinder <- function(
  object,
  assay,
  sample.by,
  db_rate,
  seed,
  verbose,
  backend = "r",
  ...
) {
  counts <- GetAssayData5(object[[assay]], layer = "counts")
  report <- if (inherits(object[[assay]], "ChromatinAssay")) {
    CheckATACData(object, assay = assay)
  } else {
    errors <- atac_counts_problems(counts)
    list(valid = !length(errors), errors = errors)
  }
  if (!report$valid) {
    log_message(
      "{paste(report$errors, collapse = ' ')}",
      message_type = "error"
    )
  }
  cells <- colnames(object[[assay]])
  metadata <- object[[]][cells, , drop = FALSE]
  if (
    !is.character(sample.by) ||
      length(sample.by) != 1L ||
      is.na(sample.by) ||
      !sample.by %in% colnames(metadata)
  ) {
    log_message(
      "ATAC doublet calling requires sample.by naming the capture/library metadata column.",
      message_type = "error"
    )
  }
  captures <- as.character(metadata[[sample.by]])
  if (anyNA(captures) || any(!nzchar(captures))) {
    log_message(
      "Every selected ATAC cell must have a non-empty capture/library ID.",
      message_type = "error"
    )
  }
  if (
    !is.null(db_rate) &&
      (!is.numeric(db_rate) ||
        length(db_rate) != 1L ||
        !is.finite(db_rate) ||
        db_rate <= 0 ||
        db_rate >= 1)
  ) {
    log_message(
      "db_rate must be NULL or one probability strictly between zero and one.",
      message_type = "error"
    )
  }
  if (
    !is.numeric(seed) ||
      length(seed) != 1L ||
      !is.finite(seed) ||
      seed < 0 ||
      seed > .Machine$integer.max ||
      seed %% 1 != 0
  ) {
    log_message(
      "seed must be one nonnegative integer within the R integer range.",
      message_type = "error"
    )
  }
  dots <- list(...)
  reserved <- c(
    "sce",
    "samples",
    "dbr",
    "aggregateFeatures",
    "processing",
    "multiSampleMode",
    "returnType",
    "verbose"
  )
  if (
    length(dots) &&
      (is.null(names(dots)) ||
        any(!nzchar(names(dots))) ||
        anyDuplicated(names(dots)) ||
        any(names(dots) %in% reserved))
  ) {
    log_message(
      "Use named native model arguments; capture grouping, aggregation, processing and return type are fixed by the ATAC contract.",
      message_type = "error"
    )
  }
  check_r(c("scDblFinder", "SingleCellExperiment", "withr"), verbose = FALSE)
  fit <- scDblFinder::scDblFinder
  make_sce <- SingleCellExperiment::SingleCellExperiment
  with_seed <- withr::with_seed
  if (is.null(dots$nfeatures)) {
    dots$nfeatures <- 25L
  }
  default_parallel <- is.null(dots$BPPARAM)
  if (default_parallel) {
    check_r("BiocParallel", verbose = FALSE)
    dots$BPPARAM <- BiocParallel::SerialParam(
      RNGseed = seed,
      progressbar = verbose
    )
  }
  parameters <- c(
    list(
      samples = captures,
      dbr = db_rate,
      aggregateFeatures = TRUE,
      processing = "normFeatures",
      multiSampleMode = "split",
      returnType = "sce",
      verbose = verbose
    ),
    dots
  )
  isolate <- FALSE
  if (backend == "r" && "monocle3" %in% loadedNamespaces()) {
    setter <- methods::getGeneric(
      "counts<-",
      where = asNamespace("scDblFinder")
    )
    implementation <- methods::selectMethod(
      setter,
      c("SingleCellExperiment", "dgCMatrix"),
      optional = TRUE
    )
    isolate <- !is.null(implementation) &&
      identical(environmentName(environment(implementation)), "monocle3") &&
      !exists(
        "assay<-",
        envir = environment(implementation),
        mode = "function",
        inherits = TRUE
      )
  }
  if (backend == "cpp") {
    model <- with_seed(
      seed,
      do.call(
        doublet_split,
        c(
          list(
            counts = counts,
            captures = captures,
            dbr = db_rate,
            atac = TRUE,
            processing = "normFeatures"
          ),
          dots
        )
      )
    )
    object <- store_doublet_fields(
      object,
      cells,
      model$score,
      model$class,
      as_labels = TRUE
    )
    native <- model
    names(native) <- paste0("scDblFinder.", names(native))
  } else {
    sce <- make_sce(
      assays = list(counts = disk_backend_matrix(counts, "scDblFinder ATAC"))
    )
  }
  if (isolate) {
    check_r("callr", verbose = FALSE)
    clean_args <- parameters
    if (default_parallel) {
      clean_args$BPPARAM <- NULL
    }
    result <- callr::r(
      function(sce, parameters, seed) {
        if (is.null(parameters$BPPARAM)) {
          parameters$BPPARAM <- BiocParallel::SerialParam(
            RNGseed = seed,
            progressbar = parameters$verbose
          )
        }
        if ("monocle3" %in% loadedNamespaces()) {
          withr::local_package("SummarizedExperiment")
        }
        notes <- character()
        set.seed(seed)
        object <- withCallingHandlers(
          do.call(scDblFinder::scDblFinder, c(list(sce = sce), parameters)),
          warning = function(w) {
            notes <<- c(notes, conditionMessage(w))
            invokeRestart("muffleWarning")
          }
        )
        list(object = object, notes = notes)
      },
      args = list(sce = sce, parameters = clean_args, seed = seed),
      libpath = .libPaths(),
      show = verbose,
      user_profile = FALSE,
      system_profile = FALSE
    )
    for (note in result$notes) {
      warning(note, call. = FALSE)
    }
    fitted <- result$object
  } else if (backend == "r") {
    fitted <- with_seed(seed, do.call(fit, c(list(sce = sce), parameters)))
  }
  if (backend == "r") {
    object <- store_doublet_predictions(object, fitted, cells, as_labels = TRUE)
    native <- as.data.frame(SummarizedExperiment::colData(fitted))
  }
  SeuratObject::Misc(object[[assay]], "scop_atac_doublets") <- list(
    cells = cells,
    captures = stats::setNames(captures, cells),
    isolated = isolate,
    engine = backend,
    sample.by = sample.by,
    parameters = parameters,
    seed = seed,
    native = native,
    backend = c(
      scDblFinder = as.character(utils::packageVersion("scDblFinder"))
    )
  )
  object
}
