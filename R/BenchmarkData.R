benchmark_prepare_data <- function(
  dataset = NULL,
  task = NULL,
  data_dir = NULL,
  dataset_version = "latest",
  cache_dir = NULL,
  offline = FALSE,
  db_update = FALSE,
  seed = 1L,
  ...,
  verbose = TRUE
) {
  validate_scalar_flag(verbose, "verbose")
  validate_scalar_flag(offline, "offline")
  validate_scalar_flag(db_update, "db_update")
  validate_scalar_string(dataset_version, "dataset_version")
  benchmark_assert_number(
    seed,
    "seed",
    lower = 0,
    upper = .Machine$integer.max,
    integer = TRUE
  )
  if (!is.null(task)) {
    validate_scalar_string(task, "task")
    task <- benchmark_normalize_task(task)
  }
  dots <- list(...)
  validate_method_arguments(dots)
  if (db_update && (offline || !is.null(data_dir))) {
    stop("Refresh requires online access without data_dir.", call. = FALSE)
  }
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  if (is.list(dataset)) {
    if (length(dots) || !is.null(data_dir) || db_update) {
      stop("Supply all local settings in the dataset list.", call. = FALSE)
    }
    if (!is.null(task) && !identical(task, dataset$task)) {
      stop(
        "The requested task conflicts with the local dataset.",
        call. = FALSE
      )
    }
    dataset$metadata$evidence <- "custom"
    dataset$metadata$public_comparison <- FALSE
    dataset$metadata$seed <- as.integer(seed)
    dataset$metadata$checksum <- NULL
    return(benchmark_finalize_data(dataset, dataset_version))
  }
  if (is.null(dataset)) {
    if (is.null(task)) {
      stop("Choose a dataset or a task.", call. = FALSE)
    }
    dataset <- switch(
      task,
      annotation = ,
      integration = ,
      grn = ,
      ccc = "panc8_sub",
      spatial_domain = "visium_human_pancreas_sub",
      deconvolution = "pancreas_sub",
      cnv = "GSE70630",
      metabolism = "islet_bulk",
      atac = ,
      multiome = "pbmcmultiome_sub"
    )
  }
  validate_scalar_string(dataset, "dataset")
  eligible <- switch(
    dataset,
    panc8_celseq = ,
    panc8_celseq2 = ,
    panc8_fluidigmc1 = ,
    panc8_smartseq2 = "annotation",
    panc8_sub = c("annotation", "integration", "ccc", "grn"),
    pancreas_sub = "deconvolution",
    visium_human_pancreas_sub = "spatial_domain",
    pbmcmultiome_sub = c("multiome", "atac"),
    islet_bulk = "metabolism",
    GSE70630 = "cnv",
    sc_mixology = c("annotation", "integration", "deconvolution"),
    pbmc_facs = "annotation",
    stop("Unknown benchmark dataset: ", dataset, ".", call. = FALSE)
  )
  task <- task %||% eligible[[1L]]
  if (!task %in% eligible) {
    stop(
      "Available tasks for ",
      dataset,
      " are ",
      paste(eligible, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  version <- switch(
    dataset,
    GSE70630 = "1def6c93.1",
    sc_mixology = "7d00ffb0.1",
    pbmc_facs = "1.1.0.1",
    panc8_celseq = ,
    panc8_celseq2 = ,
    panc8_fluidigmc1 = ,
    panc8_smartseq2 = "3.0.2.1",
    panc8_sub = switch(
      task,
      grn = "3.0.2.trrust2.1",
      ccc = "3.0.2.ccc.2",
      "3.0.2.1"
    ),
    pbmcmultiome_sub = "0.1.4.1",
    "1.0"
  )
  if (!dataset_version %in% c("latest", version)) {
    stop(
      "Requested version unavailable. The pinned version is ",
      version,
      ".",
      call. = FALSE
    )
  }
  allowed <- switch(
    dataset,
    pancreas_sub = setdiff(
      names(formals(benchmark_simulate_mixtures)),
      c("object", "group.by", "seed", "assay", "layer")
    ),
    pbmc_facs = "cells_per_class",
    character()
  )
  if (length(setdiff(names(dots), allowed))) {
    stop(
      "Unsupported dataset option: ",
      paste(setdiff(names(dots), allowed), collapse = ", "),
      call. = FALSE
    )
  }
  paths <- benchmark_data_files(
    dataset,
    task,
    version,
    data_dir,
    cache_dir,
    offline,
    db_update,
    verbose
  )
  x <- switch(
    dataset,
    panc8_celseq = ,
    panc8_celseq2 = ,
    panc8_fluidigmc1 = ,
    panc8_smartseq2 = benchmark_pancreas_data(
      task,
      paths,
      sub("^panc8_", "", dataset)
    ),
    panc8_sub = benchmark_pancreas_data(task, paths),
    pancreas_sub = benchmark_mixture_data(seed, dots),
    visium_human_pancreas_sub = benchmark_visium_data(),
    pbmcmultiome_sub = benchmark_pbmc_data(task),
    islet_bulk = benchmark_islet_data(),
    GSE70630 = benchmark_glioma_data(paths),
    sc_mixology = benchmark_mixology_data(task, paths),
    pbmc_facs = benchmark_facs_data(paths, dots$cells_per_class %||% 500L)
  )
  x$task <- task
  x$metadata <- c(
    list(
      dataset_id = dataset,
      dataset_version = version,
      task = task,
      seed = as.integer(seed),
      source_files = attr(paths, "sources")
    ),
    x$metadata
  )
  benchmark_finalize_data(x, dataset_version)
}

benchmark_data_checksum <- function(x) {
  x$metadata$checksum <- NULL
  stream <- file("", open = "w+b")
  on.exit(close(stream))
  serialize(unclass(x), stream, version = 2L)
  flush(stream)
  xdr_header_bytes <- 14L
  seek(stream, where = xdr_header_bytes, rw = "read")
  unclass(as.character(openssl::sha256(stream)))
}

benchmark_sample_table <- function(
  ids,
  sample_id = ids,
  donor_id = NA_character_,
  batch = sample_id,
  role = "test",
  ...
) {
  data.frame(
    unit_id = ids,
    sample_id = sample_id,
    donor_id = donor_id,
    batch = batch,
    role = role,
    ...,
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

benchmark_dataset <- function(
  object,
  methods,
  arguments,
  samples,
  metadata,
  validation = NULL,
  simulation = NULL,
  qc = list()
) {
  split <- samples[c("unit_id", "role")]
  samples$role <- NULL
  list(
    object = object,
    methods = methods,
    arguments = arguments,
    samples = samples,
    split = split,
    metadata = metadata,
    validation = validation,
    simulation = simulation,
    qc = qc
  )
}

benchmark_finalize_data <- function(x, dataset_version) {
  if (
    !is.list(x) ||
      !is.list(x$metadata) ||
      !is.list(x$arguments) ||
      !is.character(x$methods) ||
      !length(x$methods) ||
      anyNA(x$methods) ||
      any(!nzchar(trimws(x$methods))) ||
      anyDuplicated(x$methods)
  ) {
    stop("Missing dataset inputs, methods or metadata.", call. = FALSE)
  }
  validate_method_arguments(x$arguments)
  if (
    ".method_defaults" %in%
      names(x$arguments) ||
      length(intersect(
        names(x$arguments),
        setdiff(names(formals(RunBenchmark)), "...")
      ))
  ) {
    stop("Dataset arguments must be task-specific.", call. = FALSE)
  }
  validate_scalar_string(x$task, "task")
  x$task <- benchmark_normalize_task(x$task)
  x$metadata$task <- x$task
  required <- c(
    "dataset_id",
    "dataset_version",
    "species",
    "tissue",
    "technology",
    "modality",
    "reference_genome",
    "input_description",
    "ground_truth",
    "split_definition",
    "evaluation_scope",
    "source",
    "license",
    "citation",
    "evidence",
    "independence",
    "limitations"
  )
  for (k in required) {
    validate_scalar_string(x$metadata[[k]], paste("metadata", k))
  }
  if (!dataset_version %in% c("latest", x$metadata$dataset_version)) {
    stop("The dataset version does not match.", call. = FALSE)
  }
  x$metadata$public_comparison <- isTRUE(x$metadata$public_comparison)
  samples <- x$samples
  split <- x$split
  if (
    !is.data.frame(samples) ||
      !is.data.frame(split) ||
      !nrow(samples) ||
      !all(
        c("unit_id", "sample_id", "donor_id", "batch") %in% names(samples)
      ) ||
      !all(c("unit_id", "role") %in% names(split)) ||
      anyDuplicated(samples$unit_id) ||
      anyDuplicated(split$unit_id) ||
      !setequal(samples$unit_id, split$unit_id) ||
      !all(split$role %in% c("train", "validation", "test", "evidence"))
  ) {
    stop(
      "Provide one sample record and split assignment per unit.",
      call. = FALSE
    )
  }
  for (field in c("unit_id", "sample_id", "batch")) {
    if (
      anyNA(samples[[field]]) ||
        any(!nzchar(trimws(as.character(samples[[field]]))))
    ) {
      stop("Missing ", field, ".", call. = FALSE)
    }
  }
  if (
    !inherits(x$object, "Seurat") &&
      !methods::is(x$object, "SummarizedExperiment")
  ) {
    stop("Invalid dataset object.", call. = FALSE)
  }
  ids <- colnames(x$object)
  if (!length(ids) || anyDuplicated(ids) || !all(ids %in% split$unit_id)) {
    stop("Unmapped analysis units.", call. = FALSE)
  }
  train <- split$unit_id[split$role == "train"]
  test <- split$unit_id[split$role == "test"]
  valid <- split$unit_id[split$role == "validation"]
  expected <- if (x$task == "cnv") c(train, test) else test
  if (!length(test) || !setequal(ids, expected)) {
    stop("The analysis input must match the test split.", call. = FALSE)
  }
  if (x$task == "cnv") {
    benchmark_check_cnv_split(x$object, x$arguments, train, test)
  }

  reference <- x$arguments[["reference"]]
  if (inherits(reference, "Seurat") && !setequal(colnames(reference), train)) {
    stop("Reference cells must match the training split.", call. = FALSE)
  }
  if (
    !setequal(colnames(x$validation$object), valid) ||
      (!length(valid) && !is.null(x$validation))
  ) {
    stop("Validation units do not match the split.", call. = FALSE)
  }
  if (x$task == "annotation") {
    if (!inherits(reference, "Seurat")) {
      stop(
        "Supply a separate training reference for annotation.",
        call. = FALSE
      )
    }
    if (length(valid)) {
      benchmark_resolve_truth(
        x$validation$object,
        x$validation$gold_standard,
        min_classes = 1L
      )
    }
    benchmark_resolve_truth(
      x$object,
      x$arguments$gold_standard,
      min_classes = 1L
    )
  }
  qc <- list(
    n_features = nrow(x$object),
    n_units = ncol(x$object),
    n_train = length(train),
    n_validation = length(valid),
    n_test = length(test),
    n_evidence = sum(split$role == "evidence"),
    missing_donor = sum(is.na(samples$donor_id))
  )
  x$qc <- c(qc, x$qc[setdiff(names(x$qc), names(qc))])
  x$metadata$split_checksum <- digest::digest(
    split,
    algo = "sha256",
    serializeVersion = 2L
  )
  x$metadata$checksum <- benchmark_data_checksum(x)
  class(x) <- c("benchmark_data", "list")
  x
}

benchmark_check_cnv_split <- function(object, args, train, test) {
  refs <- cnv_reference_cells(
    object,
    "ReferenceState",
    args[["reference.by"]],
    args[["reference"]]
  )
  if (!setequal(train, refs)) {
    stop("CNV references must match the training split.", call. = FALSE)
  }
  for (p in args$method_params) {
    if (length(intersect(names(p), c("reference", "reference.by")))) {
      stop("CNV methods must use the fixed training split.", call. = FALSE)
    }
  }
  truth <- benchmark_cnv_truth(
    args$gold_standard,
    object,
    args$genome,
    args$coordinate_system
  )
  benchmark_check_cnv_truth(truth, test)
}

benchmark_check_cnv_truth <- function(truth, test) {
  if (
    (!is.null(truth$cell_info) && !setequal(truth$cell_info$cell, test)) ||
      (!is.null(truth$profile) && !setequal(colnames(truth$profile), test)) ||
      !all(truth$segments$cell %in% test)
  ) {
    stop("CNV evidence must match the fixed test split.", call. = FALSE)
  }
}

benchmark_input_overrides <- function(args, defaults) {
  changed <- function(p, base) {
    exempt <- c(
      "seed",
      "k",
      "nfeatures",
      "distance_metric",
      "cores",
      "nn_method",
      "filter_lowfreq",
      "ref_collapsing"
    )
    names(p)[vapply(
      names(p),
      function(key) {
        x <- p[[key]]
        if (
          key %in% exempt && is.atomic(x) && is.null(dim(x)) && length(x) == 1L
        ) {
          return(FALSE)
        }
        if (key == "gold_standard") {
          return(
            !identical(benchmark_solution(x), benchmark_solution(base[[key]]))
          )
        }
        !identical(x, base[[key]])
      },
      logical(1)
    )]
  }
  keys <- setdiff(
    names(args),
    c("skip_failed", "retain_predictions", "method_params")
  )
  result <- changed(args[keys], defaults)
  for (nm in names(args$method_params)) {
    fields <- changed(args$method_params[[nm]], defaults$method_params[[nm]])
    if (length(fields)) result <- c(result, paste(nm, fields, sep = "."))
  }
  result
}

benchmark_unpack_data <- function(data, task, methods, dots) {
  if (!identical(data$metadata$checksum, benchmark_data_checksum(data))) {
    stop(
      "Prepared inputs or evidence have changed. Prepare the dataset again.",
      call. = FALSE
    )
  }
  if (!is.null(task) && !identical(benchmark_normalize_task(task), data$task)) {
    stop("Task conflicts with the prepared dataset.", call. = FALSE)
  }
  methods <- methods %||% data$methods
  args <- data$arguments
  if (".method_defaults" %in% names(args)) {
    stop("Reserved dataset arguments.", call. = FALSE)
  }
  changes <- benchmark_input_overrides(dots, args)
  if (length(changes)) {
    data$metadata$public_comparison <- FALSE
    data$metadata$overrides <- changes
  }
  defaults <- args$method_params
  args$method_params <- NULL
  args[names(dots)] <- dots
  if (data$task == "cnv") {
    train <- data$split$unit_id[data$split$role == "train"]
    test <- data$split$unit_id[data$split$role == "test"]
    benchmark_check_cnv_split(data$object, args, train, test)
  }
  if (length(defaults)) {
    args$.method_defaults <- lapply(defaults, function(p) {
      p[!names(p) %in% names(dots)]
    })
  }
  proof <- list(samples = data$samples, split = data$split, qc = data$qc)
  if (
    !identical(args$retain_predictions, FALSE) &&
      data$metadata$evidence != "custom"
  ) {
    proof$gold_standard <- args$gold_standard
  }
  data$metadata$solution <- benchmark_solution(args$gold_standard)
  list(
    object = data$object,
    task = data$task,
    methods = methods,
    arguments = args,
    evidence = list(metadata = data$metadata, proof = proof)
  )
}

benchmark_attach_dataset <- function(result, metadata, proof) {
  if (
    !is.null(proof$gold_standard) &&
      !is.null(result$provenance$evaluation_policy$evaluation_reference_hash)
  ) {
    result$artifacts$evaluation_reference <- NULL
    result$provenance$evaluation_policy$evaluation_reference_hash <- NULL
  }
  result$provenance$dataset <- metadata
  result$artifacts$dataset <- proof
  result$provenance$dataset_hash <- rlang::hash(list(metadata, proof))
  result
}

benchmark_saved_dataset <- function(previous) {
  meta <- previous$provenance$dataset
  proof <- previous$artifacts$dataset
  if (
    !is.null(meta) ||
      !is.null(proof) ||
      !is.null(previous$provenance$dataset_hash)
  ) {
    if (
      !identical(
        rlang::hash(list(meta, proof)),
        previous$provenance$dataset_hash
      ) ||
        !identical(meta$task, previous$task) ||
        !identical(
          meta$split_checksum,
          digest::digest(proof$split, algo = "sha256", serializeVersion = 2L)
        )
    ) {
      stop(
        "The saved dataset identity, evidence or split has changed.",
        call. = FALSE
      )
    }
    return(list(metadata = meta, proof = proof))
  }
  NULL
}
