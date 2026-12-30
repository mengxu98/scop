glue_random_seed <- function(params, seed = NULL, check_conflict = FALSE) {
  if (
    (!is.null(params) && !is.list(params)) ||
      (!is.null(params[["init_kws"]]) && !is.list(params[["init_kws"]]))
  ) {
    stop("GLUE_params and init_kws must be lists.", call. = FALSE)
  }
  native <- params[["init_kws"]][["random_seed"]]
  validate <- function(value) {
    if (!is.null(value)) {
      validate_scalar_integer(
        value,
        "seed",
        minimum = 0L,
        message = "must be a non-negative integer"
      )
    }
  }
  native <- validate(native)
  seed <- validate(seed)
  if (check_conflict && !is.null(native) && !is.null(seed) && native != seed) {
    stop(
      "Conflicting method seed and GLUE_params$init_kws$random_seed.",
      call. = FALSE
    )
  }
  native %||% seed
}

paired_integration_input <- function(
  object,
  assay,
  reduction,
  modality,
  features = NULL,
  annotation = NULL,
  batch = NULL
) {
  counts <- GetAssayData5(object, assay = assay, layer = "counts")
  cells <- colnames(object)
  embedding <- SeuratObject::Embeddings(object[[reduction]])
  if (
    !length(cells) ||
      anyNA(cells) ||
      anyDuplicated(cells) ||
      !all(nzchar(cells)) ||
      anyDuplicated(colnames(counts)) ||
      anyDuplicated(rownames(embedding)) ||
      !setequal(colnames(counts), cells) ||
      !setequal(rownames(embedding), cells)
  ) {
    stop(
      "Both assays and reductions must contain the same uniquely named cells.",
      call. = FALSE
    )
  }
  features <- features %||% rownames(counts)
  if (
    !length(features) ||
      anyNA(features) ||
      anyDuplicated(features) ||
      !all(nzchar(features)) ||
      anyDuplicated(rownames(counts)) ||
      !all(features %in% rownames(counts))
  ) {
    stop(
      "Missing or duplicated integration features in ",
      assay,
      ".",
      call. = FALSE
    )
  }
  if (
    !identical(rownames(counts), features) ||
      !identical(colnames(counts), cells)
  ) {
    counts <- counts[features, cells, drop = FALSE]
  }
  embedding <- embedding[cells, , drop = FALSE]
  if (!ncol(embedding) || any(!is.finite(embedding))) {
    stop(
      "A finite input reduction is required for ",
      modality,
      ".",
      call. = FALSE
    )
  }
  obs <- data.frame(
    measurement = paste0(modality, "_", seq_along(cells)),
    row.names = cells
  )
  if (!is.null(batch)) {
    if (
      !is.character(batch) ||
        length(batch) != 1L ||
        !batch %in% names(object[[]])
    ) {
      stop("Specify a metadata field for the batch labels.", call. = FALSE)
    }
    obs$batch <- as.character(object[[]][cells, batch])
    if (anyNA(obs$batch) || any(!nzchar(obs$batch))) {
      stop("Missing batch labels.", call. = FALSE)
    }
  }
  if (!is.null(annotation)) {
    fields <- c(
      "chrom",
      "chromStart",
      "chromEnd",
      if (modality == "RNA") "strand"
    )
    if (
      !all(features %in% rownames(annotation)) ||
        !all(fields %in% names(annotation))
    ) {
      stop("Incomplete genomic annotation for ", modality, ".", call. = FALSE)
    }
    annotation <- annotation[features, fields, drop = FALSE]
    if (
      anyNA(annotation) ||
        any(!nzchar(annotation$chrom)) ||
        any(annotation$chromStart < 0) ||
        any(annotation$chromEnd <= annotation$chromStart) ||
        (modality == "RNA" && !all(annotation$strand %in% c("+", "-")))
    ) {
      stop("Invalid BED coordinates for ", modality, ".", call. = FALSE)
    }
  }
  list(counts = counts, obs = obs, var = annotation, representation = embedding)
}

paired_integration_embedding <- function(values, ids, cells, method) {
  expected <- paste0(
    rep(c("RNA_", "ATAC_"), each = length(cells)),
    seq_along(cells)
  )
  if (
    !is.matrix(values) ||
      !is.numeric(values) ||
      !ncol(values) ||
      nrow(values) != length(ids) ||
      any(!is.finite(values)) ||
      anyDuplicated(ids) ||
      !setequal(ids, expected)
  ) {
    stop(
      method,
      " must return one finite RNA and one finite ATAC embedding per cell.",
      call. = FALSE
    )
  }
  rna <- match(paste0("RNA_", seq_along(cells)), ids)
  atac <- match(paste0("ATAC_", seq_along(cells)), ids)
  result <- (values[rna, , drop = FALSE] + values[atac, , drop = FALSE]) / 2
  dimnames(result) <- list(cells, paste0(method, "_", seq_len(ncol(values))))
  result
}

paired_integration_run <- function(
  method,
  rna,
  atac,
  params,
  envname = env_module_name(tolower(method))
) {
  if (!identical(rownames(rna$obs), rownames(atac$obs))) {
    stop("Mismatched paired cell identifiers.", call. = FALSE)
  }
  if (
    !is.list(params) ||
      is.null(names(params)) ||
      anyDuplicated(names(params)) ||
      any(!nzchar(names(params)))
  ) {
    stop("Use uniquely named integration parameters.", call. = FALSE)
  }
  if (
    method == "GLUE" &&
      length(intersect(rownames(rna$counts), rownames(atac$counts)))
  ) {
    stop("RNA and ATAC features must have distinct identifiers.", call. = FALSE)
  }
  if (
    method == "MultiMAP" &&
      !identical(rownames(rna$counts), rownames(atac$counts))
  ) {
    stop("MultiMAP requires aligned shared features.", call. = FALSE)
  }
  python <- conda_python(envname = envname, conda = "auto")
  workdir <- tempfile(pattern = paste0(method, "_"))
  dir.create(workdir, mode = "0700")
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  write_input <- function(x, filename) {
    if (
      !identical(colnames(x$counts), rownames(x$obs)) ||
        !identical(rownames(x$representation), rownames(x$obs)) ||
        (!is.null(x$var) && !identical(rownames(x$var), rownames(x$counts)))
    ) {
      stop("Misaligned paired counts, annotations or reduction.", call. = FALSE)
    }
    disk_write_h5ad_from_disk(
      x$counts,
      file.path(workdir, filename),
      obs_df = x$obs,
      var_df = x$var,
      obsm = list(representation = x$representation)
    )
  }
  write_input(rna, "rna.h5ad")
  write_input(atac, "atac.h5ad")
  seed <- if (method == "GLUE") params$init_kws$random_seed else params$seed
  runner_write_json(
    list(seed = seed, params = params),
    file.path(workdir, "request.json")
  )
  runner_run_process(
    python,
    c(runner_script_path("runner_io.py", method), method),
    workdir,
    env = runner_python_env(workdir, seed)
  )
  output <- utils::read.csv(
    file.path(workdir, "embedding.csv"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  result <- paired_integration_embedding(
    as.matrix(output[-1L]),
    output[["measurement"]],
    rownames(rna$obs),
    method
  )
  list(
    embedding = result,
    graph_vertices = runner_read_json(file.path(
      workdir,
      "result.json"
    ))$graph_vertices
  )
}
