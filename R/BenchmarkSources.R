benchmark_data_sources <- function(dataset, task) {
  if (dataset == "sc_mixology") {
    prefix <- "https://raw.githubusercontent.com/LuyiTian/sc_mixology/7d00ffb0bd043467f365a9358d7312f294f13c9f/data/csv/"
    keys <- c(
      "cellmix1.count.csv.gz" = "2314388ff780a38ac75283725dfd0251c0c59daa0923f7ec887047d5c627de81",
      "cellmix1.metadata.csv.gz" = "57aaba0d4e62c9c5c681351faaf53357dc35d61f3cdffb1257d49a93b769b9a0",
      "cellmix2.count.csv.gz" = "036373ee198547186101d4d12bd25a4e83ca0949b49e00ac07c924d11cd82da1",
      "cellmix2.metadata.csv.gz" = "1bc1b7ecc7420e4d0f53c3f5ffa3c80f03f7c030088f1730439948fdefe924d0",
      "sc_10x.count.csv.gz" = "13e0b34091e5e81015852ee97575d12264603cabd2a48f53a4ac602f92edc7f4",
      "sc_10x.metadata.csv.gz" = "ac2789479cb757d38c92beb642420710b6fe31f9da4c136eb1aca87fc0beb3f3",
      "sc_celseq2.count.csv.gz" = "a82aa89b8995aed412f4260c0adb343967e33a801af6f2e0aa647c1d897a5a21",
      "sc_celseq2.metadata.csv.gz" = "78429916bac394d92d8c972059a8f195c5479ce578da04f1eb3ba599585ef3d9",
      "sc_dropseq.count.csv.gz" = "98c0bb6a9fbf4b93967ef82cef9985d7691cf59a31dc5b0b3699f70ed1a0fd08",
      "sc_dropseq.metadata.csv.gz" = "4c48f3e13778e89192d9861095bc102cc0deb9eba1a7f47a093f5a058ce1aa6a"
    )
    keep <- if (task == "deconvolution") {
      grepl("^(cellmix|sc_celseq2)", names(keys))
    } else {
      startsWith(names(keys), "sc_")
    }
    keys <- keys[keep]
  } else if (dataset == "GSE70630") {
    prefix <- "https://raw.githubusercontent.com/broadinstitute/infercnv/1def6c930335d00ddf251474abb0a31a1c74b0da/inst/extdata/"
    keys <- c(
      "oligodendroglioma_annotations_downsampled.txt" = "345493e0686d75418427e9c4401f3f7bbb55ae3f61deee074ccee8882dc4dc63",
      "oligodendroglioma_expression_downsampled.counts.matrix.gz" = "7b7c618e6b03d589ea36979b074d0b83e127dcaa01e059ba38f73900e7609ba3"
    )
  } else if (dataset == "pbmc_facs") {
    keys <- c(
      "b_cells_filtered_gene_bc_matrices.tar.gz" = "fdc8a77c9bfc0e78c378850df5caa77cf54352c3e6f82eea8acc35032089a622",
      "cd14_monocytes_filtered_gene_bc_matrices.tar.gz" = "dcdc45e252a838b46c4d3672647218602f817904fc933ae12178ba9a3fa48b99",
      "cd56_nk_filtered_gene_bc_matrices.tar.gz" = "17765693a1a67ce4e3b069c415d348702029a13a9dbc19885433397140cb5e00"
    )
    prefix <- paste0(
      "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/",
      sub("_filtered.*", "", names(keys)),
      "/"
    )
  } else if (dataset == "panc8_sub" && task == "grn") {
    prefix <- "https://raw.githubusercontent.com/bioinfonerd/Transcription-Factor-Databases/4e9135991d4357d88d85e6bddd371809b718ca65/Ttrust_v2/"
    keys <- c(
      "trrust_rawdata.human.tsv" = "9b909319ccc8e36588b5a1bd3640e0dfba03936c6fc154cc4304d742bec11bed"
    )
  } else {
    return(NULL)
  }
  data.frame(
    file = names(keys),
    sha256 = unname(keys),
    url = paste0(prefix, names(keys)),
    stringsAsFactors = FALSE
  )
}

benchmark_verify_file <- function(path, expected) {
  if (!file.exists(path) || dir.exists(path)) {
    stop("Missing benchmark source file: ", path, ".", call. = FALSE)
  }
  if (
    !identical(unname(expected), digest::digest(file = path, algo = "sha256"))
  ) {
    stop(
      "SHA-256 mismatch for ",
      basename(path),
      ". Restore the original file or refresh the cache.",
      call. = FALSE
    )
  }
  normalizePath(path, mustWork = TRUE)
}

benchmark_source_file <- function(
  source,
  data_dir,
  cache_dir,
  offline,
  db_update,
  verbose
) {
  file <- source$file
  if (!is.null(data_dir)) {
    if (
      is.list(data_dir) || length(data_dir) > 1L || !is.null(names(data_dir))
    ) {
      if (
        is.null(names(data_dir)) ||
          anyDuplicated(names(data_dir)) ||
          !file %in% names(data_dir)
      ) {
        stop("Missing local path for ", file, ".", call. = FALSE)
      }
      data_dir <- data_dir[[file]]
    }
    validate_scalar_string(data_dir, "data_dir")
    path <- if (dir.exists(data_dir)) file.path(data_dir, file) else data_dir
    if (!identical(basename(path), file)) {
      stop("Expected local file ", file, ".", call. = FALSE)
    }
    return(benchmark_verify_file(path, source$sha256))
  }
  dir <- file.path(cache_dir, source$sha256)
  path <- file.path(dir, file)
  if (!db_update && file.exists(path)) {
    return(benchmark_verify_file(path, source$sha256))
  }
  if (offline) {
    stop("Offline source is absent: ", file, ".", call. = FALSE)
  }
  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(dir)) {
    stop("Cannot create the benchmark cache directory.", call. = FALSE)
  }
  tmp <- tempfile(pattern = paste0(file, "."), tmpdir = dir, fileext = ".part")
  on.exit(unlink(tmp), add = TRUE)
  old <- options(timeout = max(600, getOption("timeout", 60)))
  on.exit(options(old), add = TRUE)
  status <- utils::download.file(source$url, tmp, mode = "wb", quiet = !verbose)
  if (status != 0L) {
    stop("Failed to download ", file, ".", call. = FALSE)
  }
  benchmark_verify_file(tmp, source$sha256)
  if (
    file.exists(path) &&
      identical(digest::digest(file = path, algo = "sha256"), source$sha256)
  ) {
    return(normalizePath(path))
  }
  if (!file.rename(tmp, path)) {
    stop("Cannot store verified file ", file, ".", call. = FALSE)
  }
  benchmark_verify_file(path, source$sha256)
}

benchmark_data_files <- function(
  dataset,
  task,
  version,
  data_dir,
  cache_dir,
  offline,
  db_update,
  verbose
) {
  sources <- benchmark_data_sources(dataset, task)
  if (is.null(sources)) {
    if (!is.null(data_dir) || db_update) {
      stop("This dataset uses only the installed package data.", call. = FALSE)
    }
    return(NULL)
  }
  cache_dir <- cache_dir %||%
    file.path(tools::R_user_dir("scop", "data"), "benchmark")
  validate_scalar_string(cache_dir, "cache_dir")
  location <- file.path(cache_dir, dataset, version)
  paths <- vapply(
    seq_len(nrow(sources)),
    function(i) {
      benchmark_source_file(
        sources[i, , drop = FALSE],
        data_dir,
        location,
        offline,
        db_update,
        verbose
      )
    },
    character(1)
  )
  structure(paths, names = sources$file, sources = sources)
}

benchmark_normalize_cells <- function(x) {
  assay <- SeuratObject::DefaultAssay(x)
  counts <- GetAssayData5(x, assay = assay, layer = "counts")
  SeuratObject::LayerData(
    x,
    assay = assay,
    layer = "data"
  ) <- if (is_disk_matrix(counts)) {
    thismatrix::normalize_disk_matrix(counts)
  } else {
    Seurat::NormalizeData(
      counts,
      normalization.method = "LogNormalize",
      scale.factor = 10000,
      verbose = FALSE
    )
  }
  x
}

benchmark_annotation_data <- function(x, y, samples, metadata, qc = list()) {
  if (
    !identical(colnames(x), samples$unit_id) || !setequal(names(y), colnames(x))
  ) {
    stop("Unaligned annotation inputs.", call. = FALSE)
  }
  y <- y[colnames(x)]
  if (anyNA(y) || any(!nzchar(trimws(y)))) {
    stop("Missing annotation labels.", call. = FALSE)
  }
  train <- samples$unit_id[samples$role == "train"]
  validate <- samples$unit_id[samples$role == "validation"]
  test <- samples$unit_id[samples$role == "test"]
  x <- benchmark_normalize_cells(x)
  metadata$preprocessing <- "Keep the source matrix in counts. Log-normalize each cell separately at scale 10000 for the data layer."
  ref <- x[, train]
  ref$label <- y[train]
  qc$unseen_classes <- setdiff(unique(y[test]), unique(y[train]))
  benchmark_dataset(
    x[, test],
    c("Majority", "SciBet", "KNNPredict"),
    list(
      gold_standard = y[test],
      reference = ref,
      reference_label = "label",
      method_params = list(KNNPredict = list(feature_source = "ref"))
    ),
    samples,
    metadata,
    validation = if (length(validate)) {
      list(object = x[, validate], gold_standard = y[validate])
    },
    qc = qc
  )
}

benchmark_integration_data <- function(x, y, samples, metadata, qc = list()) {
  if (!identical(colnames(x), samples$unit_id)) {
    stop("Unaligned integration inputs.", call. = FALSE)
  }
  samples$role <- "test"
  x$batch <- samples$batch
  x$label <- y[colnames(x)]
  metadata$split_definition <- "All cells enter one unsupervised fit. Use batch and withheld labels for evaluation."
  metadata$evaluation_scope <- "Batch mixing and label conservation on the same set of cells."
  metadata$independence <- "Transductive evaluation without a held-out cohort."
  metadata$public_comparison <- FALSE
  benchmark_dataset(
    x,
    c("Uncorrected", "Harmony"),
    list(
      batch = "batch",
      celltype = "label",
      nHVF = 1000L,
      linear_reduction_dims = 30L,
      linear_reduction_dims_use = 1:20,
      retain_predictions = TRUE
    ),
    samples,
    metadata,
    qc = qc
  )
}

benchmark_read_mixology <- function(prefix, paths) {
  f <- function(kind) {
    utils::read.csv(
      paths[[paste0(prefix, ".", kind, ".csv.gz")]],
      row.names = 1,
      check.names = FALSE
    )
  }
  x <- f("count")
  obs <- f("metadata")
  if (anyDuplicated(colnames(x)) || !setequal(colnames(x), rownames(obs))) {
    stop("Inconsistent mixture IDs.", call. = FALSE)
  }
  obs <- obs[colnames(x), , drop = FALSE]
  original <- nrow(obs)
  cells <- startsWith(prefix, "sc_")
  if (cells) {
    keep <- !obs$outliers &
      obs$demuxlet_cls == "SNG" &
      !is.na(obs$cell_line_demuxlet)
  } else {
    types <- c("H1975", "H2228", "HCC827")
    keep <- !obs$outliers &
      obs$poor_quality == "NO" &
      rowSums(obs[, types, drop = FALSE]) == 9L
  }
  if (anyNA(keep) || !any(keep)) {
    stop("No valid QC decision for ", prefix, ".", call. = FALSE)
  }
  obs <- obs[keep, , drop = FALSE]
  x <- Matrix::Matrix(
    as.matrix(x[startsWith(rownames(x), "ENSG"), keep, drop = FALSE]),
    sparse = TRUE
  )
  if (any(Matrix::colSums(x) <= 0) || any(matrix_values(x) < 0)) {
    stop("Invalid count matrix for ", prefix, ".", call. = FALSE)
  }
  ids <- paste(prefix, rownames(obs), sep = "-")
  colnames(x) <- ids
  rownames(obs) <- ids
  list(
    x = x,
    obs = obs,
    source = prefix,
    original = original,
    dropped = original - nrow(obs)
  )
}

benchmark_mixology_data <- function(task, paths) {
  mixtures <- task == "deconvolution"
  protocols <- if (mixtures) {
    c("sc_celseq2", "cellmix1", "cellmix2")
  } else {
    c("sc_celseq2", "sc_dropseq", "sc_10x")
  }
  input <- lapply(protocols, benchmark_read_mixology, paths = paths)
  features <- Reduce(intersect, lapply(input, function(z) rownames(z$x)))
  m <- do.call(cbind, lapply(input, function(z) z$x[features, , drop = FALSE]))
  if (!length(features) || any(Matrix::colSums(m) == 0)) {
    stop("Empty library after matching gene IDs.", call. = FALSE)
  }
  batch <- rep(protocols, vapply(input, function(z) ncol(z$x), integer(1)))
  roles <- ifelse(
    batch == "sc_celseq2",
    "train",
    ifelse(batch == "sc_dropseq", "validation", "test")
  )
  samples <- benchmark_sample_table(
    colnames(m),
    sample_id = batch,
    batch = batch,
    role = roles
  )
  qc <- list(
    input_units = stats::setNames(
      vapply(input, function(z) z$original, integer(1)),
      protocols
    ),
    excluded = stats::setNames(
      vapply(input, function(z) z$dropped, integer(1)),
      protocols
    ),
    filter = if (mixtures) {
      "Singlet reference and high-quality mixtures containing exactly nine cells."
    } else {
      "Non-outlier genotype singlets."
    },
    features = "Intersection of measured Ensembl gene identifiers, without spike-ins."
  )
  metadata <- list(
    species = "Homo_sapiens",
    tissue = "Lung adenocarcinoma cell lines",
    technology = if (mixtures) {
      "CEL-Seq2 and two cell-mixing plates"
    } else {
      "CEL-Seq2, Drop-seq, 10x Chromium"
    },
    modality = if (mixtures) "scRNA and physical cell mixtures" else "scRNA",
    reference_genome = "Ensembl gene IDs, no coordinates used",
    input_description = "Published count matrices from H1975, H2228 and HCC827.",
    ground_truth = "Genotype-based demuxlet singlets. Cell-line identities inferred from variants.",
    split_definition = "CEL-Seq2 reference, Drop-seq validation and 10x test.",
    evaluation_scope = "Cell-line identification across technologies.",
    source = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118767",
    license = "MIT for sc_mixology repository. Original data from GEO GSE118767. Download from the source.",
    citation = "Tian et al. (2019), doi:10.1038/s41592-019-0425-8",
    evidence = "genotype_assignment",
    independence = "Separate platforms share the same three cell lines.",
    limitations = "Genotype assignment can be imperfect. Three cell lines cannot establish tissue generalization.",
    public_comparison = TRUE
  )
  if (!mixtures) {
    object <- SeuratObject::CreateSeuratObject(
      counts = m,
      project = "Mixology",
      names.delim = ":"
    )
    y <- stats::setNames(
      unlist(
        lapply(input, function(z) as.character(z$obs$cell_line_demuxlet)),
        use.names = FALSE
      ),
      colnames(m)
    )
    if (task == "integration") {
      return(benchmark_integration_data(object, y, samples, metadata, qc))
    }
    return(benchmark_annotation_data(object, y, samples, metadata, qc))
  }
  types <- c("H1975", "H2228", "HCC827")
  train <- samples$role == "train"
  ref <- SeuratObject::CreateSeuratObject(
    counts = m[, train, drop = FALSE],
    project = "Reference",
    names.delim = ":"
  )
  ref$label <- input[[1]]$obs$cell_line_demuxlet
  truth <- as.matrix(do.call(
    rbind,
    lapply(input[-1L], function(z) z$obs[, types, drop = FALSE])
  )) /
    9
  object <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = m[, !train, drop = FALSE])
  )
  if (!identical(rownames(truth), colnames(object))) {
    stop("Unaligned plate compositions.", call. = FALSE)
  }
  metadata$ground_truth <- "Recorded physical cell counts per well divided by nine, independent of RNA output."
  metadata$split_definition <- "Separate CEL-Seq2 single-cell reference. Both nine-cell mixture plates are test samples."
  metadata$evaluation_scope <- "Recovery of cell fractions in physical mixtures."
  metadata$independence <- "Reference cells and mixture wells measured separately. Cell lines shared."
  metadata$limitations <- "The plates are technical replicates. RNA fractions and cell fractions may differ."
  metadata$evidence <- "known_cell_counts"
  benchmark_dataset(
    object,
    c("Mean", "NNLS"),
    list(gold_standard = truth, reference = ref, reference_label = "label"),
    samples,
    metadata,
    qc = qc
  )
}

benchmark_read_facs <- function(path, n) {
  root <- tempfile("facs-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  files <- file.path(
    "filtered_matrices_mex",
    "hg19",
    c("matrix.mtx", "genes.tsv", "barcodes.tsv")
  )
  status <- utils::untar(path, files = files, exdir = root)
  if (!all(file.exists(file.path(root, files))) || isTRUE(status != 0L)) {
    stop("Incomplete FACS source matrix.", call. = FALSE)
  }
  m <- Matrix::readMM(file.path(root, files[1L]))
  symbols <- utils::read.delim(
    file.path(root, files[2L]),
    header = FALSE,
    quote = "",
    stringsAsFactors = FALSE
  )
  barcodes <- readLines(file.path(root, files[3L]))
  if (
    nrow(m) != nrow(symbols) ||
      ncol(m) != length(barcodes) ||
      anyDuplicated(barcodes) ||
      anyDuplicated(symbols[[1L]])
  ) {
    stop("Invalid feature identifiers or barcodes.", call. = FALSE)
  }
  dimnames(m) <- list(symbols[[1L]], barcodes)
  cells <- which(Matrix::colSums(m) > 0)
  if (is.finite(n) && n > length(cells)) {
    stop("Not enough cells for the requested sample size.", call. = FALSE)
  }
  selected <- cells[sample.int(length(cells), min(n, length(cells)))]
  list(
    counts = methods::as(m[, selected, drop = FALSE], "CsparseMatrix"),
    original = ncol(m)
  )
}

benchmark_facs_data <- function(paths, n) {
  benchmark_assert_number(
    n,
    "cells_per_class",
    lower = 10,
    allow_infinite = TRUE
  )
  if (is.finite(n)) {
    benchmark_assert_number(
      n,
      "cells_per_class",
      integer = TRUE,
      upper = .Machine$integer.max
    )
  }
  gates <- c(b_cells = "CD19+", cd14_monocytes = "CD14+", cd56_nk = "CD56+")
  input <- lapply(paths, benchmark_read_facs, n = n)
  features <- rownames(input[[1L]]$counts)
  if (
    !all(vapply(
      input,
      function(z) identical(rownames(z$counts), features),
      logical(1)
    ))
  ) {
    stop("Inconsistent FACS feature spaces.", call. = FALSE)
  }
  total <- vapply(input, function(z) ncol(z$counts), integer(1))
  m <- do.call(cbind, unname(lapply(input, function(z) z$counts)))
  group <- rep(sub("_filtered.*", "", names(paths)), total)
  roles <- unlist(
    lapply(total, function(n) {
      cut <- floor(c(.6, .8) * n)
      rep(c("train", "validation", "test"), diff(c(0, cut, n)))
    }),
    use.names = FALSE
  )
  index <- sample.int(ncol(m))
  ids <- sprintf("cell%06d", seq_along(index))
  samples <- benchmark_sample_table(
    ids,
    sample_id = group[index],
    batch = group[index],
    role = roles[index],
    barcode = colnames(m)[index]
  )
  m <- m[, index, drop = FALSE]
  colnames(m) <- ids
  x <- SeuratObject::CreateSeuratObject(counts = m, project = "PBMC")
  y <- stats::setNames(unname(gates[group[index]]), ids)
  metadata <- list(
    species = "Homo_sapiens",
    tissue = "Peripheral blood",
    technology = "10x Chromium 3' v1",
    modality = "scRNA",
    reference_genome = "hg19",
    input_description = "Three purified PBMC populations from Cell Ranger 1.1.0.",
    ground_truth = "Library of origin from CD19+, CD14+ or CD56+ purified populations.",
    split_definition = "Random 60/20/20 train, validation and test partition within each gate.",
    evaluation_scope = "Identification of sorted populations in held-out cells.",
    source = "https://www.10xgenomics.com/datasets/cd-19-plus-b-cells-1-standard-1-1-0",
    license = "10x Genomics, CC BY 4.0. Cite each original dataset.",
    citation = "Zheng et al. (2017), doi:10.1038/ncomms14049",
    evidence = "purified_population",
    independence = "Sorting is external to expression analysis. Training and test cells share libraries.",
    limitations = "Library and gate are confounded. Gates can contain impurities. This split cannot measure transfer across batches or donors.",
    public_comparison = TRUE
  )
  benchmark_annotation_data(
    x,
    y,
    samples,
    metadata,
    list(
      original = vapply(input, function(z) z$original, integer(1)),
      selected = total
    )
  )
}

benchmark_glioma_data <- function(paths) {
  labels <- utils::read.delim(
    paths[["oligodendroglioma_annotations_downsampled.txt"]],
    header = FALSE,
    stringsAsFactors = FALSE
  )
  counts <- utils::read.delim(
    paths[["oligodendroglioma_expression_downsampled.counts.matrix.gz"]],
    row.names = 1,
    check.names = FALSE
  )
  if (
    anyDuplicated(labels[[1]]) ||
      anyDuplicated(colnames(counts)) ||
      !setequal(labels[[1]], colnames(counts))
  ) {
    stop("Mismatched GSE70630 annotations.", call. = FALSE)
  }
  original <- labels[[1L]]
  donor <- sub("_.*", "", original)
  normal <- !startsWith(labels[[2L]], "malignant_")
  train <- rep(FALSE, length(original))
  for (stratum in split(which(normal), donor[normal])) {
    n <- floor(length(stratum) * 2 / 3)
    train[stratum[sample.int(length(stratum), n)]] <- TRUE
  }
  order <- sample.int(length(original))
  original <- original[order]
  donor <- donor[order]
  train <- train[order]
  normal <- normal[order]
  m <- Matrix::Matrix(
    as.matrix(counts[, original, drop = FALSE]),
    sparse = TRUE
  )
  ids <- sprintf("cell%04d", seq_along(original))
  colnames(m) <- ids
  x <- SeuratObject::CreateSeuratObject(counts = m, project = "GSE70630")
  x <- benchmark_normalize_cells(x)
  x$role <- ifelse(train, "reference", "query")
  truth <- stats::setNames(ifelse(normal, "diploid", "aneuploid"), ids)
  samples <- benchmark_sample_table(
    ids,
    sample_id = donor,
    donor_id = donor,
    batch = donor,
    role = ifelse(train, "train", "test"),
    source_id = original
  )
  metadata <- list(
    species = "Homo_sapiens",
    tissue = "Oligodendroglioma",
    technology = "Plate-based scRNA-seq",
    modality = "scRNA",
    reference_genome = "Gene symbols mapped to hg38 by the CNV runner",
    input_description = "inferCNV downsampled non-integer expression matrix, normalized for the expression assay.",
    ground_truth = "Published malignant and non-malignant groups used as proxies for copy-number state.",
    split_definition = "Reserve two thirds of non-malignant cells within donor for reference. Evaluate remaining cells only.",
    evaluation_scope = "Agreement with proxy cell states. No segment or DNA truth.",
    source = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70630",
    license = "Original GEO submission terms. Download the Broad Institute inferCNV example from source.",
    citation = "Tirosh et al. (2016), doi:10.1038/nature20123",
    evidence = "proxy",
    independence = "Malignancy labels may themselves depend on inferred CNV.",
    limitations = "Not DNA validation. Reference and test can share donors. The matrix is not raw UMI counts."
  )
  benchmark_dataset(
    x,
    c("ReferenceState", "fastCNV"),
    list(
      gold_standard = truth[!train],
      reference.by = "role",
      reference = "reference",
      genome = "hg38"
    ),
    samples,
    metadata,
    qc = list(n_normal = sum(normal), n_malignant = sum(!normal))
  )
}
