benchmark_genome <- function(x) {
  validate_scalar_string(x, "genome")
  switch(
    tolower(x),
    grch38 = ,
    hg38 = "hg38",
    grch37 = ,
    hg19 = "hg19",
    grcm38 = ,
    mm10 = "mm10",
    grcm39 = ,
    mm39 = "mm39",
    tolower(x)
  )
}

benchmark_range_genome <- function(x) {
  check_r("GenomicRanges", install = FALSE, strict = TRUE, verbose = FALSE)
  imports <- names(getNamespaceImports("GenomicRanges"))
  package <- if ("Seqinfo" %in% imports) "Seqinfo" else "GenomeInfoDb"
  genome <- getExportedValue(package, "genome")
  unique(stats::na.omit(as.character(genome(x))))
}

benchmark_coordinate_system <- function(..., fallback = NULL) {
  declarations <- unlist(
    lapply(list(...), function(x) {
      c(
        if (inherits(x, "GRanges")) "1-based-closed",
        if (is.list(x)) as.character(x[["coordinate_system"]]),
        attr(x, "coordinate_system", exact = TRUE)
      )
    }),
    use.names = FALSE
  )
  if (!length(declarations)) {
    declarations <- fallback
  }
  if (!length(declarations)) {
    return(NULL)
  }
  declared <- unique(gsub("[[:space:]]+", "-", declarations))
  if (length(declared) != 1L || anyNA(declared)) {
    stop("Conflicting coordinate systems in genomic intervals.", call. = FALSE)
  }
  if (!declared %in% c("1-based-closed", "0-based-half-open")) {
    stop(
      "Unsupported coordinate_system. Use '1-based-closed' or '0-based-half-open'.",
      call. = FALSE
    )
  }
  declared
}

benchmark_interval_frame <- function(
  x,
  genome = NULL,
  coordinate_system = NULL,
  cell_specific = FALSE
) {
  coordinate_system <- benchmark_coordinate_system(
    x,
    fallback = coordinate_system
  )
  native_ranges <- inherits(x, "GRanges")
  if (native_ranges) {
    native <- benchmark_range_genome(x)
    if (length(native) > 1L) {
      stop("Multiple genome builds in a single range object.", call. = FALSE)
    }
    if (length(native)) {
      if (
        !is.null(genome) && benchmark_genome(genome) != benchmark_genome(native)
      ) {
        stop("Genome build mismatch.", call. = FALSE)
      }
      genome <- native
    }
    coordinate_system <- "1-based-closed"
    x <- as.data.frame(x)
  }
  if (is.character(x) && !length(x)) {
    x <- data.frame(
      chr = character(),
      start = integer(),
      end = integer(),
      peak = character()
    )
  }
  if (is.character(x)) {
    pieces <- regmatches(x, regexec("^(.+)[:-]([0-9]+)-([0-9]+)$", x))
    if (any(lengths(pieces) != 4L)) {
      stop("Expected chromosome, start and end positions.", call. = FALSE)
    }
    z <- do.call(rbind, pieces)
    x <- data.frame(
      chr = z[, 2L],
      start = as.numeric(z[, 3L]),
      end = as.numeric(z[, 4L]),
      peak = x
    )
  }
  if (!is.data.frame(x)) {
    stop("Supply a genomic interval table or GRanges.", call. = FALSE)
  }
  if ("genome" %in% names(x) && nrow(x)) {
    declared <- unique(as.character(x$genome))
    if (
      length(declared) != 1L ||
        (!is.null(genome) &&
          benchmark_genome(declared) != benchmark_genome(genome))
    ) {
      stop("Genome build mismatch within the interval table.", call. = FALSE)
    }
    genome <- declared
  }
  if (is.null(genome)) {
    stop("Specify the genome build for genomic evaluation.", call. = FALSE)
  }
  if (is.null(coordinate_system)) {
    stop(
      "Specify coordinate_system as '1-based-closed' or '0-based-half-open'.",
      call. = FALSE
    )
  }
  system <- coordinate_system
  chr <- x[["chr"]] %||%
    x[["seqnames"]] %||%
    x[["chromosome"]] %||%
    x[["chrom"]]
  if (is.null(chr) || !all(c("start", "end") %in% names(x))) {
    stop("Missing chromosome or interval bounds.", call. = FALSE)
  }
  chr <- sub("^chr", "", as.character(chr), ignore.case = TRUE)
  chr[chr %in% c("M", "MT")] <- "MT"
  if (anyNA(chr) || any(!nzchar(trimws(chr))) || any(grepl("[\t\r\n]", chr))) {
    stop("Missing or invalid chromosome.", call. = FALSE)
  }
  for (key in c("start", "end")) {
    v <- x[[key]]
    if (
      !is.numeric(v) ||
        any(!is.finite(v)) ||
        any(v < 0 | v > .Machine$integer.max | v != floor(v))
    ) {
      stop(
        "Interval coordinates must be finite non-negative integers.",
        call. = FALSE
      )
    }
  }
  x$start <- as.numeric(x$start) + as.integer(system == "0-based-half-open")
  x$end <- as.numeric(x$end)
  if (any(x$start < 1 | x$end < x$start)) {
    stop("Invalid genomic interval or coordinate system.", call. = FALSE)
  }
  x$chr <- chr
  if (cell_specific) {
    cell <- x[["cell"]] %||% x[["cell_id"]]
    if (
      is.null(cell) ||
        anyNA(cell) ||
        any(!nzchar(as.character(cell))) ||
        any(grepl("[\t\r\n]", cell))
    ) {
      stop("Each segment needs a cell identifier.", call. = FALSE)
    }
    x$cell <- as.character(cell)
    x$group <- paste(x$cell, chr, sep = "\t", recycle0 = TRUE)
  } else {
    x$group <- chr
  }
  if (anyDuplicated(x[, c("group", "start", "end"), drop = FALSE])) {
    stop("Duplicate genomic intervals.", call. = FALSE)
  }
  x$width <- x$end - x$start + 1
  x <- x[order(x$group, x$start, x$end, method = "radix"), , drop = FALSE]
  rownames(x) <- NULL
  if (cell_specific && nrow(x) > 1L) {
    i <- seq_len(nrow(x) - 1L)
    if (any(x$group[i] == x$group[i + 1L] & x$end[i] >= x$start[i + 1L])) {
      stop("Overlapping segments for one cell and chromosome.", call. = FALSE)
    }
  }
  if ("coordinate_system" %in% names(x)) {
    x$coordinate_system <- rep("1-based-closed", nrow(x))
  }
  attr(x, "coordinate_system") <- "1-based-closed"
  attr(x, "genome") <- benchmark_genome(genome)
  x
}

benchmark_interval_hits <- function(pred, truth) {
  if (!identical(attr(pred, "genome"), attr(truth, "genome"))) {
    stop("Genome build mismatch.", call. = FALSE)
  }
  check_r("IRanges", install = FALSE, strict = TRUE, verbose = FALSE)
  find_overlaps <- getExportedValue("IRanges", "findOverlaps")
  intervals <- get_namespace_fun("IRanges", "IRanges")
  p <- split(seq_len(nrow(pred)), pred$group)
  t <- split(seq_len(nrow(truth)), truth$group)
  rows <- lapply(intersect(names(p), names(t)), function(group) {
    a <- p[[group]]
    b <- t[[group]]
    hits <- find_overlaps(
      intervals(pred$start[a], pred$end[a]),
      intervals(truth$start[b], truth$end[b])
    )
    if (!length(hits)) {
      return(NULL)
    }
    i <- a[S4Vectors::queryHits(hits)]
    j <- b[S4Vectors::subjectHits(hits)]
    common <- pmin(pred$end[i], truth$end[j]) -
      pmax(pred$start[i], truth$start[j]) +
      1
    data.frame(
      predicted = i,
      reference = j,
      overlap = common,
      iou = common / (pred$width[i] + truth$width[j] - common)
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(
      predicted = integer(),
      reference = integer(),
      overlap = numeric(),
      iou = numeric()
    )
  }
  out
}

benchmark_interval_matching <- function(pred, truth, min_overlap) {
  benchmark_assert_number(min_overlap, "min_overlap", lower = 0, upper = 1)
  hits <- benchmark_interval_hits(pred, truth)
  hits <- hits[hits$iou >= min_overlap, , drop = FALSE]
  if (nrow(hits)) {
    m <- Matrix::sparseMatrix(
      i = hits$predicted,
      j = hits$reference,
      dims = c(nrow(pred), nrow(truth)),
      x = 1 + hits$iou / (min(nrow(pred), nrow(truth)) + 1)
    )
    g <- igraph::graph_from_biadjacency_matrix(m, weighted = TRUE)
    match <- igraph::max_bipartite_match(g, eps = 1e-12)$matching[seq_len(nrow(
      pred
    ))] -
      nrow(pred)
    hits <- hits[
      !is.na(match[hits$predicted]) &
        match[hits$predicted] == hits$reference,
      ,
      drop = FALSE
    ]
  }
  rates <- benchmark_confusion_rates(nrow(hits), nrow(pred), nrow(truth))
  list(
    summary = c(
      rates,
      mean_IoU = if (nrow(truth)) sum(hits$iou) / nrow(truth) else NA_real_
    ),
    hits = hits
  )
}
