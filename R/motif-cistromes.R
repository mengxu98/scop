peak_motif_matches <- function(peaks, pfm, genome) {
  if (is.null(pfm) || is.null(genome)) {
    stop("Supply pfm and genome for motif matching.")
  }
  b <- scenic_parse_genomic_region(peaks)
  if (
    anyNA(b) ||
      any(
        b$start < 0 |
          b$end <= b$start |
          b$start != floor(b$start) |
          b$end != floor(b$end)
      )
  ) {
    stop("Invalid zero-based peak intervals.")
  }
  gr <- GenomicRanges::GRanges(
    b$seqnames,
    IRanges::IRanges(b$start + 1L, b$end)
  )
  names(gr) <- peaks
  result <- motifmatchr::matchMotifs(pfm, gr, genome = genome, out = "matches")
  hits <- motifmatchr::motifMatches(result)
  rownames(hits) <- peaks
  hits
}

motif_cistromes <- function(prior, peaks) {
  hits <- prior[["hits"]]
  if (is.null(hits)) {
    hits <- peak_motif_matches(peaks, prior[["pfm"]], prior[["genome"]])
  } else if (!is.null(prior[["pfm"]]) || !is.null(prior[["genome"]])) {
    stop("Supply either motif hits or pfm and genome.")
  }
  map <- prior[["motif_to_tf"]]
  valid <- function(x) {
    length(x) && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
  }
  if (
    !valid(rownames(hits)) ||
      !valid(colnames(hits)) ||
      !valid(rownames(map)) ||
      !valid(colnames(map))
  ) {
    stop("Expected unique region, motif and TF names.")
  }
  selected <- which(colnames(hits) %in% rownames(map))
  if (!length(selected)) {
    stop("No matching motif IDs.")
  }
  regions <- which(
    sub(":", "-", rownames(hits), fixed = TRUE) %in%
      sub(":", "-", peaks, fixed = TRUE)
  )
  if (!length(regions)) {
    stop("No matching peak IDs.")
  }
  binary <- function(x) {
    if (any(!is.finite(x@x) | x@x < 0)) {
      stop("Invalid motif weights.")
    }
    x@x <- as.numeric(x@x > 0)
    Matrix::drop0(x)
  }
  result <- NULL
  for (cols in split(selected, ceiling(seq_along(selected) / 256L))) {
    h <- binary(disk_ensure_dgc(hits, features = regions, cells = cols))
    m <- binary(disk_ensure_dgc(
      map,
      features = match(colnames(h), rownames(map))
    ))
    links <- h %*% m
    result <- if (is.null(result)) links else result + links
  }
  binary(result)
}
