# SCEVAN 1.0.3 obtains reference cells from a standardized, pre-filtered
# expression table. Reuse its own preprocessing and top-30 decision, passing
# the same surviving references back to the unmodified inference pipeline.
scevan_reference_cells <- function(fun, args) {
  if (!all(c("count_mtx", "norm_cell", "SCEVANsignatures") %in% names(formals(fun))) ||
    length(args$norm_cell) || length(args$AdditionalGeneSets) ||
    isFALSE(args$SCEVANsignatures) || !identical(args$organism, "human") ||
    utils::packageVersion("SCEVAN") != "1.0.3" ||
    utils::packageVersion("yaGST") != "2017.8.25") {
    return(NULL)
  }
  preprocess <- get_namespace_fun("SCEVAN", "preprocessingMtx")
  signatures <- get_namespace_fun("SCEVAN", "geneSet")
  classify <- get_namespace_fun("SCEVAN", "top30classification")
  # pipelineCNA prints the same filtering report when it fits the model.
  invisible(utils::capture.output(processed <- preprocess(
    count_mtx = args$count_mtx,
    sample = args$sample,
    ngenes_chr = args$ngenes_chr %||% 5,
    perc_genes = (args$perc_genes %||% 10) / 100,
    par_cores = args$par_cores,
    findConfident = FALSE,
    organism = args$organism
  )))
  keep_cells <- colnames(processed$count_mtx_norm)
  counts <- processed$count_mtx
  rm(processed)
  scores <- scevan_mww_scores(counts, signatures)
  if (is.null(scores)) {
    return(NULL)
  }
  labels <- classify(
    NES = scores$NES,
    pValue = scores$pValue,
    FDR = scores$FDR,
    pval_filter = TRUE,
    fdr_filter = TRUE,
    pval_cutoff = 1e-10,
    nes_cutoff = 1,
    nNES = 1
  )
  intersect(names(labels), keep_cells)
}

# yaGST's two-sided Mann-Whitney comparisons all use the same full set of
# standardized genes for one cell. Share ranks and the tie adjustment across
# signatures. NULL leaves nonstandard or exact-test cases to the backend.
scevan_mww_scores <- function(counts, signatures) {
  means <- rowMeans(counts)
  sds <- apply(counts, 1L, stats::sd)
  if (any(!is.finite(sds)) || any(!is.finite(means))) {
    return(NULL)
  }
  # SCEVAN's sort() removes NaN values from constant genes.
  keep <- sds > 0
  genes <- rownames(counts)[keep]
  if (anyDuplicated(genes) || is.null(genes)) {
    return(NULL)
  }
  indices <- lapply(signatures, function(x) {
    idx <- match(x, genes, nomatch = 0L)
    idx[idx > 0L]
  })
  indices <- indices[lengths(indices) >= 5L]
  n <- as.double(length(genes))
  m <- as.double(lengths(indices))
  if (length(indices) < 2L || any(n - m < 50) ||
    any(vapply(indices, anyDuplicated, integer(1)) > 0L)) {
    return(NULL)
  }
  means <- means[keep]
  sds <- sds[keep]
  cross <- m * (n - m)
  nes <- p <- matrix(
    0, length(indices), ncol(counts),
    dimnames = list(names(indices), colnames(counts))
  )
  for (i in seq_len(ncol(counts))) {
    values <- (counts[keep, i] - means) / sds
    ranks <- rank(values, ties.method = "average")
    # Average ranks are integers or half-integers.
    ties <- tabulate(2 * ranks)
    adjusted <- (n + 1) - sum(ties^3 - ties) / (n * (n - 1))
    if (adjusted <= 0) {
      return(NULL)
    }
    u <- vapply(indices, function(idx) sum(ranks[idx]), numeric(1)) - m * (m + 1) / 2
    centered <- u - cross / 2
    z <- (centered - sign(centered) * 0.5) / sqrt(cross / 12 * adjusted)
    p[, i] <- 2 * stats::pnorm(-abs(z))
    effect <- u / m / (n - m)
    nes[, i] <- log2(effect / (1 - effect))
  }
  if (any(!is.finite(nes)) || any(!is.finite(p))) {
    return(NULL)
  }
  list(NES = nes, pValue = p, FDR = apply(p, 2L, stats::p.adjust, method = "fdr"))
}
