# Optimized orchestration for the copykat 1.2.5 human single-worker profile.
# Reference: navinlabcode/copykat@01924c0999bb660064da8d3e1561615ac6efb76f.
# Annotation, DLM smoothing, baseline fitting, segmentation and Wasserstein
# distances use the same package functions as the upstream workflow.
cnv_copykat_default_args <- function(dots) {
  if (!length(dots)) {
    return(TRUE)
  }
  if (is.null(names(dots)) || any(!nzchar(names(dots))) || anyDuplicated(names(dots))) {
    return(FALSE)
  }
  defaults <- list(
    id.type = "S", n.cores = 1, cell.line = "no", distance = "euclidean",
    ngene.chr = 5, min.gene.per.cell = 200, LOW.DR = 0.05, UP.DR = 0.1,
    win.size = 25, KS.cut = 0.1, plot.genes = FALSE, output.seg = FALSE
  )
  all(vapply(names(dots), function(key) {
    value <- dots[[key]]
    target <- defaults[[key]]
    if (is.numeric(target)) {
      is.numeric(value) && length(value) == 1L && isTRUE(value == target)
    } else {
      !is.null(target) && identical(value, target)
    }
  }, logical(1)))
}

cnv_copykat_bins <- function(segmented, genes, bins) {
  bins <- bins[bins$chrom != 24, , drop = FALSE]
  ends <- bins$chrompos
  starts <- c(0, ends[-length(ends)])
  centers <- (genes$start_position + genes$end_position) / 2
  # Both endpoints are inclusive. Keep the preceding endpoint even at
  # chromosome changes, matching the published conversion.
  by_chr <- split(seq_len(nrow(genes)), genes$chromosome_name)
  members <- vector("list", nrow(bins))
  for (windows in split(seq_len(nrow(bins)), bins$chrom)) {
    rows <- by_chr[[as.character(bins$chrom[windows[1L]])]]
    if (!length(rows)) next
    rows <- rows[order(centers[rows])]
    pos <- centers[rows]
    lo <- findInterval(starts[windows], pos, left.open = TRUE) + 1L
    hi <- findInterval(ends[windows], pos)
    for (j in which(lo <= hi)) {
      members[[windows[j]]] <- rows[lo[j]:hi[j]]
    }
  }
  used <- which(lengths(members) > 0L)
  if (!length(used)) {
    log_message("No CopyKAT windows overlap the selected genes", message_type = "error")
  }
  medians <- get_namespace_fun("matrixStats", "colMedians")
  values <- vapply(members[used], function(rows) {
    if (length(rows) == 1L) segmented[rows, ] else medians(segmented, rows = rows)
  }, numeric(ncol(segmented)), USE.NAMES = FALSE)
  dim(values) <- c(ncol(segmented), length(used))
  # Fill an empty window from the closest populated row by bin index.
  # Exact ties go to the earlier row, including chromosome boundaries.
  index <- seq_len(nrow(bins))
  prev <- findInterval(index, used)
  left <- pmax(1L, prev)
  right <- pmin(length(used), prev + 1L)
  pick <- ifelse(index - used[left] <= used[right] - index, left, right)
  x <- t(values[, pick, drop = FALSE])
  dimnames(x) <- list(rownames(bins), colnames(segmented))
  list(coords = bins, values = x)
}

cnv_copykat_clusters <- function(x, par_dist, initial = FALSE) {
  d <- par_dist(t(x), threads = 1L, method = "euclidean")
  tree <- stats::hclust(d, method = if (initial) "ward.D2" else "ward.D")
  for (k in (if (initial) 6L else 4L):2L) {
    group <- stats::cutree(tree, k)
    if (min(tabulate(group)) > 10L || (initial && k == 2L)) {
      return(list(tree = tree, groups = group))
    }
  }
  log_message("CopyKAT could not find clusters with more than ten cells", message_type = "error")
}

cnv_copykat_accelerated <- function(counts, reference_cells) {
  annotate <- get_namespace_fun("copykat", "annotateGenes.hg20")
  smooth <- get_namespace_fun("dlm", "dlmSmooth")
  poly <- get_namespace_fun("dlm", "dlmModPoly")
  par_dist <- get_namespace_fun("parallelDist", "parDist")
  row_medians <- get_namespace_fun("matrixStats", "rowMedians")
  segment <- get_namespace_fun("copykat", "CNA.MCMC")
  wasserstein <- get_namespace_fun("transport", "wasserstein1d")
  # Match the seed used by the native workflow before fitting and MCMC.
  set.seed(1234)
  detected <- diff(counts@p)
  if (!any(detected > 200L)) {
    log_message("No cells have more than 200 detected genes", message_type = "error")
  }
  # CopyKAT keeps a single low-count cell at the initial filtering step.
  if (sum(detected < 200L) > 1L) {
    counts <- counts[, detected >= 200L, drop = FALSE]
  }
  cells <- colnames(counts)
  keep <- tabulate(counts@i + 1L, nbins = nrow(counts)) / ncol(counts) > 0.05
  if (any(keep)) counts <- counts[keep, , drop = FALSE]
  threshold <- if (nrow(counts) < 7000L) 0.05 else 0.1
  anno <- annotate(as.matrix(counts), ID.type = "S")
  cycle <- getExportedValue("copykat", "cyclegenes")[[1L]]
  excluded <- anno$hgnc_symbol %in% as.character(cycle) | startsWith(anno$hgnc_symbol, "HLA-")
  idx <- order(as.numeric(anno$abspos))
  anno <- anno[idx[!excluded[idx]], , drop = FALSE]
  genes <- anno[, seq_len(7L)]
  raw <- data.matrix(anno[, -(1:7), drop = FALSE])
  chromosome <- factor(genes$chromosome_name)
  retain_cells <- function(x, chr) {
    coverage <- rowsum((x > 0) * 1L, group = chr, reorder = FALSE)
    if (nrow(coverage) != nlevels(chromosome)) {
      return(rep(FALSE, ncol(x)))
    }
    colSums(coverage < 5L) == 0L
  }
  ok <- retain_cells(raw, chromosome)
  if (!any(ok)) log_message("CopyKAT filtered all cells", message_type = "error")
  raw <- raw[, ok, drop = FALSE]
  model <- poly(order = 1L, dV = 0.16, dW = 0.001)
  smoothed <- vapply(seq_len(ncol(raw)), function(j) {
    y <- log(sqrt(raw[, j]) + sqrt(raw[, j] + 1))
    fit <- smooth(y - mean(y), model)$s[-1L]
    fit - mean(fit)
  }, numeric(nrow(raw)), USE.NAMES = FALSE)
  dimnames(smoothed) <- list(NULL, colnames(raw))

  if (length(reference_cells) > 1L) {
    norm <- which(colnames(smoothed) %in% reference_cells)
    if (!length(norm)) {
      log_message("CopyKAT retained no reference cells", message_type = "error")
    }
    baseline <- row_medians(smoothed, cols = norm)
    groups <- cnv_copykat_clusters(smoothed, par_dist, initial = TRUE)$groups
    low_confidence <- FALSE
  } else {
    fit_baseline <- get_namespace_fun("copykat", "baseline.norm.cl")
    fit <- fit_baseline(smoothed, min.cells = 10L, n.cores = 1L)
    groups <- fit$cl
    if (identical(fit$WNS, "unclassified.prediction")) {
      fit_gmm <- get_namespace_fun("copykat", "baseline.GMM")
      fit <- fit_gmm(smoothed, max.normal = 5L, mu.cut = 0.05, Nfraq.cut = 0.99, RE.before = fit, n.cores = 1L)
    }
    reference_cells <- fit$preN
    baseline <- fit$basel
    low_confidence <- identical(fit$WNS, "unclassified.prediction")
  }
  use <- rowMeans(raw > 0) >= threshold
  ok <- retain_cells(raw[use, , drop = FALSE], chromosome[use])
  if (!any(ok)) log_message("CopyKAT filtered all cells", message_type = "error")
  x <- smoothed[use, ok, drop = FALSE] - baseline[use]
  groups <- groups[colnames(x)]
  for (cutoff in c(0.1, 0.05, 0.025)) {
    fit <- segment(groups, x, bins = 25L, cut.cor = cutoff, n.cores = 1L)
    if (length(fit$breaks) >= 25L) break
  }
  if (length(fit$breaks) < 25L) {
    log_message("CopyKAT found too few breakpoints. Try a lower KS.cut with the original backend", message_type = "error")
  }
  center <- function(y) y - mean(y)
  segmented <- apply(fit$logCNA, 2L, center)
  colnames(segmented) <- colnames(x)
  windows <- cnv_copykat_bins(segmented, genes[use, ], getExportedValue("copykat", "DNA.hg20"))

  # The two clustering passes respectively select reference cells and
  # classify cells against the most and least reference-enriched clusters.
  reference_counts <- function(cl) tabulate(cl[names(cl) %in% reference_cells], nbins = max(cl))
  groups <- cnv_copykat_clusters(windows$values, par_dist)$groups
  hits <- reference_counts(groups)
  normal <- which(groups %in% which(hits == max(hits)))
  first <- windows$values - apply(windows$values[, normal, drop = FALSE], 1L, mean)
  relative <- apply(first, 2L, center)
  normal_values <- relative[, normal, drop = FALSE]
  tolerance <- 0.25 * apply(normal_values, 1L, stats::sd)
  background <- apply(normal_values, 1L, mean)
  adjusted <- apply(relative, 2L, function(y) {
    y[abs(y - background) <= tolerance] <- mean(y)
    center(y)
  })
  dimnames(adjusted) <- list(NULL, colnames(segmented))
  final <- cnv_copykat_clusters(adjusted, par_dist)
  groups <- final$groups
  hits <- reference_counts(groups)
  consensus <- function(k) row_medians(segmented, cols = which(groups %in% k))
  diploid <- consensus(which(hits == max(hits)))
  altered <- consensus(which(hits == min(hits)))
  calls <- rep("diploid", max(groups))
  if (stats::cor(diploid, altered) < 0.6) {
    for (k in seq_along(calls)) {
      profile <- consensus(k)
      if (wasserstein(profile, diploid) >= wasserstein(profile, altered)) calls[k] <- "aneuploid"
    }
  }
  if (low_confidence) {
    calls <- ifelse(calls == "diploid", "c1:diploid:low.conf", "c2:aneuploid:low.conf")
  }
  missing <- setdiff(cells, names(groups))
  # Keep native prediction row names when only some cells pass QC.
  labels <- stats::setNames(calls[groups], names(groups))
  prediction <- as.data.frame(cbind(
    cell.names = c(names(groups), missing),
    copykat.pred = c(labels, rep("not.defined", length(missing)))
  ), stringsAsFactors = FALSE)
  list(prediction = prediction, CNAmat = cbind(windows$coords, adjusted), hclustering = final$tree)
}
