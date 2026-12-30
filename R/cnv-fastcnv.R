# Native reference profiles: fastCNV 1.1.10 and 1.2.1. Keep optional
# clustering and chromosome-arm summaries in the upstream implementation.
cnv_fastcnv_plan <- function(fun, args) {
  if (
    !isNamespace(environment(fun)) ||
      getNamespaceName(environment(fun)) != "fastCNV"
  ) {
    return(NULL)
  }
  version <- as.character(getNamespaceVersion("fastCNV"))
  allowed <- c(
    "seuratObj",
    "sampleName",
    "referenceVar",
    "referenceLabel",
    "assay",
    "prepareCounts",
    "doPlot",
    "savePath",
    "pooledReference",
    "geneMetadata",
    "windowSize",
    "windowStep",
    "topNGenes",
    "thresholdPercentile",
    "getCNVClusters",
    "getCNVPerChromosomeArm",
    "mergeCNV",
    "mergeThreshold",
    "k_clusters",
    "h_clusters",
    "cellTypesToCluster",
    "scaleOnReferenceLabel"
  )
  if (
    !version %in% c("1.1.10", "1.2.1") ||
      !all(names(args) %in% allowed) ||
      !isFALSE(args$prepareCounts) ||
      !isFALSE(args$doPlot) ||
      !isTRUE(args$scaleOnReferenceLabel %||% TRUE)
  ) {
    return(NULL)
  }
  switches <- c(
    "pooledReference",
    "getCNVClusters",
    "getCNVPerChromosomeArm",
    "mergeCNV"
  )
  is_flag <- function(x) isTRUE(x) || isFALSE(x)
  if (
    !all(vapply(args[intersect(names(args), switches)], is_flag, logical(1)))
  ) {
    return(NULL)
  }
  samples <- args$seuratObj
  if (inherits(samples, "Seurat")) {
    samples <- list(samples)
  }
  pooled <- length(samples) > 1L && isTRUE(args$pooledReference %||% TRUE)
  labels <- args$referenceLabel
  if (
    !is.character(labels) ||
      !length(labels) ||
      anyDuplicated(labels) ||
      (pooled && version == "1.1.10" && length(labels) == 1L)
  ) {
    return(NULL)
  }
  # The upstream single and pooled workflows treat small reference groups
  # differently. Leave incomplete groups and split assays to the original.
  counts <- lapply(samples, function(s) {
    assay <- s[[args$assay]]
    if (
      !identical(SeuratObject::Layers(assay, search = "counts"), "counts") ||
        !identical(SeuratObject::Cells(s), colnames(s))
    ) {
      return(NULL)
    }
    m <- SeuratObject::LayerData(assay, layer = "counts")
    if (
      is_disk_matrix(m) &&
        identical(colnames(m), colnames(s)) &&
        identical(m@dtype, "uint32") &&
        identical(m@transform, "none")
    ) {
      return(m)
    }
    if (
      !identical(colnames(m), colnames(s)) ||
        !(is.matrix(m) || inherits(m, "dgCMatrix"))
    ) {
      return(NULL)
    }
    values <- if (inherits(m, "dgCMatrix")) m@x else m
    if (
      !length(values) || !isTRUE(min(values) >= 0) || !is.finite(max(values))
    ) {
      return(NULL)
    }
    m
  })
  if (any(vapply(counts, is.null, logical(1)))) {
    return(NULL)
  }
  annotations <- lapply(samples, function(s) {
    as.character(s@meta.data[[args$referenceVar]])
  })
  refs <- cnv_fastcnv_refs(annotations, labels, pooled)
  if (is.null(refs)) {
    return(NULL)
  }
  width <- args$windowSize %||% 150
  step <- args$windowStep %||% 10
  top <- args$topNGenes %||% 7000
  prob <- args$thresholdPercentile %||% 0.01
  valid <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (
    !valid(prob) ||
      prob < 0 ||
      prob > 0.5 ||
      !all(vapply(
        list(width, step, top),
        function(x) {
          valid(x) && x >= 1 && x <= .Machine$integer.max && x == floor(x)
        },
        logical(1)
      )) ||
      width %% 2 != 0
  ) {
    return(NULL)
  }

  meta <- args$geneMetadata %||% get_namespace_fun("fastCNV", "getGenes")()
  fields <- c("hgnc_symbol", "chromosome_name", "start_position", "chr_arm")
  if (!pooled) {
    fields <- c(fields, "end_position")
  }
  if (!all(c(fields, "gene_biotype") %in% names(meta))) {
    return(NULL)
  }
  meta <- as.data.frame(meta)
  keep <- meta$gene_biotype %in%
    c("protein_coding", "lncRNA") &
    meta$chromosome_name %in% c(1:22, "X") &
    nzchar(meta$hgnc_symbol)
  meta <- unique(meta[which(keep), fields, drop = FALSE])
  if (
    !is.character(meta$hgnc_symbol) ||
      !is.character(meta$chromosome_name) ||
      anyNA(meta$chr_arm) ||
      !all(meta$chr_arm %in% c("p", "q"))
  ) {
    return(NULL)
  }
  meta$chr <- match(meta$chromosome_name, c(1:22, "X"))
  batches <- if (pooled) {
    list(seq_along(samples))
  } else {
    as.list(seq_along(samples))
  }
  plans <- lapply(batches, function(batch) {
    common <- Reduce(
      intersect,
      c(lapply(counts[batch], rownames), list(meta$hgnc_symbol))
    )
    if (length(common) < max(top, 200L)) {
      return(NULL)
    }
    # Match raw rowMeans before ordering, including floating-point ties.
    means <- lapply(batch, function(i) {
      cols <- if (pooled) {
        seq_len(ncol(counts[[i]]))
      } else {
        unlist(refs[[i]], use.names = FALSE)
      }
      m <- counts[[i]][common, cols, drop = FALSE]
      if (is_disk_matrix(m)) {
        return(disk_row_means(m))
      }
      if (inherits(m, "dgCMatrix") && all(m@x == floor(m@x))) {
        return(Matrix::rowMeans(m))
      }
      height <- max(1L, 1048576L %/% length(cols))
      avg <- numeric(nrow(m))
      for (start in seq.int(1L, nrow(m), by = height)) {
        rows <- seq.int(start, min(start + height - 1L, nrow(m)))
        avg[rows] <- rowMeans(as.matrix(m[rows, , drop = FALSE]))
      }
      avg
    })
    rank <- order(rowMeans(do.call(cbind, means)), decreasing = TRUE)
    selected <- meta[meta$hgnc_symbol %in% common[rank[seq_len(top)]], ]
    # Preserve the native normalization universe, including repeated symbols
    # from its per-arm supplements. Windows use the first matching occurrence.
    arms <- split(selected$hgnc_symbol, paste0(selected$chr, selected$chr_arm))
    genes <- c(
      unlist(arms, use.names = FALSE),
      rep(common[rank[seq_len(200L)]], length(unique(meta$chr_arm)))
    )
    selected <- selected[order(selected$chr, selected$start_position), ]
    id <- paste(selected$chr, selected$chr_arm, sep = ".")
    indices <- split(
      match(selected$hgnc_symbol, genes),
      factor(id, levels = unique(id))
    )
    if (
      !length(indices) ||
        (pooled && version == "1.1.10" && any(lengths(indices) == 1L))
    ) {
      return(NULL)
    }
    windows <- lapply(indices, function(rows) {
      if (length(rows) <= width) {
        return(list(rows))
      }
      lapply(seq.int(1L, length(rows) - width, by = step), function(j) {
        rows[seq.int(j, j + width)]
      })
    })
    sizes <- lengths(windows)
    window_ids <- paste0(rep(names(windows), sizes), sequence(sizes))
    if (length(window_ids) < 2L) {
      return(NULL)
    }
    windows <- unlist(windows, recursive = FALSE, use.names = FALSE)
    list(
      batch = batch,
      genes = genes,
      labels = window_ids,
      indices = unlist(windows, use.names = FALSE),
      ends = cumsum(lengths(windows))
    )
  })
  if (any(vapply(plans, is.null, logical(1)))) {
    return(NULL)
  }
  list(
    samples = samples,
    counts = counts,
    refs = refs,
    plans = plans,
    prob = prob
  )
}

cnv_fastcnv_refs <- function(annotations, labels, pooled) {
  if (anyNA(labels) || any(vapply(annotations, anyNA, logical(1)))) {
    return(NULL)
  }
  # Native pooled preflight recycles the label vector when testing for
  # matches. Leave the no-match branch to the original implementation.
  if (
    pooled &&
      length(labels) > 1L &&
      !any(vapply(
        annotations,
        function(x) {
          any(x == rep_len(labels, length(x)))
        },
        logical(1)
      ))
  ) {
    return(NULL)
  }
  refs <- lapply(annotations, function(x) {
    lapply(labels, function(label) which(x == label))
  })
  if (any(vapply(refs, function(x) any(lengths(x) < 5L), logical(1)))) {
    return(NULL)
  }
  refs
}

cnv_fastcnv_compute <- function(plan, args) {
  samples <- plan$samples
  for (i in seq_along(samples)) {
    samples[[i]]@project.name <- args$sampleName[[i]]
  }
  for (part in plan$plans) {
    # Center across selected genes first. Each reference label has equal
    # weight across samples, then the median combines reference labels.
    selected <- lapply(plan$counts[part$batch], function(x) {
      x[part$genes, , drop = FALSE]
    })
    width <- max(1L, 1048576L %/% length(part$genes))
    refs <- plan$refs[part$batch]
    ref_profiles <- lapply(seq_along(args$referenceLabel), function(label) {
      per_sample <- lapply(seq_along(selected), function(i) {
        raw <- selected[[i]][, refs[[i]][[label]], drop = FALSE]
        total <- numeric(nrow(raw))
        for (start in seq.int(1L, ncol(raw), by = width)) {
          cols <- seq.int(start, min(start + width - 1L, ncol(raw)))
          logged <- log2(1 + as.matrix(raw[, cols, drop = FALSE]))
          centered <- sweep(
            logged,
            2L,
            colMeans(logged),
            "-",
            check.margin = FALSE
          )
          if (length(cols) == ncol(raw)) {
            return(rowMeans(centered))
          }
          total <- total + rowSums(centered)
        }
        total / ncol(raw)
      })
      rowMeans(do.call(cbind, per_sample))
    })
    reference <- if (length(ref_profiles) == 1L) {
      ref_profiles[[1L]]
    } else {
      apply(do.call(cbind, ref_profiles), 1L, stats::median)
    }
    raw_scores <- lapply(selected, function(x) {
      scores <- matrix(
        0,
        length(part$labels),
        ncol(x),
        dimnames = list(part$labels, colnames(x))
      )
      for (start in seq.int(1L, ncol(x), by = width)) {
        cols <- seq.int(start, min(start + width - 1L, ncol(x)))
        logged <- log2(1 + as.matrix(x[, cols, drop = FALSE]))
        scores[, cols] <- cnv_window_scores_cpp(
          logged,
          colMeans(logged),
          reference,
          part$indices,
          part$ends
        )
      }
      scores
    })
    controls <- do.call(
      cbind,
      lapply(seq_along(raw_scores), function(i) {
        raw_scores[[i]][, unlist(refs[[i]], use.names = FALSE), drop = FALSE]
      })
    )
    limits <- apply(
      controls,
      1L,
      stats::quantile,
      probs = c(plan$prob, 1 - plan$prob)
    )
    for (k in seq_along(part$batch)) {
      i <- part$batch[k]
      scores <- raw_scores[[k]]
      scores[scores >= limits[1L, ] & scores <= limits[2L, ]] <- 0
      samples[[i]][["rawGenomicScores"]] <- SeuratObject::CreateAssayObject(
        counts = raw_scores[[k]]
      )
      samples[[i]][["genomicScores"]] <- SeuratObject::CreateAssayObject(
        counts = scores
      )
      samples[[i]]$cnv_fraction <- colMeans(abs(scores) > 0)
    }
  }
  if (isTRUE(args$getCNVPerChromosomeArm %||% TRUE)) {
    samples <- lapply(
      samples,
      get_namespace_fun("fastCNV", "CNVPerChromosomeArm")
    )
  }
  if (isTRUE(args$getCNVClusters %||% TRUE)) {
    samples <- lapply(
      samples,
      get_namespace_fun("fastCNV", "CNVCluster"),
      k = args$k_clusters,
      h = args$h_clusters,
      referenceVar = args$referenceVar,
      cellTypesToCluster = args$cellTypesToCluster
    )
    if (isTRUE(args$mergeCNV %||% TRUE)) {
      samples <- lapply(
        samples,
        get_namespace_fun("fastCNV", "mergeCNVClusters"),
        mergeThreshold = args$mergeThreshold %||% 0.98
      )
    }
  }
  if (length(samples) == 1L) samples[[1L]] else samples
}
