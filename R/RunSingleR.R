#' @title Annotate single cells using SingleR
#'
#' @md
#' @inheritParams RunKNNPredict
#' @inheritParams thisutils::log_message
#' @inheritParams thisutils::parallelize_fun
#' @param genes Marker selection strategy: `"de"` to detect markers from the
#' reference, or a list of marker genes accepted by [SingleR::trainSingleR].
#' @param de.method Differential expression method used to select markers:
#' `"wilcox"`, `"t"`, or `"classic"`. Ignored when `genes` supplies markers.
#' Sparse Wilcoxon marker selection uses
#' double-precision tie corrections. Results can differ from scran 1.34.0
#' when large tie groups overflow its integer correction.
#' @param sd.thresh Numeric threshold forwarded to [SingleR::SingleR] for
#' compatibility with older versions; ignored by current SingleR versions.
#' @param de.n Number of marker genes selected per pair of labels. `NULL` uses
#' the default for the selected `de.method` in [SingleR::trainSingleR].
#' @param aggr.ref Logical indicating whether to aggregate reference cells into
#' pseudo-bulk samples before classification. Disk inputs use marker genes for
#' classification. Aggregation preserves reference-only genes when choosing
#' variable features. Each label uses its own PCA features and markers, with
#' the same random streams as SingleR. A large feature set can require all
#' genes of one label. The aggregated marker matrix is kept in memory.
#' @param aggr.args Named list of arguments passed to
#' [SingleR::aggregateReference] when `aggr.ref = TRUE`.
#' @param quantile "quantile" parameter in [SingleR::SingleR] function.
#' @param fine.tune `"fine.tune"` parameter in [SingleR::SingleR] function.
#' @param tune.thresh `"tune.thresh"` parameter in [SingleR::SingleR] function.
#' @param prune `"prune"` parameter in [SingleR::SingleR] function.
#'
#' @return
#' An annotate `Seurat` object.
#' The annotation results are stored in the `singler_annotation` column of the meta data,
#' and the corresponding scores are stored in the `singler_score` column.
#'
#' @seealso
#' [RunKNNPredict], [RunKNNMap]
#'
#' @export
#'
#' @examples
#' data(panc8_sub)
#' keep <- panc8_sub$celltype %in% c("ductal", "alpha", "beta")
#' panc8_sub <- Seurat::NormalizeData(panc8_sub[, keep], verbose = FALSE)
#' reference <- panc8_sub[, panc8_sub$tech != "fluidigmc1"]
#' query <- panc8_sub[, panc8_sub$tech == "fluidigmc1"]
#' query <- RunSingleR(
#'   srt_query = query, srt_ref = reference,
#'   ref_group = "celltype", genes = "de", cores = 1, verbose = FALSE
#' )
#' query <- RunStandardWorkflow(query, verbose = FALSE, linear_reduction_dims = 10)
#' CellDimPlot(
#'   query,
#'   group.by = "singler_annotation",
#'   label = TRUE, legend.position = "bottom"
#' )
#' FeatureStatPlot(
#'   query,
#'   stat.by = "singler_score",
#'   group.by = "singler_annotation"
#' )
RunSingleR <- function(
  srt_query,
  srt_ref,
  query_group = NULL,
  ref_group = NULL,
  query_assay = "RNA",
  ref_assay = "RNA",
  genes = "de",
  de.method = "wilcox",
  sd.thresh = 1,
  de.n = NULL,
  aggr.ref = FALSE,
  aggr.args = list(),
  quantile = 0.8,
  fine.tune = TRUE,
  tune.thresh = 0.05,
  prune = TRUE,
  cores = 1,
  verbose = TRUE
) {
  log_message(
    "Start {.pkg SingleR} annotation",
    verbose = verbose
  )
  check_r("SingleR", verbose = FALSE)
  if (is.null(ref_group)) {
    log_message(
      "{.arg ref_group} must be provided",
      message_type = "error"
    )
  }
  srt_ref <- prepare_mapping_reference(srt_ref, ref_group)
  ref_group <- "ref_group"

  if (!is.null(query_group)) {
    if (length(query_group) == ncol(srt_query)) {
      query_labels <- query_group
    } else if (length(query_group) == 1) {
      if (!query_group %in% colnames(srt_query@meta.data)) {
        log_message(
          "{.arg query_group} must be one of the column names in the meta.data",
          message_type = "error"
        )
      } else {
        query_labels <- srt_query[[query_group, drop = TRUE]]
      }
    } else {
      log_message(
        "Length of {.arg query_group} must be one or length of {.arg srt_query}",
        message_type = "error"
      )
    }
    query_group <- "query_group"
    method <- "SingleRCluster"
  } else {
    method <- "SingleRCell"
  }

  query_logcounts <- GetAssayData5(
    srt_query,
    layer = "data",
    assay = query_assay
  )
  ref_logcounts <- GetAssayData5(srt_ref, layer = "data", assay = ref_assay)
  status_query <- CheckDataType(object = query_logcounts)
  log_message("Detected {.arg srt_query} data type: {.val {status_query}}")
  status_ref <- CheckDataType(object = ref_logcounts)
  log_message("Detected {.arg srt_ref} data type: {.val {status_ref}}")
  if (
    status_ref != status_query ||
      any(status_query == "unknown", status_ref == "unknown")
  ) {
    log_message(
      "Data type is unknown or different between {.arg srt_query} and {.arg srt_ref}",
      message_type = "warning",
      verbose = verbose
    )
  }

  common_genes_sr <- intersect(
    rownames(ref_logcounts),
    rownames(query_logcounts)
  )
  if (!length(common_genes_sr)) {
    stop("No common SingleR genes.")
  }
  paired <- identical(de.method, "wilcox") &&
    identical(genes, "de") &&
    ncol(ref_logcounts) >= 1291L
  project <- aggr.ref ||
    paired ||
    is_disk_matrix(query_logcounts) ||
    is_disk_matrix(ref_logcounts)
  tiles <- NULL
  if (project) {
    labels <- factor(srt_ref[[]][
      colnames(ref_logcounts),
      ref_group,
      drop = TRUE
    ])
    ref <- disk_slice_view(ref_logcounts, features = common_genes_sr)
    moments <- NULL
    by_label <- factor(as.character(labels))
    compact <- is_disk_matrix(ref) &&
      !anyNA(labels) &&
      nlevels(by_label) > 1L &&
      as.double(nrow(ref_logcounts)) * nlevels(by_label) <= 2^22
    if (compact) {
      screen <- !is.list(genes) && identical(de.method, "classic")
      need_variance <- aggr.ref &&
        singler_needs_variance(ref_logcounts, by_label, aggr.args)
      if (screen || need_variance) {
        moments <- ordered_group_rows(
          ref_logcounts,
          by_label,
          variance = need_variance
        )
      }
      if (screen) {
        idx <- match(common_genes_sr, rownames(ref_logcounts))
        tiles <- singler_classic_screen(
          ref,
          by_label,
          moments$stored[idx, , drop = FALSE],
          moments$sizes
        )
      }
    }
    if (!is.list(genes)) {
      match.arg(genes, c("de", "sd", "all"))
      if (is_disk_matrix(ref) && is.null(tiles)) {
        folder <- tempfile("scop-reference-")
        on.exit(unlink(folder, recursive = TRUE), add = TRUE)
        groups <- if (
          compact && identical(de.method, "t") && all(table(by_label) >= 2L)
        ) {
          by_label
        }
        tiles <- disk_row_tiles(ref, folder, groups = groups)
      }
      genes <- singler_markers(ref, labels, de.method, de.n, cores, tiles)
    }
    selected <- unique(unlist(genes, use.names = FALSE))
    common_genes_sr <- common_genes_sr[common_genes_sr %in% selected]
    if (!length(common_genes_sr)) {
      stop("No SingleR marker genes match the expression layers.")
    }
  }
  query_genes <- rownames(query_logcounts)
  query_genes <- query_genes[query_genes %in% common_genes_sr]
  subset_logcounts <- function(x, features = common_genes_sr) {
    if (is_disk_matrix(x)) {
      return(disk_ensure_dgc(x, features = features))
    }
    x[features, , drop = FALSE]
  }
  if (project) {
    sce_query <- subset_logcounts(query_logcounts, query_genes)
    if (aggr.ref) {
      aggregated <- do.call(
        singler_aggregate,
        c(
          list(
            ref = ref_logcounts,
            labels = labels,
            markers = common_genes_sr,
            moments = moments
          ),
          aggr.args
        )
      )
      sce_ref <- aggregated$ref
      labels <- aggregated$labels
    } else {
      sce_ref <- if (is.null(tiles)) {
        subset_logcounts(ref_logcounts)
      } else {
        tiles$read(match(common_genes_sr, rownames(ref)))
      }
    }
  } else {
    subset_counts <- function(x, features) {
      if (is_disk_matrix(x)) {
        return(x[features, , drop = FALSE])
      }
      disk_ensure_dgc(x, features = features)
    }
    assays_query <- list(
      counts = subset_counts(
        GetAssayData5(
          object = srt_query,
          assay = query_assay,
          layer = "counts"
        ),
        features = query_genes
      ),
      logcounts = subset_logcounts(query_logcounts, query_genes)
    )
    sce_query <- SingleCellExperiment::SingleCellExperiment(
      assays = assays_query
    )
    metadata_query <- srt_query[[]]
    if (!is.null(query_group)) {
      metadata_query$query_group <- query_labels
    }
    SummarizedExperiment::colData(x = sce_query) <- S4Vectors::DataFrame(
      metadata_query
    )

    assays_ref <- list(
      counts = subset_counts(
        GetAssayData5(
          object = srt_ref,
          assay = ref_assay,
          layer = "counts"
        ),
        features = common_genes_sr
      ),
      logcounts = subset_logcounts(ref_logcounts)
    )
    sce_ref <- SingleCellExperiment::SingleCellExperiment(
      assays = assays_ref
    )
    metadata_ref <- srt_ref[[]]
    SummarizedExperiment::colData(x = sce_ref) <- S4Vectors::DataFrame(
      metadata_ref
    )
    labels <- factor(SummarizedExperiment::colData(sce_ref)[[ref_group]])
  }

  srt_query <- annotation_prepare_output(
    srt_query,
    "SingleR",
    "SingleR",
    c("singler_annotation", "singler_score")
  )
  log_message(
    "Perform {.val {method}}",
    verbose = verbose
  )
  clusters <- if (method == "SingleRCluster") factor(query_labels)
  results <- SingleR::SingleR(
    test = sce_query,
    ref = sce_ref,
    labels = labels,
    clusters = clusters,
    de.method = de.method,
    genes = genes,
    sd.thresh = sd.thresh,
    de.n = de.n,
    quantile = quantile,
    fine.tune = fine.tune,
    tune.thresh = tune.thresh,
    prune = prune,
    num.threads = cores
  )
  annotations <- if (isTRUE(prune)) results$pruned.labels else results$labels
  columns <- match(annotations, colnames(results$scores))
  scores <- results$scores[cbind(seq_along(annotations), columns)]
  if (!is.null(clusters)) {
    index <- as.integer(clusters)
    annotations <- annotations[index]
    scores <- scores[index]
  }
  srt_query$singler_annotation <- unname(annotations)
  srt_query$singler_score <- unname(scores)

  log_message(
    "{.pkg SingleR} annotation completed",
    message_type = "success",
    verbose = verbose
  )
  srt_query@tools$SingleR <- annotation_native_result(
    srt_query,
    "SingleR",
    "SingleR",
    "singler_annotation",
    "singler_score",
    "score"
  )
  return(srt_query)
}

singler_markers <- function(ref, labels, method, n, cores, tiles = NULL) {
  keep <- NULL
  if (anyNA(labels)) {
    keep <- which(!is.na(labels))
    if (is.null(tiles)) {
      ref <- disk_slice_view(ref, cells = keep)
    }
    labels <- droplevels(labels[!is.na(labels)])
  }
  if (!is.null(tiles$medians)) {
    return(SingleR::getClassicMarkers(
      tiles$medians,
      labels = colnames(tiles$medians),
      de.n = n,
      check.missing = FALSE,
      num.threads = cores
    ))
  }
  groups <- split(seq_along(labels), labels, drop = TRUE)
  chunks <- if (is.null(tiles)) {
    disk_analysis_blocks(nrow(ref), ncol(ref), cap = 8192L)
  } else {
    tiles$chunks
  }
  read <- function(i) {
    if (is.null(tiles)) {
      return(disk_ensure_dgc(ref, features = i))
    }
    disk_slice_view(tiles$read(i), cells = keep)
  }
  if (method == "classic" && length(chunks) == 1L) {
    return(SingleR::getClassicMarkers(
      read(chunks[[1L]]),
      labels = labels,
      de.n = n,
      num.threads = cores
    ))
  }
  if (method == "classic") {
    medians <- matrix(
      0,
      nrow(ref),
      length(groups),
      dimnames = list(rownames(ref), names(groups))
    )
    for (idx in chunks) {
      block <- read(idx)
      for (j in seq_along(groups)) {
        group <- block[, groups[[j]], drop = FALSE]
        stored <- tabulate(group@i + 1L, nbins = nrow(group))
        rows <- which(2 * stored >= ncol(group))
        if (anyNA(group@x)) {
          rows <- seq_len(nrow(group))
        }
        for (part in disk_analysis_blocks(
          length(rows),
          ncol(group),
          cap = 8192L
        )) {
          selected <- rows[part]
          medians[idx[selected], j] <- matrixStats::rowMedians(as.matrix(group[
            selected,
            ,
            drop = FALSE
          ]))
        }
      }
    }
    return(SingleR::getClassicMarkers(
      medians,
      labels = names(groups),
      de.n = n,
      num.threads = cores
    ))
  }
  if (method == "t" && !is.null(tiles$stats)) {
    result <- singler_t_statistics(
      tiles$stats,
      levels(factor(as.character(labels)))
    )
    pairs <- result$pairs
    values <- result$values
  } else if (method == "wilcox" && length(groups) > 1L) {
    g <- factor(as.character(labels))
    pairs <- singler_pairs(levels(g))
    values <- lapply(seq_len(nrow(pairs)), function(j) numeric(nrow(ref)))
    contrast <- rbind(
      match(pairs$first, levels(g)),
      match(pairs$second, levels(g))
    )
    for (chunk in chunks) {
      for (part in disk_analysis_blocks(
        length(chunk),
        nrow(pairs),
        cap = length(chunk),
        limit = 2^20
      )) {
        idx <- chunk[part]
        z <- singler_wilcox_statistics(read(idx), g, contrast)
        for (j in seq_along(values)) {
          values[[j]][idx] <- z[[j]]
        }
      }
    }
  } else {
    test <- switch(
      method,
      wilcox = scran::pairwiseWilcox,
      t = scran::pairwiseTTests,
      stop("Unknown SingleR differential expression method.")
    )
    values <- NULL
    for (idx in chunks) {
      block <- read(idx)
      z <- test(
        block,
        groups = as.character(labels),
        direction = "up",
        log.p = TRUE
      )
      if (is.null(values)) {
        pairs <- z$pairs
        values <- lapply(z$statistics, function(x) numeric(nrow(ref)))
      }
      for (j in seq_along(values)) {
        values[[j]][idx] <- z$statistics[[j]]$log.p.value
      }
    }
  }
  adjust <- function(p) {
    i <- order(p)
    q <- p[i] + log(length(p) / seq_along(p))
    q[i] <- rev(cummin(rev(q)))
    q
  }
  stats <- lapply(values, function(p) {
    S4Vectors::DataFrame(
      log.p.value = p,
      log.FDR = adjust(p),
      row.names = rownames(ref)
    )
  })
  lapply(
    scran::getTopMarkers(
      stats,
      pairs,
      n = n %||% 10L,
      pval.field = "log.p.value",
      fdr.field = "log.FDR",
      fdr.threshold = log(0.05)
    ),
    as.list
  )
}

singler_pairs <- function(classes) {
  k <- length(classes)
  a <- rep(seq_len(k), each = k)
  b <- rep(seq_len(k), times = k)
  use <- a != b
  S4Vectors::DataFrame(first = classes[a[use]], second = classes[b[use]])
}

singler_wilcox_statistics <- function(block, groups, contrast) {
  p <- wilcox_rank_sum_by_pair_sparse(
    Matrix::t(block),
    as.integer(groups),
    nlevels(groups),
    contrast,
    rep(list(seq_len(nrow(block))), ncol(contrast)),
    reference = 5L
  )
  sizes <- as.double(tabulate(groups, nbins = nlevels(groups)))
  weights <- sizes[contrast[1L, ]] * sizes[contrast[2L, ]]
  Map(
    function(value, weight) {
      if (weight < 2) {
        return(rep(NA_real_, length(value)))
      }
      metapod::combineParallelPValues(
        list(value),
        method = "stouffer",
        weights = weight,
        log.p = TRUE
      )$p.value
    },
    p,
    weights
  )
}

singler_t_statistics <- function(stats, classes) {
  pairs <- singler_pairs(classes)
  v <- pmax(stats$variance, 1e-8)
  n <- stats$sizes
  values <- Map(
    function(i, j) {
      x <- v[, i] / n[i]
      y <- v[, j] / n[j]
      df <- (x + y)^2 / (x^2 / (n[i] - 1) + y^2 / (n[j] - 1))
      t <- (stats$values[, i] - stats$values[, j]) / sqrt(x + y)
      stats::pt(t, df, lower.tail = FALSE, log.p = TRUE)
    },
    match(pairs$first, classes),
    match(pairs$second, classes)
  )
  list(pairs = pairs, values = values)
}

singler_classic_screen <- function(ref, labels, stored, sizes) {
  possible <- sweep(2 * stored, 2L, sizes, ">=")
  if (sum(colSums(possible) * as.double(sizes)) > 2^24) {
    return(NULL)
  }
  medians <- Rcpp::Module("scop_native", PACKAGE = "scop")$grouped_medians(
    count_block_reader(ref),
    as.integer(labels),
    stored,
    sizes
  )
  dimnames(medians) <- list(rownames(ref), levels(labels))
  list(medians = medians, read = function(i) disk_ensure_dgc(ref, features = i))
}

singler_aggregate <- function(
  ref,
  labels,
  markers,
  moments = NULL,
  ncenters = NULL,
  power = 0.5,
  ntop = 1000,
  rank = 20,
  subset.row = NULL,
  BSPARAM = BiocSingular::bsparam(),
  assay.type = "logcounts"
) {
  if (!is_disk_matrix(ref)) {
    keep <- !is.na(labels)
    aggr <- SingleR::aggregateReference(
      ref[, keep, drop = FALSE],
      as.character(labels[keep]),
      ncenters = ncenters,
      power = power,
      ntop = ntop,
      rank = rank,
      subset.row = subset.row,
      BSPARAM = BSPARAM,
      check.missing = FALSE
    )
    return(list(
      ref = SummarizedExperiment::assay(aggr)[markers, , drop = FALSE],
      labels = aggr$label
    ))
  }
  groups <- split(seq_along(labels), as.character(labels))
  ns <- asNamespace("SingleR")
  if (
    !exists(".aggregate_internal", ns, inherits = FALSE) ||
      !exists(".define_seeds", ns, inherits = FALSE)
  ) {
    parts <- lapply(groups, function(cells) {
      current <- disk_ensure_dgc(ref, cells = cells)
      fit <- SingleR::aggregateReference(
        current,
        as.character(labels[cells]),
        ncenters = ncenters,
        power = power,
        ntop = ntop,
        rank = rank,
        subset.row = subset.row,
        check.missing = FALSE,
        BSPARAM = BSPARAM
      )
      SummarizedExperiment::assay(fit)[markers, , drop = FALSE]
    })
    return(list(
      ref = do.call(cbind, unname(parts)),
      labels = rep(names(groups), vapply(parts, ncol, integer(1L)))
    ))
  }
  seeds <- get_namespace_fun("SingleR", ".define_seeds")(length(groups))
  aggregate <- get_namespace_fun("SingleR", ".aggregate_internal")
  if (!is.null(subset.row)) {
    ref <- ref[subset.row, , drop = FALSE]
  }
  target <- match(markers, rownames(ref))
  if (anyNA(target)) {
    stop("SingleR aggregation must retain all selected marker genes.")
  }
  parts <- lapply(seq_along(groups), function(k) {
    cells <- groups[[k]]
    centers <- ncenters %||% floor(length(cells)^power)
    rows <- target
    if (centers > 1 && centers < length(cells)) {
      rows <- seq_len(nrow(ref))
      if (ntop < nrow(ref)) {
        if (!is.null(moments) && nrow(moments$variance) == nrow(ref)) {
          variance <- moments$variance[, k]
        } else {
          variance <- numeric(nrow(ref))
          for (i in disk_analysis_blocks(
            nrow(ref),
            length(cells),
            cap = 32768L,
            limit = 2^24
          )) {
            variance[i] <- MatrixGenerics::rowVars(disk_ensure_dgc(
              ref,
              features = i,
              cells = cells
            ))
          }
        }
        rows <- sort(unique(c(
          target,
          utils::head(order(variance, decreasing = TRUE), ntop)
        )))
      }
    }
    current <- disk_ensure_dgc(ref, features = rows, cells = cells)
    result <- aggregate(
      current,
      ncenters = ncenters,
      power = power,
      rank = rank,
      ntop = ntop,
      check.missing = FALSE,
      BSPARAM = BSPARAM,
      .seed = seeds[[k]]
    )
    result[match(target, rows), , drop = FALSE]
  })
  list(
    ref = do.call(cbind, parts),
    labels = rep(names(groups), vapply(parts, ncol, integer(1)))
  )
}

singler_needs_variance <- function(ref, labels, args) {
  if (!is.null(args$subset.row) || (args$ntop %||% 1000) >= nrow(ref)) {
    return(FALSE)
  }
  sizes <- table(labels)
  centers <- args$ncenters %||% floor(sizes^(args$power %||% 0.5))
  if (!any(centers > 1 & centers < sizes)) {
    return(FALSE)
  }
  probe <- Matrix::sparseMatrix(i = rep(1L, 3L), j = 1:3, x = c(2^53, 1, 1))
  isTRUE(MatrixGenerics::rowMeans2(probe)[1L] == 2^53 / 3)
}
