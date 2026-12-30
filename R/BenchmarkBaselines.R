benchmark_majority <- function(
  cells,
  reference,
  reference_label,
  ref_assay = NULL,
  query_assay = NULL,
  query_cells = NULL
) {
  if (!is.null(query_assay)) {
    validate_scalar_string(query_assay, "query_assay")
    if (!setequal(query_cells[[query_assay]], cells)) {
      stop("Choose a query assay with all query cells.", call. = FALSE)
    }
  }
  if (!inherits(reference, "Seurat")) {
    stop("Majority requires an annotated Seurat reference.", call. = FALSE)
  }
  if (!is.null(ref_assay)) {
    if (!ref_assay %in% SeuratObject::Assays(reference)) {
      stop("Unknown reference assay.", call. = FALSE)
    }
    reference <- reference[, colnames(reference[[ref_assay]])]
  }
  labels <- as.character(resolve_reference_labels(reference, reference_label))
  labels <- labels[!is.na(labels) & nzchar(trimws(labels))]
  if (!length(labels)) {
    stop("The reference has no usable labels.", call. = FALSE)
  }
  classes <- sort(unique(labels), method = "radix")
  prior <- tabulate(match(labels, classes), nbins = length(classes)) /
    length(labels)
  probs <- matrix(
    prior,
    nrow = length(cells),
    ncol = length(classes),
    byrow = TRUE,
    dimnames = list(cells, classes)
  )
  list(
    cells = cells,
    prediction = rep(classes[which.max(prior)], length(cells)),
    assigned = rep(TRUE, length(cells)),
    score = rep(max(prior), length(cells)),
    probabilities = probs,
    score_type = "reference_prevalence",
    reference_classes = classes
  )
}

benchmark_kmeans <- function(
  object,
  n_clusters,
  assay = NULL,
  layer = "counts",
  nfeatures = 500L,
  nstart = 10L,
  iter.max = 100L,
  seed = 1L,
  cluster_colname = "KMeans_cluster",
  verbose = FALSE
) {
  benchmark_assert_number(
    n_clusters,
    "n_clusters",
    lower = 2,
    upper = ncol(object) - 1,
    integer = TRUE
  )
  benchmark_assert_number(nfeatures, "nfeatures", lower = 1, integer = TRUE)
  benchmark_assert_number(nstart, "nstart", lower = 1, integer = TRUE)
  benchmark_assert_number(iter.max, "iter.max", lower = 1, integer = TRUE)
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  x <- GetAssayData5(
    object,
    assay = assay %||% SeuratObject::DefaultAssay(object),
    layer = layer
  )
  x <- benchmark_numeric_matrix(x, "spatial expression", TRUE)
  if (!setequal(colnames(x), colnames(object))) {
    stop("Use a complete spatial expression layer.", call. = FALSE)
  }
  x <- x[
    sort(rownames(x), method = "radix"),
    sort(colnames(x), method = "radix"),
    drop = FALSE
  ]
  if (layer == "counts") {
    totals <- disk_col_sums(x)
    if (matrix_value_issue(x) != 0L || any(totals <= 0)) {
      stop("Use non-negative counts and non-empty spots.", call. = FALSE)
    }
    if (!is_disk_matrix(x)) {
      x <- log1p(x %*% Matrix::Diagonal(x = 10000 / totals))
      colnames(x) <- names(totals)
    }
  }
  if (is_disk_matrix(x)) {
    read_rows <- function(rows) {
      m <- disk_ensure_dgc(x, features = rows)
      if (layer == "counts") {
        m <- log1p(m %*% Matrix::Diagonal(x = 10000 / totals))
        colnames(m) <- names(totals)
      }
      m
    }
    variance <- unlist(
      lapply(disk_row_chunks(x), function(rows) {
        fast_row_vars(read_rows(rows))
      }),
      use.names = FALSE
    )
  } else {
    variance <- fast_row_vars(x)
  }
  top <- order(-signif(variance, 13L), rownames(x), method = "radix")
  selected <- utils::head(top[variance[top] > 0], nfeatures)
  if (!length(selected)) {
    stop("No variable features for clustering.", call. = FALSE)
  }
  selected_data <- if (is_disk_matrix(x)) {
    read_rows(selected)
  } else {
    x[selected, , drop = FALSE]
  }
  observations <- t(as.matrix(selected_data))
  fit <- stats::kmeans(
    observations,
    centers = n_clusters,
    nstart = nstart,
    iter.max = iter.max
  )
  if (isTRUE(fit$ifault > 0L) || fit$iter > iter.max) {
    stop("K-means did not converge.", call. = FALSE)
  }
  object[[cluster_colname]] <- fit$cluster[colnames(object)]
  object
}

benchmark_deconvolution_baseline <- function(
  object,
  method,
  reference,
  reference_label,
  assay = NULL,
  layer = "counts",
  reference_assay = NULL,
  reference_layer = "counts",
  sig_matrix = NULL
) {
  if (is.null(sig_matrix) || method == "Mean") {
    if (!inherits(reference, "Seurat")) {
      stop("Supply a Seurat reference with annotated cells.", call. = FALSE)
    }
    training <- GetAssayData5(
      reference,
      assay = reference_assay %||% SeuratObject::DefaultAssay(reference),
      layer = reference_layer
    )
    input <- deconv_align_reference(
      training,
      reference,
      reference_label,
      verbose = FALSE
    )
    groups <- split(seq_along(input$labels), input$labels, drop = TRUE)
    if (method == "Mean") {
      if (!is.null(sig_matrix)) {
        stop(
          "Mean uses reference cell type frequencies. Omit sig_matrix.",
          call. = FALSE
        )
      }
      return(matrix(
        lengths(groups) / sum(lengths(groups)),
        nrow = ncol(object),
        ncol = length(groups),
        byrow = TRUE,
        dimnames = list(colnames(object), names(groups))
      ))
    }
    sig_matrix <- matrix(
      vapply(
        groups,
        function(j) disk_row_means(input$counts[, j, drop = FALSE]),
        numeric(nrow(training))
      ),
      nrow = nrow(training),
      ncol = length(groups),
      dimnames = list(rownames(training), names(groups))
    )
  }
  x <- if (inherits(object, "Seurat")) {
    GetAssayData5(
      object,
      assay = assay %||% SeuratObject::DefaultAssay(object),
      layer = layer
    )
  } else {
    SummarizedExperiment::assay(object, assay %||% layer)
  }
  x <- benchmark_numeric_matrix(x, "mixtures", TRUE)
  sig_matrix <- benchmark_numeric_matrix(
    sig_matrix,
    "reference signatures",
    TRUE
  )
  features <- intersect(rownames(sig_matrix), rownames(x))
  design <- as.matrix(sig_matrix[features, , drop = FALSE])
  if (
    matrix_value_issue(x) != 0L ||
      any(design < 0) ||
      !length(features) ||
      qr(design)$rank != ncol(design)
  ) {
    stop(
      "NNLS requires non-negative inputs and linearly independent signatures on shared features.",
      call. = FALSE
    )
  }
  check_r("nnls", install = FALSE, strict = TRUE, verbose = FALSE)
  solve_block <- function(block) {
    vapply(
      seq_len(ncol(block)),
      function(i) {
        fit <- nnls::nnls(design, as.numeric(block[, i]))
        b <- fit$x
        if (fit$mode != 1L || any(!is.finite(b)) || sum(b) <= 0) {
          stop(
            "NNLS could not estimate a nonzero mixture for ",
            colnames(block)[i],
            ".",
            call. = FALSE
          )
        }
        b / sum(b)
      },
      numeric(ncol(design))
    )
  }
  values <- x[features, , drop = FALSE]
  estimates <- if (is_disk_matrix(values)) {
    unlist(
      lapply(disk_column_chunks(values), function(cells) {
        solve_block(disk_ensure_dgc(values, cells = cells))
      }),
      use.names = FALSE
    )
  } else {
    solve_block(values)
  }
  matrix(
    estimates,
    nrow = ncol(x),
    ncol = ncol(design),
    byrow = TRUE,
    dimnames = list(colnames(x), colnames(design))
  )
}

benchmark_check_edge_count <- function(regulators, targets) {
  n <- as.double(length(regulators)) * length(targets)
  limit <- getOption("scop.benchmark.memory_limit_mb", Inf) * 1024^2
  if (n > 2e7 || n * 128 > limit) {
    stop(
      "The candidate product is too large. Supply a smaller candidate edge table or restrict regulators and targets.",
      call. = FALSE
    )
  }
}

benchmark_correlation <- function(
  object,
  regulators = NULL,
  targets = NULL,
  assay = NULL,
  layer = "counts",
  candidate_keys = NULL,
  directed = TRUE
) {
  x <- GetAssayData5(
    object,
    assay = assay %||% SeuratObject::DefaultAssay(object),
    layer = layer
  )
  x <- benchmark_numeric_matrix(x, "expression", TRUE)
  genes <- rownames(x)
  regulators <- regulators %||% genes
  targets <- targets %||% genes
  if (
    !all(c(regulators, targets) %in% genes) ||
      !length(regulators) ||
      !length(targets) ||
      anyDuplicated(regulators) ||
      anyDuplicated(targets)
  ) {
    stop("Choose distinct, measured regulators and targets.", call. = FALSE)
  }
  if (ncol(x) < 2L) {
    stop("Correlation needs at least two cells.", call. = FALSE)
  }
  if (!is.null(candidate_keys)) {
    from <- sub("\t.*", "", candidate_keys)
    to <- sub(".*\t", "", candidate_keys)
    valid <- from %in% regulators & to %in% targets
    if (!directed) {
      reverse <- !valid & to %in% regulators & from %in% targets
      tmp <- from[reverse]
      from[reverse] <- to[reverse]
      to[reverse] <- tmp
      valid <- valid | reverse
    }
    if (!any(valid)) {
      stop("No candidate edges connect measured genes.", call. = FALSE)
    }
    by_target <- split(from[valid], to[valid])
    targets <- names(by_target)
    regulators <- unique(from[valid])
  }
  if (is.null(candidate_keys)) {
    benchmark_check_edge_count(regulators, targets)
  }
  read_genes <- function(ids) {
    disk_transpose(x, features = ids)
  }
  reuse <- length(regulators) * as.double(ncol(x)) <= 2^22
  predictors <- if (reuse) read_genes(regulators)
  width <- if (is.null(candidate_keys)) 2048L else 256L
  chunks <- split(targets, ceiling(seq_along(targets) / width))
  edges <- do.call(
    rbind,
    unname(lapply(chunks, function(genes) {
      selected <- if (is.null(candidate_keys)) {
        regulators
      } else {
        unique(unlist(by_target[genes], use.names = FALSE))
      }
      rows <- disk_analysis_blocks(
        length(selected),
        ncol(x),
        cap = length(selected)
      )
      cols <- disk_analysis_blocks(length(genes), ncol(x), cap = width)
      parts <- lapply(cols, function(j) {
        targets_j <- genes[j]
        b <- if (reuse && all(targets_j %in% regulators)) {
          predictors[, targets_j, drop = FALSE]
        } else {
          read_genes(targets_j)
        }
        block <- lapply(rows, function(i) {
          ids <- selected[i]
          a <- if (!reuse) {
            read_genes(ids)
          } else if (identical(ids, regulators)) {
            predictors
          } else {
            predictors[, ids, drop = FALSE]
          }
          moments <- grn_finite_pearson_cpp(a, b, capabilities("long.double"))
          if (is.null(moments)) {
            stop(
              "Unable to compute finite Pearson correlations.",
              call. = FALSE
            )
          }
          moments$correlation
        })
        correlations <- do.call(rbind, block)
        if (!is.null(candidate_keys)) {
          for (gene in targets_j) {
            correlations[!selected %in% by_target[[gene]], gene] <- NA_real_
          }
        }
        grn_rna_matrix_edges(correlations)
      })
      do.call(rbind, parts)
    }))
  )
  list(
    edges = edges[edges$regulator != edges$target, , drop = FALSE],
    native_directed = FALSE
  )
}

benchmark_expression_support <- function(
  object,
  group.by,
  lr_pairs,
  assay = NULL,
  layer = "counts",
  min_fraction = .1
) {
  benchmark_assert_number(min_fraction, "min_fraction", lower = 0, upper = 1)
  if (
    !is.data.frame(lr_pairs) ||
      !all(c("ligand", "receptor") %in% names(lr_pairs)) ||
      !nrow(lr_pairs) ||
      anyNA(benchmark_ccc_row_keys(lr_pairs, "lr_only")) ||
      anyDuplicated(benchmark_ccc_row_keys(lr_pairs, "lr_only"))
  ) {
    stop(
      "Supply distinct ligand and receptor pairs in lr_pairs.",
      call. = FALSE
    )
  }
  x <- GetAssayData5(
    object,
    assay = assay %||% SeuratObject::DefaultAssay(object),
    layer = layer
  )
  labels <- benchmark_unit_vector(group.by, colnames(x), "group.by", object)
  lig <- as.character(lr_pairs$ligand)
  rec <- as.character(lr_pairs$receptor)
  genes <- unique(c(lig, rec))
  if (!all(genes %in% rownames(x))) {
    stop(
      "Use ligand and receptor genes measured in the selected layer.",
      call. = FALSE
    )
  }
  x <- benchmark_numeric_matrix(
    x[genes, , drop = FALSE],
    "ligand and receptor expression",
    TRUE
  )
  if (matrix_value_issue(x) != 0L) {
    stop(
      "Expression support requires non-negative measurements.",
      call. = FALSE
    )
  }
  groups <- split(seq_len(ncol(x)), as.character(labels))
  sizes <- lengths(groups)
  if (is_disk_matrix(x)) {
    group <- factor(labels, levels = names(groups))
    stats <- thismatrix::disk_group_stats(x, group)
    sums <- stats$sum
    positive <- stats$nnz
  } else {
    weights <- Matrix::sparseMatrix(
      i = unlist(groups, use.names = FALSE),
      j = rep(seq_along(groups), lengths(groups)),
      x = 1,
      dims = c(ncol(x), length(groups)),
      dimnames = list(colnames(x), names(groups))
    )
    sums <- x %*% weights
    positive <- (x > 0) %*% weights
  }
  means <- sweep(as.matrix(sums), 2L, sizes, "/")
  detected <- sweep(as.matrix(positive), 2L, sizes, "/")
  grid <- expand.grid(
    sender = names(groups),
    receiver = names(groups),
    pair = seq_along(lig),
    stringsAsFactors = FALSE
  )
  grid$ligand <- lig[grid$pair]
  grid$receptor <- rec[grid$pair]
  a <- cbind(match(grid$ligand, genes), match(grid$sender, names(groups)))
  b <- cbind(match(grid$receptor, genes), match(grid$receiver, names(groups)))
  grid$pair <- NULL
  grid$score <- sqrt(means[a] * means[b])
  grid$native_retained <- grid$score > 0 &
    detected[a] >= min_fraction &
    detected[b] >= min_fraction
  grid$significance_basis <- "not_tested"
  grid$method <- "ExpressionSupport"
  grid
}

benchmark_reference_state <- function(
  object,
  reference.by = NULL,
  reference = NULL,
  genome = NULL
) {
  if (xor(is.null(reference.by), is.null(reference))) {
    stop("Specify both reference.by and reference.", call. = FALSE)
  }
  cnv_validate_metadata(object, reference.by, "reference.by")
  cells <- cnv_reference_cells(
    object,
    "ReferenceState",
    reference.by,
    reference
  )
  list(
    cell_info = data.frame(cell = colnames(object), prediction = "diploid"),
    reference_cells = cells,
    genome = genome
  )
}
