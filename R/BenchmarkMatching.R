benchmark_modality_pairs <- function(x) {
  pairs <- if (is.list(x) && !is.data.frame(x)) x[["pairs"]] else x
  if (is.data.frame(pairs)) {
    if (!all(c("rna", "atac") %in% names(pairs))) {
      stop("Use rna and atac columns for paired identities.", call. = FALSE)
    }
    pairs <- stats::setNames(as.character(pairs$atac), as.character(pairs$rna))
  }
  if (
    !is.character(pairs) ||
      is.null(names(pairs)) ||
      length(pairs) < 2L ||
      anyNA(c(names(pairs), pairs)) ||
      any(!nzchar(trimws(c(names(pairs), pairs)))) ||
      anyDuplicated(names(pairs)) ||
      anyDuplicated(pairs)
  ) {
    stop(
      "Supply a one-to-one named RNA to ATAC reference for at least two cells.",
      call. = FALSE
    )
  }
  pairs
}

benchmark_crossmodal_matrix <- function(x, features, cells) {
  if (
    !is.numeric(matrix_values(x)) ||
      any(!is.finite(matrix_values(x))) ||
      any(matrix_values(x) < 0)
  ) {
    stop(
      "Use non-negative finite counts for cross-modal projection.",
      call. = FALSE
    )
  }
  if (inherits(x, "sparseMatrix")) {
    x <- methods::as(x, "dgCMatrix")
    return(Matrix::sparseMatrix(
      i = x@i,
      p = x@p,
      x = x@x,
      index1 = FALSE,
      dims = dim(x),
      dimnames = list(features, cells)
    ))
  }
  matrix(as.numeric(x), nrow = nrow(x), dimnames = list(features, cells))
}

benchmark_feature_links <- function(
  object,
  assay,
  rna,
  atac,
  feature_map,
  genome
) {
  if (is.null(feature_map)) {
    annotation <- get_namespace_fun("Signac", "Annotation")(object[[assay]])
    if (!length(annotation) || is.null(annotation$gene_name)) {
      stop(
        "Provide a fixed peak-to-gene feature_map or a gene annotation.",
        call. = FALSE
      )
    }
    benchmark_atac_build(annotation, genome)
    transcripts <- if (!is.null(annotation$type)) {
      annotation[annotation$type %in% c("transcript", "gene")]
    } else {
      annotation
    }
    if (!length(transcripts)) {
      stop("The annotation has no transcript or gene spans.", call. = FALSE)
    }
    ranges <- getExportedValue("Signac", "granges")(object[[assay]])
    ids <- atac_range_ids(ranges)
    if (!identical(as.vector(ids), as.vector(rownames(atac)))) {
      stop("The chromatin intervals are not aligned.", call. = FALSE)
    }
    promoters <- GenomicRanges::promoters(
      transcripts,
      upstream = 2000L,
      downstream = 500L
    )
    hits <- GenomicRanges::findOverlaps(ranges, promoters, ignore.strand = TRUE)
    links <- data.frame(
      peak = ids[S4Vectors::queryHits(hits)],
      gene = as.character(transcripts$gene_name[S4Vectors::subjectHits(hits)])
    )
    links <- unique(links[links$gene %in% rownames(rna), , drop = FALSE])
  } else {
    benchmark_atac_build(feature_map, genome)
    if (
      !identical(
        benchmark_coordinate_system(feature_map, fallback = "1-based-closed"),
        "1-based-closed"
      )
    ) {
      stop(
        "Use 1-based-closed assay peak identifiers for the feature_map.",
        call. = FALSE
      )
    }
    links <- if (is.character(feature_map) && !is.null(names(feature_map))) {
      data.frame(peak = names(feature_map), gene = unname(feature_map))
    } else {
      feature_map
    }
    if (!is.data.frame(links) || !all(c("peak", "gene") %in% names(links))) {
      stop("Use a peak-to-gene feature_map.", call. = FALSE)
    }
    links <- data.frame(
      peak = as.character(links$peak),
      gene = as.character(links$gene)
    )
    if (
      anyDuplicated(links) ||
        !all(links$peak %in% rownames(atac)) ||
        !all(links$gene %in% rownames(rna))
    ) {
      stop("Duplicated or unaligned peak-to-gene associations.", call. = FALSE)
    }
  }
  genes <- sort(unique(links$gene), method = "radix")
  if (length(genes) < 2L) {
    stop(
      "At least two genes need independent chromatin features.",
      call. = FALSE
    )
  }
  mapping <- Matrix::sparseMatrix(
    i = match(links$gene, genes),
    j = match(links$peak, rownames(atac)),
    x = 1,
    dims = c(length(genes), nrow(atac)),
    dimnames = list(genes, rownames(atac))
  )
  list(
    rna = rna[genes, , drop = FALSE],
    atac = mapping %*% atac,
    feature_hash = rlang::hash(links),
    n_links = nrow(links)
  )
}

benchmark_blind_pairs <- function(inputs, seed) {
  restore <- rng_seed_restorer()
  on.exit(restore(), add = TRUE)
  set.seed(seed)
  cells <- lapply(inputs[c("rna", "atac")], function(x) sample(colnames(x)))
  features <- paste0("F", seq_len(nrow(inputs$rna)))
  masked <- lapply(names(cells), function(key) {
    ids <- cells[[key]]
    benchmark_crossmodal_matrix(
      inputs[[key]][, ids, drop = FALSE],
      features,
      paste0(key, seq_along(ids))
    )
  })
  names(masked) <- names(cells)
  list(input = masked, cells = cells)
}

benchmark_normalize_modality <- function(x) {
  depth <- Matrix::colSums(x)
  normalized <- log1p(x %*% Matrix::Diagonal(x = 1e4 / pmax(depth, 1)))
  dimnames(normalized) <- dimnames(x)
  normalized
}

benchmark_match_modalities <- function(rna, atac, method) {
  if (!identical(rownames(rna), rownames(atac))) {
    stop("Unaligned feature space.", call. = FALSE)
  }
  list(
    rna = benchmark_normalize_modality(rna),
    atac = benchmark_normalize_modality(atac),
    distance = method
  )
}

benchmark_crossmodal_distances <- function(x, y, method) {
  product <- as.matrix(Matrix::crossprod(x, y))
  nx <- as.numeric(Matrix::colSums(x * x))
  ny <- as.numeric(Matrix::colSums(y * y))
  if (method == "Euclidean") {
    d <- outer(nx, ny, "+") - 2 * product
    d[d < 0] <- 0
    return(sqrt(d))
  }
  if (method == "Pearson") {
    mx <- as.numeric(Matrix::colMeans(x))
    my <- as.numeric(Matrix::colMeans(y))
    product <- product - nrow(x) * outer(mx, my)
    centered <- function(norm, average, n) {
      residual <- norm - n * average^2
      residual[residual <= 64 * .Machine$double.eps * norm] <- 0
      residual
    }
    nx <- centered(nx, mx, nrow(x))
    ny <- centered(ny, my, nrow(y))
  } else if (method != "Cosine") {
    stop("Unknown cross-modal distance.", call. = FALSE)
  }
  norms <- outer(sqrt(nx), sqrt(ny))
  d <- 1 - product / norms
  d[norms == 0] <- 1
  d[d < 0] <- 0
  d[d > 2] <- 2
  d
}

benchmark_match_scores <- function(
  value,
  pairs,
  top_k,
  labels = NULL,
  block_size = 256L
) {
  benchmark_assert_number(top_k, "top_k", lower = 1L, integer = TRUE)
  benchmark_assert_number(block_size, "block_size", lower = 1L, integer = TRUE)
  n <- length(pairs)
  k <- min(n, top_k)
  rna <- names(pairs)
  atac <- unname(pairs)
  if (is.atomic(value) && is.null(dim(value)) && is.character(value)) {
    value <- list(matches = value)
  }
  if (!is.list(value) || is.data.frame(value)) {
    value <- list(distances = value)
  }
  for (key in intersect(
    names(value),
    c("matches", "distances", "rna", "atac")
  )) {
    benchmark_check_complete(value[[key]])
  }
  if (!is.null(value[["matches"]])) {
    pred <- benchmark_modality_pairs(value[["matches"]])
    if (!setequal(names(pred), rna) || !setequal(pred, atac)) {
      stop("The predicted pairs do not cover the same cells.", call. = FALSE)
    }
    top <- as.numeric(pred[rna] == atac)
    tab <- data.frame(
      rna = rna,
      atac = atac,
      matched = unname(pred[rna]),
      top1 = top
    )
    metrics <- benchmark_observations(
      c(top1 = mean(top)),
      n,
      category = "matching"
    )
  } else {
    d <- value[["distances"]]
    if (!is.null(d)) {
      d <- benchmark_numeric_matrix(d, "pair distances", TRUE)
      if (
        any(matrix_values(d) < 0) ||
          !setequal(rownames(d), rna) ||
          !setequal(colnames(d), atac)
      ) {
        stop(
          "Expected non-negative distances for exactly the reference RNA and ATAC cells.",
          call. = FALSE
        )
      }
    } else {
      x <- benchmark_numeric_matrix(value[["rna"]], "RNA projection", TRUE)
      y <- benchmark_numeric_matrix(value[["atac"]], "ATAC projection", TRUE)
      if (
        !setequal(colnames(x), rna) ||
          !setequal(colnames(y), atac) ||
          !identical(rownames(x), rownames(y))
      ) {
        stop("Unaligned projections for modality matching.", call. = FALSE)
      }
      y <- y[, atac, drop = FALSE]
    }
    harmonic <- c(0, cumsum(1 / seq_len(n)))
    chunks <- split(seq_len(n), ceiling(seq_len(n) / block_size))
    tab <- do.call(
      rbind,
      lapply(chunks, function(i) {
        distances <- if (!is.null(d)) {
          as.matrix(d[rna[i], atac, drop = FALSE])
        } else {
          benchmark_crossmodal_distances(
            x[, rna[i], drop = FALSE],
            y,
            value[["distance"]]
          )
        }
        if (any(!is.finite(distances))) {
          stop("Non-finite pair distances.", call. = FALSE)
        }
        paired <- distances[cbind(seq_along(i), i)]
        tolerance <- 32 * .Machine$double.eps * pmax(1, abs(paired))
        lower <- rowSums(distances < paired - tolerance)
        ties <- rowSums(abs(distances - paired) <= tolerance)
        rr <- (harmonic[lower + ties + 1] - harmonic[lower + 1]) / ties
        data.frame(
          rna = rna[i],
          atac = atac[i],
          paired_distance = paired,
          n_closer = lower,
          n_tied = ties,
          top1 = as.numeric(lower == 0) / ties,
          topK = pmin(1, pmax(0, (k - lower) / ties)),
          reciprocal_rank = rr,
          FOSCTTM = (lower + (ties - 1) / 2) / (n - 1),
          FOSCTTM_strict = lower / (n - 1),
          row.names = NULL
        )
      })
    )
    rownames(tab) <- NULL
    metrics <- rbind(
      benchmark_observations(
        c(
          top1 = mean(tab$top1),
          topK = mean(tab$topK),
          MRR = mean(tab$reciprocal_rank),
          FOSCTTM = mean(tab$FOSCTTM)
        ),
        n,
        c("higher", "higher", "higher", "lower"),
        "matching",
        ranking = c(TRUE, k < n, TRUE, TRUE)
      ),
      benchmark_observations(
        c(
          FOSCTTM_strict = mean(tab$FOSCTTM_strict),
          paired_distance = mean(tab$paired_distance)
        ),
        n,
        "lower",
        "diagnostic",
        comparable = c(TRUE, FALSE),
        ranking = FALSE
      )
    )
  }
  group <- NULL
  if (!is.null(labels)) {
    tab$celltype <- as.character(benchmark_unit_vector(labels, rna, "celltype"))
    group <- do.call(
      rbind,
      lapply(split(tab, tab$celltype), function(z) {
        data.frame(
          celltype = z$celltype[1],
          n = nrow(z),
          top1 = mean(z$top1),
          topK = if (!is.null(z$topK)) mean(z$topK) else NA_real_,
          row.names = NULL
        )
      })
    )
  }
  list(
    observations = metrics,
    per_cell = tab,
    per_celltype = group,
    n_expected = n,
    n_evaluated = n
  )
}

benchmark_modality_split <- function(
  object,
  ids,
  test_cells,
  train_cells,
  split.by,
  test_groups
) {
  valid <- function(x) {
    is.character(x) &&
      length(x) > 0L &&
      !anyNA(x) &&
      !anyDuplicated(x) &&
      all(x %in% ids)
  }
  groups <- if (!is.null(split.by)) {
    benchmark_unit_vector(split.by, ids, "split.by", object)
  }
  if (!is.null(test_groups)) {
    if (
      !is.null(test_cells) ||
        is.null(groups) ||
        !length(test_groups) ||
        anyNA(test_groups) ||
        anyDuplicated(test_groups) ||
        !all(test_groups %in% groups)
    ) {
      stop(
        "Supply split.by and distinct held-out groups or specify test_cells.",
        call. = FALSE
      )
    }
    test_cells <- ids[groups %in% test_groups]
  }
  if (!valid(test_cells)) {
    stop("Supply distinct held-out test_cells or test_groups.", call. = FALSE)
  }
  train_cells <- train_cells %||% setdiff(ids, test_cells)
  if (!valid(train_cells) || length(intersect(train_cells, test_cells))) {
    stop("Use disjoint training and held-out cells.", call. = FALSE)
  }
  if (
    !is.null(groups) &&
      length(intersect(groups[train_cells], groups[test_cells]))
  ) {
    stop("Training and held-out groups overlap.", call. = FALSE)
  }
  list(
    train_cells = unname(train_cells),
    test_cells = unname(test_cells),
    split_by = if (length(split.by) == 1L) split.by,
    train_groups = unique(as.character(groups[train_cells])),
    test_groups = unique(as.character(groups[test_cells]))
  )
}

benchmark_predict_modality <- function(
  train,
  query,
  response,
  method,
  k = 5L,
  block_size = 256L
) {
  if (
    !identical(rownames(train), rownames(query)) ||
      !identical(colnames(train), colnames(response)) ||
      length(intersect(colnames(train), colnames(query)))
  ) {
    stop("Invalid training and query alignment.", call. = FALSE)
  }
  benchmark_assert_number(k, "k", lower = 1, integer = TRUE)
  benchmark_assert_number(block_size, "block_size", lower = 1, integer = TRUE)
  if (method == "Mean") {
    pred <- Matrix::Matrix(
      Matrix::rowMeans(response),
      nrow = nrow(response),
      ncol = ncol(query)
    )
  } else {
    if (method != "KNN") {
      stop("Unknown cross-modal prediction method.", call. = FALSE)
    }
    train <- benchmark_normalize_modality(train)
    query <- benchmark_normalize_modality(query)
    k <- min(k, ncol(train))
    chunks <- split(
      seq_len(ncol(query)),
      ceiling(seq_len(ncol(query)) / block_size)
    )
    pred <- do.call(
      cbind,
      lapply(chunks, function(j) {
        d <- benchmark_crossmodal_distances(
          train,
          query[, j, drop = FALSE],
          "Cosine"
        )
        neighbor <- lapply(seq_along(j), function(i) {
          w <- benchmark_top_weights(-d[, i], k) / k
          hit <- which(w > 0)
          list(idx = hit, weight = w[hit])
        })
        indices <- lapply(neighbor, "[[", "idx")
        weights <- Matrix::sparseMatrix(
          i = unlist(indices, use.names = FALSE),
          j = rep(seq_along(j), lengths(indices)),
          x = unlist(lapply(neighbor, "[[", "weight"), use.names = FALSE),
          dims = c(ncol(train), length(j))
        )
        response %*% weights
      })
    )
  }
  dimnames(pred) <- list(rownames(response), colnames(query))
  pred
}

benchmark_validate_modality_split <- function(
  split,
  reference,
  raw,
  genome,
  system
) {
  if (is.null(split)) {
    return(NULL)
  }
  if (
    !is.list(split) ||
      is.data.frame(split) ||
      is.null(names(split)) ||
      anyNA(names(split)) ||
      any(!nzchar(names(split))) ||
      anyDuplicated(names(split))
  ) {
    stop("Provide a named modality split.", call. = FALSE)
  }
  if (!is.null(split$split_by)) {
    validate_scalar_string(split$split_by, "split_by")
  }
  valid <- function(x) {
    is.character(x) &&
      length(x) > 0L &&
      !anyNA(x) &&
      all(nzchar(trimws(x))) &&
      !anyDuplicated(x)
  }
  if (
    !valid(split$train_cells) ||
      !valid(split$test_cells) ||
      !setequal(split$test_cells, colnames(reference)) ||
      length(intersect(split$train_cells, split$test_cells))
  ) {
    stop(
      "The reference does not match the disjoint held-out cells.",
      call. = FALSE
    )
  }
  if (
    !is.null(split$split_by) ||
      length(split$train_groups) ||
      length(split$test_groups)
  ) {
    if (
      !valid(split$train_groups) ||
        !valid(split$test_groups) ||
        length(intersect(split$train_groups, split$test_groups))
    ) {
      stop(
        "Training and held-out groups must be distinct and non-overlapping.",
        call. = FALSE
      )
    }
  }
  features <- split$features %||% rownames(raw)
  if (!valid(features)) {
    stop("Invalid held-out target features.", call. = FALSE)
  }
  if (!is.null(genome)) {
    benchmark_atac_build(split, genome)
  }
  if (!is.null(system)) {
    keys <- if (
      is.null(split[["coordinate_system"]]) && setequal(features, rownames(raw))
    ) {
      rownames(reference)
    } else {
      benchmark_peak_ids(
        features,
        genome,
        benchmark_coordinate_system(split, fallback = system)
      )
    }
    if (anyDuplicated(keys) || !setequal(keys, rownames(reference))) {
      stop("The held-out target features have changed.", call. = FALSE)
    }
    split$coordinate_system <- system
    split$genome <- genome
  } else if (!setequal(features, rownames(reference))) {
    stop("The held-out target features have changed.", call. = FALSE)
  }
  split$features <- rownames(raw)
  split
}

benchmark_consistent_holdout <- function(scores, split) {
  valid <- Filter(
    function(s) {
      !((s$evaluation_status %||% "success") %in%
        c("failed", "not_run", "unscorable"))
    },
    scores
  )
  if (!length(valid)) {
    return(split)
  }
  splits <- lapply(valid, "[[", "split")
  split <- split %||% splits[[1L]]
  same <- function(x) {
    if (is.null(x) || is.null(split)) {
      return(is.null(x) && is.null(split))
    }
    equal <- function(key) setequal(x[[key]], split[[key]])
    identical(x[["split_by"]], split[["split_by"]]) &&
      all(vapply(
        c(
          "train_cells",
          "test_cells",
          "train_groups",
          "test_groups",
          "features"
        ),
        equal,
        logical(1)
      ))
  }
  if (!all(vapply(splits, same, logical(1)))) {
    stop("Incompatible held-out splits across methods.", call. = FALSE)
  }
  split
}

benchmark_modality_matrix <- function(
  x,
  binary,
  reference,
  genome,
  coordinate_system
) {
  benchmark_check_complete(x)
  wrapper <- if (is.list(x) && !is.data.frame(x)) x
  if (!is.null(wrapper)) {
    key <- if (!reference) {
      "prediction"
    } else if (binary) {
      "atac"
    } else {
      "rna"
    }
    x <- wrapper[[key]]
  }
  benchmark_check_complete(x)
  x <- benchmark_numeric_matrix(
    x,
    if (reference) "held-out modality" else "modality prediction",
    TRUE
  )
  if (
    !is.null(genome) ||
      !is.null(wrapper[["genome"]]) ||
      !is.null(attr(x, "genome", exact = TRUE))
  ) {
    genome <- benchmark_atac_build(x, genome %||% wrapper[["genome"]])
    if (!is.null(wrapper)) benchmark_atac_build(wrapper, genome)
  }
  if (binary) {
    coordinates <- grepl("^.+[:-][0-9]+-[0-9]+$", rownames(x))
    system <- benchmark_coordinate_system(
      wrapper,
      x,
      fallback = coordinate_system
    )
    if (any(coordinates)) {
      if (!all(coordinates)) {
        stop(
          "Do not mix genomic and arbitrary feature identifiers.",
          call. = FALSE
        )
      }
      if (is.null(genome)) {
        stop(
          "Specify a reference genome for accessibility prediction.",
          call. = FALSE
        )
      }
      ids <- benchmark_peak_ids(rownames(x), genome, system)
      if (anyDuplicated(ids)) {
        stop("Duplicate accessibility intervals.", call. = FALSE)
      }
      rownames(x) <- ids
    }
    if (reference && !all(matrix_values(x) %in% c(0, 1))) {
      stop(
        "Use binary accessibility as the prediction reference.",
        call. = FALSE
      )
    }
    if (!reference && any(matrix_values(x) < 0 | matrix_values(x) > 1)) {
      stop(
        "Use accessibility probabilities between zero and one.",
        call. = FALSE
      )
    }
  }
  x
}
