gene_set_scoring_to_dgC <- function(expr) {
  thisutils::as_dgc_matrix(expr)
}

gene_set_scoring_drop_stored_zeros <- function(expr) {
  if (!inherits(expr, "sparseMatrix")) {
    return(expr)
  }
  if (inherits(expr, "dgCMatrix") && !any(expr@x == 0)) {
    return(expr)
  }
  Matrix::drop0(expr)
}

normalize_gene_set_scoring_method <- function(method, arg_name = "method") {
  method_map <- c(
    "seurat" = "Seurat",
    "aucell" = "AUCell",
    "ucell" = "UCell",
    "gsva" = "GSVA",
    "ssgsea" = "ssGSEA",
    "zscore" = "zscore",
    "plage" = "PLAGE",
    "vision" = "VISION"
  )
  method_key <- tolower(as.character(method[[1]]))
  if (!method_key %in% names(method_map)) {
    log_message(
      "{.arg {arg_name}} must be one of {.val {unname(method_map)}}",
      message_type = "error"
    )
  }
  unname(method_map[[method_key]])
}

gene_set_scoring_make_score_prefix <- function(prefix = NULL, fallback = NULL) {
  prefix_use <- prefix %||% ""
  prefix_use <- as.character(prefix_use[[1]])
  if (!is.na(prefix_use) && nzchar(prefix_use)) {
    return(prefix_use)
  }
  fallback_use <- fallback %||% ""
  fallback_use <- as.character(fallback_use[[1]])
  if (!is.na(fallback_use) && nzchar(fallback_use)) {
    return(fallback_use)
  }
  ""
}

gene_set_scoring_split_terms <- function(term2gene, term2name, id_type) {
  terms <- as.character(term2gene[["Term"]])
  term_ids <- unique(terms)
  label_ids <- as.character(term2name[["Term"]])
  if (anyDuplicated(label_ids)) {
    log_message(
      "{.arg TERM2NAME} must contain one label per term ID.",
      message_type = "error"
    )
  }
  labels <- term2name[["Name"]][match(term_ids, label_ids)]
  i <- order(labels, na.last = NA)
  stats::setNames(
    split(term2gene[[id_type]], factor(terms, levels = term_ids[i])),
    as.character(labels[i])
  )
}

gene_set_scoring_make_score_colnames <- function(
  feature_names,
  prefix = NULL,
  fallback = NULL
) {
  prefix_use <- gene_set_scoring_make_score_prefix(
    prefix = prefix,
    fallback = fallback
  )
  if (nzchar(prefix_use)) {
    return(make.names(paste(prefix_use, feature_names, sep = "_")))
  }
  make.names(feature_names)
}

gene_set_scoring_make_classification_colname <- function(
  prefix = NULL,
  fallback = NULL
) {
  prefix_use <- gene_set_scoring_make_score_prefix(
    prefix = prefix,
    fallback = fallback
  )
  if (nzchar(prefix_use)) {
    return(make.names(paste0(prefix_use, "_classification")))
  }
  "classification"
}

gene_set_scoring_indices <- function(gene_sets, feature_names) {
  feature_idx <- stats::setNames(seq_along(feature_names), feature_names)
  if (
    length(gene_sets) >= 2L &&
      all(vapply(
        gene_sets,
        function(gs) is.character(gs) && is.null(attributes(gs)),
        logical(1)
      ))
  ) {
    idx <- unname(feature_idx[as.character(unlist(
      gene_sets,
      use.names = FALSE
    ))])
    keep <- !is.na(idx)
    sets <- rep.int(seq_along(gene_sets), lengths(gene_sets))
    groups <- split(
      idx[keep],
      factor(sets[keep], levels = seq_along(gene_sets))
    )
    return(stats::setNames(
      lapply(groups, function(idx) unique(as.integer(idx))),
      names(gene_sets)
    ))
  }
  stats::setNames(
    lapply(gene_sets, function(gs) {
      idx <- unname(feature_idx[gs])
      idx <- idx[!is.na(idx)]
      unique(as.integer(idx))
    }),
    names(gene_sets)
  )
}

gene_set_scoring_subset_to_index_union <- function(expr, gene_set_idx) {
  union_idx <- sort(unique(unlist(gene_set_idx, use.names = FALSE)))
  if (!length(union_idx)) {
    return(list(expr = expr, gene_sets = gene_set_idx))
  }
  index_map <- integer(nrow(expr))
  index_map[union_idx] <- seq_along(union_idx)
  list(
    expr = expr[union_idx, , drop = FALSE],
    gene_sets = stats::setNames(
      lapply(gene_set_idx, function(idx) {
        as.integer(index_map[idx])
      }),
      names(gene_set_idx)
    )
  )
}

gene_set_scoring_drop_invalid_score_sets <- function(scores) {
  keep <- colSums(!is.na(scores)) > 0
  scores[, keep, drop = FALSE]
}

disk_nonzero_mask <- function(x) {
  if (
    !is_disk_matrix(x) ||
      !identical(x@dtype, "uint32") ||
      !identical(x@transform, "log1p_norm") ||
      !ncol(x) ||
      !nrow(x) ||
      length(x@col_scale) != ncol(x) ||
      any(!is.finite(x@col_scale) | x@col_scale < 0) ||
      !file.exists(file.path(x@path, "stats.bin"))
  ) {
    return(NULL)
  }
  stats <- get_namespace_fun("thismatrix", "disk_cached_stats_impl")(x@path)
  if (
    ncol(x) != length(stats$col_sums) ||
      (length(x@col_idx) && !identical(x@col_idx, seq_len(ncol(x)))) ||
      any(x@col_scale == 0 & stats$col_sums > 0)
  ) {
    return(NULL)
  }
  mask <- stats$row_pos_nnz > 0
  if (length(x@row_idx)) {
    mask <- mask[x@row_idx]
  }
  mask
}

gene_set_scoring_nonzero_rows <- function(expr) {
  if (inherits(expr, "DiskMatrix")) {
    cached <- disk_nonzero_mask(expr)
    if (!is.null(cached)) {
      return(cached)
    }
    st <- thismatrix::disk_matrix_stats(expr)
    return(st$row_pos_nnz > 0 | st$row_sums != 0)
  }
  totals <- if (inherits(expr, "Matrix")) {
    Matrix::rowSums(expr)
  } else {
    rowSums(expr)
  }
  keep <- totals > 0 | (is.finite(totals) & totals < 0)
  zero <- which(totals == 0)
  if (length(zero)) {
    entries <- expr[zero, , drop = FALSE] != 0
    keep[zero] <- if (inherits(entries, "Matrix")) {
      Matrix::rowSums(entries) > 0L
    } else {
      rowSums(entries) > 0L
    }
  }
  keep
}

gene_set_scoring_normalize_chunk_size <- function(
  chunk_size,
  n_genes = NULL,
  n_cells = NULL,
  max_dense_entries = 1e8
) {
  if (
    is.null(chunk_size) || length(chunk_size) == 0L || is.na(chunk_size[[1]])
  ) {
    if (
      is.null(n_genes) ||
        is.null(n_cells) ||
        !is.finite(n_genes) ||
        !is.finite(n_cells) ||
        n_genes <= 0 ||
        n_cells <= 0
    ) {
      return(0L)
    }
    chunk_size_auto <- floor(max_dense_entries / as.numeric(n_genes))
    if (
      !is.finite(chunk_size_auto) ||
        chunk_size_auto <= 0 ||
        chunk_size_auto >= n_cells
    ) {
      return(0L)
    }
    return(max(1L, as.integer(chunk_size_auto)))
  }
  if (
    is.character(chunk_size[[1]]) && identical(tolower(chunk_size[[1]]), "auto")
  ) {
    return(gene_set_scoring_normalize_chunk_size(
      chunk_size = NULL,
      n_genes = n_genes,
      n_cells = n_cells,
      max_dense_entries = max_dense_entries
    ))
  }
  if (is.na(chunk_size[[1]])) {
    return(0L)
  }
  chunk_size_num <- suppressWarnings(as.numeric(chunk_size[[1]]))
  if (!is.finite(chunk_size_num) || chunk_size_num <= 0) {
    return(0L)
  }
  as.integer(chunk_size_num)
}

aucell_rank_cutoff <- function(rank, normalized = TRUE, threshold = NULL) {
  validate_scalar_flag(normalized, "normAUC")
  if (
    !is.numeric(rank) ||
      length(rank) != 1L ||
      !is.finite(rank) ||
      round(rank) < 1 ||
      rank > .Machine$integer.max
  ) {
    stop("auc_max_rank must be a positive value.", call. = FALSE)
  }
  rank <- as.integer(round(rank))
  if (normalized && rank < 2L) {
    hint <- if (!is.null(threshold)) {
      paste0(
        " Use at least ",
        floor(1 / threshold) + 1L,
        " measured genes at this threshold."
      )
    }
    stop(
      "Normalized AUCell needs a rank cutoff of at least two.",
      hint,
      call. = FALSE
    )
  }
  rank
}

run_aucell_scores <- function(
  expr_counts,
  gene_sets,
  strategy = c("sparse", "topk", "full"),
  algorithm = c("aucell", "ctxcore"),
  seed = 0L,
  tie_method = c("first", "hash", "numpy"),
  auc_threshold = 0.05,
  normalize_by_signature_max = FALSE,
  cores = NULL,
  norm_auc = TRUE,
  raw_auc = FALSE
) {
  strategy <- match.arg(strategy)
  algorithm <- match.arg(algorithm)
  tie_method <- match.arg(tie_method)
  strategy_id <- c("topk" = 1L, "sparse" = 2L, "full" = 3L)[[strategy]]
  algorithm_id <- c("aucell" = 1L, "ctxcore" = 2L)[[algorithm]]

  gene_set_idx <- gene_set_scoring_indices(
    gene_sets = gene_sets,
    feature_names = rownames(expr_counts)
  )
  gene_set_idx <- gene_set_idx[lengths(gene_set_idx) > 0L]
  if (length(gene_set_idx) == 0L) {
    log_message(
      "No gene sets retain genes after intersecting with the expression matrix",
      message_type = "error"
    )
  }

  auc_threshold <- suppressWarnings(as.numeric(auc_threshold)[1L])
  if (!is.finite(auc_threshold) || auc_threshold <= 0 || auc_threshold > 1) {
    log_message(
      "{.arg auc_threshold} must be one finite number in (0, 1]",
      message_type = "error"
    )
  }
  auc_max_rank <- aucell_rank_cutoff(
    ceiling(auc_threshold * nrow(expr_counts)),
    algorithm == "aucell" && isTRUE(norm_auc) && !isTRUE(raw_auc),
    auc_threshold
  )
  rank_seed <- switch(
    tie_method,
    "first" = -1L,
    "hash" = as.integer(seed %||% 0L),
    "numpy" = -as.integer(seed %||% 0L) - 2L
  )
  score_block <- function(x) {
    aucell_auc_sparse(
      expr = x,
      gene_sets = gene_set_idx,
      auc_max_rank = as.integer(auc_max_rank),
      norm_auc = isTRUE(norm_auc),
      strategy = strategy_id,
      algorithm = algorithm_id,
      seed = rank_seed,
      n_threads = normalize_thread_count(cores),
      raw_auc = raw_auc
    )
  }
  scores <- if (is_disk_matrix(expr_counts)) {
    do.call(
      rbind,
      lapply(disk_column_chunks(expr_counts), function(cells) {
        score_block(disk_ensure_dgc(expr_counts, cells = cells))
      })
    )
  } else {
    score_block(gene_set_scoring_to_dgC(expr_counts))
  }
  dimnames(scores) <- list(colnames(expr_counts), names(gene_set_idx))
  names(dimnames(scores)) <- c("cells", "gene sets")
  if (isTRUE(normalize_by_signature_max)) {
    maxima <- fast_col_maxs(scores, na.rm = TRUE)
    valid <- is.finite(maxima) & maxima > 0
    if (any(valid)) {
      scores[, valid] <- sweep(
        scores[, valid, drop = FALSE],
        2L,
        maxima[valid],
        "/"
      )
    }
  }
  scores
}

aucell_max_auc_denom <- function(n_genes, auc_max_rank) {
  k <- pmin(as.numeric(n_genes), as.numeric(auc_max_rank) - 1)
  as.numeric(auc_max_rank) * k - k * (k + 1) / 2
}

aucell_score_blocks <- function(
  blocks,
  gene_sets,
  layer = "counts",
  assay = NULL,
  auc_threshold = 0.05,
  expressed_features = NULL,
  tie_method = c("first", "hash", "numpy"),
  seed = 0L,
  cores = 1L
) {
  tie_method <- match.arg(tie_method)
  if (
    !is.list(gene_sets) || length(gene_sets) == 0L || is.null(names(gene_sets))
  ) {
    log_message(
      "{.arg features} must be a non-empty named list",
      message_type = "error"
    )
  }
  auc_threshold <- suppressWarnings(as.numeric(auc_threshold)[1L])
  if (!is.finite(auc_threshold) || auc_threshold <= 0 || auc_threshold > 1) {
    log_message(
      "{.arg auc_threshold} must be one finite number in (0, 1]",
      message_type = "error"
    )
  }

  is_generator <- is.function(blocks)
  if (!is_generator && (!is.list(blocks) || length(blocks) == 0L)) {
    log_message(
      "{.arg object} must be a non-empty list or generator function",
      message_type = "error"
    )
  }

  extract_block <- function(obj) {
    if (inherits(obj, "Seurat")) {
      assay_use <- assay %||% DefaultAssay(obj)
      mat <- GetAssayData5(obj, layer = layer, assay = assay_use)
    } else {
      mat <- obj
    }
    gene_set_scoring_to_dgC(mat)
  }

  universe <- NULL
  auc_max_rank <- NULL
  sets_in_universe <- NULL
  sig_union <- NULL
  sig_union_idx <- NULL
  seen_mask <- NULL
  known_expressed <- !is.null(expressed_features)
  if (known_expressed) {
    expressed_features <- unique(as.character(expressed_features))
  }

  block_results <- list()
  block_uncertain <- list()
  block_idx <- 0L
  total_cells <- 0L

  repeat {
    block_idx <- block_idx + 1L
    raw_block <- if (is_generator) {
      blocks(block_idx)
    } else if (block_idx <= length(blocks)) {
      blocks[[block_idx]]
    } else {
      NULL
    }
    if (is.null(raw_block)) {
      block_idx <- block_idx - 1L
      break
    }

    mat <- extract_block(raw_block)
    if (ncol(mat) == 0L) {
      next
    }
    if (is.null(universe)) {
      universe <- rownames(mat)
      if (is.null(universe) || length(universe) == 0L) {
        log_message(
          "Block matrices must have non-empty rownames defining the feature universe",
          message_type = "error"
        )
      }
      auc_max_rank <- aucell_rank_cutoff(
        ceiling(auc_threshold * length(universe)),
        threshold = auc_threshold
      )
      sets_in_universe <- lapply(gene_sets, function(gs) {
        unique(intersect(as.character(gs), universe))
      })
      if (known_expressed) {
        sets_in_universe <- lapply(sets_in_universe, function(gs) {
          intersect(gs, expressed_features)
        })
        sets_in_universe <- sets_in_universe[lengths(sets_in_universe) > 0L]
        if (length(sets_in_universe) == 0L) {
          log_message(
            "No gene sets retain genes after intersecting with {.arg expressed_features}",
            message_type = "error"
          )
        }
      } else {
        sets_in_universe <- sets_in_universe[lengths(sets_in_universe) > 0L]
        if (length(sets_in_universe) == 0L) {
          log_message(
            "No gene sets retain genes after intersecting with the feature universe",
            message_type = "error"
          )
        }
        sig_union <- unique(unlist(sets_in_universe, use.names = FALSE))
        sig_union_idx <- match(sig_union, universe)
        seen_mask <- logical(length(sig_union))
      }
    } else if (!identical(rownames(mat), universe)) {
      log_message(
        "Block {.val {block_idx}} rownames do not match the fixed feature universe of block 1",
        message_type = "error"
      )
    }

    total_cells <- total_cells + ncol(mat)
    if (known_expressed) {
      block_results[[length(block_results) + 1L]] <- run_aucell_scores(
        expr_counts = mat,
        gene_sets = sets_in_universe,
        strategy = "topk",
        tie_method = tie_method,
        seed = seed,
        auc_threshold = auc_threshold,
        cores = cores
      )
    } else {
      still_unseen <- which(!seen_mask)
      if (length(still_unseen) > 0L) {
        seen_now <- sparse_rows_any_positive_cpp(
          mat,
          as.integer(sig_union_idx[still_unseen])
        )
        if (any(seen_now)) {
          seen_mask[still_unseen[seen_now]] <- TRUE
        }
      }
      uncertain_genes <- if (identical(tie_method, "first")) {
        sig_union[!seen_mask & sig_union_idx < auc_max_rank]
      } else {
        sig_union[!seen_mask]
      }
      query_sets <- if (length(uncertain_genes) > 0L) {
        c(
          sets_in_universe,
          stats::setNames(
            as.list(uncertain_genes),
            paste0("..scop_singleton_", seq_along(uncertain_genes))
          )
        )
      } else {
        sets_in_universe
      }
      raw_auc <- run_aucell_scores(
        expr_counts = mat,
        gene_sets = query_sets,
        strategy = "topk",
        tie_method = tie_method,
        seed = seed,
        auc_threshold = auc_threshold,
        cores = cores,
        raw_auc = TRUE
      )
      block_results[[length(block_results) + 1L]] <- raw_auc
      block_uncertain[[length(block_uncertain) + 1L]] <- uncertain_genes
    }
  }

  if (length(block_results) == 0L) {
    log_message(
      "No non-empty blocks were provided to {.fn CellScoring}",
      message_type = "error"
    )
  }

  if (known_expressed) {
    scores_all <- do.call(rbind, block_results)
    effective_sets <- sets_in_universe
  } else {
    found_genes <- sig_union[seen_mask]
    effective_sets <- lapply(sets_in_universe, function(gs) {
      intersect(gs, found_genes)
    })
    keep_sets <- lengths(effective_sets) > 0L
    if (!any(keep_sets)) {
      log_message(
        "No gene sets retain globally expressed genes across the supplied blocks",
        message_type = "error"
      )
    }
    n_orig_sets <- length(sets_in_universe)
    kept_idx <- which(keep_sets)
    final_denom <- aucell_max_auc_denom(
      lengths(effective_sets[kept_idx]),
      auc_max_rank
    )
    removed_by_set <- lapply(sets_in_universe[kept_idx], function(gs) {
      setdiff(gs, found_genes)
    })

    norm_blocks <- vector("list", length(block_results))
    for (b in seq_along(block_results)) {
      raw_b <- block_results[[b]]
      unc_b <- block_uncertain[[b]]
      out_b <- matrix(0, nrow = nrow(raw_b), ncol = length(kept_idx))
      rownames(out_b) <- rownames(raw_b)
      colnames(out_b) <- names(sets_in_universe)[kept_idx]
      for (pos in seq_along(kept_idx)) {
        s_i <- kept_idx[[pos]]
        rem <- removed_by_set[[pos]]
        if (length(rem) > 0L) {
          sing_match <- match(rem, unc_b)
          sing_match <- sing_match[!is.na(sing_match)]
          if (length(sing_match) > 0L) {
            sing_cols <- n_orig_sets + sing_match
            adj_raw <- raw_b[, s_i] - rowSums(raw_b[, sing_cols, drop = FALSE])
          } else {
            adj_raw <- raw_b[, s_i]
          }
        } else {
          adj_raw <- raw_b[, s_i]
        }
        out_b[, pos] <- adj_raw / final_denom[[pos]]
      }
      norm_blocks[[b]] <- out_b
    }
    scores_all <- do.call(rbind, norm_blocks)
    effective_sets <- effective_sets[kept_idx]
  }

  names(dimnames(scores_all)) <- c("cells", "gene sets")
  list(
    scores = scores_all,
    gene_sets = effective_sets,
    auc_max_rank = auc_max_rank,
    n_universe = length(universe),
    n_cells = total_cells,
    n_blocks = length(block_results)
  )
}

run_ucell_scores <- function(
  expr_counts,
  gene_sets,
  max_rank = 1500,
  negative_weight = 1,
  missing_genes = c("impute", "skip"),
  ties_method = c("average", "min", "max", "dense", "first", "last"),
  cores = NULL
) {
  missing_genes <- match.arg(missing_genes)
  ties_method <- match.arg(ties_method)
  max_rank <- suppressWarnings(as.integer(max_rank)[1])
  negative_weight <- suppressWarnings(as.numeric(negative_weight)[1])
  if (is.na(max_rank) || max_rank <= 0L) {
    log_message(
      "{.arg max_rank} must be a positive integer",
      message_type = "error"
    )
  }
  if (!is.finite(negative_weight) || negative_weight < 0) {
    log_message(
      "{.arg negative_weight} must be a non-negative number",
      message_type = "error"
    )
  }
  if (!is.list(gene_sets) || length(gene_sets) == 0L) {
    log_message(
      "{.arg gene_sets} must be a non-empty list",
      message_type = "error"
    )
  }
  if (is.null(names(gene_sets))) {
    names(gene_sets) <- paste0("signature_", seq_along(gene_sets))
  } else {
    invalid_names <- !nzchar(names(gene_sets)) | duplicated(names(gene_sets))
    names(gene_sets)[invalid_names] <- paste0(
      "signature_",
      which(invalid_names)
    )
  }

  is_disk_ucell <- inherits(expr_counts, "DiskMatrix")
  if (!is_disk_ucell) {
    expr_counts <- gene_set_scoring_to_dgC(expr_counts)
  }
  max_rank <- min(max_rank, nrow(expr_counts))
  signature_lengths <- lengths(gene_sets)
  if (any(signature_lengths > max_rank)) {
    log_message(
      "One or more signatures contain more genes than {.arg max_rank}",
      message_type = "error"
    )
  }

  feature_index <- stats::setNames(
    seq_len(nrow(expr_counts)),
    rownames(expr_counts)
  )
  positive_sets <- vector("list", length(gene_sets))
  negative_sets <- vector("list", length(gene_sets))
  positive_missing <- integer(length(gene_sets))
  negative_missing <- integer(length(gene_sets))
  for (set_index in seq_along(gene_sets)) {
    signature <- as.character(gene_sets[[set_index]])
    negative <- grep("-$", signature, perl = TRUE, value = TRUE)
    positive <- setdiff(signature, negative)
    positive <- gsub("\\+$", "", positive, perl = TRUE)
    negative <- gsub("-$", "", negative, perl = TRUE)

    positive_index <- unname(feature_index[positive])
    negative_index <- unname(feature_index[negative])
    if (identical(missing_genes, "impute")) {
      positive_missing[[set_index]] <- sum(is.na(positive_index))
      negative_missing[[set_index]] <- sum(is.na(negative_index))
    }
    positive_sets[[set_index]] <- as.integer(positive_index[
      !is.na(positive_index)
    ])
    negative_sets[[set_index]] <- as.integer(negative_index[
      !is.na(negative_index)
    ])
  }
  names(positive_sets) <- names(gene_sets)
  names(negative_sets) <- names(gene_sets)

  scores <- if (is_disk_ucell) {
    chunks <- lapply(disk_column_chunks(expr_counts), function(cells) {
      sub_dgc <- methods::as(expr_counts[, cells, drop = FALSE], "dgCMatrix")
      ucell_scores_sparse(
        expr = sub_dgc,
        positive_sets = positive_sets,
        positive_missing = positive_missing,
        negative_sets = negative_sets,
        negative_missing = negative_missing,
        max_rank = max_rank,
        negative_weight = negative_weight,
        tie_method = match(
          ties_method,
          c("average", "min", "max", "dense", "first", "last")
        ),
        n_threads = normalize_thread_count(cores)
      )
    })
    do.call(rbind, chunks)
  } else {
    ucell_scores_sparse(
      expr = expr_counts,
      positive_sets = positive_sets,
      positive_missing = positive_missing,
      negative_sets = negative_sets,
      negative_missing = negative_missing,
      max_rank = max_rank,
      negative_weight = negative_weight,
      tie_method = match(
        ties_method,
        c("average", "min", "max", "dense", "first", "last")
      ),
      n_threads = normalize_thread_count(cores)
    )
  }
  dimnames(scores) <- list(colnames(expr_counts), names(gene_sets))
  names(dimnames(scores)) <- c("cells", "gene sets")
  scores
}

run_aucell_official_scores <- function(
  expr_counts,
  gene_sets,
  tie_method = c("first", "random"),
  ...
) {
  tie_method <- match.arg(tie_method)

  if (identical(tie_method, "first")) {
    dots <- list(...)
    n_genes <- nrow(expr_counts)
    if (!is.null(dots[["auc_max_rank"]])) {
      auc_thr <- dots[["auc_max_rank"]] / max(n_genes, 1L)
    } else if (!is.null(dots[["auc_threshold"]])) {
      auc_thr <- dots[["auc_threshold"]]
    } else {
      auc_thr <- 0.05
    }
    return(run_aucell_scores(
      expr_counts = expr_counts,
      gene_sets = gene_sets,
      strategy = "topk",
      tie_method = "first",
      auc_threshold = auc_thr,
      cores = dots[["cores"]]
    ))
  }

  check_r("AUCell", verbose = FALSE)
  calc_auc <- get_namespace_fun("AUCell", "AUCell_calcAUC")
  expr_rank <- AUCell::AUCell_buildRankings(
    as_matrix(expr_counts),
    plotStats = FALSE
  )
  cells_auc <- calc_auc(
    geneSets = gene_sets,
    rankings = expr_rank,
    ...
  )
  scores <- Matrix::t(AUCell::getAUC(cells_auc))
  as_matrix(scores)
}

run_aucell_scores_from_official_rankings <- function(
  rankings,
  gene_sets,
  auc_max_rank = ceiling(0.05 * nrow(rankings)),
  norm_auc = TRUE
) {
  check_r("AUCell", verbose = FALSE)
  if (!methods::is(rankings, "aucellResults")) {
    log_message(
      "rankings must be an aucellResults object from AUCell_buildRankings()",
      message_type = "error"
    )
  }
  if (!is.list(gene_sets) || is.null(names(gene_sets))) {
    log_message("gene_sets must be a named list", message_type = "error")
  }
  auc_max_rank <- aucell_rank_cutoff(auc_max_rank, norm_auc)

  rank_mat <- AUCell::getRanking(rankings)
  gene_sets <- lapply(gene_sets, unique)
  gene_sets <- gene_sets[lengths(gene_sets) > 0L]
  if (length(gene_sets) == 0L) {
    log_message("No gene sets provided or remaining.", message_type = "error")
  }
  gene_set_idx <- gene_set_scoring_indices(gene_sets, rownames(rank_mat))
  n_genes <- lengths(gene_sets)
  missing_percent <- (n_genes - lengths(gene_set_idx)) / n_genes
  if (all(missing_percent >= 0.8)) {
    log_message(
      "Fewer than 20% of the genes in the gene sets are included in the rankings.",
      " Check whether the gene IDs in the rankings and gene sets match.",
      message_type = "error"
    )
  }
  keep <- missing_percent < 0.8
  gene_set_idx <- gene_set_idx[keep]
  if (length(gene_set_idx) == 0L) {
    log_message(
      "No gene sets remain after AUCell gene-ID filtering.",
      message_type = "error"
    )
  }

  scores <- aucell_auc_ranked_full(
    rankings = as.matrix(rank_mat),
    gene_sets = gene_set_idx,
    auc_max_rank = auc_max_rank,
    norm_auc = isTRUE(norm_auc)
  )
  dimnames(scores) <- list(colnames(rank_mat), names(gene_set_idx))
  scores
}

run_aucell_scores_from_rankings <- function(
  rankings,
  gene_sets,
  n_ranked = ncol(rankings)
) {
  if (!is.matrix(rankings)) {
    rankings <- as.matrix(rankings)
  }
  if (is.null(rownames(rankings)) || is.null(colnames(rankings))) {
    log_message(
      "{.arg rankings} must have cell row names and gene column names",
      message_type = "error"
    )
  }
  indices <- ranked_signature_indices(gene_sets, colnames(rankings))
  score_ranked_signatures(rankings, indices, round(0.05 * n_ranked))
}

ranked_signature_indices <- function(gene_sets, features) {
  gene_set_idx <- gene_set_scoring_indices(
    gene_sets = gene_sets,
    feature_names = features
  )
  gene_set_idx <- gene_set_idx[lengths(gene_set_idx) > 0L]
  if (length(gene_set_idx) == 0L) {
    log_message(
      "No gene sets retain genes after intersecting with the ranking matrix",
      message_type = "error"
    )
  }
  gene_set_idx
}

score_ranked_signatures <- function(rankings, gene_set_idx, auc_max_rank) {
  scores <- aucell_auc_ranked(
    rankings = rankings,
    gene_sets = gene_set_idx,
    auc_max_rank = as.integer(auc_max_rank)
  )
  dimnames(scores) <- list(rownames(rankings), names(gene_set_idx))
  scores
}

module_score_control_sampler <- function(data_cut) {
  controls_by_bin <- split(data_cut, data_cut)
  bin_keys <- as.integer(names(controls_by_bin))
  bin_sizes <- as.double(lengths(controls_by_bin))
  bin_offsets <- cumsum(bin_sizes) - bin_sizes
  bin_genes <- names(unlist(unname(controls_by_bin)))

  function(features_use, ctrl) {
    bin <- match(data_cut[features_use], bin_keys)
    sizes <- bin_sizes[bin]
    sizes[is.na(bin)] <- 0
    offsets <- c(0, cumsum(sizes))
    available <- offsets[[length(offsets)]]
    n_controls <- min(ctrl * length(features_use), available)
    if (available > 1L) {
      selected <- sample.int(available, n_controls, replace = FALSE)
      block <- findInterval(selected - 1, offsets)
      ctrl_use <- bin_genes[bin_offsets[bin[block]] + selected - offsets[block]]
    } else {
      members <- unlist(unname(controls_by_bin[bin]))
      ctrl_use <- names(sample(members, n_controls, replace = FALSE))
    }
    ctrl_use
  }
}

module_score_seurat_control_sampler <- function(data_cut) {
  bin_groups <- split(data_cut, data_cut)
  bin_names <- lapply(bin_groups, names)
  bin_sizes <- lengths(bin_groups)
  bin_keys <- as.integer(names(bin_groups))

  function(features_use, ctrl) {
    bins <- match(data_cut[features_use], bin_keys)
    draws <- vector("list", length(bins))
    for (j in seq_along(bins)) {
      b <- bins[[j]]
      if (is.na(b)) {
        draws[[j]] <- names(sample(data_cut[0L], size = ctrl, replace = FALSE))
      } else {
        n_b <- bin_sizes[[b]]
        if (n_b > 1L) {
          draws[[j]] <- bin_names[[b]][sample.int(
            n_b,
            size = ctrl,
            replace = FALSE
          )]
        } else {
          draws[[j]] <- names(sample(
            bin_groups[[b]],
            size = ctrl,
            replace = FALSE
          ))
        }
      }
    }
    unique(unlist(draws, use.names = FALSE))
  }
}

disk_module_scores <- function(data, features, controls, cores) {
  sets <- c(features, controls)
  lens <- lengths(sets)
  n_sets <- length(features)
  rows <- unlist(sets, use.names = FALSE)
  nc <- ncol(data)
  if (!nc || !n_sets) {
    return(matrix(numeric(), nrow = nc, ncol = n_sets))
  }
  used <- sort(unique(rows))
  selected <- data[used, , drop = FALSE]
  threads <- normalize_thread_count(cores)
  if (
    n_sets <= 8L &&
      all(lens > 0L) &&
      threads %in% c(0L, 8L) &&
      n_sets * (as.double(nc) + length(rows)) <= 5e6 &&
      !is.unsorted(selected@row_idx, strictly = TRUE)
  ) {
    members <- rep.int(seq_along(sets), lens)
    if (any(vapply(sets, anyDuplicated, integer(1L)) > 0L)) {
      ord <- order(rows)
      selected <- data[rows[ord], , drop = FALSE]
      idx <- seq_along(rows)
      members <- members[ord]
    } else {
      idx <- match(rows, used)
    }
    weights <- matrix(0, nrow = nrow(selected), ncol = length(sets))
    weights[cbind(idx, members)] <- 1
    sums <- Matrix::crossprod(selected, weights)
    out <- matrix(0, nrow = nc, ncol = n_sets)
    for (k in seq_len(n_sets)) {
      out[, k] <- sums[, k] *
        (1 / lens[k]) -
        sums[, k + n_sets] * (1 / lens[k + n_sets])
    }
    return(out)
  }
  remap <- integer(nrow(data))
  remap[used] <- seq_along(used)
  feat_sub <- lapply(features, function(ii) remap[ii])
  ctrl_sub <- lapply(controls, function(ii) remap[ii])
  step <- 16384L
  chunks <- lapply(seq.int(1L, nc, by = step), function(s) {
    e <- min(nc, s + step - 1L)
    sub_dgc <- methods::as(selected[, s:e, drop = FALSE], "dgCMatrix")
    module_score_sparse(
      expr = sub_dgc,
      feature_sets = feat_sub,
      control_sets = ctrl_sub,
      n_threads = threads
    )
  })
  do.call(rbind, chunks)
}

run_seurat_module_scores <- function(
  expr_data,
  features,
  pool = NULL,
  nbin = 24,
  ctrl = 100,
  seed = 11,
  cores = NULL,
  sampling = c("legacy", "seurat")
) {
  sampling <- match.arg(sampling)
  if (!is.null(seed)) {
    set.seed(seed = seed)
  }
  is_disk_mod <- inherits(expr_data, "DiskMatrix")
  if (!is_disk_mod) {
    expr_data <- gene_set_scoring_to_dgC(expr_data)
  }
  pool <- pool %||% rownames(expr_data)
  pool <- intersect(pool, rownames(expr_data))
  if (length(pool) == 0L) {
    log_message(
      "{.arg pool} has no overlap with expression features",
      message_type = "error"
    )
  }

  features <- lapply(features, function(x) intersect(x, rownames(expr_data)))
  keep <- lengths(features) > 0L
  features <- features[keep]
  if (length(features) == 0L) {
    log_message(
      "No feature sets retain genes after intersecting with the expression matrix",
      message_type = "error"
    )
  }

  data_avg <- disk_row_means(expr_data)
  if (!identical(pool, rownames(expr_data))) {
    data_avg <- data_avg[pool]
  }
  data_avg <- data_avg[order(data_avg)]
  data_cut <- ggplot2::cut_number(
    data_avg + stats::rnorm(n = length(data_avg)) / 1e+30,
    n = nbin,
    labels = FALSE,
    right = FALSE
  )
  names(data_cut) <- names(data_avg)

  sample_controls <- if (identical(sampling, "seurat")) {
    module_score_seurat_control_sampler(data_cut)
  } else {
    module_score_control_sampler(data_cut)
  }
  control_sets <- lapply(features, sample_controls, ctrl = ctrl)

  feature_idx <- lapply(features, function(x) {
    idx <- match(x, rownames(expr_data))
    as.integer(idx[!is.na(idx)])
  })
  control_idx <- lapply(control_sets, function(x) {
    idx <- match(x, rownames(expr_data))
    as.integer(idx[!is.na(idx)])
  })

  scores <- if (is_disk_mod) {
    disk_module_scores(expr_data, feature_idx, control_idx, cores)
  } else {
    module_score_sparse(
      expr = expr_data,
      feature_sets = feature_idx,
      control_sets = control_idx,
      n_threads = normalize_thread_count(cores)
    )
  }
  dimnames(scores) <- list(colnames(expr_data), names(features))
  scores
}

gsva_set_indices <- function(gene_sets, feature_names, version) {
  idx <- gene_set_scoring_indices(gene_sets, feature_names)
  if (!is.null(version) && version >= "3.0.0") {
    idx <- lapply(idx, sort.int, method = "radix")
  }
  idx
}

gsva_ecdf_param <- function(...) {
  constructor <- get_namespace_fun("GSVA", "gsvaParam")
  args <- list(...)
  if ("rowNorm" %in% names(formals(constructor))) {
    args$rowNorm <- "ecdf"
  }
  do.call(constructor, args)
}

disk_gsva_read <- function(part, rows) {
  con <- file(part$path, "rb")
  on.exit(close(con))
  ptr <- part$p[c(rows, rows[length(rows)] + 1L)]
  start <- ptr[1L]
  count <- ptr[length(ptr)] - start
  seek(con, 2 * start)
  i <- readBin(con, integer(), count, size = 2L, signed = FALSE)
  seek(con, part$offset + 8 * start)
  x <- readBin(con, numeric(), count)
  if (length(x) != count || length(i) != count) {
    stop("Incomplete GSVA scratch file.")
  }
  Matrix::t(methods::new(
    "dgCMatrix",
    Dim = c(length(part$cells), length(rows)),
    p = ptr - start,
    i = i,
    x = x
  ))
}

disk_gsva_write <- function(part, start, values) {
  if (!length(values)) {
    return(invisible(NULL))
  }
  con <- file(part$path, "r+b")
  on.exit(close(con))
  seek(con, part$offset + 8 * part$p[start], rw = "write")
  writeBin(values, con)
}

disk_gsva_prepare <- function(expr, kcdf, threads, path, budget = 12000000L) {
  blocks <- disk_scoring_blocks(expr)
  parts <- lapply(seq_along(blocks), function(j) {
    cells <- blocks[[j]]
    block <- gene_set_scoring_to_dgC(expr[, cells, drop = FALSE])
    x <- Matrix::t(gene_set_scoring_drop_stored_zeros(block))
    if (any(!is.finite(x@x)) || (kcdf == "Poisson" && any(x@x < 0))) {
      stop("GSVA requires finite values and nonnegative Poisson inputs.")
    }
    dest <- file.path(path, as.character(j))
    con <- file(dest, "wb")
    on.exit(close(con))
    if (length(cells) > 65536L) {
      stop("GSVA block exceeds 16-bit column range.")
    }
    writeBin(x@i, con, size = 2L)
    writeBin(x@x, con)
    list(path = dest, cells = cells, p = x@p, offset = 2 * length(x@i))
  })
  counts <- numeric(nrow(expr))
  for (part in parts) {
    counts <- counts + diff(part$p)
  }
  bands <- split(seq_along(counts), cumsum(counts) %/% budget)
  keep <- counts > 0
  perm <- unlist(blocks, use.names = FALSE)
  reorder <- is.unsorted(perm)
  if (reorder) {
    inverse <- order(perm)
  }
  for (rows in bands) {
    if (!any(keep[rows])) {
      next
    }
    chunks <- lapply(parts, disk_gsva_read, rows = rows)
    x <- methods::new(
      "dgCMatrix",
      Dim = c(length(rows), ncol(expr)),
      p = c(0L, cumsum(unlist(lapply(chunks, function(z) diff(z@p))))),
      i = unlist(lapply(chunks, function(z) z@i)),
      x = unlist(lapply(chunks, function(z) z@x))
    )
    rm(chunks)
    if (reorder) {
      x <- x[, inverse, drop = FALSE]
    }
    keep[rows] <- keep[rows] & !gsva_constant_stored_rows(x)
    x@x <- as.numeric(gsva_gaussian_dense(
      x,
      list(),
      n_threads = threads,
      operation = kcdf
    ))
    for (part in parts) {
      values <- Matrix::t(x[, part$cells, drop = FALSE])@x
      disk_gsva_write(part, rows[1L], values)
    }
  }
  list(parts = parts, keep = keep)
}

disk_ordered_gsva <- function(expr, kcdf, path, threads) {
  stage_fn <- get0(
    "disk_ordered_counts",
    asNamespace("thismatrix"),
    inherits = FALSE
  )
  if (
    !is.function(stage_fn) ||
      is.unsorted(expr@col_idx) ||
      (kcdf == "Poisson" && !identical(expr@transform, "none"))
  ) {
    return(NULL)
  }
  stage <- if ("replay" %in% names(formals(stage_fn))) {
    stage_fn(expr, path, threads, replay = TRUE)
  } else {
    stage_fn(expr, path, threads)
  }
  if (is.null(stage)) {
    return(NULL)
  }
  kernel <- Rcpp::Module("ordered_gsva_kernel", PACKAGE = "scop")
  chunks <- vector("list", length(stage$bands))
  size <- 0
  for (j in seq_along(chunks)) {
    band <- stage$read(stage$bands[[j]])
    chunks[[j]] <- kernel$levels(band, kcdf == "Poisson", threads)
    size <- size + length(chunks[[j]]$value)
    if (size > 128000000) return(NULL)
  }
  join <- function(field) unlist(lapply(chunks, `[[`, field), use.names = FALSE)
  list(
    p = c(0L, cumsum(join("sizes"))),
    value = join("value"),
    cdf = join("cdf"),
    start = join("start"),
    inverse = join("inverse"),
    blocks = stage$blocks,
    replay = stage$replay
  )
}

disk_gsva_scores <- function(
  expr,
  gene_sets,
  kcdf,
  min_size,
  max_size,
  max_diff,
  abs_ranking,
  tau,
  cores
) {
  path <- tempfile("scop-gsva-")
  if (!dir.create(path, mode = "0700")) {
    stop("Cannot create GSVA scratch directory.")
  }
  on.exit(unlink(path, recursive = TRUE))
  threads <- normalize_thread_count(cores)
  distribution <- NULL
  kernel <- get0(
    "disk_count_distribution",
    asNamespace("thismatrix"),
    inherits = FALSE
  )
  if (kcdf == "none" && is.function(kernel)) {
    distribution <- kernel(expr, threads)
  } else if (kcdf %in% c("Gaussian", "Poisson")) {
    distribution <- disk_ordered_gsva(expr, kcdf, path, threads)
    if (is.null(distribution$replay)) {
      unlink(list.files(path, full.names = TRUE))
    }
  }
  if (!is.null(distribution)) {
    sizes <- diff(distribution$p)
    if (kcdf == "none") {
      cumulative <- c(0, cumsum(distribution$freq))
      totals <- diff(cumulative[distribution$p + 1L])
      distribution$cdf <- (cumulative[-1L] -
        rep.int(
          cumulative[distribution$p[-length(distribution$p)] + 1L],
          sizes
        )) /
        rep.int(totals, sizes)
    }
    prepared <- list(
      keep = sizes > 1L,
      parts = if (is.function(distribution$replay)) {
        blocks <- distribution$blocks
        lapply(seq_len(length(blocks) - 1L), function(j) {
          list(cells = seq.int(blocks[j] + 1L, blocks[j + 1L]), block = j)
        })
      } else {
        lapply(disk_scoring_blocks(expr), function(cells) list(cells = cells))
      }
    )
  } else {
    prepared <- disk_gsva_prepare(expr, kcdf, threads, path)
  }
  version <- gsva_installed_version()
  idx <- gsva_set_indices(gene_sets, rownames(expr)[prepared$keep], version)
  idx <- idx[lengths(idx) >= min_size & lengths(idx) <= max_size]
  if (!length(idx)) {
    stop("No gene sets remain after intersecting with the expression matrix.")
  }
  scores <- matrix(
    0,
    ncol(expr),
    length(idx),
    dimnames = list(colnames(expr), names(idx))
  )
  legacy <- gsva_uses_legacy_sparse_walk(version)
  reciprocal <- gsva_uses_reciprocal_walk(version)
  for (part in prepared$parts) {
    if (is.null(distribution)) {
      x <- disk_gsva_read(part, seq_len(nrow(expr)))
      x <- x[prepared$keep, , drop = FALSE]
    } else if (!is.null(part$block)) {
      x <- distribution$replay(part$block)
      unlink(file.path(path, as.character(part$block - 1L)))
    } else {
      x <- gene_set_scoring_to_dgC(expr[, part$cells, drop = FALSE])
    }
    scores[part$cells, ] <- gsva_gaussian_dense(
      x,
      idx,
      max_diff,
      abs_ranking,
      tau,
      n_threads = threads,
      legacy_zero_walk = legacy,
      reciprocal_walk = reciprocal,
      operation = "walk",
      distribution = distribution
    )
  }
  if (kcdf != "Gaussian") {
    genes <- rownames(expr)[prepared$keep]
    attr(scores, "geneSets") <- lapply(idx, function(i) genes[i])
  }
  scores
}

run_gsva_scores <- function(
  expr_counts,
  gene_sets,
  kcdf = c("Poisson", "Gaussian", "none"),
  min_gs_size = 10,
  max_gs_size = 500,
  max_diff = TRUE,
  abs_ranking = FALSE,
  tau = 1,
  chunk_size = NULL,
  sparse = NULL,
  kernel = c("auto", "delegated", "native"),
  cores = NULL
) {
  kcdf <- match.arg(kcdf)
  kernel <- match.arg(kernel)
  if (is_disk_matrix(expr_counts)) {
    if (identical(sparse, FALSE)) {
      stop("DiskMatrix GSVA requires sparse scoring.")
    }
    if (kernel == "native" && kcdf != "Gaussian") {
      stop("The native kernel selection requires Gaussian scoring.")
    }
    return(disk_gsva_scores(
      expr_counts,
      gene_sets,
      kcdf,
      min_gs_size,
      max_gs_size,
      max_diff,
      abs_ranking,
      tau,
      cores
    ))
  }
  sparse_input <- inherits(expr_counts, "sparseMatrix")
  if (identical(kernel, "auto")) {
    kernel <- if (
      identical(kcdf, "Gaussian") &&
        (isTRUE(sparse) || (is.null(sparse) && sparse_input))
    ) {
      "native"
    } else {
      "delegated"
    }
  }

  expr_counts <- gene_set_scoring_to_dgC(expr_counts)
  expr_counts <- gene_set_scoring_drop_stored_zeros(expr_counts)
  keep_features <- gene_set_scoring_nonzero_rows(expr_counts)
  if (nrow(expr_counts) > 0L && inherits(expr_counts, "dgCMatrix")) {
    keep_features <- keep_features & !gsva_constant_stored_rows(expr_counts)
  }
  expr_counts <- expr_counts[keep_features, , drop = FALSE]
  version <- gsva_installed_version()
  gene_set_idx <- gsva_set_indices(gene_sets, rownames(expr_counts), version)
  gs_size <- lengths(gene_set_idx)
  gene_set_idx <- gene_set_idx[
    gs_size >= min_gs_size & gs_size <= max_gs_size
  ]
  if (length(gene_set_idx) == 0L) {
    log_message(
      "No gene sets remain after intersecting with the expression matrix",
      message_type = "error"
    )
  }
  chunk_size <- gene_set_scoring_normalize_chunk_size(
    chunk_size = chunk_size,
    n_genes = nrow(expr_counts),
    n_cells = ncol(expr_counts)
  )

  if (identical(kernel, "native")) {
    if (!identical(kcdf, "Gaussian")) {
      log_message(
        "{.arg kernel = 'native'} currently supports {.arg kcdf = 'Gaussian'} only",
        message_type = "error"
      )
    }
    scores <- gsva_gaussian_dense(
      expr = expr_counts,
      gene_sets = gene_set_idx,
      max_diff = max_diff,
      abs_ranking = abs_ranking,
      tau = tau,
      chunk_size = chunk_size,
      n_threads = normalize_thread_count(cores),
      legacy_zero_walk = gsva_uses_legacy_sparse_walk(version),
      reciprocal_walk = gsva_uses_reciprocal_walk(version)
    )
    dimnames(scores) <- list(colnames(expr_counts), names(gene_set_idx))
    return(scores)
  }

  check_r("GSVA", verbose = FALSE)
  gene_sets_exact <- lapply(gene_set_idx, function(idx) {
    rownames(expr_counts)[idx]
  })
  param_args <- list(
    exprData = expr_counts,
    geneSets = gene_sets_exact,
    minSize = min_gs_size,
    maxSize = max_gs_size,
    kcdf = kcdf,
    tau = tau,
    maxDiff = max_diff,
    absRanking = abs_ranking
  )
  if (!is.null(sparse)) {
    param_args$sparse <- sparse
  }
  param <- do.call(gsva_ecdf_param, param_args)
  scores <- get_namespace_fun("GSVA", "gsva")(param = param, verbose = FALSE)
  if (inherits(scores, "SummarizedExperiment")) {
    scores <- SummarizedExperiment::assay(scores)
  }
  if (!is.matrix(scores)) {
    scores <- as.matrix(scores)
  }
  score_terms <- rownames(scores)
  if (is.null(score_terms)) {
    score_terms <- names(gene_set_idx)[seq_len(nrow(scores))]
  }
  scores <- Matrix::t(scores)
  attr(scores, "gsvaParam") <- NULL
  attr(scores, "assay") <- NULL
  attr(scores, "gsvaVersion") <- NULL
  dimnames(scores) <- list(colnames(expr_counts), score_terms)
  scores
}

disk_scoring_blocks <- function(x) {
  if (!ncol(x)) {
    return(list())
  }
  limit <- min(4096L, max(1L, 32000000L %/% max(1L, nrow(x))))
  info <- get_namespace_fun("thismatrix", "disk_info_impl")
  ends <- if ("blocks_only" %in% names(formals(info))) {
    info(x@path, blocks_only = TRUE)$block_ends
  }
  cells <- seq_len(ncol(x))
  if (!length(ends)) {
    return(split(cells, (cells - 1L) %/% limit))
  }
  physical <- if (length(x@col_idx)) x@col_idx else cells
  blocks <- split(cells, findInterval(physical - 1L, ends))
  limit <- min(4096L, max(1L, .Machine$integer.max %/% max(1L, nrow(x))))
  if (all(lengths(blocks) <= limit)) {
    return(unname(blocks))
  }
  unlist(
    lapply(blocks, function(i) {
      split(i, (seq_along(i) - 1L) %/% limit)
    }),
    recursive = FALSE,
    use.names = FALSE
  )
}

run_ssgsea_scores <- function(
  expr_counts,
  gene_sets,
  min_gs_size = 10,
  max_gs_size = 500,
  alpha = 0.25,
  normalize = TRUE,
  keep_zero_rows = FALSE,
  cores = NULL
) {
  if (!is_disk_matrix(expr_counts)) {
    expr_counts <- gene_set_scoring_to_dgC(expr_counts)
  }
  if (!isTRUE(keep_zero_rows)) {
    keep_features <- gene_set_scoring_nonzero_rows(expr_counts)
    expr_counts <- expr_counts[keep_features, , drop = FALSE]
  }
  gene_set_idx <- gene_set_scoring_indices(
    gene_sets = gene_sets,
    feature_names = rownames(expr_counts)
  )
  gs_size <- lengths(gene_set_idx)
  gene_set_idx <- gene_set_idx[
    gs_size >= min_gs_size & gs_size <= max_gs_size
  ]
  if (length(gene_set_idx) == 0L) {
    log_message(
      "No gene sets remain after intersecting with the expression matrix",
      message_type = "error"
    )
  }

  if (is_disk_matrix(expr_counts)) {
    nc <- ncol(expr_counts)
    scores <- matrix(0, nc, length(gene_set_idx))
    bounds <- c(Inf, -Inf)
    if (nc > 0L) {
      for (cells in disk_scoring_blocks(expr_counts)) {
        block <- ssgsea_rank_dense(
          expr = gene_set_scoring_to_dgC(expr_counts[, cells, drop = FALSE]),
          gene_sets = gene_set_idx,
          alpha = alpha,
          normalize = FALSE,
          n_threads = normalize_thread_count(cores)
        )
        scores[cells, ] <- block
        if (normalize && any(is.finite(block))) {
          limits <- range(block, finite = TRUE)
          bounds <- c(min(bounds[1L], limits[1L]), max(bounds[2L], limits[2L]))
        }
      }
    }
    if (normalize) scores <- scores / (bounds[2L] - bounds[1L])
  } else {
    scores <- ssgsea_rank_dense(
      expr = expr_counts,
      gene_sets = gene_set_idx,
      alpha = alpha,
      normalize = normalize
    )
  }
  dimnames(scores) <- list(colnames(expr_counts), names(gene_set_idx))
  scores
}

run_zscore_scores <- function(
  expr_counts,
  gene_sets,
  min_gs_size = 10,
  max_gs_size = 500,
  sparse_standardize = FALSE,
  sparse_standardize_full = FALSE
) {
  if (inherits(expr_counts, "DiskMatrix")) {
    keep_features <- gene_set_scoring_nonzero_rows(expr_counts)
    expr_counts <- expr_counts[keep_features, , drop = FALSE]
  } else {
    expr_counts <- gene_set_scoring_to_dgC(expr_counts)
    keep_features <- gene_set_scoring_nonzero_rows(expr_counts)
    expr_counts <- expr_counts[keep_features, , drop = FALSE]
  }
  gene_set_idx <- gene_set_scoring_indices(
    gene_sets = gene_sets,
    feature_names = rownames(expr_counts)
  )
  gs_size <- lengths(gene_set_idx)
  gene_set_idx <- gene_set_idx[
    gs_size >= min_gs_size & gs_size <= max_gs_size
  ]
  if (length(gene_set_idx) == 0L) {
    log_message(
      "No gene sets remain after intersecting with the expression matrix",
      message_type = "error"
    )
  }
  subset <- gene_set_scoring_subset_to_index_union(expr_counts, gene_set_idx)
  expr_counts <- gene_set_scoring_to_dgC(subset$expr)
  gene_set_idx <- subset$gene_sets

  max_size <- if (is.finite(max_gs_size)) {
    as.integer(max_gs_size)
  } else {
    .Machine$integer.max
  }
  scores <- zscore_dense(
    expr = expr_counts,
    gene_sets = gene_set_idx,
    min_size = as.integer(min_gs_size),
    max_size = max_size,
    sparse_standardize = sparse_standardize,
    sparse_standardize_full = sparse_standardize_full
  )
  dimnames(scores) <- list(colnames(expr_counts), names(gene_set_idx))
  gene_set_scoring_drop_invalid_score_sets(scores)
}

run_plage_scores <- function(
  expr_counts,
  gene_sets,
  min_gs_size = 10,
  max_gs_size = 500,
  dense_standardize = FALSE
) {
  if (inherits(expr_counts, "DiskMatrix")) {
    keep_features <- gene_set_scoring_nonzero_rows(expr_counts)
    expr_counts <- expr_counts[keep_features, , drop = FALSE]
  } else {
    expr_counts <- gene_set_scoring_to_dgC(expr_counts)
    keep_features <- gene_set_scoring_nonzero_rows(expr_counts)
    expr_counts <- expr_counts[keep_features, , drop = FALSE]
  }
  gene_set_idx <- gene_set_scoring_indices(
    gene_sets = gene_sets,
    feature_names = rownames(expr_counts)
  )
  gs_size <- lengths(gene_set_idx)
  gene_set_idx <- gene_set_idx[
    gs_size >= min_gs_size & gs_size <= max_gs_size
  ]
  if (length(gene_set_idx) == 0L) {
    log_message(
      "No gene sets remain after intersecting with the expression matrix",
      message_type = "error"
    )
  }
  subset <- gene_set_scoring_subset_to_index_union(expr_counts, gene_set_idx)
  expr_counts <- gene_set_scoring_to_dgC(subset$expr)
  gene_set_idx <- subset$gene_sets

  max_size <- if (is.finite(max_gs_size)) {
    as.integer(max_gs_size)
  } else {
    .Machine$integer.max
  }
  scores <- plage_dense(
    expr = expr_counts,
    gene_sets = gene_set_idx,
    min_size = as.integer(min_gs_size),
    max_size = max_size,
    dense_standardize = dense_standardize
  )
  dimnames(scores) <- list(colnames(expr_counts), names(gene_set_idx))
  gene_set_scoring_drop_invalid_score_sets(scores)
}


orient_plage_scores <- function(scores, expr, gene_sets) {
  if (is.null(scores) || length(gene_sets) == 0L) {
    return(scores)
  }
  expr <- gene_set_scoring_to_dgC(expr)
  if (!is.matrix(scores)) {
    scores <- as_matrix(scores)
  }
  feature_names <- rownames(expr)
  n_cells <- ncol(expr)
  if (n_cells <= 1L) {
    return(scores)
  }

  row_sum <- Matrix::rowSums(expr)
  expr_sq <- expr
  expr_sq@x <- expr_sq@x * expr_sq@x
  row_sq_sum <- Matrix::rowSums(expr_sq)
  row_mean <- row_sum / n_cells
  row_var <- (row_sq_sum - n_cells * row_mean * row_mean) / (n_cells - 1L)
  row_var[row_var < 0 & row_var > -1e-12] <- 0
  row_sd <- sqrt(row_var)
  valid_rows <- is.finite(row_sd) & row_sd > 0

  for (set_name in intersect(rownames(scores), names(gene_sets))) {
    idx <- match(gene_sets[[set_name]], feature_names)
    idx <- unique(idx[!is.na(idx)])
    idx <- idx[valid_rows[idx]]
    if (length(idx) == 0L) {
      next
    }
    inv_sd <- 1 / row_sd[idx]
    ref <- rep(sum(-row_mean[idx] * inv_sd), n_cells)
    ref <- ref +
      as.numeric(Matrix::colSums(
        Matrix::Diagonal(x = inv_sd) %*% expr[idx, , drop = FALSE]
      ))
    ref <- ref / length(idx)
    score <- as.numeric(scores[set_name, ])
    dot <- sum(score * ref, na.rm = TRUE)
    if (is.finite(dot) && dot < 0) {
      scores[set_name, ] <- -scores[set_name, ]
    }
  }
  scores
}

run_vision_scores <- function(
  expr_counts,
  gene_sets,
  scale_by_library = FALSE,
  sig_gene_importance = FALSE
) {
  check_r("YosefLab/VISION", verbose = FALSE)
  Vision_fun <- get_namespace_fun("VISION", "Vision")
  calc_signature_scores_fun <- get_namespace_fun(
    "VISION",
    "calcSignatureScores"
  )
  create_gene_signature_fun <- get_namespace_fun(
    "VISION",
    "createGeneSignature"
  )

  expr_mat <- as_matrix(expr_counts)
  if (isTRUE(scale_by_library)) {
    n_umi <- Matrix::colSums(expr_counts)
    expr_mat <- Matrix::t(Matrix::t(expr_mat) / n_umi) * stats::median(n_umi)
  }

  signatures <- lapply(gene_sets, function(gs) {
    intersect(gs, rownames(expr_mat))
  })
  signatures <- signatures[lengths(signatures) > 0L]
  if (length(signatures) == 0L) {
    log_message(
      "No gene sets retain genes after intersecting with the expression matrix",
      message_type = "error"
    )
  }

  signatures <- Map(
    function(sig_name, sig_genes) {
      create_gene_signature_fun(
        sig_name,
        stats::setNames(rep(1, length(sig_genes)), sig_genes)
      )
    },
    names(signatures),
    signatures
  )

  vis <- Vision_fun(
    expr_mat,
    signatures = signatures,
    projection_methods = character()
  )
  vis <- calc_signature_scores_fun(
    vis,
    sig_gene_importance = sig_gene_importance
  )
  as_matrix(vis@SigScores)
}

gsva_installed_version <- function() {
  if (isTRUE(check_r("GSVA", install = FALSE, verbose = FALSE)[["GSVA"]])) {
    utils::packageVersion("GSVA")
  }
}

gsva_standardize <- function() {
  !gsva_uses_legacy_sparse_walk()
}

gsva_uses_legacy_sparse_walk <- function(version = gsva_installed_version()) {
  !is.null(version) && version < "2.6.0"
}

gsva_uses_reciprocal_walk <- function(version = gsva_installed_version()) {
  !is.null(version) && version >= "3.0.0"
}

disk_official_ssgsea <- function(
  x,
  sets,
  min_size,
  max_size,
  alpha = 0.25,
  normalize = TRUE,
  verbose = FALSE,
  BPPARAM = NULL
) {
  check_r("GSVA", verbose = FALSE)
  chunks <- disk_column_chunks(x)
  scores <- NULL
  for (cells in chunks) {
    param <- GSVA::ssgseaParam(
      exprData = disk_ensure_dense(x, cells = cells),
      geneSets = sets,
      minSize = min_size,
      maxSize = max_size,
      alpha = alpha,
      normalize = FALSE
    )
    block <- if (is.null(BPPARAM)) {
      GSVA::gsva(param, verbose = verbose)
    } else {
      GSVA::gsva(param, verbose = verbose, BPPARAM = BPPARAM)
    }
    if (inherits(block, "SummarizedExperiment")) {
      block <- SummarizedExperiment::assay(block)
    }
    if (is.null(scores)) {
      scores <- matrix(
        0,
        nrow(block),
        ncol(x),
        dimnames = list(rownames(block), colnames(x))
      )
    }
    if (
      !identical(rownames(block), rownames(scores)) ||
        !identical(colnames(block), colnames(x)[cells])
    ) {
      stop("GSVA changed gene set or cell order between blocks.", call. = FALSE)
    }
    scores[, cells] <- as.matrix(block)
  }
  if (normalize) {
    limits <- range(scores, na.rm = TRUE)
    if (any(!is.finite(limits))) {
      stop("Cannot normalize non-finite ssGSEA scores.", call. = FALSE)
    }
    scores <- scores / diff(limits)
  }
  scores
}

disk_official_poisson <- function(
  x,
  sets,
  min_size,
  max_size,
  verbose,
  budget = 2^20
) {
  cdf <- get_namespace_fun("GSVA", "compute.gene.cdf")
  nr <- nrow(x)
  nc <- ncol(x)
  if (nr < 2L || nc < 2L) {
    stop(
      "Poisson GSVA requires at least two genes and two cells.",
      call. = FALSE
    )
  }
  tables <- list()
  kept <- logical(nr)
  scratch <- tempfile("gsva_lookup_")
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  height <- max(1L, floor(budget / nc))
  rows <- seq_len(nr)
  entries <- 0
  for (idx in split(rows, (rows - 1L) %/% height)) {
    raw <- disk_ensure_dense(x, features = idx)
    limits <- matrixStats::rowRanges(raw, useNames = FALSE)
    keep <- limits[, 1L] != limits[, 2L]
    if (!any(keep)) {
      next
    }
    raw <- raw[keep, , drop = FALSE]
    density <- cdf(
      raw,
      seq_len(nc),
      Gaussk = FALSE,
      kernel = TRUE,
      sparse = FALSE,
      verbose = FALSE
    )
    block <- lapply(seq_len(nrow(raw)), function(i) {
      first <- !duplicated(raw[i, ])
      list(count = raw[i, first], value = density[i, first])
    })
    size <- sum(vapply(block, function(item) length(item$count), numeric(1L)))
    if (entries + size > budget) {
      if (!dir.exists(scratch) && !dir.create(scratch, mode = "0700")) {
        stop("Cannot create temporary GSVA lookup storage.", call. = FALSE)
      }
      dest <- file.path(scratch, as.character(length(tables) + 1L))
      saveRDS(block, dest, compress = FALSE)
      block <- dest
    } else {
      entries <- entries + size
    }
    tables[[length(tables) + 1L]] <- block
    kept[idx[keep]] <- TRUE
  }
  kept <- which(kept)
  if (length(kept) < 2L) {
    stop("Less than two nonconstant genes in the input assay.", call. = FALSE)
  }
  x <- x[kept, , drop = FALSE]
  width <- max(1L, floor(budget / nrow(x)))
  cells <- seq_len(nc)
  scores <- NULL
  for (idx in split(cells, (cells - 1L) %/% width)) {
    z <- disk_ensure_dense(x, cells = idx)
    i <- 0L
    for (table in tables) {
      if (is.character(table)) {
        table <- readRDS(table)
      }
      for (item in table) {
        i <- i + 1L
        z[i, ] <- item$value[match(z[i, ], item$count)]
      }
    }
    ranks <- matrixStats::colRanks(
      z,
      ties.method = "last",
      preserveShape = TRUE
    )
    dimnames(ranks) <- dimnames(z)
    param <- gsva_ecdf_param(
      exprData = ranks,
      geneSets = sets,
      minSize = min_size,
      maxSize = max_size,
      kcdf = "Poisson"
    )
    ranked <- methods::new("gsvaRanksParam", param, assay = "gsvaranks")
    part <- GSVA::gsvaScores(ranked, verbose = verbose)
    if (is.null(scores)) {
      scores <- matrix(
        0,
        nrow(part),
        nc,
        dimnames = list(rownames(part), colnames(x))
      )
    }
    if (
      !identical(rownames(part), rownames(scores)) ||
        !identical(colnames(part), colnames(x)[idx])
    ) {
      stop("GSVA changed gene set or cell order between blocks.", call. = FALSE)
    }
    scores[, idx] <- part
  }
  scores
}
