#' @title Transcript-averaged cell scoring (TACS)
#'
#' @description TACS is a method for plotting a FACS-like plot for two features based on sc-RNA-seq data.
#' For each of two query features, 100 features with similar expression patterns are selected and ranked by their Pearson correlation with the query.
#' In a process akin to compensation, the intersection of the feature lists is removed from each list.
#' The log normalized expression of the resulting features are then averaged within each cell, and the resulting quantities are plotted.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @inheritParams CellDimPlot
#' @inheritParams RunStandardWorkflow
#' @inheritParams FeatureDimPlot
#' @inheritParams scop-params
#' @param ref_srt A Seurat object.
#' If your dataset is perturbed in a way that would substantially alter feature-feature correlations,
#' for example if different time points are present or certain cell types are mostly depleted,
#' you can feed in a reference srt, and TACS will choose axes based on the reference data.
#' @param assay Which assay to use. Default is `"RNA"`.
#' @param feature1 Horizontal axis on plot mimics this feature.
#' Character, usually length 1 but possibly longer.
#' @param feature2 Vertical axis on plot mimics this feature. Character, usually length 1 but possibly longer.
#' @param features_predetermined If `FALSE`, plot the sum of many features similar to feature1 instead of feature1 alone (same for feature2).
#' See [GetSimilarFeatures].
#' If `TRUE`, plot the sum of only the features given.
#' @param num_features_add Each axis shows a simple sum of similar features. This is how many (before removing overlap).
#' @param aggregator How to combine correlations when finding similar features.
#' Options: `"sum"` (default), `"min"` (for "and"-like filter), `"max"`, or `"mean"`.
#' @param cutoffs If given, divide plot into four quadrants and annotate with percentages.
#' Can be a numeric vector of length 1 or 2, or a list of two numeric vectors for x and y axes respectively.
#' @param density If `TRUE`, plot contours instead of points.
#' @param bins Number of bins for density plot.
#' @param h Bandwidth for density plot.
#' @param remove_outliers If `TRUE`, remove outliers from the plot. Default is `FALSE`.
#' @param suffix The suffix of the axis labels.
#' @param include_all If `TRUE`, include a panel with all cells. Default is `FALSE`.
#' @param all_color The color of the all cells panel.
#' @param quadrants_line_color The color of the quadrants lines.
#' @param quadrants_line_type The type of the quadrants lines.
#' @param quadrants_line_width The width of the quadrants lines.
#' @param quadrants_label_size The size of the quadrants labels.
#' @param density_alpha The alpha of the density plot.
#' @param ... Arguments passed to other functions.
#' @export
#'
#' @references
#' Kernfeld EM, Genga RMJ, Neherin K, et al. (2018). A Single-Cell
#' Transcriptomic Atlas of Thymus Organogenesis Resolves Cell Types and
#' Developmental Maturation. Immunity, 48(6), 1258-1270.
#' doi:10.1016/j.immuni.2018.04.015
#'
#' [GitHub](https://github.com/maehrlab/thymusatlastools2/blob/f8b51ad684d56b2eeda780787eb9ad4ff3003eef/R/data_handling_seurat.R#L271)
#' @examples
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' TACSPlot(
#'   pancreas_sub,
#'   feature1 = "H3f3b",
#'   feature2 = "Eif1",
#'   group.by = "CellType"
#' )
#'
#' TACSPlot(
#'   pancreas_sub,
#'   feature1 = "H3f3b",
#'   feature2 = "Eif1",
#'   group.by = "CellType",
#'   density = TRUE,
#'   include_all = TRUE,
#'   cutoffs = c(3, 2.5)
#' )
#'
#' TACSPlot(
#'   pancreas_sub,
#'   feature1 = "H3f3b",
#'   feature2 = "Eif1",
#'   group.by = "CellType",
#'   density = TRUE,
#'   cutoffs = list(x = c(2, 3), y = c(2.5))
#' )
#'
#' TACSPlot(
#'   pancreas_sub,
#'   feature1 = "H3f3b",
#'   feature2 = "Eif1",
#'   group.by = "SubCellType",
#'   density = TRUE
#' )
TACSPlot <- function(
  object,
  ref_srt = NULL,
  assay = "RNA",
  layer = "data",
  group.by = NULL,
  feature1,
  feature2,
  cutoffs = NULL,
  density = FALSE,
  palette = "Chinese",
  num_features_add = 100,
  features_predetermined = FALSE,
  aggregator = "sum",
  remove_outliers = FALSE,
  aspect.ratio = 1,
  title = NULL,
  subtitle = NULL,
  xlab = NULL,
  ylab = NULL,
  suffix = " expression level",
  legend.position = "right",
  legend.direction = "vertical",
  theme_use = "theme_scop",
  theme_args = list(),
  include_all = FALSE,
  all_color = "grey20",
  quadrants_line_color = "grey30",
  quadrants_line_type = "solid",
  quadrants_line_width = 0.3,
  quadrants_label_size = 3,
  density_alpha = NULL,
  bins = 20,
  h = NULL,
  nrow = NULL,
  ncol = NULL,
  verbose = TRUE,
  ...
) {
  check_removed_arguments(...names())
  srt <- object
  if (is.null(ref_srt)) {
    ref_srt <- srt
  }

  if (features_predetermined) {
    feature1_similar <- feature1
    feature2_similar <- feature2
  } else {
    similar_pair <- tacs_similar_feature_sets(
      object = ref_srt,
      feature_sets = list(feature1, feature2),
      n = num_features_add,
      aggregator = aggregator,
      assay = assay,
      layer = layer,
      verbose = verbose
    )
    feature1_similar <- c(similar_pair[[1L]], feature1)
    feature2_similar <- c(similar_pair[[2L]], feature2)
    shared <- intersect(feature1_similar, feature2_similar)
    feature1_similar <- setdiff(feature1_similar, shared)
    feature2_similar <- setdiff(feature2_similar, shared)
  }

  dots <- list(...)
  cells_use <- dots$cells
  extra_dots <- setdiff(names(dots), "cells")
  if (length(extra_dots) > 0L) {
    log_message(
      "Unsupported argument(s) in {.arg ...}: {.val {extra_dots}}",
      message_type = "error"
    )
  }
  feats1 <- feature1_similar[stats::complete.cases(feature1_similar)]
  feats2 <- feature2_similar[stats::complete.cases(feature2_similar)]
  assay_features <- rownames(srt[[assay]])
  avail1 <- intersect(feats1, assay_features)
  avail2 <- intersect(feats2, assay_features)
  avail_union <- union(avail1, avail2)
  if (length(avail_union) == 0L) {
    cells_out <- cells_use %||% colnames(srt[[assay]])
    feature1_score <- stats::setNames(numeric(length(cells_out)), cells_out)
    feature2_score <- stats::setNames(numeric(length(cells_out)), cells_out)
  } else {
    shared_mat <- GetAssayData5(
      srt,
      assay = assay,
      layer = layer,
      features = avail_union,
      cells = cells_use
    )
    cells_out <- colnames(shared_mat)
    if (nrow(shared_mat) == 0L) {
      feature1_score <- stats::setNames(numeric(length(cells_out)), cells_out)
      feature2_score <- stats::setNames(numeric(length(cells_out)), cells_out)
    } else {
      mat_rows <- rownames(shared_mat)
      build_weights <- function(feats) {
        w <- numeric(length(mat_rows))
        if (length(feats) == 0L) {
          return(w)
        }
        freq <- table(feats)
        idx <- match(names(freq), mat_rows)
        ok <- !is.na(idx)
        if (any(ok)) {
          w[idx[ok]] <- as.numeric(freq[ok]) / length(feats)
        }
        w
      }
      weight_mat <- cbind(build_weights(feats1), build_weights(feats2))
      storage.mode(weight_mat) <- "double"
      score_mat <- as.matrix(Matrix::crossprod(shared_mat, weight_mat))
      feature1_score <- stats::setNames(as.numeric(score_mat[, 1L]), cells_out)
      feature2_score <- stats::setNames(as.numeric(score_mat[, 2L]), cells_out)
    }
  }
  if (is.null(names(feature1_score))) {
    names(feature1_score) <- cells_use %||% colnames(srt[[assay]])
  }
  if (is.null(names(feature2_score))) {
    names(feature2_score) <- names(feature1_score)
  }
  feature1_suffix <- paste0(feature1[1], suffix)
  feature2_suffix <- paste0(feature2[1], suffix)

  plot_df <- data.frame(
    x = unname(as.numeric(feature1_score)),
    y = unname(as.numeric(feature2_score)),
    row.names = names(feature1_score),
    check.names = FALSE
  )
  colnames(plot_df) <- c(feature1_suffix, feature2_suffix)

  colors <- NULL
  if (!is.null(group.by)) {
    if (!group.by %in% colnames(srt@meta.data)) {
      log_message(
        "{.arg group.by} {.val {group.by}} is not present in {.field meta.data}",
        message_type = "error"
      )
    }
    group_vals <- srt@meta.data[rownames(plot_df), group.by, drop = TRUE]
    plot_df[[group.by]] <- group_vals
    facet_levels <- if (is.factor(group_vals)) {
      levels(group_vals)
    } else {
      levels(factor(group_vals))
    }
    colors <- palette_colors(
      facet_levels,
      palette = palette
    )
    if (include_all) {
      plot_df_all <- plot_df
      plot_df_all[[group.by]] <- "All"
      plot_df[[group.by]] <- as.character(plot_df[[group.by]])
      plot_df <- rbind(plot_df, plot_df_all)
      facet_levels <- c("All", facet_levels)
      colors <- c("All" = all_color, colors)
    }
    plot_df[[group.by]] <- factor(
      plot_df[[group.by]],
      levels = facet_levels,
      ordered = TRUE
    )
    plot_df[[group.by]] <- droplevels(plot_df[[group.by]])
  }

  if (remove_outliers) {
    q1_g1 <- stats::quantile(
      plot_df[[feature1_suffix]],
      0.25,
      na.rm = TRUE
    )
    q3_g1 <- stats::quantile(
      plot_df[[feature1_suffix]],
      0.75,
      na.rm = TRUE
    )
    iqr_g1 <- q3_g1 - q1_g1
    upper_bound_g1 <- q3_g1 + 1.5 * iqr_g1

    q1_g2 <- stats::quantile(
      plot_df[[feature2_suffix]],
      0.25,
      na.rm = TRUE
    )
    q3_g2 <- stats::quantile(
      plot_df[[feature2_suffix]],
      0.75,
      na.rm = TRUE
    )
    iqr_g2 <- q3_g2 - q1_g2
    upper_bound_g2 <- q3_g2 + 1.5 * iqr_g2

    original_rows <- nrow(plot_df)
    plot_df <- plot_df[
      plot_df[[feature1_suffix]] <= upper_bound_g1 &
        plot_df[[feature2_suffix]] <= upper_bound_g2,
    ]
    removed_count <- original_rows - nrow(plot_df)
    if (removed_count > 0) {
      log_message(
        "Removed {.val {removed_count}} outlier cells.",
        message_type = "warning",
        verbose = verbose
      )
    }
  }

  if (density) {
    plot_df[[feature1_suffix]] <- jitter(plot_df[[feature1_suffix]])
    plot_df[[feature2_suffix]] <- jitter(plot_df[[feature2_suffix]])
  }

  p <- ggplot(plot_df)
  if (density) {
    alpha_use <- density_alpha %||% 0.85
    if (is.null(group.by)) {
      p <- p +
        stat_density2d(
          aes(
            x = .data[[feature1_suffix]],
            y = .data[[feature2_suffix]]
          ),
          color = all_color,
          alpha = alpha_use,
          linewidth = 0.45,
          bins = bins,
          h = h
        )
    } else {
      p <- p +
        stat_density2d(
          aes(
            x = .data[[feature1_suffix]],
            y = .data[[feature2_suffix]],
            color = .data[[group.by]]
          ),
          alpha = alpha_use,
          linewidth = 0.45,
          bins = bins,
          h = h
        ) +
        scale_color_manual(values = colors)
    }
  } else {
    if (is.null(group.by)) {
      p <- p +
        geom_point(
          aes(
            x = .data[[feature1_suffix]],
            y = .data[[feature2_suffix]]
          ),
          color = all_color,
          size = 0.8,
          alpha = 0.7
        )
    } else {
      p <- p +
        geom_point(
          aes(
            x = .data[[feature1_suffix]],
            y = .data[[feature2_suffix]],
            color = .data[[group.by]]
          ),
          size = 0.8,
          alpha = 0.7
        ) +
        scale_color_manual(values = colors)
    }
  }
  p <- p + expand_limits(y = 0, x = 0)
  if (!is.null(group.by)) {
    p <- p +
      facet_wrap(
        stats::as.formula(paste0("~", group.by)),
        nrow = nrow,
        ncol = ncol
      )
  }

  xlab_use <- xlab %||% feature1_suffix
  ylab_use <- ylab %||% feature2_suffix

  p <- p +
    labs(title = title, subtitle = subtitle, x = xlab_use, y = ylab_use) +
    apply_plot_theme(theme_use, theme_args) +
    theme(
      aspect.ratio = aspect.ratio,
      panel.spacing = grid::unit(0.75, "lines"),
      legend.position = if (is.null(group.by)) "none" else legend.position,
      legend.direction = legend.direction
    )
  if (!is.null(group.by)) {
    p <- p +
      guides(
        color = guide_legend(
          title = group.by,
          title.hjust = 0,
          order = 1,
          override.aes = if (density) {
            list(linewidth = 1.2, alpha = 1)
          } else {
            list(size = 3.5, alpha = 1)
          }
        )
      )
  }

  if (!is.null(cutoffs)) {
    p <- thisplot::annotate_quadrants(
      plot = p,
      x = feature1_suffix,
      y = feature2_suffix,
      cutoffs = cutoffs,
      line_color = quadrants_line_color,
      line_type = quadrants_line_type,
      line_width = quadrants_line_width,
      label_size = quadrants_label_size,
      group = group.by
    )
  }

  return(p)
}


#' @title Find features with expression patterns similar to provided features
#'
#' @md
#' @inheritParams TACSPlot
#' @inheritParams FetchDataZero
#' @param n An integer; number of results to return.
#' @param features_use Features eligible to be returned.
#' @param anticorr Whether to allow negatively correlated features.
#'
#' @return character vector.
#' @export
GetSimilarFeatures <- function(
  object,
  features,
  n,
  features_use = rownames(object[[assay]]),
  anticorr = FALSE,
  aggregator = "sum",
  assay = "RNA",
  layer = "data",
  verbose = TRUE
) {
  tacs_similar_feature_sets(
    object = object,
    feature_sets = list(features),
    n = n,
    features_use = features_use,
    anticorr = anticorr,
    aggregator = aggregator,
    assay = assay,
    layer = layer,
    verbose = verbose
  )[[1L]]
}

tacs_similar_feature_sets <- function(
  object,
  feature_sets,
  n,
  features_use = rownames(object[[assay]]),
  anticorr = FALSE,
  aggregator = "sum",
  assay = "RNA",
  layer = "data",
  verbose = TRUE
) {
  srt <- object
  assay_features <- rownames(srt[[assay]])
  q_avail <- lapply(feature_sets, function(feats) {
    if (!all(feats %in% assay_features)) {
      log_message(
        "Some of your features have no data available.",
        message_type = "warning",
        verbose = verbose
      )
    }
    intersect(feats, assay_features)
  })
  if (!all(features_use %in% assay_features)) {
    log_message(
      "Some of your genes have no data available.",
      message_type = "warning",
      verbose = verbose
    )
  }
  features_use <- intersect(features_use, assay_features)
  all_query_features <- unique(unlist(q_avail, use.names = FALSE))
  if (length(features_use) == 0L || length(all_query_features) == 0L) {
    return(rep(list(character(0L)), length(feature_sets)))
  }

  data_use <- GetAssayData5(
    srt,
    assay = assay,
    layer = layer,
    features = features_use
  )
  if (!is_disk_matrix(data_use)) {
    data_use <- disk_ensure_dgc(data_use)
  }

  gene_averages <- disk_row_means(data_use)
  if (is_disk_matrix(data_use)) {
    gene_vars <- if (ncol(data_use) > 1L) {
      pmax(
        0,
        thismatrix::row_vars(data_use) * ((ncol(data_use) - 1) / ncol(data_use))
      )
    } else {
      stats::setNames(numeric(nrow(data_use)), rownames(data_use))
    }
  } else {
    squares <- Matrix::rowSums(data_use^2)
    gene_vars <- pmax(0, squares / ncol(data_use) - gene_averages^2)
  }
  gene_sds <- sqrt(gene_vars)

  query_mat <- GetAssayData5(
    srt,
    assay = assay,
    layer = layer,
    features = all_query_features
  )
  if (is_disk_matrix(data_use)) {
    return(lapply(q_avail, function(feats) {
      if (!length(feats)) {
        return(character())
      }
      batch <- max(1L, min(64L, floor(2^20 / nrow(data_use))))
      score <- NULL
      for (start in seq.int(1L, length(feats), by = batch)) {
        ids <- feats[start:min(length(feats), start + batch - 1L)]
        cor_block <- disk_query_correlations(
          data_use,
          query_mat[ids, , drop = FALSE],
          gene_averages,
          gene_sds
        )
        part <- get_similar_features_aggregate(
          cor_block,
          if (aggregator == "mean") "sum" else aggregator
        )
        score <- if (is.null(score)) {
          part
        } else {
          switch(
            aggregator,
            min = pmin(score, part),
            max = pmax(score, part),
            score + part
          )
        }
      }
      if (aggregator == "mean") {
        score <- score / length(feats)
      }
      rank_similar_features(score, feats, anticorr, n)
    }))
  }
  query <- disk_transpose(query_mat, sparse = FALSE)
  if (!is.matrix(query)) {
    query <- matrix(query, ncol = nrow(query_mat))
  }
  n_obs <- ncol(data_use)
  query_means <- colMeans(query)
  query_vars <- pmax(
    0,
    colSums(query^2) / n_obs - query_means^2
  )
  query_sds <- sqrt(query_vars)
  covariances_all <- as.matrix(data_use %*% query) -
    gene_averages %o% colSums(query)
  correlations_all <- sweep(
    covariances_all / (gene_sds * n_obs),
    2L,
    query_sds,
    "/"
  )
  rownames(correlations_all) <- rownames(data_use)
  colnames(correlations_all) <- rownames(query_mat)

  lapply(q_avail, function(feats) {
    q_cols <- intersect(feats, colnames(correlations_all))
    if (length(q_cols) == 0L) {
      return(character(0L))
    }
    cor_sub <- correlations_all[, q_cols, drop = FALSE]
    if (ncol(cor_sub) == 1L) {
      correlation <- stats::setNames(
        as.vector(cor_sub),
        rownames(cor_sub)
      )
    } else {
      correlation <- get_similar_features_aggregate(cor_sub, aggregator)
    }
    rank_similar_features(correlation, q_cols, anticorr, n)
  })
}

rank_similar_features <- function(correlation, features, anticorr, n) {
  correlation <- correlation[setdiff(names(correlation), features)]
  correlation <- correlation[is.finite(correlation)]
  if (anticorr) {
    correlation <- abs(correlation)
  }
  utils::head(names(sort(correlation, decreasing = TRUE)), n)
}

disk_query_correlations <- function(data, query, means, sds) {
  n <- ncol(data)
  sums <- squares <- numeric(nrow(query))
  products <- matrix(
    0,
    nrow(data),
    nrow(query),
    dimnames = list(rownames(data), rownames(query))
  )
  for (start in seq.int(1L, n, by = 4096L)) {
    cols <- start:min(n, start + 4095L)
    block <- base::t(as.matrix(query[, cols, drop = FALSE]))
    sums <- sums + colSums(block)
    squares <- squares + colSums(block^2)
    products <- products + data[, cols, drop = FALSE] %*% block
  }
  query_sds <- sqrt(pmax(0, squares / n - (sums / n)^2))
  sweep((products - means %o% sums) / (sds * n), 2L, query_sds, "/")
}


#' @title FetchData but with zeroes for unavailable genes
#'
#' @md
#' @inheritParams TACSPlot
#' @param features Feature names.
#' @param ... Arguments passed to other functions.
#' @export
FetchDataZero <- function(
  object,
  features,
  assay = "RNA",
  layer = "data",
  verbose = TRUE,
  ...
) {
  check_removed_arguments(...names())
  dots <- list(...)
  cells_use <- dots$cells
  extra_dots <- setdiff(names(dots), "cells")
  if (length(extra_dots) > 0L) {
    log_message(
      "Unsupported argument(s) in {.arg ...}: {.val {extra_dots}}",
      message_type = "error"
    )
  }
  srt <- object
  features <- features[stats::complete.cases(features)]
  assay_features <- rownames(srt[[assay]])
  avail <- intersect(features, assay_features)

  cells <- cells_use %||% colnames(srt[[assay]])
  returned_features <- character(0L)
  if (length(avail) > 0L) {
    expr_mat <- GetAssayData5(
      srt,
      assay = assay,
      layer = layer,
      features = avail,
      cells = cells_use
    )
    returned_features <- rownames(expr_mat)
    cells <- colnames(expr_mat)
    if (length(returned_features) > 0L) {
      mat <- disk_transpose(expr_mat, sparse = FALSE)
      to_return <- as.data.frame(mat, check.names = FALSE)
    } else {
      to_return <- data.frame(row.names = cells, check.names = FALSE)
    }
  } else {
    to_return <- data.frame(row.names = cells, check.names = FALSE)
  }
  unavail <- setdiff(features, returned_features)
  if (length(unavail) > 0L) {
    log_message(
      "Some features are not available. Returning zeroes",
      message_type = "warning",
      verbose = verbose
    )
    pad <- as.data.frame(
      matrix(
        0,
        nrow = length(cells),
        ncol = length(unavail),
        dimnames = list(cells, unavail)
      ),
      check.names = FALSE
    )
    to_return <- cbind(to_return, pad)
  }
  to_return <- to_return[, features, drop = FALSE]
  return(to_return)
}

get_similar_features_aggregate <- function(correlations, aggregator) {
  switch(
    EXPR = aggregator,
    "sum" = Matrix::rowSums(correlations),
    "min" = {
      check_r("matrixStats", verbose = FALSE)
      out <- matrixStats::rowMins(as_matrix(correlations))
      names(out) <- rownames(correlations)
      out
    },
    "max" = {
      check_r("matrixStats", verbose = FALSE)
      out <- matrixStats::rowMaxs(as_matrix(correlations))
      names(out) <- rownames(correlations)
      out
    },
    "mean" = Matrix::rowMeans(correlations),
    log_message(
      "{.arg aggregator} must be one of: 'sum', 'min', 'max', 'mean'",
      message_type = "error"
    )
  )
}
