heatmap_colorbar_params <- function(...) {
  params <- list(
    grid_width = grid::unit(4, "mm"),
    grid_height = grid::unit(4, "mm"),
    legend_height = grid::unit(24, "mm"),
    legend_width = grid::unit(36, "mm"),
    border = "grey55",
    title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 8)
  )
  overrides <- list(...)
  params[names(overrides)] <- overrides
  params
}

heatmap_colorbar <- function(...) {
  do.call(
    get_namespace_fun("ComplexHeatmap", "Legend"),
    heatmap_colorbar_params(...)
  )
}

heatmap_color_mapping <- function(col_fun, values) {
  values <- unique(as.vector(values))
  mapped <- col_fun(values)
  fun <- function(x = NULL, return_rgb = FALSE, max_value = 1) {
    if (is.null(x) || !is.numeric(x) || return_rgb || all(is.na(x))) {
      return(col_fun(x, return_rgb = return_rgb, max_value = max_value))
    }
    index <- match(x, values)
    result <- mapped[index]
    unmatched <- is.na(index)
    if (any(unmatched)) {
      result[unmatched] <- col_fun(x[unmatched])
    }
    attributes(result) <- attributes(x)
    result
  }
  attributes(fun) <- attributes(col_fun)
  fun
}

heatmap_append_panel <- function(ht_list, ht_args, ht_params, flip) {
  duplicated <- intersect(names(ht_params), names(ht_args))
  if (length(duplicated) > 0L) {
    log_message(
      "ht_params: ",
      paste0(duplicated, collapse = ","),
      " were duplicated and will not be used.",
      message_type = "warning"
    )
  }
  panel_args <- c(ht_args, ht_params[setdiff(names(ht_params), names(ht_args))])
  panel <- do.call(
    get_namespace_fun("ComplexHeatmap", "Heatmap"),
    args = panel_args
  )
  if (!isTRUE(flip)) {
    return(ht_list + panel)
  }
  if (is.null(ht_list)) {
    return(panel)
  }
  get_namespace_fun("ComplexHeatmap", "%v%")(ht_list, panel)
}

heatmap_render_units <- function(
  rendersize,
  fix,
  width,
  height,
  units,
  ht_list,
  legend_list
) {
  width_sum <- rendersize[["width_sum"]]
  height_sum <- rendersize[["height_sum"]]
  if (!isTRUE(fix)) {
    return(list(
      ht_width = grid::unit(width_sum, units = units),
      ht_height = grid::unit(height_sum, units = units)
    ))
  }
  fixsize_env <- new.env(parent = emptyenv())
  invisible(grid::grid.grabExpr({
    fixsize_env[["value"]] <- heatmap_fixsize(
      width = width,
      width_sum = width_sum,
      height = height,
      height_sum = height_sum,
      units = units,
      ht_list = ht_list,
      legend_list = legend_list
    )
  }))
  fixsize_env[["value"]]
}

heatmap_capture_grob <- function(render_units, expr) {
  grid::grid.grabExpr(
    expr,
    width = render_units[["ht_width"]],
    height = render_units[["ht_height"]],
    wrap = TRUE,
    wrap.grobs = TRUE
  )
}

heatmap_wrap_grob <- function(g_tree, render_units, units, fix) {
  if (isTRUE(fix)) {
    return(panel_fix_overall(
      g_tree,
      width = as.numeric(render_units[["ht_width"]]),
      height = as.numeric(render_units[["ht_height"]]),
      units = units
    ))
  }
  patchwork::wrap_plots(g_tree)
}

heatmap_decorate_enrichment <- function(right_annotation, db) {
  for (enrich in db) {
    enrich_anno <- names(right_annotation)[grep(
      paste0("_split_", enrich),
      names(right_annotation)
    )]
    if (length(enrich_anno) > 0) {
      for (enrich_anno_element in enrich_anno) {
        enrich_obj <- strsplit(enrich_anno_element, "_split_")[[1]][1]
        get_namespace_fun("ComplexHeatmap", "decorate_annotation")(
          enrich_anno_element,
          slice = 1,
          {
            grid::grid.text(
              paste0(enrich, " (", enrich_obj, ")"),
              x = grid::unit(1, "npc"),
              y = grid::unit(1, "npc") + grid::unit(2.5, "mm"),
              just = c("left", "bottom")
            )
          }
        )
      }
    }
  }
}

heatmap_expand_within_groups <- function(
  srt,
  group_by,
  group_palette,
  group_palcolor
) {
  new_group_by <- NULL
  new_group_palette <- group_palette
  new_group_palcolor <- if (!is.null(group_palcolor)) list() else NULL
  for (g in group_by) {
    j <- match(g, group_by)
    groups <- split(colnames(srt), srt[[g, drop = TRUE]])
    new_group_palette[g] <- list(rep(new_group_palette[g], length(groups)))
    for (nm in names(groups)) {
      group_name <- make.names(nm)
      srt[[group_name]] <- factor(
        NA,
        levels = levels(srt[[g, drop = TRUE]])
      )
      srt[[group_name]][colnames(srt) %in% groups[[nm]], ] <- nm
      new_group_by <- c(new_group_by, group_name)
      if (!is.null(new_group_palcolor)) {
        new_group_palcolor <- c(new_group_palcolor, list(group_palcolor[[j]]))
      }
    }
  }
  list(
    srt = srt,
    group_by = new_group_by,
    group_palette = unlist(new_group_palette),
    group_palcolor = new_group_palcolor
  )
}

heatmap_order_feature_splits <- function(
  df_order,
  row_split,
  feature_split,
  split_order,
  decreasing
) {
  df_order <- df_order[
    order(df_order[["order_by"]], decreasing = decreasing),
    ,
    drop = FALSE
  ]
  if (!is.null(split_order)) {
    df_order <- df_order[split_order, , drop = FALSE]
  }
  split_levels <- character(nrow(df_order))
  for (i in seq_len(nrow(df_order))) {
    raw_nm <- df_order[i, "row_split"]
    cluster <- paste0("C", i)
    feature_split[feature_split == raw_nm] <- cluster
    level <- paste0(cluster, "(", sum(row_split == raw_nm), ")")
    row_split[row_split == raw_nm] <- level
    split_levels[i] <- level
  }
  list(
    row_split = factor(row_split, levels = split_levels),
    feature_split = factor(
      feature_split,
      levels = paste0("C", seq_len(nrow(df_order)))
    )
  )
}

heatmap_mark_features <- function(
  annotation,
  at,
  labels,
  flip,
  size,
  color,
  wrap
) {
  if (!is.null(wrap)) {
    labels <- heatmap_wrap_row_labels(labels, width = wrap)
  }
  which <- ifelse(flip, "column", "row")
  label_gp <- grid::gpar(fontsize = size, col = color)
  mark <- get_namespace_fun("ComplexHeatmap", "HeatmapAnnotation")(
    gene = get_namespace_fun("ComplexHeatmap", "anno_mark")(
      at = at,
      labels = labels,
      side = ifelse(flip, "top", "left"),
      labels_gp = label_gp,
      link_gp = label_gp,
      which = which
    ),
    which = which,
    show_annotation_name = FALSE
  )
  if (is.null(annotation)) mark else c(mark, annotation)
}

heatmap_fuzzy_feature_clusters <- function(
  mat,
  n_split,
  fuzzification,
  warn_fuzzification
) {
  check_r("e1071", verbose = FALSE)
  colnames(mat) <- make.unique(colnames(mat))
  mat <- standardise(mat)
  min_fuzzification <- mestimate(mat)
  if (is.null(fuzzification)) {
    fuzzification <- min_fuzzification + 0.1
  } else if (fuzzification <= min_fuzzification) {
    warn_fuzzification(min_fuzzification)
  }
  fit <- e1071::cmeans(
    mat,
    centers = n_split,
    method = "cmeans",
    m = fuzzification
  )
  if (length(fit$cluster) == 0) {
    log_message(
      "Clustering with mfuzz failed (fuzzification=",
      round(fuzzification, 2),
      "). Please set a larger fuzzification parameter manually.",
      message_type = "error"
    )
  }
  fit$cluster
}

heatmap_hard_feature_clusters <- function(values, method, n_split) {
  if (method == "kmeans") {
    return(
      stats::kmeans(
        values,
        centers = n_split,
        iter.max = 1e4,
        nstart = 20
      )$cluster
    )
  }
  fit <- stats::hclust(stats::as.dist(proxyC::dist(values)))
  stats::cutree(fit, k = n_split)
}

heatmap_annotation_palettes <- function(
  annotations,
  palette,
  palcolor,
  length_error
) {
  n <- length(annotations)
  if (length(palette) == 1L) {
    palette <- rep(palette, n)
  }
  if (length(palcolor) == 1L) {
    palcolor <- rep(palcolor, n)
  }
  npal <- unique(c(length(palette), length(palcolor), n))
  if (length(npal[npal != 0L]) > 1L) {
    log_message(length_error, message_type = "error")
  }
  list(palette = palette, palcolor = palcolor)
}

heatmap_group_palettes <- function(group_by, group_palette, group_palcolor) {
  n <- length(group_by)
  if (length(group_palette) == 1L) {
    group_palette <- rep(group_palette, n)
  }
  if (length(group_palette) != n) {
    log_message(
      "{.arg group_palette} must be the same length as {.arg group.by}",
      message_type = "error"
    )
  }
  group_palette <- stats::setNames(group_palette, nm = group_by)
  if (!is.null(group_palcolor)) {
    if (!is.list(group_palcolor)) {
      if (n == 1L) {
        group_palcolor <- list(group_palcolor)
      } else {
        log_message(
          "'group_palcolor' must be a list of the same length as 'group.by' when specifying custom colors for multiple groups.",
          message_type = "error"
        )
      }
    }
    if (length(group_palcolor) != n) {
      log_message(
        "'group_palcolor' must be the same length as 'group.by'.",
        message_type = "error"
      )
    }
  }
  list(palette = group_palette, palcolor = group_palcolor)
}

prepare_heatmap_borders <- function(
  border,
  heatmap_border,
  cell_annotation_border,
  feature_annotation_border,
  heatmap_border_palcolor,
  cell_annotation_border_palcolor,
  feature_annotation_border_palcolor,
  heatmap_border_size,
  cell_annotation_border_size,
  feature_annotation_border_size
) {
  heatmap_border <- heatmap_border %||% border
  cell_annotation_border <- cell_annotation_border %||% border
  feature_annotation_border <- feature_annotation_border %||% border
  heatmap_border_color <- heatmap_border_color(
    heatmap_border,
    heatmap_border_palcolor
  )
  cell_annotation_border_color <- heatmap_border_color(
    cell_annotation_border,
    cell_annotation_border_palcolor
  )
  feature_annotation_border_color <- heatmap_border_color(
    feature_annotation_border,
    feature_annotation_border_palcolor
  )
  heatmap_border_size <- heatmap_border_size_value(heatmap_border_size)
  cell_annotation_border_size <- heatmap_border_size_value(
    cell_annotation_border_size
  )
  feature_annotation_border_size <- heatmap_border_size_value(
    feature_annotation_border_size
  )
  heatmap_border <- heatmap_border_enabled(heatmap_border)
  cell_annotation_border <- heatmap_border_enabled(cell_annotation_border)
  feature_annotation_border <- heatmap_border_enabled(feature_annotation_border)
  list(
    heatmap_border = heatmap_border,
    cell_annotation_border = cell_annotation_border,
    feature_annotation_border = feature_annotation_border,
    heatmap_border_color = heatmap_border_color,
    cell_annotation_border_color = cell_annotation_border_color,
    feature_annotation_border_color = feature_annotation_border_color,
    heatmap_border_size = heatmap_border_size,
    cell_annotation_border_size = cell_annotation_border_size,
    feature_annotation_border_size = feature_annotation_border_size
  )
}

compact_heatmap_feature_annotation <- function(values, annotation_name) {
  if (is.numeric(values) || is.logical(values)) {
    return(values)
  }
  value_chr <- as.character(values)
  has_value <- !is.na(value_chr) & nzchar(value_chr)
  if (!any(has_value)) {
    return(values)
  }

  needs_compact <- any(grepl(";", value_chr[has_value], fixed = TRUE)) ||
    any(nchar(value_chr[has_value], type = "width") > 80)
  if (!isTRUE(needs_compact)) {
    return(values)
  }

  out <- rep(NA_character_, length(value_chr))
  names(out) <- names(values)
  out[has_value] <- annotation_name
  out
}

heatmap_wrap_row_labels <- function(labels, width = NULL) {
  if (is.null(width)) {
    return(labels)
  }
  if (
    length(width) != 1L ||
      !is.numeric(width) ||
      is.na(width) ||
      !is.finite(width) ||
      width < 1
  ) {
    cli::cli_abort(
      "{.arg row_names_wrap} must be a single positive number or {.code NULL}."
    )
  }
  width <- as.integer(floor(width))
  wrapped <- vapply(
    as.character(labels),
    function(label) {
      if (is.na(label)) {
        return(NA_character_)
      }
      display_label <- gsub("_", " ", label, fixed = TRUE)
      paragraphs <- strsplit(display_label, "\n", fixed = TRUE)[[1]]
      lines <- unlist(
        lapply(paragraphs, function(paragraph) {
          out <- strwrap(paragraph, width = width)
          if (length(out) == 0L) "" else out
        }),
        use.names = FALSE
      )
      paste(lines, collapse = "\n")
    },
    character(1)
  )
  names(wrapped) <- names(labels)
  wrapped
}

heatmap_row_labels_max_width <- function(labels, gp = NULL) {
  gp <- gp %||% grid::gpar(fontsize = 10)
  lines <- unlist(
    strsplit(as.character(labels), "\n", fixed = TRUE),
    use.names = FALSE
  )
  lines <- lines[!is.na(lines)]
  if (length(lines) == 0L) {
    return(grid::unit(0, "mm"))
  }
  get_namespace_fun("ComplexHeatmap", "max_text_width")(lines, gp = gp) +
    grid::unit(2, "mm")
}

heatmap_discrete_legend_gp <- function(
  fill,
  border,
  border_color,
  border_size
) {
  do.call(
    grid::gpar,
    c(
      list(fill = fill),
      heatmap_border_gp(border, border_color, border_size)
    )
  )
}

heatmap_discrete_legend <- function(
  title,
  labels,
  fill,
  border = TRUE,
  border_color = "black",
  border_size = 1,
  ...
) {
  params <- list(
    title = title,
    labels = labels,
    legend_gp = heatmap_discrete_legend_gp(
      fill = fill,
      border = border,
      border_color = border_color,
      border_size = border_size
    ),
    border = heatmap_legend_border(border, border_color),
    title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
    labels_gp = grid::gpar(fontsize = 8),
    grid_height = grid::unit(3.8, "mm"),
    grid_width = grid::unit(3.8, "mm")
  )
  overrides <- list(...)
  params[names(overrides)] <- overrides
  do.call(get_namespace_fun("ComplexHeatmap", "Legend"), params)
}

build_heatmap_feature_annotation <- function(
  annotation_name,
  values,
  palette,
  palcolor = NULL,
  flip = FALSE,
  border = TRUE,
  annotation_border = border,
  border_color = "black",
  border_size = 1,
  discrete_legend_border = heatmap_legend_border(border, border_color),
  discrete_legend_gp_border = TRUE,
  params = list()
) {
  check_r("ComplexHeatmap", verbose = FALSE)

  values <- compact_heatmap_feature_annotation(values, annotation_name)
  which <- ifelse(flip, "column", "row")
  annotation <- list()

  if (!is.numeric(values)) {
    if (is.logical(values)) {
      values <- factor(values, levels = c(TRUE, FALSE))
    } else if (!is.factor(values)) {
      values <- factor(values, levels = unique(values))
    }
    annotation[[annotation_name]] <- get_namespace_fun(
      "ComplexHeatmap",
      "anno_simple"
    )(
      x = as.character(values),
      col = palette_colors(values, palette = palette, palcolor = palcolor),
      which = which,
      na_col = "transparent",
      border = annotation_border
    )
    levels <- levels(values)
    levels <- levels[!is.na(levels) & nzchar(levels)]
    legend <- if (length(levels) > 0) {
      legend_gp <- list(
        fill = palette_colors(levels, palette = palette, palcolor = palcolor)
      )
      if (isTRUE(discrete_legend_gp_border)) {
        legend_gp <- c(
          legend_gp,
          col = heatmap_border_color(border, border_color),
          lwd = border_size
        )
      }
      get_namespace_fun("ComplexHeatmap", "Legend")(
        title = annotation_name,
        labels = levels,
        legend_gp = do.call(grid::gpar, legend_gp),
        border = discrete_legend_border,
        title_gp = grid::gpar(fontsize = 9, fontface = "bold"),
        labels_gp = grid::gpar(fontsize = 8),
        grid_height = grid::unit(3.8, "mm"),
        grid_width = grid::unit(3.8, "mm")
      )
    } else {
      NULL
    }
  } else {
    col_fun <- circlize::colorRamp2(
      breaks = seq(
        min(values, na.rm = TRUE),
        max(values, na.rm = TRUE),
        length = 100
      ),
      colors = palette_colors(palette = palette, palcolor = palcolor)
    )
    annotation[[annotation_name]] <- get_namespace_fun(
      "ComplexHeatmap",
      "anno_simple"
    )(
      x = values,
      col = col_fun,
      which = which,
      na_col = "transparent",
      border = annotation_border
    )
    legend <- heatmap_colorbar(
      title = annotation_name,
      col_fun = col_fun,
      legend_gp = heatmap_border_gp(border, border_color, border_size),
      border = heatmap_legend_border(border, border_color)
    )
  }

  annotation <- build_heatmap_annotation(
    annotations = annotation,
    which = which,
    show_annotation_name = TRUE,
    annotation_name_side = ifelse(flip, "left", "top"),
    border = annotation_border,
    params = params
  )
  list(annotation = annotation, legend = legend)
}

enrichment_go_keywords <- function(go_id) {
  path <- system.file("extdata", "tdm_GO.rds", package = "simplifyEnrichment")
  native <- get_namespace_fun(
    "simplifyEnrichment",
    "keyword_enrichment_from_GO"
  )
  version <- as.character(utils::packageVersion("simplifyEnrichment"))
  if (!nzchar(path) || !version %in% c("2.4.1", "2.6.0")) {
    return(native(go_id))
  }
  tdm <- readRDS(path)
  if (!inherits(tdm, "simple_triplet_matrix")) {
    return(native(go_id))
  }
  mat <- Matrix::sparseMatrix(
    i = tdm$i,
    j = tdm$j,
    x = tdm$v,
    dims = c(tdm$nrow, tdm$ncol),
    dimnames = tdm$dimnames
  )
  selected <- colnames(mat) %in% go_id
  n_selected <- sum(selected)
  present <- mat != 0
  n_term <- Matrix::rowSums(present[, selected, drop = FALSE])
  n_bg <- Matrix::rowSums(present)
  keep <- Matrix::rowSums(mat) >= 5 & n_term >= 2
  n_term <- as.numeric(n_term[keep])
  n_bg <- as.numeric(n_bg[keep])
  p <- vapply(
    seq_along(n_term),
    function(i) {
      s11 <- n_term[[i]]
      s12 <- n_selected - s11
      s21 <- n_bg[[i]] - s11
      s22 <- ncol(mat) - n_selected - s21
      stats::fisher.test(
        cbind(c(s11, s21), c(s12, s22)),
        alternative = "greater"
      )$p.value
    },
    numeric(1)
  )
  df <- data.frame(
    keyword = rownames(mat)[keep],
    n_term = n_term,
    n_bg = n_bg,
    p = p
  )
  df$padj <- stats::p.adjust(df$p)
  df <- df[order(df$padj, df$p), , drop = FALSE]
  rownames(df) <- NULL
  df
}

heatmap_enrichment <- function(
  geneID,
  geneID_groups,
  feature_split_palette = "simspec",
  feature_split_palcolor = NULL,
  feature_annotation_border = TRUE,
  feature_annotation_border_color = "black",
  feature_annotation_border_size = 1,
  ha_right = NULL,
  flip = FALSE,
  anno_terms = FALSE,
  anno_keys = FALSE,
  anno_features = FALSE,
  terms_width = grid::unit(4, "in"),
  terms_stat_width = grid::unit(1.35, "in"),
  terms_fontsize = 8,
  terms_stat = "none",
  terms_stat_digits = 2,
  terms_stat_label = "value",
  terms_stat_axis = FALSE,
  terms_stat_background_palcolor = NULL,
  terms_stat_border = NULL,
  terms_stat_border_palcolor = NULL,
  terms_stat_border_size = NULL,
  terms_stat_label_palcolor = NULL,
  terms_group_background = FALSE,
  terms_background_palcolor = "grey98",
  terms_background_alpha = 1,
  terms_border = TRUE,
  terms_border_palcolor = "black",
  terms_border_size = 0.8,
  terms_text_palcolor = NULL,
  terms_bar_palcolor = NULL,
  keys_width = grid::unit(2, "in"),
  keys_fontsize = c(6, 10),
  features_width = grid::unit(2, "in"),
  features_fontsize = c(6, 10),
  IDtype = "symbol",
  species = "Homo_sapiens",
  db_update = FALSE,
  db_combine = FALSE,
  db_version = "latest",
  convert_species = FALSE,
  Ensembl_version = NULL,
  mirror = NULL,
  db = "GO_BP",
  TERM2GENE = NULL,
  TERM2NAME = NULL,
  minGSSize = 10,
  maxGSSize = 500,
  GO_simplify = FALSE,
  GO_simplify_cutoff = "p.adjust < 0.05",
  simplify_method = "Wang",
  simplify_similarityCutoff = 0.7,
  pvalueCutoff = NULL,
  padjustCutoff = 0.05,
  topTerm = 5,
  show_termid = FALSE,
  topWord = 20,
  words_excluded = NULL,
  ...
) {
  check_r("ComplexHeatmap", verbose = FALSE)

  res <- NULL
  lgd <- list()
  words_excluded <- words_excluded %||% scop::words_excluded

  if (isTRUE(anno_keys) || isTRUE(anno_features) || isTRUE(anno_terms)) {
    if (isTRUE(flip)) {
      log_message(
        "{.arg anno_keys}, {.arg anno_features} and {.arg anno_terms} can only be used when {.arg flip = FALSE}",
        message_type = "error"
      )
    }
    if (all(is.na(geneID_groups))) {
      geneID_groups <- rep(1, length(geneID))
    }
    if (!is.factor(geneID_groups)) {
      geneID_groups <- factor(geneID_groups, levels = unique(geneID_groups))
    }
    fill_split <- palette_colors(
      levels(geneID_groups),
      type = "discrete",
      palette = feature_split_palette,
      palcolor = feature_split_palcolor
    )[levels(geneID_groups) %in% geneID_groups]
    res <- RunEnrichment(
      geneID = geneID,
      geneID_groups = geneID_groups,
      IDtype = IDtype,
      species = species,
      db_update = db_update,
      db_version = db_version,
      db_combine = db_combine,
      convert_species = convert_species,
      Ensembl_version = Ensembl_version,
      mirror = mirror,
      db = db,
      TERM2GENE = TERM2GENE,
      TERM2NAME = TERM2NAME,
      minGSSize = minGSSize,
      maxGSSize = maxGSSize,
      GO_simplify = GO_simplify,
      GO_simplify_cutoff = GO_simplify_cutoff,
      simplify_method = simplify_method,
      simplify_similarityCutoff = simplify_similarityCutoff,
      ...
    )
    if (!is.null(TERM2GENE)) {
      db <- "custom"
    }
    if (isTRUE(db_combine)) {
      db <- "Combined"
    }
    go_dbs <- c("GO_BP", "GO_CC", "GO_MF")
    if (isTRUE(GO_simplify) && any(db %in% go_dbs)) {
      db[db %in% go_dbs] <- paste0(
        db[db %in% go_dbs],
        "_sim"
      )
    }
    if (nrow(res$enrichment) == 0) {
      log_message(
        "No enrichment result found",
        message_type = "warning"
      )
    } else {
      metric <- ifelse(is.null(padjustCutoff), "pvalue", "p.adjust")
      metric_value <- ifelse(
        is.null(padjustCutoff),
        pvalueCutoff,
        padjustCutoff
      )
      pvalueCutoff <- ifelse(is.null(pvalueCutoff), 1, pvalueCutoff)
      padjustCutoff <- ifelse(is.null(padjustCutoff), 1, padjustCutoff)

      df <- res$enrichment
      df <- df[df[["Database"]] %in% db, , drop = FALSE]
      df <- df[df[[metric]] < metric_value, , drop = FALSE]
      df <- df[order(df[[metric]]), , drop = FALSE]
      if (nrow(df) == 0) {
        log_message(
          "No term enriched using the threshold:\n",
          "pvalueCutoff = {.pkg {pvalueCutoff}}\n",
          "padjustCutoff = {.pkg {padjustCutoff}}",
          message_type = "warning"
        )
      } else {
        df_list <- split.data.frame(df, ~ Database + Groups)
        df_list <- df_list[lapply(df_list, nrow) > 0]

        for (enrich in db) {
          nm <- strsplit(names(df_list), "\\.")
          subdf_list <- df_list[
            unlist(lapply(nm, function(x) x[[1]])) %in% enrich
          ]
          if (length(subdf_list) == 0) {
            log_message(
              "No {.pkg {enrich}} term enriched using the threshold:\n",
              "pvalueCutoff = {.pkg {pvalueCutoff}}\n",
              "padjustCutoff = {.pkg {padjustCutoff}}",
              message_type = "warning"
            )
            next
          }
          nm <- strsplit(names(subdf_list), "\\.")

          ha_terms <- NULL
          if (isTRUE(anno_terms)) {
            use_graphic_terms <- !heatmap_enrichment_terms_stat_none(terms_stat)
            terms_list <- lapply(subdf_list, function(df) {
              heatmap_enrichment_terms_data(
                df = df,
                metric = metric,
                topTerm = topTerm,
                show_termid = show_termid,
                terms_fontsize = terms_fontsize,
                terms_stat = if (isTRUE(use_graphic_terms)) {
                  terms_stat
                } else {
                  "none"
                }
              )
            })
            names(terms_list) <- unlist(lapply(nm, function(x) x[[2]]))
            uses_term_score_colors <-
              !isTRUE(use_graphic_terms) ||
              is.null(terms_text_palcolor)
            if (isTRUE(uses_term_score_colors)) {
              lgd[[paste0(enrich, "_terms_score")]] <-
                heatmap_enrichment_score_legend_from_terms(
                  terms = terms_list,
                  title = paste0(enrich, " terms\n-log10(", metric, ")"),
                  border = terms_border,
                  border_color = terms_border_palcolor,
                  border_size = terms_border_size
                )
            }
            terms_annotation <- if (isTRUE(use_graphic_terms)) {
              terms_list <- heatmap_enrichment_rescale_terms_stats(terms_list)
              heatmap_enrichment_terms_annotation(
                align_to = geneID_groups,
                terms = terms_list,
                width = terms_width,
                stat_width = terms_stat_width,
                axis_digits = terms_stat_digits,
                stat_label = terms_stat_label,
                group_colors = fill_split,
                show_axis = terms_stat_axis,
                stat_background = terms_stat_background_palcolor,
                stat_border = terms_stat_border,
                stat_border_color = terms_stat_border_palcolor,
                stat_border_size = terms_stat_border_size,
                stat_label_color = terms_stat_label_palcolor,
                group_background = terms_group_background,
                background_color = terms_background_palcolor,
                background_alpha = terms_background_alpha,
                border = terms_border,
                border_color = terms_border_palcolor,
                border_size = terms_border_size,
                text_color = terms_text_palcolor,
                bar_color = terms_bar_palcolor,
                which = "row"
              )
            } else {
              textbox_terms <- lapply(
                terms_list,
                heatmap_enrichment_terms_textbox_df
              )
              get_namespace_fun("ComplexHeatmap", "anno_textbox")(
                align_to = geneID_groups,
                text = textbox_terms,
                max_width = terms_width,
                word_wrap = TRUE,
                add_new_line = TRUE,
                background_gp = do.call(
                  grid::gpar,
                  c(
                    list(
                      fill = scales::alpha(
                        terms_background_palcolor,
                        terms_background_alpha
                      )
                    ),
                    heatmap_border_gp(
                      terms_border,
                      terms_border_palcolor,
                      terms_border_size
                    )
                  )
                ),
                round_corners = TRUE,
                which = "row"
              )
            }
            if (length(intersect(geneID_groups, names(terms_list))) > 0) {
              ha_terms_args <- list(
                "terms_empty" = get_namespace_fun(
                  "ComplexHeatmap",
                  "anno_empty"
                )(
                  width = grid::unit(0.05, "in"),
                  border = FALSE,
                  which = "row"
                ),
                "terms_split" = get_namespace_fun(
                  "ComplexHeatmap",
                  "anno_block"
                )(
                  gp = heatmap_discrete_legend_gp(
                    fill_split,
                    feature_annotation_border,
                    feature_annotation_border_color,
                    feature_annotation_border_size
                  ),
                  width = grid::unit(0.1, "in"),
                  which = "row"
                ),
                "terms" = if (is.list(terms_annotation)) {
                  terms_annotation[["terms"]]
                } else {
                  terms_annotation
                },
                which = "row",
                gap = grid::unit(0, "points")
              )
              if (is.list(terms_annotation)) {
                ha_terms_args[["terms_stat"]] <- terms_annotation[["stat"]]
                ha_terms_args[["gap"]] <- grid::unit(c(0, 0, 1), "mm")
              }
              ha_terms <- do.call(
                get_namespace_fun("ComplexHeatmap", "HeatmapAnnotation"),
                ha_terms_args
              )
              names(ha_terms) <- paste0(names(ha_terms), "_", enrich)
            }
          }

          ha_keys <- NULL
          if (isTRUE(anno_keys)) {
            check_r("simplifyEnrichment", verbose = FALSE)
            keys_list <- lapply(subdf_list, function(df) {
              if (all(df$Database %in% c("GO", "GO_BP", "GO_CC", "GO_MF"))) {
                df0 <- enrichment_go_keywords(df[[
                  "ID"
                ]])
                if (nrow(df0) > 0) {
                  df <- df0 %>%
                    dplyr::reframe(
                      keyword = .data[["keyword"]],
                      score = -(log10(.data[["padj"]])),
                      count = .data[["n_term"]],
                      Database = df[["Database"]][1],
                      Groups = df[["Groups"]][1]
                    ) %>%
                    dplyr::filter(
                      !grepl(pattern = "\\[.*\\]", x = .data[["keyword"]])
                    ) %>%
                    dplyr::filter(nchar(.data[["keyword"]]) >= 1) %>%
                    dplyr::filter(
                      !tolower(.data[["keyword"]]) %in% tolower(words_excluded)
                    ) %>%
                    dplyr::distinct() %>%
                    dplyr::mutate(
                      angle = 90 *
                        sample(
                          c(0, 1),
                          dplyr::n(),
                          replace = TRUE,
                          prob = c(60, 40)
                        )
                    ) %>%
                    as.data.frame()
                  df <- df[
                    utils::head(
                      order(df[["score"]], decreasing = TRUE),
                      topWord
                    ),
                    ,
                    drop = FALSE
                  ]
                } else {
                  df <- NULL
                }
              } else {
                df <- df %>%
                  dplyr::mutate(
                    keyword = strsplit(
                      tolower(as.character(.data[["Description"]])),
                      " "
                    )
                  ) %>%
                  unnest_fun(cols = "keyword") %>%
                  dplyr::group_by(.data[["keyword"]], Database, Groups) %>%
                  dplyr::reframe(
                    keyword = .data[["keyword"]],
                    score = sum(-(log10(.data[[metric]]))),
                    count = dplyr::n(),
                    Database = .data[["Database"]],
                    Groups = .data[["Groups"]],
                    .groups = "keep"
                  ) %>%
                  dplyr::filter(
                    !grepl(pattern = "\\[.*\\]", x = .data[["keyword"]])
                  ) %>%
                  dplyr::filter(nchar(.data[["keyword"]]) >= 1) %>%
                  dplyr::filter(
                    !tolower(.data[["keyword"]]) %in% tolower(words_excluded)
                  ) %>%
                  dplyr::distinct() %>%
                  dplyr::mutate(
                    angle = 90 *
                      sample(
                        c(0, 1),
                        dplyr::n(),
                        replace = TRUE,
                        prob = c(60, 40)
                      )
                  ) %>%
                  as.data.frame()
                df <- df[
                  utils::head(order(df[["score"]], decreasing = TRUE), topWord),
                  ,
                  drop = FALSE
                ]
              }
              if (isTRUE(nrow(df) > 0)) {
                df[["col"]] <- palette_colors(
                  df[, "score"],
                  type = "continuous",
                  palette = "Spectral",
                  matched = TRUE
                )
                df[["col"]] <- sapply(
                  df[["col"]],
                  function(x) blend_colors(c(x, "black"))
                )
                df[["fontsize"]] <- scales::rescale(
                  df[, "count"],
                  to = keys_fontsize
                )
                return(df)
              } else {
                return(NULL)
              }
            })
            names(keys_list) <- unlist(lapply(nm, function(x) x[[2]]))
            keys_list <- keys_list[lapply(keys_list, length) > 0]
            if (length(intersect(geneID_groups, names(keys_list))) > 0) {
              ha_keys <- get_namespace_fun(
                "ComplexHeatmap",
                "HeatmapAnnotation"
              )(
                "keys_empty" = get_namespace_fun(
                  "ComplexHeatmap",
                  "anno_empty"
                )(
                  width = grid::unit(0.05, "in"),
                  border = FALSE,
                  which = "row"
                ),
                "keys_split" = get_namespace_fun(
                  "ComplexHeatmap",
                  "anno_block"
                )(
                  gp = heatmap_discrete_legend_gp(
                    fill_split,
                    feature_annotation_border,
                    feature_annotation_border_color,
                    feature_annotation_border_size
                  ),
                  width = grid::unit(0.1, "in"),
                  which = "row"
                ),
                "keys" = get_namespace_fun("ComplexHeatmap", "anno_textbox")(
                  align_to = geneID_groups,
                  text = keys_list,
                  max_width = keys_width,
                  background_gp = grid::gpar(fill = "grey98", col = "black"),
                  round_corners = TRUE,
                  which = "row"
                ),
                which = "row",
                gap = grid::unit(0, "points")
              )
              names(ha_keys) <- paste0(names(ha_keys), "_", enrich)
            }
          }

          ha_features <- NULL
          if (isTRUE(anno_features)) {
            features_list <- lapply(subdf_list, function(df) {
              df <- df %>%
                dplyr::mutate(
                  keyword = strsplit(as.character(.data[["geneID"]]), "/")
                ) %>%
                unnest_fun(cols = "keyword") %>%
                dplyr::group_by(.data[["keyword"]], Database, Groups) %>%
                dplyr::reframe(
                  keyword = .data[["keyword"]],
                  score = sum(-(log10(.data[[metric]]))),
                  count = dplyr::n(),
                  Database = .data[["Database"]],
                  Groups = .data[["Groups"]],
                  .groups = "keep"
                ) %>%
                dplyr::distinct() %>%
                dplyr::mutate(
                  angle = 90 *
                    sample(
                      c(0, 1),
                      dplyr::n(),
                      replace = TRUE,
                      prob = c(60, 40)
                    )
                ) %>%
                as.data.frame()
              df <- df[
                utils::head(order(df[["score"]], decreasing = TRUE), topWord),
                ,
                drop = FALSE
              ]
              df[["col"]] <- palette_colors(
                df[, "score"],
                type = "continuous",
                palette = "Spectral",
                matched = TRUE
              )
              df[["col"]] <- sapply(
                df[["col"]],
                function(x) blend_colors(c(x, "black"))
              )
              df[["fontsize"]] <- scales::rescale(
                df[, "count"],
                to = features_fontsize
              )
              return(df)
            })
            names(features_list) <- unlist(lapply(nm, function(x) x[[2]]))
            if (length(intersect(geneID_groups, names(features_list))) > 0) {
              ha_features <- get_namespace_fun(
                "ComplexHeatmap",
                "HeatmapAnnotation"
              )(
                "features_empty" = get_namespace_fun(
                  "ComplexHeatmap",
                  "anno_empty"
                )(
                  width = grid::unit(0.05, "in"),
                  border = FALSE,
                  which = "row"
                ),
                "features_split" = get_namespace_fun(
                  "ComplexHeatmap",
                  "anno_block"
                )(
                  gp = heatmap_discrete_legend_gp(
                    fill_split,
                    feature_annotation_border,
                    feature_annotation_border_color,
                    feature_annotation_border_size
                  ),
                  width = grid::unit(0.1, "in"),
                  which = "row"
                ),
                "features" = get_namespace_fun(
                  "ComplexHeatmap",
                  "anno_textbox"
                )(
                  align_to = geneID_groups,
                  text = features_list,
                  max_width = features_width,
                  background_gp = grid::gpar(fill = "grey98", col = "black"),
                  round_corners = TRUE,
                  which = "row"
                ),
                which = "row",
                gap = grid::unit(0, "points")
              )
              names(ha_features) <- paste0(names(ha_features), "_", enrich)
            }
          }

          ha_enrichment <- list(ha_terms, ha_keys, ha_features)
          ha_enrichment <- ha_enrichment[sapply(ha_enrichment, length) > 0]
          ha_enrichment <- do.call(c, ha_enrichment)

          if (is.null(ha_right)) {
            ha_right <- ha_enrichment
          } else {
            ha_right <- c(ha_right, ha_enrichment)
          }
        }
      }
    }
  }
  list(ha_right = ha_right, res = res, lgd = lgd)
}

heatmap_enrichment_terms_data <- function(
  df,
  metric,
  topTerm,
  show_termid,
  terms_fontsize,
  terms_stat = "none"
) {
  df <- utils::head(df, topTerm)
  terms <- if (isTRUE(show_termid)) {
    paste(df[["ID"]], df[["Description"]])
  } else {
    capitalize(df[["Description"]])
  }
  metric_value <- suppressWarnings(as.numeric(df[[metric]]))
  score <- -log10(pmax(metric_value, .Machine$double.xmin))
  term_col <- heatmap_enrichment_score_colors(score)
  stat <- heatmap_enrichment_term_stat(
    df = df,
    metric = metric,
    score = score,
    terms_stat = terms_stat
  )
  if (is.null(stat)) {
    return(data.frame(
      term = terms,
      col = term_col,
      term_score = score,
      fontsize = rep(terms_fontsize, length(terms)),
      stat_label = NA_character_,
      stat_signif = NA_character_,
      stat_axis_label = NA_character_,
      stat_strength = NA_real_,
      stat_scaled = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  strength <- stat[["strength"]]
  finite_strength <- strength[is.finite(strength)]
  if (length(finite_strength) == 0 || diff(range(finite_strength)) == 0) {
    scaled <- rep(1, length(strength))
  } else {
    scaled <- (strength - min(finite_strength)) / diff(range(finite_strength))
    scaled[!is.finite(scaled)] <- 0
  }
  data.frame(
    term = terms,
    col = term_col,
    term_score = score,
    fontsize = rep(terms_fontsize, length(terms)),
    stat_label = stat[["label"]],
    stat_signif = heatmap_enrichment_p_significance(stat[["pvalue"]]),
    stat_axis_label = stat[["axis_label"]],
    stat_strength = strength,
    stat_scaled = scaled,
    stringsAsFactors = FALSE
  )
}

heatmap_enrichment_terms_textbox_df <- function(data) {
  df_out <- data.frame(keyword = data[["term"]], stringsAsFactors = FALSE)
  df_out[["col"]] <- data[["col"]]
  df_out[["fontsize"]] <- data[["fontsize"]]
  df_out
}

heatmap_enrichment_rescale_terms_stats <- function(terms) {
  strength <- unlist(
    lapply(terms, function(data) {
      data[["stat_strength"]]
    }),
    use.names = FALSE
  )
  finite_strength <- strength[is.finite(strength)]
  if (length(finite_strength) == 0 || max(finite_strength) <= 0) {
    return(lapply(terms, function(data) {
      data[["stat_scaled"]] <- rep(0, nrow(data))
      data
    }))
  }
  max_strength <- max(finite_strength)
  lapply(terms, function(data) {
    scaled <- data[["stat_strength"]] / max_strength
    scaled[!is.finite(scaled)] <- 0
    data[["stat_scaled"]] <- scaled
    data
  })
}

heatmap_enrichment_terms_annotation <- function(
  align_to,
  terms,
  width,
  stat_width = grid::unit(1.35, "in"),
  axis_digits = 2,
  stat_label = "value",
  group_colors = NULL,
  show_axis = FALSE,
  stat_background = NULL,
  stat_border = NULL,
  stat_border_color = NULL,
  stat_border_size = NULL,
  stat_label_color = NULL,
  group_background = FALSE,
  background_color = "grey98",
  background_alpha = 1,
  border = TRUE,
  border_color = "black",
  border_size = 0.8,
  text_color = NULL,
  bar_color = NULL,
  which = "row"
) {
  force(width)
  force(stat_width)
  force(axis_digits)
  force(which)
  stat_label <- match.arg(
    as.character(stat_label %||% "none")[[1]],
    c("none", "value", "significance", "both")
  )
  align_to <- heatmap_enrichment_terms_align_to(
    align_to = align_to,
    terms = terms
  )
  terms <- terms[names(align_to)]
  if (length(terms) == 0) {
    return(get_namespace_fun("ComplexHeatmap", "anno_empty")(
      width = width,
      border = FALSE,
      which = which
    ))
  }
  term_groups <- names(terms)
  last_group <- names(which.max(vapply(
    align_to,
    function(index) max(index, na.rm = TRUE),
    numeric(1)
  )))
  panel_colors <- if (isTRUE(group_background)) {
    heatmap_enrichment_group_colors(
      groups = term_groups,
      colors = group_colors,
      alpha = background_alpha
    )
  } else {
    colors <- rep(background_color, length(term_groups))
    colors <- grDevices::adjustcolor(colors, alpha.f = background_alpha)
    stats::setNames(as.list(colors), term_groups)
  }
  stat_strength <- unlist(
    lapply(terms, function(data) {
      data[["stat_strength"]]
    }),
    use.names = FALSE
  )
  stat_strength <- stat_strength[is.finite(stat_strength)]
  stat_max <- if (length(stat_strength) == 0) 1 else max(stat_strength)
  stat_axis_label <- unique(unlist(
    lapply(terms, function(data) {
      data[["stat_axis_label"]]
    }),
    use.names = FALSE
  ))
  stat_axis_label <- stat_axis_label[
    !is.na(stat_axis_label) & nzchar(stat_axis_label)
  ]
  stat_axis_label <- if (length(stat_axis_label) == 0) {
    ""
  } else {
    stat_axis_label[[1]]
  }
  size <- heatmap_enrichment_terms_size(
    terms = terms,
    max_width = width,
    axis_group = if (isTRUE(show_axis)) last_group else NULL
  )
  terms_width <- heatmap_enrichment_terms_width(
    terms = terms,
    max_width = width
  )
  terms_annotation <- get_namespace_fun("ComplexHeatmap", "anno_link")(
    align_to = align_to,
    which = which,
    side = "right",
    size = size,
    gap = grid::unit(2, "mm"),
    width = terms_width,
    link_gp = grid::gpar(fill = "grey98", col = "black", lwd = 0.8),
    internal_line = FALSE,
    panel_fun = function(index, nm = NULL) {
      if (is.null(nm) || !nm %in% names(terms)) {
        return(invisible(NULL))
      }
      data <- terms[[nm]]
      if (is.null(data) || nrow(data) == 0) {
        return(invisible(NULL))
      }
      heatmap_enrichment_draw_terms_box(
        data = data,
        max_width = terms_width,
        background = panel_colors[[nm]],
        border_color = if (isTRUE(border)) border_color else NA,
        border_size = border_size,
        term_color = text_color,
        reserve_axis = isTRUE(show_axis) && identical(nm, last_group)
      )
      invisible(NULL)
    }
  )
  stat_annotation <- get_namespace_fun("ComplexHeatmap", "anno_link")(
    align_to = align_to,
    which = which,
    side = "right",
    size = size,
    gap = grid::unit(2, "mm"),
    link_width = grid::unit(0, "mm"),
    width = stat_width,
    link_gp = grid::gpar(fill = NA, col = NA),
    internal_line = FALSE,
    panel_fun = function(index, nm = NULL) {
      if (is.null(nm) || !nm %in% names(terms)) {
        return(invisible(NULL))
      }
      data <- terms[[nm]]
      if (is.null(data) || nrow(data) == 0) {
        return(invisible(NULL))
      }
      heatmap_enrichment_draw_stat_box(
        data = data,
        max_width = width,
        background = stat_background %||% panel_colors[[nm]],
        border_color = if (isTRUE(stat_border %||% border)) {
          stat_border_color %||% border_color
        } else {
          NA
        },
        border_size = stat_border_size %||% border_size,
        bar_color = bar_color %||% text_color,
        label_mode = stat_label,
        label_color = stat_label_color,
        show_axis = isTRUE(show_axis) && identical(nm, last_group),
        axis_max = stat_max,
        axis_label = stat_axis_label,
        axis_digits = axis_digits
      )
      invisible(NULL)
    }
  )
  list(terms = terms_annotation, stat = stat_annotation)
}

heatmap_enrichment_terms_align_to <- function(align_to, terms) {
  term_names <- names(terms)
  if (is.null(term_names)) {
    term_names <- character(0)
  }
  if (is.list(align_to)) {
    if (is.null(names(align_to))) {
      names(align_to) <- term_names[seq_along(align_to)]
    }
    return(align_to[intersect(names(align_to), term_names)])
  }
  align_to_names <- as.character(align_to)
  split(seq_along(align_to_names), align_to_names)[term_names]
}

heatmap_enrichment_group_colors <- function(
  groups,
  colors = NULL,
  alpha = 0.16
) {
  groups <- as.character(groups)
  if (is.null(colors) || length(colors) == 0) {
    colors <- palette_colors(groups, type = "discrete", palette = "simspec")
  }
  if (!is.null(names(colors))) {
    colors <- colors[groups]
  } else {
    colors <- rep(colors, length.out = length(groups))
  }
  colors[is.na(colors) | !nzchar(colors)] <- "grey85"
  colors <- grDevices::adjustcolor(colors, alpha.f = alpha)
  stats::setNames(as.list(colors), groups)
}

heatmap_enrichment_terms_size <- function(terms, max_width, axis_group = NULL) {
  sizes <- lapply(names(terms), function(group) {
    data <- terms[[group]]
    fontsize <- data[["fontsize"]]
    n_lines <- heatmap_enrichment_terms_n_lines(data, max_width = max_width)
    grid::unit(
      sum(n_lines * fontsize * 1.55) +
        10 +
        ifelse(group %in% axis_group, 24, 0),
      "pt"
    )
  })
  do.call(grid::unit.c, sizes)
}

heatmap_enrichment_terms_width <- function(terms, max_width) {
  widths <- lapply(terms, function(data) {
    label_widths <- lapply(seq_len(nrow(data)), function(i) {
      grid::grobWidth(grid::textGrob(
        label = data[["term"]][[i]],
        gp = grid::gpar(fontsize = data[["fontsize"]][[i]])
      ))
    })
    label_widths <- do.call(grid::unit.c, label_widths)
    min(max(label_widths) + grid::unit(8, "mm"), max_width)
  })
  max(do.call(grid::unit.c, widths))
}

heatmap_enrichment_terms_n_lines <- function(data, max_width) {
  max_width_in <- grid::convertWidth(max_width, "in", valueOnly = TRUE)
  vapply(
    seq_len(nrow(data)),
    function(i) {
      term <- data[["term"]][[i]]
      wrap_width <- pmax(
        20L,
        floor(max_width_in * 72 * 0.95 / (data[["fontsize"]][[i]] * 0.35))
      )
      max(length(strwrap(term, width = wrap_width)), 1L)
    },
    integer(1)
  )
}


heatmap_enrichment_draw_terms_box <- function(
  data,
  max_width = NULL,
  background = "grey98",
  border_color = "black",
  border_size = 0.8,
  term_color = NULL,
  reserve_axis = FALSE
) {
  grid::grid.rect(
    x = grid::unit(0.5, "npc"),
    y = grid::unit(0.5, "npc"),
    width = grid::unit(1, "npc"),
    height = grid::unit(1, "npc"),
    gp = grid::gpar(fill = background, col = border_color, lwd = border_size)
  )
  layout <- heatmap_enrichment_terms_layout(
    data = data,
    max_width = max_width,
    reserve_axis = reserve_axis
  )
  fontsize <- data[["fontsize"]]
  x_text <- 0.005

  for (i in seq_len(nrow(data))) {
    y <- layout[["block_top"]][[i]]
    for (line in layout[["term_lines"]][[i]]) {
      y <- y - layout[["line_height"]] / 2
      grid::grid.text(
        label = line,
        x = grid::unit(x_text, "npc"),
        y = grid::unit(y, "npc"),
        just = c("left", "center"),
        gp = grid::gpar(
          col = term_color %||% data[["col"]][[i]],
          fontsize = fontsize[[i]]
        )
      )
      y <- y - layout[["line_height"]] / 2
    }
  }
}

heatmap_enrichment_terms_layout <- function(
  data,
  max_width,
  reserve_axis = FALSE
) {
  width_in <- grid::convertWidth(max_width, "in", valueOnly = TRUE)
  fontsize <- data[["fontsize"]]
  wrap_width <- pmax(16L, floor(width_in * 72 * 0.95 / (fontsize * 0.35)))
  term_lines <- lapply(seq_len(nrow(data)), function(i) {
    out <- strwrap(data[["term"]][[i]], width = wrap_width[[i]])
    if (length(out) == 0) "" else out
  })
  block_units <- vapply(term_lines, length, integer(1))
  total_units <- sum(block_units)
  if (!is.finite(total_units) || total_units <= 0) {
    total_units <- 1
  }
  bottom_reserved <- if (isTRUE(reserve_axis)) 0.42 else 0.04
  line_height <- (0.95 - bottom_reserved) / total_units
  block_top <- numeric(length(block_units))
  block_center <- numeric(length(block_units))
  y <- 0.95
  for (i in seq_along(block_units)) {
    block_top[[i]] <- y
    block_height <- line_height * block_units[[i]]
    block_center[[i]] <- y - block_height / 2
    y <- y - block_height
  }
  list(
    term_lines = term_lines,
    line_height = line_height,
    block_top = block_top,
    block_center = block_center
  )
}

heatmap_enrichment_draw_stat_box <- function(
  data,
  max_width,
  background = "white",
  border_color = "grey60",
  border_size = 0.8,
  bar_color = NULL,
  label_mode = "value",
  label_color = NULL,
  show_axis = FALSE,
  axis_max = NULL,
  axis_label = "",
  axis_digits = 2
) {
  panel_bottom <- if (isTRUE(show_axis)) 0.34 else 0
  grid::grid.rect(
    x = grid::unit(0.5, "npc"),
    y = grid::unit(panel_bottom + (1 - panel_bottom) / 2, "npc"),
    width = grid::unit(1, "npc"),
    height = grid::unit(1 - panel_bottom, "npc"),
    gp = grid::gpar(fill = background, col = border_color, lwd = border_size)
  )
  layout <- heatmap_enrichment_terms_layout(
    data = data,
    max_width = max_width,
    reserve_axis = show_axis
  )
  labels <- heatmap_enrichment_stat_labels(
    data = data,
    mode = label_mode,
    digits = axis_digits
  )
  has_graphic <- !is.na(data[["stat_label"]])
  for (i in seq_len(nrow(data))) {
    if (!isTRUE(has_graphic[[i]])) {
      next
    }
    heatmap_enrichment_draw_term_stat(
      data = data[i, , drop = FALSE],
      y = layout[["block_center"]][[i]],
      height_npc = max(layout[["line_height"]] * 0.72, 0.016),
      stat_x_npc = 0.04,
      stat_width_npc = 0.91,
      bar_color = bar_color,
      label = labels[[i]],
      label_color = label_color,
      fontsize = data[["fontsize"]][[i]]
    )
  }
  if (isTRUE(show_axis)) {
    heatmap_enrichment_draw_stat_axis(
      x_npc = 0.04,
      width_npc = 0.91,
      max_value = axis_max,
      label = axis_label,
      fontsize = min(data[["fontsize"]]),
      digits = axis_digits
    )
  }
}

heatmap_enrichment_draw_term_stat <- function(
  data,
  y,
  height_npc = NULL,
  stat_x_npc = 0,
  stat_width_npc = 0.3,
  bar_color = NULL,
  label = "",
  label_color = NULL,
  fontsize = 8
) {
  scaled <- data[["stat_scaled"]][[1]]
  if (!is.finite(scaled)) {
    scaled <- 0
  }
  scaled <- max(0, min(1, scaled))
  col <- data[["col"]][[1]]
  fill_color <- bar_color %||% col
  x0 <- stat_x_npc
  x1 <- min(0.96, x0 + stat_width_npc)
  grid::grid.rect(
    x = grid::unit(x0, "npc"),
    y = grid::unit(y, "npc"),
    width = grid::unit((x1 - x0) * scaled, "npc"),
    height = grid::unit(height_npc %||% 0.03, "npc"),
    just = c("left", "center"),
    gp = grid::gpar(
      fill = fill_color,
      col = NA,
      alpha = 1
    )
  )
  if (!is.null(label) && !is.na(label) && nzchar(label)) {
    bar_length <- (x1 - x0) * scaled
    label_inside <- bar_length >= 0.24
    resolved_label_color <- label_color
    if (is.null(resolved_label_color) || is.na(resolved_label_color)) {
      resolved_label_color <- if (isTRUE(label_inside)) {
        heatmap_enrichment_contrast_color(fill_color)
      } else {
        "black"
      }
    }
    grid::grid.text(
      label = label,
      x = grid::unit(
        if (isTRUE(label_inside)) {
          x0 + bar_length / 2
        } else {
          min(x1, x0 + bar_length + 0.025)
        },
        "npc"
      ),
      y = grid::unit(y, "npc"),
      just = if (isTRUE(label_inside)) "center" else c("left", "center"),
      gp = grid::gpar(
        col = resolved_label_color,
        fontsize = max(fontsize - 1, 5)
      )
    )
  }
}

heatmap_enrichment_contrast_color <- function(
  color,
  dark = "black",
  light = "white",
  threshold = 0.45
) {
  rgb <- grDevices::col2rgb(color)[, 1] / 255
  rgb <- ifelse(
    rgb <= 0.04045,
    rgb / 12.92,
    ((rgb + 0.055) / 1.055)^2.4
  )
  luminance <- sum(c(0.2126, 0.7152, 0.0722) * rgb)
  if (luminance < threshold) light else dark
}

heatmap_enrichment_draw_stat_axis <- function(
  x_npc = 0,
  width_npc,
  max_value,
  label,
  fontsize = 8,
  digits = 2
) {
  if (!is.finite(max_value) || max_value <= 0) {
    max_value <- 1
  }
  at <- c(0, 0.5, 1)
  values <- at * max_value
  y <- 0.24
  grid::grid.lines(
    x = grid::unit(x_npc + c(0, width_npc), "npc"),
    y = grid::unit(c(y, y), "npc"),
    gp = grid::gpar(col = "grey25", lwd = 0.8)
  )
  for (i in seq_along(at)) {
    x <- x_npc + width_npc * at[[i]]
    grid::grid.lines(
      x = grid::unit(c(x, x), "npc"),
      y = grid::unit(c(y, y + 0.035), "npc"),
      gp = grid::gpar(col = "grey25", lwd = 0.8)
    )
    grid::grid.text(
      label = heatmap_enrichment_format_stat(values[[i]], digits = digits),
      x = grid::unit(x, "npc"),
      y = grid::unit(y - 0.06, "npc"),
      just = c("center", "top"),
      gp = grid::gpar(col = "grey20", fontsize = max(fontsize - 1, 5))
    )
  }
  if (!is.null(label) && nzchar(label)) {
    grid::grid.text(
      label = label,
      x = grid::unit(x_npc + width_npc / 2, "npc"),
      y = grid::unit(0.055, "npc"),
      just = c("center", "center"),
      gp = grid::gpar(col = "grey20", fontsize = max(fontsize - 2, 5))
    )
  }
}

heatmap_enrichment_term_stat <- function(
  df,
  metric,
  score,
  terms_stat = "none"
) {
  if (identical(terms_stat, FALSE) || identical(terms_stat, "none")) {
    return(NULL)
  }
  terms_stat <- as.character(terms_stat %||% "none")[[1]]
  if (identical(terms_stat, "none")) {
    return(NULL)
  }
  aliases <- c(
    score = "score",
    `-log10` = "score",
    `-log10(metric)` = "score",
    pvalue = "pvalue",
    p_value = "pvalue",
    padj = "p.adjust",
    p_adjust = "p.adjust"
  )
  stat_key <- if (terms_stat %in% names(aliases)) {
    aliases[[terms_stat]]
  } else {
    terms_stat
  }
  if (identical(stat_key, "score")) {
    value <- score
    strength <- score
    label <- paste0("-log10(", metric, ")")
    pvalue <- if (metric %in% colnames(df)) {
      suppressWarnings(as.numeric(df[[metric]]))
    } else {
      rep(NA_real_, length(score))
    }
    axis_label <- heatmap_enrichment_p_axis_label(metric)
  } else {
    if (!stat_key %in% colnames(df)) {
      log_message(
        "{.arg terms_stat} must be {.val none}, {.val score}, or one enrichment column. ",
        "Available columns include: {.val {colnames(df)}}",
        message_type = "error"
      )
    }
    value <- df[[stat_key]]
    is_pvalue <- stat_key %in% c("pvalue", "p.adjust", "qvalue")
    pvalue <- if (is_pvalue) {
      suppressWarnings(as.numeric(value))
    } else {
      rep(NA_real_, length(value))
    }
    strength <- if (is_pvalue) {
      -log10(pmax(pvalue, .Machine$double.xmin))
    } else {
      suppressWarnings(as.numeric(value))
    }
    label <- stat_key
    axis_label <- if (is_pvalue) {
      heatmap_enrichment_p_axis_label(stat_key)
    } else {
      stat_key
    }
  }
  list(
    label = label,
    strength = strength,
    pvalue = pvalue,
    axis_label = axis_label
  )
}

heatmap_enrichment_p_axis_label <- function(metric) {
  if (metric %in% c("p.adjust", "qvalue")) {
    return("-log10(Q)")
  }
  if (metric %in% "pvalue") {
    return("-log10(P)")
  }
  paste0("-log10(", metric, ")")
}

heatmap_enrichment_p_significance <- function(
  pvalue,
  cutoffs = c(`*` = 5e-2, `**` = 1e-2, `***` = 1e-3, `****` = 1e-4)
) {
  pvalue <- suppressWarnings(as.numeric(pvalue))
  out <- rep("", length(pvalue))
  for (label in names(cutoffs)) {
    out[!is.na(pvalue) & pvalue < cutoffs[[label]]] <- label
  }
  out
}

heatmap_enrichment_stat_labels <- function(data, mode = "value", digits = 2) {
  mode <- match.arg(
    as.character(mode %||% "none")[[1]],
    c("none", "value", "significance", "both")
  )
  value <- heatmap_enrichment_format_stat(
    data[["stat_strength"]],
    digits = digits
  )
  significance <- data[["stat_signif"]]
  significance[is.na(significance)] <- ""
  switch(
    mode,
    none = rep("", nrow(data)),
    value = value,
    significance = significance,
    both = trimws(paste(value, significance))
  )
}

heatmap_enrichment_terms_stat_none <- function(terms_stat) {
  if (is.null(terms_stat) || identical(terms_stat, FALSE)) {
    return(TRUE)
  }
  identical(as.character(terms_stat)[[1]], "none")
}

heatmap_enrichment_format_stat <- function(value, digits = 2) {
  if (is.numeric(value)) {
    out <- vapply(
      value,
      function(x) {
        if (!is.finite(x)) {
          return(as.character(x))
        }
        if (x != 0 && (abs(x) < 0.01 || abs(x) >= 1e4)) {
          return(format(
            signif(x, digits = digits),
            scientific = TRUE,
            trim = TRUE
          ))
        }
        formatted <- format(
          signif(x, digits = digits),
          scientific = FALSE,
          trim = TRUE
        )
        formatted <- sub("\\.?0+$", "", formatted)
        if (identical(formatted, "")) {
          formatted <- "0"
        }
        formatted
      },
      character(1)
    )
    return(out)
  }
  as.character(value)
}

heatmap_enrichment_score_colors <- function(
  score,
  palette = "Spectral",
  limits = NULL
) {
  finite <- is.finite(score)
  out <- rep("black", length(score))
  if (!any(finite)) {
    return(out)
  }
  if (is.null(limits)) {
    limits <- range(score[finite])
  }
  limits <- as.numeric(limits)
  limits <- limits[is.finite(limits)]
  if (length(limits) < 2) {
    limits <- range(score[finite])
  } else {
    limits <- range(limits)
  }
  if (!is.finite(diff(limits)) || diff(limits) == 0) {
    limits <- limits[[1]] + c(-0.5, 0.5)
  }
  cols <- palette_colors(
    c(limits, score[finite]),
    type = "continuous",
    palette = palette,
    matched = TRUE
  )
  cols <- utils::tail(cols, sum(finite))
  out[finite] <- sapply(cols, function(x) blend_colors(c(x, x, "black")))
  out
}

heatmap_enrichment_score_legend_from_terms <- function(
  terms,
  title,
  border = TRUE,
  border_color = "black",
  border_size = 0.8
) {
  score <- unlist(
    lapply(terms, function(data) {
      data[["term_score"]]
    }),
    use.names = FALSE
  )
  keep <- is.finite(score)
  score <- score[keep]
  if (length(score) == 0) {
    return(NULL)
  }
  at <- sort(unique(round(score, digits = 1)))
  if (length(at) > 6) {
    at <- at[unique(round(seq(1, length(at), length.out = 6)))]
  }
  cols <- heatmap_enrichment_score_colors(at, limits = range(score))
  border_gp <- heatmap_border_gp(border, border_color, border_size)
  get_namespace_fun("ComplexHeatmap", "Legend")(
    title = title,
    labels = heatmap_enrichment_format_stat(at, digits = 2),
    legend_gp = do.call(grid::gpar, c(list(fill = cols), border_gp)),
    border = border_gp$col
  )
}
