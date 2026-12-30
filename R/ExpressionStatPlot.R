ExpressionStatPlot <- function(
  exp.data,
  meta.data,
  stat.by,
  group.by = NULL,
  split.by = NULL,
  bg.by = NULL,
  plot.by = c("group", "feature"),
  fill.by = c("group", "feature", "expression"),
  cells = NULL,
  keep_empty = FALSE,
  individual = FALSE,
  plot_type = c("violin", "box", "bar", "dot", "col"),
  palette = "Chinese",
  palcolor = NULL,
  alpha = 1,
  bg_palette = "Chinese",
  bg_palcolor = NULL,
  bg_alpha = 0.2,
  add_box = FALSE,
  box_color = "black",
  box_width = 0.1,
  box_ptsize = 2,
  add_point = FALSE,
  pt.color = "grey30",
  pt.size = NULL,
  pt.alpha = 1,
  jitter.width = 0.4,
  jitter.height = 0.1,
  add_trend = FALSE,
  trend_color = "black",
  trend_linewidth = 1,
  trend_ptsize = 2,
  add_stat = c("none", "mean", "median"),
  stat_color = "black",
  stat_size = 1,
  stat_stroke = 1,
  stat_shape = 25,
  add_line = NULL,
  line_color = "red",
  line_size = 1,
  line_type = 1,
  cells.highlight = NULL,
  cols.highlight = "red",
  sizes.highlight = 1,
  alpha.highlight = 1,
  calculate_coexp = FALSE,
  same.y.lims = FALSE,
  y.min = NULL,
  y.max = NULL,
  y.trans = "identity",
  y.nbreaks = 5,
  sort = FALSE,
  stack = FALSE,
  flip = FALSE,
  comparisons = NULL,
  ref_group = NULL,
  auto_comparison = FALSE,
  pairwise_method = "wilcox.test",
  multiplegroup_comparisons = FALSE,
  multiple_method = "kruskal.test",
  sig_label = c("p.signif", "p.format"),
  sig_labelsize = 3.5,
  aspect.ratio = NULL,
  title = NULL,
  subtitle = NULL,
  xlab = NULL,
  ylab = "Expression level",
  legend.position = "right",
  legend.direction = "vertical",
  legend.title = NULL,
  theme_use = "theme_scop",
  theme_args = list(),
  grid_major = TRUE,
  grid_major_colour = "grey80",
  grid_major_linetype = 2,
  grid_major_linewidth = 0.3,
  force = FALSE,
  seed = 11,
  x_text_angle = 45
) {
  check_r("withr", verbose = FALSE)
  withr::local_preserve_seed()
  set.seed(seed)

  plot.by <- match.arg(plot.by)
  plot_type <- match.arg(plot_type)
  if (identical(plot_type, "bar")) {
    check_r("Hmisc", verbose = FALSE)
  }
  fill.by <- match.arg(fill.by)
  sig_label <- match.arg(sig_label)
  add_stat <- match.arg(add_stat)
  grid_major_element <- if (isTRUE(grid_major)) {
    element_line(
      colour = grid_major_colour,
      linetype = grid_major_linetype,
      linewidth = grid_major_linewidth
    )
  } else {
    element_blank()
  }
  if (!is.null(add_line)) {
    stopifnot(is.numeric(add_line))
  }

  if (missing(exp.data) || is.null(exp.data)) {
    exp.data <- matrix(0, nrow = 0L, ncol = 0L)
  }

  allfeatures <- rownames(exp.data) %||% character(0)
  allcells <- rownames(meta.data)

  if (plot_type == "col") {
    if (
      isTRUE(add_box) ||
        isTRUE(add_point) ||
        isTRUE(add_trend) ||
        isTRUE(add_stat != "none")
    ) {
      log_message(
        "Cannot add other layers when {.arg plot_type} is set to {.val col}",
        message_type = "warning"
      )
      add_box <- add_point <- add_trend <- FALSE
    }
  }
  if (
    (isTRUE(multiplegroup_comparisons) ||
      length(comparisons) > 0 ||
      isTRUE(auto_comparison)) &&
      plot_type %in% c("col")
  ) {
    log_message(
      "Cannot add comparison when {.arg plot_type} is set to {.val col}",
      message_type = "warning"
    )
    multiplegroup_comparisons <- FALSE
    comparisons <- NULL
    auto_comparison <- FALSE
  }
  if (isTRUE(comparisons) && is.null(split.by)) {
    log_message(
      "{.arg split.by} must provided when {.arg comparisons} is set to {.pkg TRUE}",
      message_type = "error"
    )
  }

  if (nrow(meta.data) == 0) {
    log_message(
      "{.arg meta.data} is empty",
      message_type = "error"
    )
  }
  if (is.null(group.by)) {
    group.by <- "All.groups"
    xlab <- ""
    meta.data[[group.by]] <- factor("")
  }
  if (is.null(split.by)) {
    split.by <- "All.groups"
    meta.data[[split.by]] <- factor("")
  }
  if (isTRUE(auto_comparison) && split.by != "All.groups") {
    log_message(
      "{.arg auto_comparison} is only supported when {.arg split.by} is {.pkg NULL}",
      message_type = "warning"
    )
    auto_comparison <- FALSE
  }
  if (isTRUE(auto_comparison) && length(comparisons) > 0) {
    log_message(
      "Ignoring {.arg auto_comparison} because explicit {.arg comparisons} were provided",
      message_type = "warning"
    )
    auto_comparison <- FALSE
  }
  if (isTRUE(auto_comparison) && !is.null(ref_group)) {
    log_message(
      "Using explicit {.arg ref_group} as the reference for {.arg auto_comparison}"
    )
  }
  if (isTRUE(group.by == "All.groups") && isTRUE(split.by == "All.groups")) {
    legend.position <- "none"
  }
  for (i in unique(c(group.by, split.by, bg.by))) {
    if (!i %in% colnames(meta.data)) {
      log_message(
        "{.val {i}} is not in the {.arg meta.data}",
        message_type = "error"
      )
    }
    if (!is.factor(meta.data[[i]])) {
      meta.data[[i]] <- factor(meta.data[[i]], levels = unique(meta.data[[i]]))
    }
  }
  bg_map <- NULL
  if (!is.null(bg.by)) {
    for (g in group.by) {
      df_table <- table(meta.data[[g]], meta.data[[bg.by]])
      if (max(Matrix::rowSums(df_table > 0), na.rm = TRUE) > 1) {
        log_message(
          "{.arg group.by} must be a part of {.arg bg.by}",
          message_type = "error"
        )
      } else {
        bg_map[[g]] <- stats::setNames(
          colnames(df_table)[apply(df_table, 1, function(x) which(x > 0))],
          rownames(df_table)
        )
      }
    }
  } else {
    for (g in group.by) {
      bg_map[[g]] <- stats::setNames(
        levels(meta.data[[g]]),
        levels(meta.data[[g]])
      )
    }
  }
  cells.highlight <- normalize_plot_highlight(cells.highlight, allcells)
  if (isTRUE(cells.highlight)) {
    cells.highlight <- allcells
  }
  if (!is.null(cells.highlight) && isFALSE(add_point)) {
    log_message(
      "{.arg cells.highlight} is valid only when {.arg add_point} is set to {.pkg TRUE}",
      message_type = "warning"
    )
  }
  if (isTRUE(stack) && isTRUE(sort)) {
    log_message(
      "Set {.arg sort} to {.pkg FALSE} when {.arg stack} is set to {.pkg TRUE}",
      message_type = "warning"
    )
    sort <- FALSE
  }
  if (
    isTRUE(multiplegroup_comparisons) ||
      length(comparisons) > 0 ||
      isTRUE(auto_comparison)
  ) {
    check_r("ggpubr", verbose = FALSE)
    ncomp <- sapply(comparisons, length)
    if (any(ncomp > 2)) {
      log_message(
        "{.arg comparisons} must be a list in which all elements must be vectors of length 2",
        message_type = "error"
      )
    }
  }

  stat.by <- unique(stat.by)
  features_drop <- stat.by[
    !stat.by %in% c(rownames(exp.data), colnames(meta.data))
  ]
  if (length(features_drop) > 0) {
    log_message(
      "{.val {features_drop}} are not found",
      message_type = "warning"
    )
    stat.by <- stat.by[!stat.by %in% features_drop]
  }

  features_gene <- stat.by[stat.by %in% rownames(exp.data)]
  features_meta <- stat.by[stat.by %in% colnames(meta.data)]
  if (length(intersect(features_gene, features_meta)) > 0) {
    log_message(
      "Features appear in both gene names and metadata names: {.val {intersect(features_gene, features_meta)}}",
      message_type = "warning"
    )
  }

  if (isTRUE(calculate_coexp) && length(features_gene) > 1) {
    if (length(features_meta) > 0) {
      log_message(
        "{.val {features_meta}} are not used when calculating co-expression",
        message_type = "warning"
      )
    }
    status <- CheckDataType(exp.data)
    log_message(
      "Data type: {.val {status}}"
    )
    if (status %in% c("raw_counts", "raw_normalized_counts")) {
      meta.data[["CoExp"]] <- feature_cor_geometric_mean(
        exp.data[features_gene, , drop = FALSE],
        log_normalized = FALSE
      )
    } else if (status == "log_normalized_counts") {
      meta.data[["CoExp"]] <- feature_cor_geometric_mean(
        exp.data[features_gene, , drop = FALSE],
        log_normalized = TRUE
      )
    } else {
      log_message(
        "Can not determine the data type",
        message_type = "error"
      )
    }
    stat.by <- c(stat.by, "CoExp")
    features_meta <- c(features_meta, "CoExp")
  }
  if (length(features_gene) > 0) {
    if (all(allfeatures %in% features_gene)) {
      dat_gene <- disk_transpose(exp.data, sparse = TRUE)
    } else {
      dat_gene <- disk_transpose(
        exp.data,
        features = features_gene,
        sparse = TRUE
      )
    }
  } else {
    dat_gene <- NULL
  }
  if (length(features_meta) > 0) {
    dat_meta <- as_matrix(meta.data[, features_meta, drop = FALSE])
    if (is.null(rownames(dat_meta))) {
      rownames(dat_meta) <- allcells
    }
  } else {
    dat_meta <- NULL
  }
  dat_exp <- if (!is.null(dat_gene) && !is.null(dat_meta)) {
    cbind(dat_gene, dat_meta)
  } else if (!is.null(dat_gene)) {
    dat_gene
  } else {
    dat_meta
  }
  stat.by <- unique(stat.by[stat.by %in% c(features_gene, features_meta)])

  if (!is.numeric(dat_exp) && !inherits(dat_exp, "Matrix")) {
    log_message(
      "{.arg stat.by} must be type of numeric variable",
      message_type = "error"
    )
  }
  dat_group <- meta.data[,
    unique(c("cells", group.by, bg.by, split.by)),
    drop = FALSE
  ]
  if (!is.null(cells) && !identical(rownames(dat_group), cells)) {
    dat_group <- dat_group[
      intersect(rownames(dat_group), cells),
      ,
      drop = FALSE
    ]
  }
  if (nrow(dat_group) == 0) {
    log_message(
      "No specified cells found",
      message_type = "error"
    )
  }

  dat_use <- if (identical(rownames(dat_exp), rownames(dat_group))) {
    cbind(dat_group, as_matrix(dat_exp))
  } else {
    cbind(dat_group, as_matrix(dat_exp[row.names(dat_group), , drop = FALSE]))
  }

  if (is.null(pt.size)) {
    pt.size <- min(3000 / nrow(dat_group), 0.5)
  }

  nlev <- sapply(dat_group, nlevels)
  nlev <- nlev[nlev > 100]
  if (length(nlev) > 0 && isFALSE(force)) {
    log_message(
      "{.val {names(nlev)}} have more than 100 levels",
      message_type = "warning"
    )
    if (interactive()) {
      answer <- utils::askYesNo("Are you sure to continue?", default = FALSE)
      if (isFALSE(answer)) {
        return(invisible(NULL))
      }
    }
  }

  if (isTRUE(same.y.lims)) {
    values <- as_matrix(dat_use[, stat.by, drop = FALSE])
    values <- values[is.finite(values)]
    if (is.null(y.max)) {
      y.max <- max(values, na.rm = TRUE)
    } else if (is.character(y.max)) {
      q.max <- as.numeric(sub("(^q)(\\d+)", "\\2", y.max)) / 100
      y.max <- stats::quantile(values, q.max, na.rm = TRUE)
    }
    if (is.null(y.min)) {
      y.min <- min(values, na.rm = TRUE)
    } else if (is.character(y.min)) {
      q.min <- as.numeric(sub("(^q)(\\d+)", "\\2", y.min)) / 100
      y.min <- stats::quantile(values, q.min, na.rm = TRUE)
    }
  }

  plist <- list()

  comb_list <- list()
  comb <- expand.grid(
    group_name = group.by,
    stat_name = stat.by,
    stringsAsFactors = FALSE
  )
  if (isTRUE(individual)) {
    for (g in group.by) {
      individual_groups <- expand.grid(
        group_name = g,
        group_element = levels(dat_use[[g]]),
        split_name = levels(dat_use[[split.by]]),
        stringsAsFactors = FALSE
      )
      if (fill.by == "expression") {
        present <- table(dat_use[[g]], dat_use[[split.by]]) > 0L
        individual_groups <- individual_groups[
          as.vector(present),
          ,
          drop = FALSE
        ]
      }
      comb_list[[g]] <- merge(
        comb,
        individual_groups,
        by = "group_name",
        all = FALSE
      )
    }
  } else {
    for (g in group.by) {
      comb_list[[g]] <- merge(
        comb,
        expand.grid(
          group_name = g,
          group_element = list(levels(dat_use[[g]])),
          split_name = list(levels(dat_use[[split.by]])),
          stringsAsFactors = FALSE
        ),
        by = "group_name",
        all = FALSE
      )
    }
  }
  comb <- do.call(rbind, comb_list)
  if (isTRUE(individual) && fill.by == "expression" && nrow(comb) == 0L) {
    log_message("No observed groups to plot", message_type = "error")
  }
  rownames(comb) <- paste0(
    comb[["stat_name"]],
    ":",
    comb[["group_name"]],
    ":",
    sapply(comb[["group_element"]], function(x) paste0(x, collapse = ",")),
    ":",
    sapply(comb[["split_name"]], function(x) paste0(x, collapse = ","))
  )

  reuse_expression_medians <- identical(fill.by, "expression") &&
    nrow(comb) > length(group.by) &&
    identical(class(dat_use), "data.frame") &&
    all(vapply(
      dat_use[, stat.by, drop = FALSE],
      function(x) {
        !is.object(x) && is.null(dim(x)) && is.numeric(x)
      },
      logical(1)
    ))
  expression_medians <- vector("list", length(group.by))
  compute_expression_medians <- function(g) {
    median_values <- stats::aggregate(
      dat_use[, stat.by, drop = FALSE],
      by = list(dat_use[[g]], dat_use[[split.by]]),
      FUN = stats::median
    )
    rownames(median_values) <- paste0(
      median_values[, 1],
      "-",
      median_values[, 2]
    )
    median_values
  }

  plist <- lapply(
    stats::setNames(rownames(comb), rownames(comb)),
    function(i) {
      g <- comb[i, "group_name"]
      f <- comb[i, "stat_name"]
      single_group <- comb[[i, "group_element"]]
      sp <- comb[[i, "split_name"]]
      xlab <- xlab %||% g
      ylab <- ylab %||% "Expression level"
      if (identical(theme_use, "theme_blank")) {
        theme_args[["xlab"]] <- xlab
        theme_args[["ylab"]] <- ylab
      }
      if (fill.by == "feature") {
        colors <- palette_colors(
          stat.by,
          palette = palette,
          palcolor = palcolor
        )
      }
      if (fill.by == "group") {
        if (split.by != "All.groups") {
          colors <- palette_colors(
            levels(dat_use[[split.by]]),
            palette = palette,
            palcolor = palcolor
          )
        } else {
          colors <- palette_colors(
            levels(dat_use[[g]]),
            palette = palette,
            palcolor = palcolor
          )
        }
      }
      if (fill.by == "expression") {
        if (reuse_expression_medians) {
          group_index <- match(g, group.by)
          if (is.null(expression_medians[[group_index]])) {
            expression_medians[[group_index]] <<- compute_expression_medians(g)
          }
          median_values <- expression_medians[[group_index]]
        } else {
          median_values <- compute_expression_medians(g)
        }
        colors <- palette_colors(
          unlist(median_values[, stat.by]),
          type = "continuous",
          palette = palette,
          palcolor = palcolor
        )
        colors_limits <- range(median_values[, stat.by])
      }

      if (
        isFALSE(individual) &&
          !anyNA(dat_use[[g]]) &&
          !anyNA(dat_use[[split.by]])
      ) {
        dat <- dat_use[, c(colnames(dat_group), f), drop = FALSE]
      } else {
        dat <- dat_use[
          dat_use[[g]] %in% single_group & dat_use[[split.by]] %in% sp,
          c(colnames(dat_group), f),
          drop = FALSE
        ]
      }
      g_levs <- levels(dat[[g]])
      obs_g <- tabulate(as.integer(dat[[g]]), nbins = length(g_levs)) > 0L
      if (!all(obs_g)) {
        dat[[g]] <- factor(dat[[g]], levels = g_levs[obs_g])
      }
      if (!is.null(bg.by)) {
        bg <- bg.by
        bg_color <- palette_colors(
          levels(dat[[bg]]),
          palette = bg_palette,
          palcolor = bg_palcolor
        )
      } else {
        bg <- g
        bg_color <- palette_colors(
          levels(dat[[bg]]),
          palcolor = bg_palcolor %||%
            rep(c("transparent", "grey85"), nlevels(dat[[bg]]))
        )
      }
      dat[["bg.by"]] <- dat[[bg]]
      dat[["value"]] <- dat[[f]]
      dat[["group.by"]] <- dat[[g]]
      dat[["split.by"]] <- dat[[split.by]]
      if (split.by == g) {
        dat[["split.by"]] <- dat[["group.by"]]
      }

      dat[, "features"] <- rep(f, nrow(dat))
      if (
        nrow(dat) > 0 &&
          ((is.character(x = sort) && nchar(x = sort) > 0) || sort)
      ) {
        df_sort <- stats::aggregate(
          dat[, "value", drop = FALSE],
          by = list(dat[["group.by"]]),
          FUN = stats::median
        )
        if (is.character(sort) && sort == "increasing") {
          decreasing <- FALSE
        } else {
          decreasing <- TRUE
        }
        sortlevel <- as.character(df_sort[
          order(df_sort[["value"]], decreasing = decreasing),
          1
        ])
        dat[, "group.by"] <- factor(dat[, "group.by"], levels = sortlevel)
      }
      if (fill.by == "feature") {
        dat[, "fill.by"] <- rep(f, nrow(dat))
        keynm <- "Features"
      }
      if (fill.by == "group") {
        dat[, "fill.by"] <- if (split.by == "All.groups") {
          dat[, "group.by"]
        } else {
          dat[, "split.by"]
        }
        keynm <- ifelse(split.by == "All.groups", g, split.by)
      }
      if (fill.by == "expression") {
        g_levs_med <- levels(dat[["group.by"]])
        s_levs_med <- levels(dat[["split.by"]])
        med_key_grid <- outer(g_levs_med, s_levs_med, paste, sep = "-")
        med_lut <- matrix(
          median_values[as.vector(med_key_grid), f],
          nrow = length(g_levs_med),
          ncol = length(s_levs_med)
        )
        dat[, "fill.by"] <- med_lut[
          cbind(as.integer(dat[["group.by"]]), as.integer(dat[["split.by"]]))
        ]
        keynm <- "Median expression"
      }
      if (split.by != "All.groups") {
        levels_order <- levels(dat[["split.by"]])
      } else {
        levels_order <- levels(dat[["group.by"]])
      }
      if (fill.by == "feature") {
        levels_order <- unique(stat.by)
      }

      sp_levels <- levels(dat[["split.by"]])
      gp_levels <- levels(dat[["group.by"]])
      n_sp <- length(sp_levels)
      gu_levels <- paste(
        "sp",
        rep.int(sp_levels, times = length(gp_levels)),
        "gp",
        rep(gp_levels, each = n_sp),
        sep = "-"
      )
      gu_code <- if (nrow(dat) > 0L) {
        as.integer(dat[["split.by"]]) +
          (as.integer(dat[["group.by"]]) - 1L) * n_sp
      } else {
        integer(0)
      }
      dat[["group.unique"]] <- structure(
        gu_code,
        levels = gu_levels,
        class = "factor"
      )
      if (length(gu_code) > 1L) {
        ord_gu <- order(gu_code, method = "radix")
        dat <- dat[ord_gu, , drop = FALSE]
        gu_code <- gu_code[ord_gu]
      }

      if (plot_type == "violin") {
        group_counts <- tabulate(gu_code, nbins = length(gu_levels))
        remove_idx <- which(group_counts < 2L)
        if (length(remove_idx) > 0L) {
          remove_groups <- gu_levels[remove_idx]
          log_message(
            "Removed {.val {length(remove_groups)}} group{?s} with < 2 observations for violin plot: {.val {remove_groups}}",
            message_type = "warning"
          )
          keep_rows <- !(gu_code %in% remove_idx)
          dat <- dat[keep_rows, , drop = FALSE]
          dat[["group.unique"]] <- droplevels(dat[["group.unique"]])
        }
        if (nrow(dat) == 0) {
          return(NULL)
        }
      }

      values <- dat[, "value"][is.finite(x = dat[, "value"])]
      if (is.null(y.max)) {
        y_max_use <- max(values, na.rm = TRUE)
      } else if (is.character(y.max)) {
        q.max <- as.numeric(sub("(^q)(\\d+)", "\\2", y.max)) / 100
        y_max_use <- stats::quantile(values, q.max, na.rm = TRUE)
      } else {
        y_max_use <- y.max
      }
      if (is.null(y.min)) {
        y_min_use <- min(values, na.rm = TRUE)
      } else if (is.character(y.min)) {
        q.min <- as.numeric(sub("(^q)(\\d+)", "\\2", y.min)) / 100
        y_min_use <- stats::quantile(values, q.min, na.rm = TRUE)
      } else {
        y_min_use <- y.min
      }

      if (isTRUE(flip)) {
        dat[["group.by"]] <- factor(
          dat[["group.by"]],
          levels = rev(levels(dat[["group.by"]]))
        )
        aspect.ratio <- 1 / aspect.ratio
        if (length(aspect.ratio) == 0 || is.na(aspect.ratio)) {
          aspect.ratio <- NULL
        }
      }

      if (plot_type == "col") {
        if (isTRUE(flip)) {
          dat[["cell"]] <- rev(seq_len(nrow(dat)))
        } else {
          dat[["cell"]] <- seq_len(nrow(dat))
        }
        p <- ggplot(
          dat,
          aes(
            x = .data[["cell"]],
            y = .data[["value"]],
            fill = .data[["fill.by"]]
          )
        )
      } else {
        p <- ggplot(
          dat,
          aes(
            x = .data[["group.by"]],
            y = .data[["value"]],
            fill = .data[["fill.by"]]
          )
        )
      }

      if (isFALSE(individual)) {
        if (plot_type == "col") {
          x_index <- split(dat[["cell"]], dat[["group.by"]])
          bg_data <- as.data.frame(Matrix::t(sapply(x_index, range)))
          colnames(bg_data) <- c("xmin", "xmax")
          bg_data[["group.by"]] <- names(x_index)
          bg_data[["xmin"]] <- ifelse(
            bg_data[["xmin"]] == min(bg_data[["xmax"]]),
            -Inf,
            bg_data[["xmin"]] - 0.5
          )
          bg_data[["xmax"]] <- ifelse(
            bg_data[["xmax"]] == max(bg_data[["xmax"]]),
            Inf,
            bg_data[["xmax"]] + 0.5
          )
          bg_data[["ymin"]] <- -Inf
          bg_data[["ymax"]] <- Inf
          bg_data[["fill"]] <- bg_color[bg_map[[g]][as.character(bg_data[[
            "group.by"
          ]])]]
        } else {
          bg_data <- unique(dat[, "group.by", drop = FALSE])
          bg_data[["x"]] <- as.numeric(bg_data[["group.by"]])
          bg_data[["xmin"]] <- ifelse(
            bg_data[["x"]] == min(bg_data[["x"]]),
            -Inf,
            bg_data[["x"]] - 0.5
          )
          bg_data[["xmax"]] <- ifelse(
            bg_data[["x"]] == max(bg_data[["x"]]),
            Inf,
            bg_data[["x"]] + 0.5
          )
          bg_data[["ymin"]] <- -Inf
          bg_data[["ymax"]] <- Inf
          bg_data[["fill"]] <- bg_color[bg_map[[g]][as.character(bg_data[[
            "group.by"
          ]])]]
        }
        bg_layer <- geom_rect(
          data = bg_data,
          xmin = bg_data[["xmin"]],
          xmax = bg_data[["xmax"]],
          ymin = bg_data[["ymin"]],
          ymax = bg_data[["ymax"]],
          fill = bg_data[["fill"]],
          alpha = bg_alpha,
          inherit.aes = FALSE
        )
        p <- p + bg_layer
      }

      if (plot_type %in% c("bar", "col")) {
        p <- p + geom_hline(yintercept = 0, linetype = 2)
      }
      if (plot_type == "violin") {
        p <- p +
          geom_violin(
            scale = "width",
            trim = TRUE,
            alpha = alpha,
            position = position_dodge()
          )
      }
      if (plot_type == "box") {
        add_box <- FALSE
        p <- p +
          geom_boxplot(
            mapping = aes(group = .data[["group.unique"]]),
            position = position_dodge(width = 0.9),
            color = "black",
            width = box_width,
            outlier.shape = NA
          ) +
          stat_summary(
            fun = stats::median,
            geom = "point",
            mapping = aes(group = .data[["split.by"]]),
            position = position_dodge(width = 0.9),
            color = "black",
            fill = "white",
            size = 1.5,
            shape = 21,
          )
      }
      if (plot_type == "bar") {
        p <- p +
          stat_summary(
            fun = mean,
            geom = "col",
            mapping = aes(group = .data[["split.by"]]),
            position = position_dodge(width = 0.9),
            width = 0.8,
            color = "black"
          ) +
          stat_summary(
            fun.data = mean_sdl,
            fun.args = list(mult = 1),
            geom = "errorbar",
            mapping = aes(group = .data[["split.by"]]),
            position = position_dodge(width = 0.9),
            width = 0.2,
            color = "black"
          )
        y_min_use <- layer_scales(p)$y$range$range[1]
      }
      if (plot_type == "dot") {
        bins <- cut(
          dat$value,
          breaks = seq(min(dat$value), max(dat$value), length.out = 15),
          include.lowest = TRUE
        )
        bins_median <- sapply(
          strsplit(levels(bins), ","),
          function(x) {
            stats::median(
              as.numeric(gsub("\\(|\\)|\\[|\\]", "", x)),
              na.rm = TRUE
            )
          }
        )
        names(bins_median) <- levels(bins)
        dat[["bins"]] <- bins_median[bins]
        p <- p +
          geom_count(
            data = dat,
            aes(y = bins),
            shape = 21,
            alpha = alpha,
            position = position_dodge(width = 0.9)
          ) +
          scale_size_area(name = "Count", max_size = 6, n.breaks = 4) +
          guides(
            size = guide_legend(
              override.aes = list(fill = "grey30", shape = 21),
              order = 2
            )
          )
      }
      if (plot_type == "col") {
        p <- p + geom_col()
        if (flip) {
          p <- p +
            theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
        } else {
          p <- p +
            theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
        }
        if (isFALSE(individual) && isTRUE(nlevels(dat[["group.by"]]) > 1)) {
          x_index <- split(dat[["cell"]], dat[["group.by"]])
          border_data <- as.data.frame(sapply(x_index, min) - 0.5)
          colnames(border_data) <- "xintercept"
          border_data <- border_data[2:nrow(border_data), , drop = FALSE]
          border_layer <- geom_vline(
            xintercept = border_data[["xintercept"]],
            linetype = 2,
            alpha = 0.5
          )
          p <- p + border_layer
        }
      }

      comparisons_use <- comparisons
      ref_group_use <- ref_group

      if (
        isTRUE(auto_comparison) &&
          split.by == "All.groups" &&
          length(comparisons_use) == 0
      ) {
        auto_dat <- dat[
          is.finite(dat[["value"]]) & !is.na(dat[["group.by"]]),
          ,
          drop = FALSE
        ]
        auto_groups <- split(
          auto_dat[["value"]],
          auto_dat[["group.by"]],
          drop = TRUE
        )
        auto_group_order <- levels(dat[["group.by"]])
        auto_summary <- data.frame(
          group = names(auto_groups),
          n_cells = lengths(auto_groups),
          median_value = vapply(
            auto_groups,
            stats::median,
            numeric(1),
            na.rm = TRUE
          ),
          mean_value = vapply(auto_groups, mean, numeric(1), na.rm = TRUE),
          stringsAsFactors = FALSE
        )
        auto_summary <- auto_summary[
          auto_summary[["n_cells"]] >= 2,
          ,
          drop = FALSE
        ]
        auto_summary[["group_order"]] <- match(
          auto_summary[["group"]],
          auto_group_order
        )

        if (nrow(auto_summary) >= 2) {
          if (!is.null(ref_group_use)) {
            ref_group_use <- as.character(ref_group_use)[1]
            if (!ref_group_use %in% auto_summary[["group"]]) {
              log_message(
                "{.arg ref_group} is not a valid group with at least two finite values for {.arg auto_comparison}",
                message_type = "warning"
              )
              ref_group_use <- NULL
              comparisons_use <- NULL
            }
          } else {
            auto_summary <- auto_summary[
              order(
                -auto_summary[["median_value"]],
                -auto_summary[["mean_value"]],
                auto_summary[["group_order"]]
              ),
              ,
              drop = FALSE
            ]
            ref_group_use <- auto_summary[["group"]][1]
          }

          if (!is.null(ref_group_use)) {
            other_auto_groups <- setdiff(auto_summary[["group"]], ref_group_use)
            other_auto_groups <- auto_group_order[
              auto_group_order %in% other_auto_groups
            ]
            comparisons_use <- lapply(other_auto_groups, function(x) {
              c(ref_group_use, x)
            })
            if (length(comparisons_use) == 0) {
              comparisons_use <- NULL
            }
          }
        } else {
          comparisons_use <- NULL
        }
      }

      if (length(comparisons_use) > 0) {
        if (isTRUE(comparisons_use)) {
          row_sums <- Matrix::rowSums(
            table(dat[["group.by"]], dat[["split.by"]]) >= 2
          )
          group_use <- names(which(
            row_sums >= 2
          ))
          if (any(row_sums >= 3)) {
            log_message(
              "Detected more than 2 groups. Use {.val {multiple_method}} for comparison"
            )
            method <- multiple_method
          } else {
            method <- pairwise_method
          }
          p <- p +
            ggpubr::stat_compare_means(
              data = dat[dat[["group.by"]] %in% group_use, , drop = FALSE],
              mapping = aes(
                x = .data[["group.by"]],
                y = .data[["value"]],
                group = .data[["group.unique"]]
              ),
              label = sig_label,
              label.y = y_max_use,
              size = sig_labelsize,
              step.increase = 0.1,
              tip.length = 0.03,
              vjust = 1,
              method = method
            )

          y_max_use <- layer_scales(p)$y$range$range[2]
        } else {
          if (split.by != "All.groups") {
            valid_comparisons <- list()
            for (comp in comparisons_use) {
              if (
                length(comp) == 2 && all(comp %in% levels(dat[["split.by"]]))
              ) {
                valid_comparisons <- append(valid_comparisons, list(comp))
              }
            }
            if (length(valid_comparisons) > 0) {
              p <- p +
                ggpubr::stat_compare_means(
                  mapping = aes(
                    x = .data[["group.by"]],
                    y = .data[["value"]],
                    group = .data[["split.by"]]
                  ),
                  label = sig_label,
                  label.y = y_max_use,
                  size = sig_labelsize,
                  step.increase = 0.1,
                  tip.length = 0.03,
                  vjust = 0,
                  comparisons = valid_comparisons,
                  ref.group = ref_group_use,
                  method = pairwise_method
                )
            }
          } else {
            p <- p +
              ggpubr::stat_compare_means(
                mapping = aes(
                  x = .data[["group.by"]],
                  y = .data[["value"]],
                  group = .data[["group.unique"]]
                ),
                label = sig_label,
                label.y = y_max_use,
                size = sig_labelsize,
                step.increase = 0.1,
                tip.length = 0.03,
                vjust = 0,
                comparisons = comparisons_use,
                ref.group = ref_group_use,
                method = pairwise_method
              )
          }
          y_max_use <- layer_scales(p)$y$range$range[1] +
            (layer_scales(p)$y$range$range[2] -
              layer_scales(p)$y$range$range[1]) *
              1.15
        }
      }
      if (isTRUE(multiplegroup_comparisons)) {
        p <- p +
          ggpubr::stat_compare_means(
            aes(
              x = .data[["group.by"]],
              y = .data[["value"]],
              group = .data[["group.unique"]]
            ),
            method = multiple_method,
            label = sig_label,
            label.y = y_max_use,
            size = sig_labelsize,
            vjust = 1.2,
            hjust = 0
          )
        if (
          identical(sig_label, "p.format") &&
            exists(
              "create_p_label",
              envir = asNamespace("ggpubr"),
              inherits = FALSE
            )
        ) {
          label_env <- rlang::env(
            create_p_label = getFromNamespace("create_p_label", "ggpubr")
          )
          p$layers[[length(p$layers)]]$mapping$label <- rlang::new_quosure(
            quote(ggplot2::after_stat(create_p_label(p.format))),
            env = label_env
          )
        }
        y_max_use <- layer_scales(p)$y$range$range[1] +
          (layer_scales(p)$y$range$range[2] -
            layer_scales(p)$y$range$range[1]) *
            1.15
      }

      if (isTRUE(add_point)) {
        suppressWarnings(
          p <- p +
            geom_point(
              aes(
                x = .data[["group.by"]],
                y = .data[["value"]],
                linetype = rep(f, nrow(dat)),
                group = .data[["group.unique"]]
              ),
              inherit.aes = FALSE,
              color = pt.color,
              size = pt.size,
              alpha = pt.alpha,
              position = position_jitterdodge(
                jitter.width = jitter.width,
                jitter.height = jitter.height,
                dodge.width = 0.9,
                seed = 11
              ),
              show.legend = FALSE
            )
        )
        if (!is.null(cells.highlight)) {
          cell_df <- subset(p$data, rownames(p$data) %in% cells.highlight)
          if (nrow(cell_df) > 0) {
            p <- p +
              geom_point(
                data = cell_df,
                aes(
                  x = .data[["group.by"]],
                  y = .data[["value"]],
                  linetype = rep(f, nrow(cell_df)),
                  group = .data[["group.unique"]]
                ),
                inherit.aes = FALSE,
                color = cols.highlight,
                size = sizes.highlight,
                alpha = alpha.highlight,
                position = position_jitterdodge(
                  jitter.width = jitter.width,
                  jitter.height = jitter.height,
                  dodge.width = 0.9,
                  seed = 11
                ),
                show.legend = FALSE
              )
          }
        }
      }
      if (isTRUE(add_box)) {
        p <- p +
          geom_boxplot(
            aes(group = .data[["group.unique"]]),
            position = position_dodge(width = 0.9),
            color = box_color,
            fill = box_color,
            width = box_width,
            show.legend = FALSE,
            outlier.shape = NA
          ) +
          stat_summary(
            fun = stats::median,
            geom = "point",
            mapping = aes(group = .data[["split.by"]]),
            position = position_dodge(width = 0.9),
            color = "black",
            fill = "white",
            size = box_ptsize,
            shape = 21,
          )
      }
      if (isTRUE(add_trend)) {
        if (plot_type %in% c("violin", "box")) {
          if (nlevels(dat[["split.by"]]) > 1) {
            point_layer <- stat_summary(
              fun = stats::median,
              geom = "point",
              mapping = aes(
                group = .data[["split.by"]],
                color = .data[["group.by"]]
              ),
              position = position_dodge(width = 0.9),
              fill = "white",
              size = trend_ptsize,
              shape = 21
            )
            p_data <- p + point_layer
            p <- p +
              geom_line(
                data = layer_data(p_data, length(p_data$layers)),
                aes(x = x, y = y, group = colour),
                color = trend_color,
                linewidth = trend_linewidth,
                inherit.aes = FALSE
              ) +
              stat_summary(
                fun = stats::median,
                geom = "point",
                mapping = aes(group = .data[["split.by"]]),
                position = position_dodge(width = 0.9),
                color = "black",
                fill = "white",
                size = trend_ptsize,
                shape = 21
              )
          } else {
            p <- p +
              stat_summary(
                fun = stats::median,
                geom = "line",
                mapping = aes(group = .data[["split.by"]]),
                position = position_dodge(width = 0.9),
                color = trend_color,
                linewidth = trend_linewidth
              ) +
              stat_summary(
                fun = stats::median,
                geom = "point",
                mapping = aes(group = .data[["split.by"]]),
                position = position_dodge(width = 0.9),
                color = "black",
                fill = "white",
                size = trend_ptsize,
                shape = 21
              )
          }
        }
        if (plot_type %in% c("bar")) {
          if (nlevels(dat[["split.by"]]) > 1) {
            point_layer <- stat_summary(
              fun = mean,
              geom = "point",
              mapping = aes(
                group = .data[["split.by"]],
                color = .data[["group.by"]]
              ),
              position = position_dodge(width = 0.9),
              fill = "white",
              size = trend_ptsize,
              shape = 21
            )
            p_data <- p + point_layer
            p <- p +
              geom_line(
                data = layer_data(p_data, length(p_data$layers)),
                aes(x = x, y = y, group = colour),
                color = trend_color,
                linewidth = trend_linewidth,
                inherit.aes = FALSE
              ) +
              stat_summary(
                fun = mean,
                geom = "point",
                mapping = aes(group = .data[["split.by"]]),
                position = position_dodge(width = 0.9),
                color = "black",
                fill = "white",
                size = trend_ptsize,
                shape = 21
              )
          } else {
            p <- p +
              stat_summary(
                fun = mean,
                geom = "line",
                mapping = aes(group = .data[["split.by"]]),
                position = position_dodge(width = 0.9),
                color = trend_color,
                linewidth = trend_linewidth,
              ) +
              stat_summary(
                fun = mean,
                geom = "point",
                mapping = aes(group = .data[["split.by"]]),
                position = position_dodge(width = 0.9),
                color = "black",
                fill = "white",
                size = trend_ptsize,
                shape = 21
              )
          }
        }
      }
      if (add_stat != "none") {
        p <- p +
          stat_summary(
            fun = add_stat,
            geom = "point",
            mapping = aes(group = .data[["split.by"]], shape = stat_shape),
            position = position_dodge(width = 0.9),
            color = stat_color,
            fill = stat_color,
            size = stat_size,
            stroke = stat_stroke,
          ) +
          scale_shape_identity()
      }
      if (!is.null(add_line)) {
        p <- p +
          geom_hline(
            yintercept = add_line,
            color = line_color,
            linetype = line_type,
            linewidth = line_size
          )
      }

      if (nrow(dat) == 0) {
        p <- p + facet_null()
      } else {
        if (isTRUE(stack) && isFALSE(flip)) {
          p <- p +
            facet_grid(features ~ .) +
            theme(strip.text.y = element_text(angle = 0))
        } else {
          p <- p + facet_grid(. ~ features)
        }
      }
      p <- p + labs(title = title, subtitle = subtitle, x = xlab, y = ylab)
      if (nrow(dat) != 0) {
        p <- p + scale_x_discrete(drop = !keep_empty)
      }

      if (isTRUE(flip)) {
        if (isTRUE(stack)) {
          p <- p +
            apply_plot_theme(theme_use, theme_args) +
            theme(
              aspect.ratio = aspect.ratio,
              axis.text.x = element_text(angle = 90, hjust = 1),
              strip.text.x = element_text(angle = 90),
              panel.grid.major = element_blank(),
              panel.grid.major.x = grid_major_element,
              legend.position = legend.position,
              legend.direction = legend.direction
            ) +
            coord_flip(ylim = c(y_min_use, y_max_use))
        } else {
          p <- p +
            apply_plot_theme(theme_use, theme_args) +
            theme(
              aspect.ratio = aspect.ratio,
              axis.text.x = element_text(
                angle = x_text_angle,
                hjust = 1,
                vjust = 1
              ),
              strip.text.y = element_text(angle = 0),
              panel.grid.major = element_blank(),
              panel.grid.major.x = grid_major_element,
              legend.position = legend.position,
              legend.direction = legend.direction
            ) +
            coord_flip(ylim = c(y_min_use, y_max_use))
        }
      } else {
        p <- p +
          apply_plot_theme(theme_use, theme_args) +
          theme(
            aspect.ratio = aspect.ratio,
            axis.text.x = element_text(
              angle = x_text_angle,
              hjust = 1,
              vjust = 1
            ),
            strip.text.y = element_text(angle = 0),
            panel.grid.major = element_blank(),
            panel.grid.major.y = grid_major_element,
            legend.position = legend.position,
            legend.direction = legend.direction
          ) +
          coord_cartesian(ylim = c(y_min_use, y_max_use))
      }

      if (isTRUE(stack)) {
        p <- p +
          scale_y_continuous(
            trans = y.trans,
            breaks = c(y_min_use, y_max_use),
            labels = c(round(y_min_use, 1), round(y_max_use, 1))
          )
      } else {
        p <- p + scale_y_continuous(trans = y.trans, n.breaks = y.nbreaks)
      }

      legend_title_use <- if (is.null(legend.title)) {
        paste0(keynm, ":")
      } else {
        legend.title
      }
      if (fill.by != "expression") {
        if (isTRUE(stack)) {
          p <- p +
            scale_fill_manual(
              name = legend_title_use,
              values = colors,
              breaks = levels_order,
              limits = levels_order,
              drop = FALSE
            )
        } else {
          p <- p +
            scale_fill_manual(
              name = legend_title_use,
              values = colors,
              breaks = levels_order,
              drop = FALSE
            )
        }
        p <- p +
          guides(
            fill = guide_legend(
              title.hjust = 0,
              order = 1,
              override.aes = list(size = 4, color = "black", alpha = 1)
            )
          )
      } else {
        p <- p +
          scale_fill_gradientn(
            name = legend_title_use,
            colours = colors,
            limits = colors_limits
          ) +
          guides(
            fill = guide_colorbar(
              frame.colour = "black",
              ticks.colour = "black",
              title.hjust = 0,
              order = 1
            )
          )
      }
    }
  )

  return(plist)
}
