enrichment_mirror_plot <- function(
  tab,
  group_use,
  db,
  topTerm,
  padjustCutoff,
  palcolor,
  row_step,
  db_gap,
  bar_height,
  term_size,
  gene_size,
  gene_width,
  gene_nlabel,
  show_genes,
  show_count,
  border,
  theme_use,
  theme_args,
  character_width,
  palette,
  alpha_range,
  corner_mm,
  title,
  symmetric_axis,
  band_gap,
  base_size,
  legend.position,
  legend.direction
) {
  legend.position <- match.arg(
    legend.position,
    c("bottom", "right", "top", "left", "none")
  )
  if (is.null(legend.direction)) {
    legend.direction <- if (legend.position %in% c("bottom", "top")) {
      "horizontal"
    } else {
      "vertical"
    }
  } else {
    legend.direction <- match.arg(legend.direction, c("horizontal", "vertical"))
  }
  if (length(group_use) != 2L || anyNA(group_use) || anyDuplicated(group_use)) {
    log_message(
      "group_use must specify exactly two distinct groups, left then right",
      message_type = "error"
    )
  }
  group_use <- as.character(group_use)
  values <- list(
    topTerm = topTerm,
    row_step = row_step,
    bar_height = bar_height,
    term_size = term_size,
    gene_size = gene_size,
    character_width = character_width,
    base_size = base_size
  )
  if (
    any(
      !vapply(
        values,
        function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0,
        logical(1)
      )
    ) ||
      topTerm != floor(topTerm)
  ) {
    log_message(
      "topTerm must be a positive integer and size/spacing parameters must be positive finite numbers",
      message_type = "error"
    )
  }
  for (x in list(db_gap, band_gap, corner_mm)) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
      log_message(
        "db_gap, band_gap and corner_mm must be finite non-negative numbers",
        message_type = "error"
      )
    }
  }
  if (
    !is.logical(symmetric_axis) ||
      length(symmetric_axis) != 1L ||
      is.na(symmetric_axis) ||
      !is.numeric(alpha_range) ||
      length(alpha_range) != 2L ||
      anyNA(alpha_range) ||
      any(alpha_range < 0 | alpha_range > 1) ||
      alpha_range[1] > alpha_range[2]
  ) {
    log_message(
      "symmetric_axis must be logical and alpha_range must be increasing within [0, 1]",
      message_type = "error"
    )
  }
  if (
    !is.numeric(gene_width) ||
      length(gene_width) != 1L ||
      is.na(gene_width) ||
      gene_width < 4 ||
      !is.numeric(padjustCutoff) ||
      length(padjustCutoff) != 1L ||
      !is.finite(padjustCutoff) ||
      padjustCutoff <= 0 ||
      padjustCutoff > 1
  ) {
    log_message(
      "gene_width must be at least 4 or Inf; padjustCutoff must be in (0, 1]",
      message_type = "error"
    )
  }
  if (is.null(palcolor)) {
    palcolor <- unname(thisplot::palette_colors(
      n = 2,
      type = "discrete",
      palette = palette
    ))
  }
  if (length(palcolor) != 2L || anyNA(palcolor)) {
    log_message("palcolor must provide two colors", message_type = "error")
  }
  if (is.null(names(palcolor))) {
    names(palcolor) <- group_use
  }
  if (!all(group_use %in% names(palcolor))) {
    log_message("palcolor names must match group_use", message_type = "error")
  }
  required <- c(
    "ID",
    "Description",
    "Database",
    "Groups",
    "p.adjust",
    if (show_genes) "geneID"
  )
  if (
    !is.data.frame(tab) ||
      !all(required %in% names(tab)) ||
      !is.numeric(tab$p.adjust)
  ) {
    log_message(
      "Enrichment table requires ID, Description, Database, Groups, numeric p.adjust and, when showing genes, geneID",
      message_type = "error"
    )
  }
  db <- resolve_enrichment_plot_db(db, tab)
  tab <- tab[tab$Groups %in% group_use & tab$Database %in% db, , drop = FALSE]
  if (
    any(
      !is.na(tab$p.adjust) &
        (!is.finite(tab$p.adjust) | tab$p.adjust < 0 | tab$p.adjust > 1)
    )
  ) {
    log_message(
      "Adjusted P values must be between zero and one",
      message_type = "error"
    )
  }
  if (anyNA(tab$p.adjust)) {
    log_message(
      "Omitting terms with missing adjusted P values",
      message_type = "warning"
    )
  }
  tab <- tab[
    !is.na(tab$p.adjust) & tab$p.adjust < padjustCutoff,
    ,
    drop = FALSE
  ]
  if (!all(group_use %in% tab$Groups)) {
    log_message(
      "Both selected groups must have significant terms",
      message_type = "error"
    )
  }
  d <- enrichment_top_terms(tab, topTerm, "p.adjust")
  d <- d[
    order(
      match(d$Database, db),
      match(d$Groups, rev(group_use)),
      d$p.adjust,
      d$ID
    ),
    ,
    drop = FALSE
  ]
  rownames(d) <- NULL
  d <- enrichment_term_labels(
    d,
    character_width,
    gene_width,
    show_genes,
    gene_nlabel
  )
  d$.rank <- stats::ave(seq_len(nrow(d)), d$Database, d$Groups, FUN = seq_along)
  d$.score <- enrichment_metric_weight(d$p.adjust)
  d$.side <- ifelse(d$Groups == group_use[1], -1, 1)
  d$.xmin <- pmin(0, d$.side * d$.score)
  d$.xmax <- pmax(0, d$.side * d$.score)
  d$.hjust <- as.numeric(d$.side > 0)
  d$.count <- ""
  if (show_count && "Count" %in% names(d)) {
    if (
      !is.numeric(d$Count) ||
        any(!is.na(d$Count) & (!is.finite(d$Count) | d$Count < 0))
    ) {
      stop("Count must be finite and non-negative.")
    }
    i <- !is.na(d$Count)
    if (any(i)) d$.count[i] <- paste0("n=", d$Count[i])
  }
  present <- unique(as.character(d$Database))
  db_index <- match(d$Database, present)
  step <- max(row_step, bar_height * 1.2)
  heights <- step * (d$.lines + as.integer(show_genes))
  if (show_genes) {
    bar_height <- bar_height * 1.8
  }
  d$.y <- rev(cumsum(rev(heights))) -
    heights / 2 +
    (length(present) - db_index) * db_gap
  top <- sum(heights) + (length(present) - 1) * db_gap
  xmax <- max(1, d$.score)
  label_width <- vapply(
    strsplit(d$.term, "\n"),
    function(x) max(c(0, nchar(x))),
    numeric(1)
  )
  span <- function(side) {
    bars <- d$.side == side
    max(
      xmax * .15,
      d$.score[bars] + xmax * .029 * nchar(d$.count[bars]),
      label_width[!bars] * .026 * xmax * term_size / 3,
      nchar(d$.genes[!bars]) * .023 * xmax * gene_size / 3
    )
  }
  left <- span(-1)
  right <- span(1)
  if (symmetric_axis) {
    left <- right <- max(left, right)
  }
  offset <- .017 * xmax
  d$.text_x <- -d$.side * offset
  d$.value_x <- d$.side * (d$.score + offset)
  d$.opacity <- scales::rescale(
    d$.score,
    to = alpha_range,
    from = range(d$.score)
  )
  bounds <- c(-left, right) * 1.045
  term_lh <- 0.88
  if (show_genes) {
    has_genes <- nzchar(d$.genes)
    label_df <- d
    label_df$.y_split <- ifelse(
      has_genes,
      d$.y - step * (d$.lines - 1) / 2,
      d$.y
    )
    label_df$.term_vjust <- ifelse(has_genes, 0, 0.5)
    label_df$.term_offset <- ifelse(has_genes, 0.9, 0)
    label_df$.gene_offset <- ifelse(has_genes, -0.9, 0)
  }
  p <- ggplot2::ggplot(d) +
    thisplot::geom_round_rect(
      aes(
        xmin = .data$.xmin,
        xmax = .data$.xmax,
        ymin = .data$.y - bar_height / 2,
        ymax = .data$.y + bar_height / 2,
        fill = .data$Groups,
        alpha = .data$.opacity
      ),
      radius = corner_mm,
      colour = if (border) "black" else NA
    ) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .4, colour = "grey20") +
    (if (show_genes) {
      ggplot2::layer(
        geom = GeomEnrichmentAxisText,
        stat = "identity",
        position = "identity",
        data = label_df,
        mapping = aes(
          x = .data$.text_x,
          y = .data$.y_split,
          label = .data$.term,
          hjust = .data$.hjust,
          vjust = .data$.term_vjust,
          offset_y_pt = .data$.term_offset
        ),
        inherit.aes = FALSE,
        show.legend = FALSE,
        params = list(
          size = term_size,
          lineheight = term_lh,
          offset_x_pt = 0,
          na.rm = FALSE
        )
      )
    } else {
      ggplot2::geom_text(
        aes(
          x = .data$.text_x,
          y = .data$.y,
          label = .data$.term,
          hjust = .data$.hjust
        ),
        size = term_size,
        lineheight = term_lh
      )
    })
  if (any(nzchar(d$.count))) {
    p <- p +
      ggplot2::geom_text(
        aes(
          x = .data$.value_x,
          y = .data$.y,
          label = .data$.count,
          hjust = 1 - .data$.hjust,
          colour = .data$Groups
        ),
        size = term_size * .94,
        fontface = "bold"
      )
  }
  if (show_genes) {
    p <- p +
      ggplot2::layer(
        geom = GeomEnrichmentAxisText,
        stat = "identity",
        position = "identity",
        data = label_df,
        mapping = aes(
          x = .data$.text_x,
          y = .data$.y_split,
          label = .data$.genes,
          hjust = .data$.hjust,
          offset_y_pt = .data$.gene_offset
        ),
        inherit.aes = FALSE,
        show.legend = FALSE,
        params = list(
          vjust = 1,
          size = gene_size,
          fontface = "italic",
          colour = "grey35",
          offset_x_pt = 0,
          na.rm = FALSE
        )
      )
  }
  if (length(present) > 1) {
    bands <- do.call(
      rbind,
      lapply(seq_along(present), function(i) {
        rows <- which(db_index == i)
        data.frame(
          label = sub("^GO_", "", present[i]),
          bottom = min(d$.y[rows] - heights[rows] / 2),
          top = max(d$.y[rows] + heights[rows] / 2)
        )
      })
    )
    edge <- bounds[1] - band_gap
    bounds[1] <- edge - .085 * xmax
    if (symmetric_axis) {
      bounds[2] <- -bounds[1]
    }
    p <- p +
      ggplot2::geom_rect(
        data = bands,
        aes(ymin = .data$bottom, ymax = .data$top),
        xmin = bounds[1],
        xmax = edge,
        fill = "grey94",
        colour = NA
      ) +
      ggplot2::geom_text(
        data = bands,
        aes(y = (.data$bottom + .data$top) / 2, label = .data$label),
        x = (bounds[1] + edge) / 2,
        angle = 90,
        size = term_size * .88
      )
  }
  if (is.null(theme_args$base_size)) {
    theme_args$base_size <- base_size
  }
  p +
    ggplot2::annotate(
      "text",
      x = c(-left, right),
      y = top + .53 * step,
      label = group_use,
      hjust = c(0, 1),
      colour = unname(palcolor[group_use]),
      size = term_size * 1.11,
      fontface = "bold"
    ) +
    ggplot2::scale_fill_manual(values = palcolor, guide = "none") +
    ggplot2::scale_colour_manual(values = palcolor, guide = "none") +
    ggplot2::scale_alpha_identity() +
    ggplot2::scale_x_continuous(
      limits = bounds,
      breaks = pretty(c(-left, right), n = 6),
      labels = abs,
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(-.25 * step, top + 1.32 * step),
      breaks = NULL,
      expand = c(0, 0)
    ) +
    ggplot2::labs(title = title, x = "-log10(adjusted P)", y = NULL) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      panel.grid.major.x = plot_grid_line(),
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = legend.position,
      legend.direction = legend.direction
    )
}
