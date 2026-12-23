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
    corner_mm = corner_mm,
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
  for (x in list(db_gap, band_gap)) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
      log_message(
        "db_gap and band_gap must be finite non-negative numbers",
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
  if (length(palcolor) != 2L || anyNA(palcolor)) {
    log_message("palcolor must provide two colors", message_type = "error")
  }
  if (is.null(names(palcolor))) {
    names(palcolor) <- group_use
  }
  if (!all(group_use %in% names(palcolor))) {
    log_message("palcolor names must match group_use", message_type = "error")
  }
  required <- c("ID", "Description", "Database", "Groups", "p.adjust", "geneID")
  if (
    !is.data.frame(tab) ||
      !all(required %in% names(tab)) ||
      !is.numeric(tab$p.adjust)
  ) {
    log_message(
      "Enrichment table requires ID, Description, Database, Groups, numeric p.adjust and geneID",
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
  d <- do.call(
    rbind,
    lapply(db, function(database) {
      do.call(
        rbind,
        lapply(group_use, function(group) {
          z <- tab[
            tab$Database == database & tab$Groups == group,
            ,
            drop = FALSE
          ]
          z <- utils::head(z[order(z$p.adjust, z$ID), , drop = FALSE], topTerm)
          z$.rank <- seq_len(nrow(z))
          z
        })
      )
    })
  )
  rownames(d) <- NULL
  present <- db[db %in% d$Database]
  n_rows <- vapply(
    present,
    function(database) {
      max(table(factor(d$Groups[d$Database == database], levels = group_use)))
    },
    numeric(1)
  )
  total_height <- sum(n_rows) * row_step + (length(present) - 1) * db_gap
  offset <- 0
  d$.y <- NA_real_
  bands <- list()
  for (i in seq_along(present)) {
    keep <- d$Database == present[i]
    d$.y[keep] <- total_height - offset - (d$.rank[keep] - 1) * row_step
    yy <- d$.y[keep]
    bands[[i]] <- data.frame(
      label = sub("^GO_", "", present[i]),
      ymin = min(yy) - 0.42,
      ymax = max(yy) + 0.38,
      ymid = mean(range(yy))
    )
    offset <- offset + n_rows[i] * row_step + db_gap
  }
  bands <- do.call(rbind, bands)
  d$.score <- -log10(pmax(d$p.adjust, .Machine$double.xmin))
  d$.side <- ifelse(d$Groups == group_use[1], -1, 1)
  d$.xmin <- ifelse(d$.side == -1, -d$.score, 0)
  d$.xmax <- ifelse(d$.side == -1, 0, d$.score)
  xmax <- max(1, d$.score)
  d$.text_x <- d$.side * 0.018 * xmax
  d$.hjust <- ifelse(d$.side == -1, 1, 0)
  d$.term <- gsub("[\r\n]+", " ", as.character(d$Description))
  missing_term <- is.na(d$.term) | !nzchar(trimws(d$.term))
  d$.term[missing_term] <- as.character(d$ID[missing_term])
  d$.term[is.na(d$.term) | !nzchar(trimws(d$.term))] <- "(unnamed term)"
  char_unit <- max(0.12, 0.013 * xmax * (term_size / 3))
  left_chars <- max(nchar(d$.term[d$.side == -1]), 0L)
  right_chars <- max(nchar(d$.term[d$.side == 1]), 0L)
  left_span <- max(d$.score[d$.side == -1], char_unit * left_chars)
  right_span <- max(d$.score[d$.side == 1], char_unit * right_chars)
  if (symmetric_axis) {
    left_span <- right_span <- max(left_span, right_span)
  }
  band_right <- -left_span - band_gap
  band_left <- band_right - 0.045 * xmax
  d$.genes <- gsub("/", ", ", as.character(d$geneID), fixed = TRUE)
  d$.genes[is.na(d$.genes)] <- ""
  if (is.finite(gene_width)) {
    long <- nchar(d$.genes) > gene_width
    d$.genes[long] <- paste0(substr(d$.genes[long], 1, gene_width - 3), "...")
  }
  text_colors <- thisplot::contrast_text(
    unname(palcolor[as.character(d$Groups)]),
    alpha = scales::rescale(d$.score, to = alpha_range, from = range(d$.score))
  )
  check_r("shadowtext", verbose = FALSE)
  p <- ggplot2::ggplot(d) +
    thisplot::geom_round_rect(
      data = bands,
      mapping = ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax),
      inherit.aes = FALSE,
      xmin = band_left,
      xmax = band_right,
      fill = "#EEF1F5",
      colour = NA,
      radius = corner_mm
    ) +
    ggplot2::geom_text(
      data = bands,
      ggplot2::aes(y = .data$ymid, label = label),
      x = (band_left + band_right) / 2,
      angle = 90,
      fontface = "bold",
      colour = "#485466",
      size = 3.4
    ) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.4, colour = "#6E7781") +
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = .data$.xmin,
        xmax = .data$.xmax,
        ymin = .data$.y + 0.10 - bar_height / 2,
        ymax = .data$.y + 0.10 + bar_height / 2,
        fill = Groups,
        alpha = .data$.score
      ),
      colour = NA
    ) +
    shadowtext::geom_shadowtext(
      ggplot2::aes(
        x = .data$.text_x,
        y = .data$.y + 0.10,
        label = .data$.term,
        hjust = .data$.hjust
      ),
      size = term_size,
      colour = text_colors,
      alpha = 1,
      bg.colour = ifelse(text_colors == "white", "black", "white"),
      bg.r = 0.04,
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(
        x = .data$.text_x,
        y = .data$.y + 0.10 - bar_height / 2 - 0.15,
        label = .data$.genes,
        hjust = .data$.hjust,
        colour = Groups,
        alpha = .data$.score
      ),
      size = gene_size,
      fontface = "italic",
      show.legend = FALSE
    ) +
    ggplot2::annotate(
      "text",
      x = -0.5 * left_span,
      y = max(d$.y) + 0.9,
      label = group_use[1],
      colour = palcolor[group_use[1]],
      fontface = "bold",
      size = 4.7
    ) +
    ggplot2::annotate(
      "text",
      x = 0.5 * right_span,
      y = max(d$.y) + 0.9,
      label = group_use[2],
      colour = palcolor[group_use[2]],
      fontface = "bold",
      size = 4.7
    ) +
    ggplot2::scale_fill_manual(values = palcolor, guide = "none") +
    ggplot2::scale_colour_manual(values = palcolor, guide = "none") +
    ggplot2::scale_alpha_continuous(
      name = "-log10(adjusted P)",
      range = alpha_range,
      limits = range(d$.score),
      n.breaks = 3,
      guide = ggplot2::guide_legend(
        override.aes = list(fill = "grey30", colour = "grey30")
      )
    ) +
    ggplot2::scale_x_continuous(
      limits = c(band_left - 0.15, right_span * 1.06),
      breaks = pretty(c(-left_span, right_span), n = 7),
      labels = function(x) abs(x),
      expand = ggplot2::expansion(mult = 0)
    ) +
    ggplot2::scale_y_continuous(
      breaks = NULL,
      expand = ggplot2::expansion(add = c(0.35, 0.15))
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      title = title,
      x = "-log10(adjusted P)",
      y = NULL
    ) +
    ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_line(linewidth = 0.35),
      plot.title = ggplot2::element_text(size = 16),
      legend.position = legend.position,
      legend.direction = legend.direction,
      plot.margin = ggplot2::margin(10, 20, 8, 20)
    )
  p
}
