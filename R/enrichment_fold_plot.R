enrichment_fold_plot <- function(
  d,
  type,
  db,
  groups,
  ids,
  n,
  cutoff,
  raw_cutoff,
  palette,
  colors,
  theme_use,
  theme_args,
  position,
  combine,
  seed
) {
  if (!is.data.frame(d)) {
    stop("Supply an enrichment or motif results table.")
  }
  motif <- "motif" %in% names(d)
  if (motif) {
    d$ID <- d$motif
    d$Description <- d[["motif.name"]] %||% d$ID
    d$Groups <- d[["Group"]] %||% d[["Groups"]] %||% rep("Motifs", nrow(d))
    d$FoldEnrichment <- d[["fold.enrichment"]]
    d$Count <- d[["observed"]]
  } else {
    db <- resolve_enrichment_plot_db(db, d)
    if (length(db) != 1L) {
      stop("Select one database for fold enrichment plots.")
    }
    d <- d[d$Database %in% db, , drop = FALSE]
  }
  required <- c(
    "ID",
    "Description",
    "Groups",
    "FoldEnrichment",
    "p.adjust",
    if (type == "scatter") "Count",
    if (!is.null(raw_cutoff)) "pvalue"
  )
  if (!all(required %in% names(d))) {
    stop(
      "Missing enrichment columns: ",
      paste(setdiff(required, names(d)), collapse = ", ")
    )
  }
  groups <- as.character(groups %||% unique(d$Groups))
  if (
    !length(groups) ||
      anyNA(groups) ||
      anyDuplicated(groups) ||
      !all(groups %in% d$Groups)
  ) {
    stop("Select distinct available groups in group_use.")
  }
  d <- d[d$Groups %in% groups, , drop = FALSE]
  d$Groups <- factor(d$Groups, levels = groups)
  d$ID <- as.character(d$ID)
  if (anyNA(d$ID) || anyDuplicated(d[c("Groups", "ID")])) {
    stop("Each group must have unique non-missing term IDs.")
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("topTerm must be a positive integer or Inf.")
  }
  for (x in list(cutoff, raw_cutoff)) {
    if (
      !is.null(x) &&
        (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 || x > 1)
    ) {
      stop("P-value cutoffs must be between 0 and 1.")
    }
  }
  for (k in c("p.adjust", if (!is.null(raw_cutoff)) "pvalue")) {
    if (!is.numeric(d[[k]]) || any(d[[k]] < 0 | d[[k]] > 1, na.rm = TRUE)) {
      stop("Invalid probabilities in ", k)
    }
  }
  if (!is.numeric(d$FoldEnrichment)) {
    stop("Fold enrichment must be numeric.")
  }
  d <- d[
    is.finite(d$FoldEnrichment) & d$FoldEnrichment > 0 & is.finite(d$p.adjust),
    ,
    drop = FALSE
  ]
  d$pass <- d$p.adjust < (cutoff %||% Inf)
  if (!is.null(raw_cutoff)) {
    d$pass <- d$pass & is.finite(d$pvalue) & d$pvalue < raw_cutoff
  }
  if (type == "scatter") {
    d <- d[d$pass & d$FoldEnrichment > 1, , drop = FALSE]
    if (!is.numeric(d$Count) || any(!is.finite(d$Count) | d$Count < 0)) {
      stop("Count must be finite and non-negative.")
    }
  }
  if (!nrow(d)) {
    stop("No valid enrichment results remain.")
  }
  d <- d[order(d$Groups, d$p.adjust, d$ID), , drop = FALSE]
  d$Description <- as.character(d$Description)
  missing_label <- is.na(d$Description) | !nzchar(d$Description)
  d$Description[missing_label] <- d$ID[missing_label]
  d$.row <- seq_len(nrow(d))
  if (is.null(ids)) {
    hits <- d[d$pass & d$FoldEnrichment > 1, , drop = FALSE]
    if (!nrow(hits)) {
      stop("No significant enriched terms remain.")
    }
    selected <- do.call(
      rbind,
      lapply(split(hits, hits$Groups, drop = TRUE), function(x) {
        utils::head(x, min(n, nrow(x)))
      })
    )
    ids <- unique(selected$ID)
  } else {
    ids <- unique(as.character(ids))
    if (!length(ids) || !all(ids %in% d$ID)) {
      stop("No valid results for one or more id_use terms.")
    }
    selected <- d[d$ID %in% ids, , drop = FALSE]
  }
  if (is.null(names(colors))) {
    colors <- thisplot::palette_colors(
      factor(groups, levels = groups),
      type = "discrete",
      palette = palette,
      palcolor = colors
    )
  }
  if (!all(groups %in% names(colors))) {
    stop("Named palcolor must cover all selected groups.")
  }
  if (type == "scatter") {
    d$.label <- ifelse(d$.row %in% selected$.row, d$Description, "")
    p <- ggplot2::ggplot(
      d,
      aes(
        .data$FoldEnrichment,
        -log10(pmax(.data$p.adjust, .Machine$double.xmin)),
        colour = .data$Groups
      )
    ) +
      ggplot2::geom_point(aes(size = .data$Count), alpha = .52) +
      ggplot2::geom_point(
        data = selected,
        shape = 21,
        fill = "white",
        size = 2.6,
        stroke = .85,
        show.legend = FALSE
      ) +
      ggrepel::geom_text_repel(
        aes(label = .data$.label),
        nudge_y = .09 * max(-log10(pmax(d$p.adjust, .Machine$double.xmin))),
        bg.colour = "white",
        bg.r = .1,
        colour = "black",
        size = 3,
        seed = seed,
        box.padding = .45,
        point.padding = .18,
        min.segment.length = 0,
        segment.colour = "grey50",
        max.overlaps = Inf,
        show.legend = FALSE
      ) +
      ggplot2::scale_size_area(
        name = if (motif) "Observed peaks" else "Count",
        max_size = 4
      ) +
      ggplot2::labs(x = "Fold enrichment", y = "\u2212log10 FDR") +
      ggplot2::guides(
        colour = ggplot2::guide_legend(
          order = 1,
          override.aes = list(size = 3, alpha = 1)
        ),
        size = ggplot2::guide_legend(order = 2, override.aes = list(alpha = .9))
      )
  } else {
    d <- d[d$ID %in% ids, , drop = FALSE]
    labels <- d$Description[match(ids, d$ID)]
    dup <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
    labels[dup] <- paste0(labels[dup], " (", ids[dup], ")")
    d$term <- factor(d$ID, levels = rev(ids), labels = rev(labels))
    d$effect <- log2(d$FoldEnrichment)
    d$status <- ifelse(d$pass, "Significant", "Other")
    p <- ggplot2::ggplot(
      d,
      aes(.data$effect, .data$term, colour = .data$Groups)
    ) +
      ggplot2::geom_hline(
        yintercept = seq(.5, length(ids) + .5, 2),
        linewidth = .27,
        colour = "grey86"
      ) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey68", linewidth = .3) +
      ggplot2::geom_segment(
        aes(
          x = 0,
          xend = .data$effect,
          yend = .data$term,
          alpha = .data$status
        ),
        linewidth = .65
      ) +
      ggplot2::geom_point(aes(alpha = .data$status), size = 2.4) +
      ggplot2::facet_grid(cols = ggplot2::vars(.data$Groups), drop = FALSE) +
      ggplot2::scale_alpha_manual(
        values = c(Significant = 1, Other = .24),
        name = NULL,
        guide = ggplot2::guide_legend(override.aes = list(colour = "grey25"))
      ) +
      ggplot2::labs(x = "log2 fold enrichment", y = NULL) +
      ggplot2::guides(colour = "none")
  }
  p <- p +
    ggplot2::scale_colour_manual(values = colors, name = NULL) +
    apply_plot_theme(theme_use, theme_args) +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      legend.position = position,
      legend.box = "vertical",
      legend.spacing.y = grid::unit(0, "mm")
    )
  if (type == "scatter") {
    p <- p +
      ggplot2::theme(
        panel.grid.major.y = plot_grid_line(),
        axis.line.x = ggplot2::element_line(colour = "grey55", linewidth = .28)
      )
  }
  if (combine) p else stats::setNames(list(p), type)
}
