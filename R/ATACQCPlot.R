#' @title Plot ATAC quality control and depth diagnostics
#' @md
#' @description Combine fragment lengths, TSS profiles, depth correlations,
#' peak detection and per-cell QC distributions. No cells are filtered.
#' @param object A Seurat object containing a ChromatinAssay.
#' @param assay Chromatin assay. Defaults to the active assay.
#' @param plot_type One or more panel names, in display order. The default
#' requests all eight panels. Use `"tss"` for a positional profile and
#' `"tss_score"` for the distribution of per-cell TSS enrichment.
#' @param group.by Optional metadata column for fragment, TSS, peak detection
#' and distribution panels. Depth correlations use all selected cells.
#' @param cells Unique assay cell names. Defaults to all assay cells.
#' @param region Optional region for [Signac::FragmentHistogram()]. With
#' `NULL`, scan attached indexed files in blocks and count fragment records
#' shorter than 800 bp in 5 bp bins, ignoring duplicate read support.
#' @param log.scale Use a logarithmic count axis for the fragment histogram.
#' @param idents Optional groups to retain in the TSS profile only.
#' @param reduction,n Reduction name and number of leading components.
#' Set `n = NULL` to use all components.
#' @param depth.column Numeric depth metadata column. By default use peak
#' count totals from the counts layer, which can differ from fragment totals.
#' @param method Correlation method, one of `"pearson"`, `"spearman"` or `"kendall"`.
#' @param palette,palcolor Discrete palette and optional custom group colors.
#' @param ncol Maximum number of columns in the combined plot.
#' @param combine Combine panels with patchwork. If false, return a named list.
#' @param return.data Return panel data instead of plots. A single requested
#' panel returns its data frame directly.
#' @details Run [RunATACQC()] with `fast = FALSE` and matching TSS positions
#' for the positional profile. FRiP uses `frip` or `pct_reads_in_peaks` in
#' 0–1 units. Blacklist ratio is the fraction of counts in peaks overlapping
#' blacklist intervals. These two distributions are displayed as percentages.
#' Dashed lines in distributions mark medians. The depth plot retains undefined
#' correlations as missing values and does not exclude components.
#' @return A ggplot, patchwork, named list of plots, or panel data.
#' @export
#' @examples
#' data(pbmcmultiome_sub)
#' ATACQCPlot(pbmcmultiome_sub, assay = "peaks", plot_type = "peak")
ATACQCPlot <- function(
  object,
  assay = NULL,
  plot_type = c(
    "fragment",
    "tss",
    "depth",
    "peak",
    "frip",
    "tss_score",
    "nucleosome",
    "blacklist"
  ),
  group.by = NULL,
  cells = NULL,
  region = NULL,
  log.scale = FALSE,
  idents = NULL,
  reduction = "lsi",
  n = 30L,
  depth.column = NULL,
  method = "pearson",
  palette = "Chinese",
  palcolor = NULL,
  ncol = 4L,
  combine = TRUE,
  return.data = FALSE
) {
  labels <- c(
    fragment = "Fragment length",
    tss = "TSS profile",
    depth = "Depth correlation",
    peak = "Peak detection",
    frip = "FRiP",
    tss_score = "TSS enrichment",
    nucleosome = "Nucleosome signal",
    blacklist = "Blacklist ratio"
  )
  if (!atac_unique_ids(plot_type) || !all(plot_type %in% names(labels))) {
    stop(
      "Select unique plot_type values from: ",
      paste(names(labels), collapse = ", "),
      call. = FALSE
    )
  }
  if (
    !is.logical(combine) ||
      length(combine) != 1L ||
      is.na(combine) ||
      !is.logical(return.data) ||
      length(return.data) != 1L ||
      is.na(return.data)
  ) {
    stop("combine and return.data must be TRUE or FALSE.", call. = FALSE)
  }
  if (
    !is.numeric(ncol) ||
      length(ncol) != 1L ||
      !is.finite(ncol) ||
      ncol < 1 ||
      ncol != floor(ncol)
  ) {
    stop("ncol must be a positive integer.", call. = FALSE)
  }
  checked <- atac_plot_input(object, assay, cells, group.by)
  assay <- checked$assay
  cells <- checked$cells
  md <- object[[]][cells, , drop = FALSE]
  groups <- if (is.null(group.by)) {
    factor(rep("All", length(cells)))
  } else {
    droplevels(factor(md[[group.by]]))
  }
  colors <- palette_colors(
    levels(groups),
    palette = palette,
    palcolor = palcolor,
    type = "discrete"
  )
  columns <- c(
    frip = if ("frip" %in% names(md)) "frip" else "pct_reads_in_peaks",
    tss_score = "TSS.enrichment",
    nucleosome = "nucleosome_signal",
    blacklist = "blacklist_ratio"
  )
  missing_metrics <- setdiff(
    columns[intersect(plot_type, names(columns))],
    names(md)
  )
  if (length(missing_metrics)) {
    stop(
      "RunATACQC() or supply missing metadata: ",
      paste(missing_metrics, collapse = ", "),
      call. = FALSE
    )
  }
  plots <- lapply(plot_type, function(type) {
    if (type == "depth") {
      p <- atac_qc_depth(
        object,
        assay,
        reduction,
        n,
        depth.column,
        method,
        cells,
        return.data
      )
      if (return.data) return(p)
    } else if (type == "fragment") {
      if (
        !is.logical(log.scale) || length(log.scale) != 1L || is.na(log.scale)
      ) {
        stop("log.scale must be TRUE or FALSE.", call. = FALSE)
      }
      if (is.null(region)) {
        d <- atac_qc_lengths(object, assay, cells, groups)
        p <- ggplot2::ggplot(
          d,
          ggplot2::aes(x = .data$length, y = .data$count, fill = .data$group)
        ) +
          ggplot2::geom_col(width = 5)
      } else {
        d <- atac_qc_region(object, region, assay, group.by, cells)$data
        if (is.null(group.by)) {
          d$group <- groups[match(d$cell, cells)]
        }
        p <- ggplot2::ggplot(
          d,
          ggplot2::aes(x = .data$length, fill = .data$group)
        ) +
          ggplot2::geom_histogram(binwidth = 5, boundary = 0)
      }

      p <- p + ggplot2::labs(x = "Length (bp)", y = "Fragments")
    } else if (type == "tss") {
      d <- atac_qc_tss(object, assay, group.by, idents, cells)
      if (is.null(group.by)) {
        colors <- palette_colors(
          unique(as.character(d$group)),
          palette = palette,
          palcolor = palcolor,
          type = "discrete"
        )
      }
      p <- ggplot2::ggplot(
        d,
        ggplot2::aes(
          x = .data$position,
          y = .data$norm.value,
          colour = .data$group
        )
      ) +
        ggplot2::geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
        ggplot2::geom_line(
          linewidth = .32,
          alpha = if (length(unique(d$position)) >= 11L) .35 else 1
        ) +
        ggplot2::labs(x = "Distance from TSS (bp)", y = "Normalized insertions")
      if (length(unique(d$position)) >= 11L) {
        profile <- d[order(d$group, d$position), , drop = FALSE]
        profile$norm.value <- stats::ave(
          profile$norm.value,
          profile$group,
          FUN = function(v) as.numeric(stats::filter(v, rep(1 / 11, 11)))
        )
        p <- p +
          ggplot2::geom_line(data = profile, linewidth = .56, na.rm = TRUE)
      }
    } else if (type == "peak") {
      mat <- GetAssayData5(object, assay = assay, layer = "counts")[,
        cells,
        drop = FALSE
      ]
      d <- data.frame(
        cell = cells,
        counts = disk_col_sums(mat),
        peaks = disk_col_nnz(mat),
        group = groups
      )
      p <- ggplot2::ggplot(
        d,
        ggplot2::aes(x = .data$counts, y = .data$peaks, colour = .data$group)
      ) +
        ggplot2::geom_point(size = 1.3, alpha = .6) +
        ggplot2::labs(x = "Peak counts per cell", y = "Detected peaks")
      if (all(d$counts > 0)) {
        p <- p +
          ggplot2::scale_x_log10(labels = scales::label_comma()) +
          ggplot2::labs(x = "Peak counts per cell (log scale)")
      }
    } else {
      value <- md[[columns[[type]]]]
      percent <- type %in% c("frip", "blacklist")
      if (
        !is.numeric(value) ||
          !any(is.finite(value)) ||
          any(is.infinite(value)) ||
          any(value < 0, na.rm = TRUE) ||
          (percent && any(value > 1, na.rm = TRUE))
      ) {
        stop("Invalid QC values in ", columns[[type]], call. = FALSE)
      }
      if (percent) {
        value <- value * 100
      }
      d <- data.frame(cell = cells, value = value, group = groups)
      med <- stats::aggregate(value ~ group, d, stats::median)
      axis <- c(
        frip = "Fragments in peaks (%)",
        tss_score = "Per-cell score",
        nucleosome = "Mono / nucleosome-free fragments",
        blacklist = "Blacklisted peak counts (%, sqrt scale)"
      )
      p <- ggplot2::ggplot(
        d,
        ggplot2::aes(x = .data$value, fill = .data$group)
      ) +
        ggplot2::geom_histogram(
          bins = 36,
          colour = "white",
          linewidth = .15,
          na.rm = TRUE
        ) +
        ggplot2::geom_vline(
          data = med,
          ggplot2::aes(xintercept = .data$value),
          colour = "#ED5736",
          linetype = 2,
          linewidth = .5
        ) +
        ggplot2::labs(x = axis[[type]], y = "Cells")
      if (type == "blacklist") {
        p <- p +
          ggplot2::scale_x_sqrt(breaks = function(limits) {
            pretty(sqrt(pmax(limits, 0)), n = 5)^2
          })
      } else if (nlevels(groups) > 1L) {
        p <- p +
          ggplot2::scale_x_continuous(
            breaks = function(limits) {
              b <- scales::breaks_pretty(n = 3L)(limits)
              b <- b[is.finite(b) & b >= limits[[1L]] & b <= limits[[2L]]]
              if (length(b) > 3L) {
                b <- b[unique(round(seq(1, length(b), length.out = 3L)))]
              }
              b
            },
            labels = function(x) format(x, trim = TRUE, drop0trailing = TRUE)
          )
      }
      if (nlevels(groups) == 1L) {
        p <- p +
          ggplot2::annotate(
            "text",
            x = if (type == "frip") -Inf else Inf,
            y = Inf,
            hjust = if (type == "frip") -.08 else 1.05,
            vjust = 1.3,
            size = 3,
            label = paste0("Median  ", signif(med$value, 3), if (percent) "%")
          )
      }
    }
    if (return.data) {
      return(p$data)
    }
    if (type %in% c("fragment", names(columns))) {
      p <- p +
        ggplot2::scale_fill_manual(values = colors, guide = "none") +
        ggplot2::scale_y_continuous(
          labels = scales::label_comma(),
          expand = ggplot2::expansion(mult = c(0, .2)),
          transform = if (type == "fragment" && log.scale) {
            "log10"
          } else {
            "identity"
          }
        )
      if (nlevels(groups) > 1L) p <- p + ggplot2::facet_wrap(~group)
    } else if (type != "depth") {
      p <- p +
        ggplot2::scale_colour_manual(
          values = colors,
          name = group.by,
          guide = if (length(colors) > 1L) "legend" else "none"
        )
    }
    p +
      ggplot2::labs(title = labels[[type]]) +
      theme_scop(base_size = 10) +
      ggplot2::theme(
        panel.border = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        panel.spacing.x = grid::unit(10, "pt"),
        strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(face = "plain", colour = "black"),
        plot.title.position = "plot",
        plot.margin = ggplot2::margin(8, 16, 8, 8),
        axis.line = ggplot2::element_line(colour = "black", linewidth = .34),
        axis.title = ggplot2::element_text(size = 10),
        axis.text = ggplot2::element_text(size = 9),
        legend.position = "bottom",
        plot.title = ggplot2::element_text(face = "plain", hjust = 0.5)
      )
  })
  names(plots) <- plot_type
  if (length(plots) == 1L && (combine || return.data)) {
    return(plots[[1L]])
  }
  if (!combine || return.data) {
    return(plots)
  }
  check_r("patchwork", verbose = FALSE)
  patchwork::wrap_plots(
    plots,
    ncol = min(ncol, length(plots)),
    guides = "collect"
  )
}

atac_qc_lengths <- function(object, assay, cells, groups) {
  check_r("Rsamtools", verbose = FALSE)
  check_r("data.table", verbose = FALSE)
  validated <- atac_validate_fragment_inputs(object, assay, cells)
  counts <- numeric(160L * nlevels(groups))
  for (i in seq_along(validated$maps)) {
    map <- validated$maps[[i]]
    group_id <- as.integer(groups)[match(names(map), cells)]
    handle <- Rsamtools::TabixFile(
      validated$resources$path[i],
      index = validated$resources$index[i],
      yieldSize = 100000L
    )
    open(handle)
    tryCatch(
      {
        repeat {
          lines <- Rsamtools::scanTabix(handle)[[1L]]
          if (!length(lines)) {
            break
          }
          d <- data.table::fread(
            text = paste0(paste(lines, collapse = "\n"), "\n"),
            header = FALSE,
            sep = "\t",
            select = 2:4,
            colClasses = list(character = 4L),
            showProgress = FALSE,
            data.table = FALSE
          )
          id <- group_id[match(d[[3]], unname(map))]
          len <- d[[2]] - d[[1]]
          if (any(!is.na(id) & (!is.finite(len) | len <= 0))) {
            stop("Invalid fragment lengths.", call. = FALSE)
          }
          keep <- !is.na(id) & len < 800
          bins <- (id[keep] - 1L) * 160L + floor(len[keep] / 5) + 1L
          counts <- counts + tabulate(bins, nbins = length(counts))
        }
      },
      finally = close(handle)
    )
  }
  if (!sum(counts)) {
    stop("No mapped fragments shorter than 800 bp.", call. = FALSE)
  }
  data.frame(
    length = rep(seq(2.5, 797.5, 5), nlevels(groups)),
    group = rep(levels(groups), each = 160L),
    count = counts
  )
}

atac_qc_region <- function(
  object,
  region,
  assay = NULL,
  group.by = NULL,
  cells = NULL
) {
  if (length(region) == 0L) {
    stop(
      "Supply an explicit non-empty genomic region for the fragment histogram.",
      call. = FALSE
    )
  }
  if (
    !inherits(region, "GRanges") &&
      (!is.character(region) || anyNA(region) || any(!nzchar(region)))
  ) {
    stop(
      "region must be genomic region strings or a GRanges object.",
      call. = FALSE
    )
  }
  fragments <- Signac::Fragments(object[[assay]])
  get_data <- Signac::GetFragmentData
  active <- vapply(
    fragments,
    function(fragment) {
      any(names(get_data(fragment, "cells")) %in% cells)
    },
    logical(1)
  )
  fragments <- fragments[active]
  if (!length(fragments)) {
    stop(
      "Fragment plotting requires mapped fragment files for the selected cells.",
      call. = FALSE
    )
  }
  maps <- lapply(fragments, function(fragment) {
    mapping <- get_data(fragment, "cells")
    mapping[names(mapping) %in% cells]
  })
  mapped <- unlist(lapply(maps, names), use.names = FALSE)
  if (
    anyDuplicated(mapped) ||
      !setequal(mapped, cells) ||
      !all(vapply(
        maps,
        function(x) atac_unique_ids(x) && atac_unique_ids(names(x)),
        logical(1)
      ))
  ) {
    stop(
      "Fragment mappings must cover each selected cell exactly once.",
      call. = FALSE
    )
  }
  paths <- vapply(fragments, get_data, character(1), slot = "path")
  indexed <- file.exists(paste0(paths, ".tbi")) |
    file.exists(paste0(paths, ".csi"))
  if (any(!file.exists(paths)) || any(!indexed)) {
    stop(
      "Fragment plotting requires accessible local fragment files and .tbi or .csi indexes.",
      call. = FALSE
    )
  }
  if (anyDuplicated(normalizePath(paths, mustWork = TRUE))) {
    stop(
      "Fragment objects must refer to different files, not aliases of the same path.",
      call. = FALSE
    )
  }
  for (i in seq_along(fragments)) {
    fragments[[i]]@cells <- maps[[i]]
  }
  object[[assay]]@fragments <- fragments
  plot <- Signac::FragmentHistogram(
    object = object,
    assay = assay,
    region = region,
    group.by = group.by,
    cells = cells,
    log.scale = FALSE
  )
  if (is.null(plot$data) || !nrow(plot$data)) {
    stop(
      "No mapped fragments overlap the requested region; check chromosome names and coordinates.",
      call. = FALSE
    )
  }
  plot
}

atac_qc_tss <- function(
  object,
  assay = NULL,
  group.by = NULL,
  idents = NULL,
  cells = NULL
) {
  groups <- if (is.null(group.by)) {
    SeuratObject::Idents(object)[cells]
  } else {
    object[[]][cells, group.by]
  }
  if (
    !is.null(idents) &&
      (!is.character(idents) ||
        !length(idents) ||
        anyNA(idents) ||
        any(!idents %in% as.character(groups)))
  ) {
    stop(
      "idents must contain existing non-missing group labels.",
      call. = FALSE
    )
  }
  matrix <- object[[assay]]@positionEnrichment[["TSS"]]
  if (is.null(matrix) || length(dim(matrix)) != 2L || ncol(matrix) < 2L) {
    stop(
      "TSS position enrichment is unavailable; run TSSEnrichment(fast = FALSE) or RunATACQC(tss.positions = tss, fast = FALSE) first.",
      call. = FALSE
    )
  }
  if (
    is.null(rownames(matrix)) ||
      anyDuplicated(rownames(matrix)) ||
      !all(cells %in% rownames(matrix))
  ) {
    stop(
      "TSS position enrichment must have unique rows for every selected assay cell.",
      call. = FALSE
    )
  }
  positions <- suppressWarnings(as.numeric(colnames(matrix)))
  if (
    length(positions) != ncol(matrix) ||
      any(!is.finite(positions)) ||
      anyDuplicated(positions)
  ) {
    stop(
      "TSS position enrichment must have unique numeric position column names.",
      call. = FALSE
    )
  }
  matrix <- matrix[cells, , drop = FALSE]
  if (any(!is.finite(matrix))) {
    stop(
      "TSS position enrichment contains non-finite values for selected cells.",
      call. = FALSE
    )
  }
  groups <- as.character(groups)
  labels <- unique(groups)
  if (!is.null(idents)) {
    labels <- labels[labels %in% idents]
  }
  means <- unlist(
    lapply(labels, function(label) {
      Matrix::colMeans(matrix[groups == label, , drop = FALSE])
    }),
    use.names = FALSE
  )
  data.frame(
    group = rep(labels, each = length(positions)),
    position = rep(positions, times = length(labels)),
    count = means,
    norm.value = means
  )
}

atac_qc_depth <- function(
  object,
  assay = NULL,
  reduction = "lsi",
  n = 10L,
  depth.column = NULL,
  method = "pearson",
  cells = NULL,
  return.data = FALSE
) {
  if (
    !is.character(reduction) ||
      length(reduction) != 1L ||
      is.na(reduction) ||
      !reduction %in% SeuratObject::Reductions(object)
  ) {
    stop(
      "reduction must name an existing dimensional reduction.",
      call. = FALSE
    )
  }
  embedding <- SeuratObject::Embeddings(object[[reduction]])
  if (
    is.null(rownames(embedding)) ||
      anyDuplicated(rownames(embedding)) ||
      !all(cells %in% rownames(embedding))
  ) {
    stop(
      "The reduction must contain every selected assay cell exactly once.",
      call. = FALSE
    )
  }
  if (
    !is.null(n) &&
      (!is.numeric(n) ||
        length(n) != 1L ||
        !is.finite(n) ||
        n < 1 ||
        n != floor(n))
  ) {
    stop("n must be a positive integer or NULL.", call. = FALSE)
  }
  n <- if (is.null(n)) ncol(embedding) else min(n, ncol(embedding))
  if (n < 1L) {
    stop("The reduction has no components.", call. = FALSE)
  }
  embedding <- embedding[cells, seq_len(n), drop = FALSE]
  if (is.null(depth.column)) {
    counts <- GetAssayData5(object, assay = assay, layer = "counts")
    if (!all(cells %in% colnames(counts))) {
      stop(
        "The counts layer must contain every selected assay cell.",
        call. = FALSE
      )
    }
    depth <- disk_col_sums(counts[, cells, drop = FALSE])
  } else {
    if (
      !is.character(depth.column) ||
        length(depth.column) != 1L ||
        is.na(depth.column) ||
        !depth.column %in% colnames(object[[]])
    ) {
      stop(
        "depth.column must name an existing numeric metadata column.",
        call. = FALSE
      )
    }
    depth <- object[[]][cells, depth.column]
  }
  method <- match.arg(method, c("pearson", "spearman", "kendall"))
  result <- atac_depth_cor_data(embedding, depth, method)
  if (return.data) {
    return(result)
  }
  ggplot2::ggplot(
    result,
    ggplot2::aes(x = .data$component, y = .data$correlation)
  ) +
    atac_depth_cor_layers() +
    ggplot2::scale_x_continuous(
      breaks = if (nrow(result) <= 10L) {
        result$component
      } else {
        unique(c(1, pretty(result$component, n = 6)[-1L]))
      }
    ) +
    ggplot2::scale_y_continuous(limits = c(-1, 1)) +
    ggplot2::labs(
      x = paste(if (reduction == "lsi") "LSI" else reduction, "component"),
      y = if (is.null(depth.column)) {
        "Depth correlation"
      } else {
        paste(method, "correlation with", depth.column)
      }
    )
}

atac_depth_cor_layers <- function() {
  list(
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.35),
    ggplot2::geom_segment(
      ggplot2::aes(
        xend = .data$component,
        yend = .data$correlation,
        colour = sign(.data$correlation)
      ),
      y = 0,
      linewidth = 0.5,
      na.rm = TRUE
    ),
    ggplot2::geom_point(
      ggplot2::aes(colour = sign(.data$correlation)),
      size = 2.2,
      na.rm = TRUE
    ),
    ggplot2::scale_colour_gradient2(
      low = "#1772B4",
      mid = "grey55",
      high = "#ED5736",
      limits = c(-1, 1),
      na.value = NA,
      guide = "none"
    )
  )
}

atac_depth_cor_data <- function(embedding, depth, method) {
  if (
    !is.numeric(depth) ||
      length(depth) != nrow(embedding) ||
      length(depth) < 3L ||
      any(!is.finite(depth)) ||
      any(depth < 0) ||
      any(!is.finite(embedding))
  ) {
    stop(
      "Depth and embeddings must be finite and aligned for at least three cells; depth must be non-negative.",
      call. = FALSE
    )
  }
  if (stats::sd(depth) == 0) {
    stop("Depth must vary across selected cells.", call. = FALSE)
  }
  correlations <- vapply(
    seq_len(ncol(embedding)),
    function(i) {
      if (stats::sd(embedding[, i]) == 0) {
        return(NA_real_)
      }
      stats::cor(embedding[, i], depth, method = method)
    },
    numeric(1)
  )
  data.frame(
    component = seq_len(ncol(embedding)),
    correlation = correlations,
    n.cells = nrow(embedding),
    row.names = NULL
  )
}
