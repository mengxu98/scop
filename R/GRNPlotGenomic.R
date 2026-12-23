grn_plot_genomic <- function(chains, tf, region, gene, label_nodes, title) {
  data <- data.frame(
    TF = chains[[tf]],
    Region = chains[[region]],
    Gene = chains[[gene]]
  )
  if (
    !nrow(data) ||
      !all(vapply(data, is.character, logical(1))) ||
      any(
        !vapply(
          data,
          function(x) all(!is.na(x) & nzchar(trimws(x))),
          logical(1)
        )
      )
  ) {
    stop(
      "Genomic chains require complete character TF, region and gene identifiers.",
      call. = FALSE
    )
  }
  bounds <- utils::strcapture(
    "^([^:[:space:]]+?)(?::|-)([0-9]+)-([0-9]+)$",
    data$Region,
    proto = data.frame(chrom = character(), start = double(), end = double()),
    perl = TRUE
  )
  if (
    anyNA(bounds) ||
      any(
        !is.finite(bounds$end) | bounds$end > 2^53 | bounds$end <= bounds$start
      )
  ) {
    stop(
      "Regions must be increasing chromosome:start-end or chromosome-start-end intervals.",
      call. = FALSE
    )
  }
  data <- unique(cbind(data, bounds))
  pads <- function(x) ceiling(max(1, diff(x) * .035))
  windows <- lapply(split(data, data$chrom), function(x) {
    lim <- c(min(x$start), max(x$end))
    c(max(0, lim[1] - pads(lim)), lim[2] + pads(lim))
  })
  lanes <- unique(data[c("chrom", "Gene")])
  lanes <- lanes[order(lanes$chrom, lanes$Gene), , drop = FALSE]
  data$lane <- match(
    grn_plot_pair_key(data$chrom, data$Gene),
    grn_plot_pair_key(lanes$chrom, lanes$Gene)
  )
  smooth <- function(t) t^2 * (3 - 2 * t)
  seq_path <- seq(0, 1, length.out = 81L)
  parts <- lapply(split(data, data$lane), function(z) {
    lim <- windows[[z$chrom[1]]]
    pos <- function(x) (x - lim[1]) / diff(lim)
    peaks <- unique(z[c("Region", "chrom", "start", "end", "lane")])
    peaks$midpoint <- peaks$start + (peaks$end - peaks$start) / 2
    peaks <- peaks[
      order(
        peaks$midpoint,
        peaks$start,
        peaks$end,
        peaks$Region,
        method = "radix"
      ),
      ,
      drop = FALSE
    ]
    peaks$xmin <- pos(peaks$start)
    peaks$xmax <- pos(peaks$end)
    peaks$x <- pos(peaks$midpoint)
    z$x <- peaks$x[match(z$Region, peaks$Region)]
    regulators <- stats::aggregate(x ~ TF, z, stats::median)
    regulators <- regulators[order(regulators$x, regulators$TF), , drop = FALSE]
    n <- nrow(regulators)
    regulators$y <- if (n == 1L) .72 else seq(.60, .94, length.out = n)
    regulators$lane <- z$lane[1]
    z <- z[order(z$TF, z$x, z$Region), , drop = FALSE]
    fan <- stats::ave(z$x, z$TF, FUN = function(x) {
      seq(1, 1.8, length.out = length(x))
    })
    left <- do.call(
      rbind,
      lapply(seq_len(nrow(z)), function(i) {
        y <- regulators$y[match(z$TF[i], regulators$TF)]
        t <- seq_path
        data.frame(
          lane = z$lane[i],
          key = i,
          x = -.037 + (z$x[i] + .037) * t,
          y = .49 + (y - .49) * (1 - smooth(t^fan[i])),
          TF = z$TF[i],
          Region = z$Region[i]
        )
      })
    )
    n <- nrow(peaks)
    depths <- if (n == 1L) .347 else seq(.214, .343, length.out = n)
    ports <- if (n == 1L) .432 else seq(.394, .470, length.out = n)
    join <- max(.79, max(peaks$x) + .012)
    end <- 1.035
    right <- do.call(
      rbind,
      lapply(seq_len(n), function(i) {
        t <- seq_path
        after <- t[-1L]
        data.frame(
          lane = z$lane[1],
          key = i,
          x = c(
            peaks$x[i] + (join - peaks$x[i]) * t,
            join + (end - join) * after
          ),
          y = c(
            .4 - (.4 - depths[i]) * smooth(t),
            depths[i] + (ports[i] - depths[i]) * smooth(after)
          ),
          Region = peaks$Region[i],
          Gene = z$Gene[1]
        )
      })
    )
    ticks <- pretty(lim, n = 3)
    ticks <- ticks[ticks >= lim[1] & ticks <= lim[2]]
    if (length(ticks) < 2L || anyDuplicated(round(ticks))) {
      ticks <- unique(round(seq(lim[1], lim[2], length.out = 3L)))
    }
    tick_labels <- format(
      round(ticks),
      scientific = FALSE,
      trim = TRUE,
      big.mark = ","
    )
    tick_labels[1] <- paste0(z$chrom[1], ":", tick_labels[1])
    list(
      peaks = peaks,
      regulators = regulators,
      left = left,
      right = right,
      ticks = data.frame(lane = z$lane[1], x = pos(ticks), label = tick_labels),
      target = z[1, c("lane", "Gene"), drop = FALSE]
    )
  })
  combine <- function(key) do.call(rbind, lapply(parts, "[[", key))
  peaks <- combine("peaks")
  regulators <- combine("regulators")
  targets <- combine("target")
  left <- combine("left")
  right <- combine("right")
  ticks <- combine("ticks")
  ticks <- ticks[
    ticks$lane %in% which(!duplicated(lanes$chrom, fromLast = TRUE)),
    ,
    drop = FALSE
  ]
  palette <- palette_colors(
    c("TF", "gene", "region"),
    palette = "Chinese",
    type = "discrete"
  )
  arrow <- grid::arrow(
    length = grid::unit(.95, "mm"),
    angle = 20,
    type = "closed"
  )
  plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = peaks,
      ggplot2::aes(x = .data$x, xend = .data$x),
      y = .4,
      yend = .1,
      linewidth = .47,
      linetype = "23",
      colour = "#707070"
    ) +
    ggplot2::geom_segment(
      data = targets,
      x = 0,
      xend = 1,
      y = .1,
      yend = .1,
      linewidth = .27,
      colour = "#788692"
    ) +
    ggplot2::geom_path(
      data = left,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$key),
      linewidth = .46,
      linetype = "solid",
      colour = "#9570A6",
      alpha = .86,
      arrow = arrow
    ) +
    ggplot2::geom_path(
      data = right,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$key),
      linewidth = .47,
      linetype = "solid",
      colour = "#B34740",
      alpha = .88,
      arrow = arrow
    ) +
    ggplot2::geom_rect(
      data = peaks,
      ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax),
      ymin = .4,
      ymax = .49,
      fill = palette[["region"]]
    ) +
    ggplot2::geom_point(
      data = regulators,
      ggplot2::aes(y = .data$y),
      x = -.052,
      shape = 23,
      size = 2.55,
      stroke = .32,
      fill = palette[["TF"]],
      colour = "#273440"
    ) +
    ggplot2::geom_point(
      data = targets,
      x = 1.049,
      y = .432,
      shape = 21,
      size = 2.55,
      stroke = .32,
      fill = palette[["gene"]],
      colour = "#273440"
    ) +
    ggplot2::geom_segment(
      data = ticks,
      ggplot2::aes(x = .data$x, xend = .data$x),
      y = .1,
      yend = .065,
      linewidth = .27,
      colour = "#788692"
    ) +
    ggplot2::geom_text(
      data = ticks,
      ggplot2::aes(x = .data$x, label = .data$label),
      y = .014,
      size = 2.95,
      colour = "#52616D"
    ) +
    ggplot2::coord_cartesian(
      xlim = c(-.205, 1.198),
      ylim = c(-.08, 1.015),
      expand = FALSE,
      clip = "off"
    ) +
    ggplot2::facet_wrap(ggplot2::vars(.data$lane), ncol = 1L) +
    ggplot2::theme_void() +
    ggplot2::theme(
      strip.text = ggplot2::element_blank(),
      panel.spacing = grid::unit(.6, "mm")
    ) +
    ggplot2::labs(title = title)
  if (label_nodes) {
    plot <- plot +
      ggplot2::geom_text(
        data = regulators,
        ggplot2::aes(y = .data$y, label = .data$TF),
        x = -.067,
        hjust = 1,
        fontface = "bold",
        size = 3.15,
        colour = "#24313A"
      ) +
      ggplot2::geom_text(
        data = targets,
        ggplot2::aes(label = .data$Gene),
        x = 1.063,
        y = .432,
        hjust = 0,
        size = 3.2,
        colour = "#24313A"
      )
  }
  attr(plot, "grn_data") <- list(
    chains = chains,
    peaks = peaks,
    tf_paths = left,
    gene_paths = right,
    lanes = lanes,
    windows = windows
  )
  plot
}
