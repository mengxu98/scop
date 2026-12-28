normalize_plot_highlight <- function(highlight, cells, verbose = TRUE) {
  if (is.null(highlight) || isFALSE(highlight)) {
    return(NULL)
  }
  if (isTRUE(highlight)) {
    return(TRUE)
  }
  if (!is.character(highlight)) {
    log_message(
      "{.arg cells.highlight} must be NULL, TRUE, FALSE, or a character vector of cell IDs.",
      message_type = "error"
    )
  }
  if (!length(highlight)) {
    return(NULL)
  }
  keep <- highlight %in% cells
  if (!any(keep)) {
    log_message(
      "No cells in {.arg cells.highlight} found.",
      message_type = "error"
    )
  }
  if (!all(keep)) {
    log_message(
      "Some cells in {.arg cells.highlight} were not found and are ignored.",
      message_type = "warning",
      verbose = verbose
    )
  }
  highlight[keep]
}

combine_plot_list <- function(
  plots,
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE
) {
  if (!isTRUE(combine)) {
    return(plots)
  }
  if (length(plots) > 1L) {
    return(patchwork::wrap_plots(
      plotlist = plots,
      nrow = nrow,
      ncol = ncol,
      byrow = byrow
    ))
  }
  plots[[1L]]
}

matrix_to_long <- function(mat, row_name, col_name, value_name) {
  df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
  colnames(df) <- c(row_name, col_name, value_name)
  df[[row_name]] <- factor(df[[row_name]], levels = rownames(mat))
  df[[col_name]] <- factor(df[[col_name]], levels = colnames(mat))
  df
}

resolve_plot_theme_use <- function(theme_use) {
  if (identical(theme_use, "theme_scop")) {
    return(thisplot::theme_this)
  }
  if (identical(theme_use, "theme_this")) {
    return(thisplot::theme_this)
  }
  if (identical(theme_use, "theme_blank")) {
    return(thisplot::theme_blank)
  }
  if (identical(theme_use, "theme_spatial")) {
    return(theme_spatial)
  }
  theme_use
}

apply_plot_theme <- function(
  theme_use = "theme_scop",
  theme_args = list(),
  fallback = ggplot2::theme_bw,
  allow_null = FALSE
) {
  if (is.null(theme_use)) {
    if (isTRUE(allow_null)) {
      return(NULL)
    }
    return(do.call(fallback, list()))
  }
  if (inherits(theme_use, "theme")) {
    return(theme_use)
  }
  theme_use <- resolve_plot_theme_use(theme_use)
  theme_fun <- if (is.function(theme_use)) {
    theme_use
  } else if (is.character(theme_use) && length(theme_use) == 1L) {
    tryCatch(
      get(theme_use, mode = "function", inherits = TRUE),
      error = function(e) NULL
    )
  } else {
    NULL
  }
  if (is.null(theme_fun)) {
    return(do.call(fallback, list()))
  }
  fmls <- names(formals(theme_fun))
  if (length(theme_args) > 0L && !is.null(names(theme_args))) {
    keep <- setdiff(fmls, "...")
    if ("..." %in% fmls) {
      keep <- union(keep, names(formals(ggplot2::theme)))
    }
    theme_args <- theme_args[names(theme_args) %in% keep]
  }
  do.call(theme_fun, theme_args)
}

scop_colour_guide <- function(..., horizontal = FALSE) {
  ggplot2::guide_colorbar(
    ...,
    direction = if (horizontal) "horizontal" else "vertical",
    theme = ggplot2::theme(
      legend.key.width = grid::unit(if (horizontal) 36 else 4, "mm"),
      legend.key.height = grid::unit(if (horizontal) 4 else 26, "mm"),
      legend.frame = ggplot2::element_rect(
        colour = "grey55",
        fill = NA,
        linewidth = 0.25
      ),
      legend.ticks = ggplot2::element_line(colour = "grey55", linewidth = 0.25),
      legend.ticks.length = grid::unit(0.8, "mm")
    )
  )
}
