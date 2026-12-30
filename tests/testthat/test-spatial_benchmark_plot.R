make_benchmark_plot_result <- function(
  status = c("success", "success", "failed")
) {
  summary <- data.frame(
    method = c("BayesSpace", "BANKSY", "A very long unavailable method name"),
    ARI = c(0.82, 0.63, NA),
    NMI = c(0.76, 0.59, NA),
    purity = c(0.88, 0.71, NA),
    runtime_s = c(1.2, 24, NA),
    baseline_memory_mb = c(90, 120, NA),
    peak_memory_mb = c(180, 2400, NA),
    memory_delta_mb = c(90, 2280, NA),
    n_evaluated = c(100L, 96L, 0L),
    n_clusters = c(4L, 5L, NA_integer_),
    status = status,
    error = c("", "", "optional backend is unavailable"),
    stringsAsFactors = FALSE
  )
  metric_names <- c("ARI", "NMI", "purity", "runtime_s", "peak_memory_mb")
  metrics <- do.call(
    rbind,
    lapply(seq_len(nrow(summary)), function(i) {
      data.frame(
        method = summary$method[[i]],
        metric = metric_names,
        value = unlist(summary[i, metric_names], use.names = FALSE),
        workflow = "SpatialDomain",
        direction = c("higher", "higher", "higher", "lower", "lower"),
        status = summary$status[[i]],
        stringsAsFactors = FALSE
      )
    })
  )
  structure(
    list(
      summary = summary,
      metrics = metrics,
      predictions = data.frame(),
      runs = data.frame(),
      objects = list(),
      parameters = list(metrics = c("ARI", "NMI"))
    ),
    class = c("spatial_benchmark_result", "benchmark_result", "list")
  )
}

test_that("quality ordering and automatic log scales are explicit", {
  result <- make_benchmark_plot_result()
  expect_identical(
    benchmark_plot_method_levels(result, c("ARI", "NMI"), "quality")[[1]],
    "BayesSpace"
  )
  efficiency <- BenchmarkPlot(data = result, plot_type = "efficiency")
  expect_s3_class(efficiency, "ggplot")
  expect_true(inherits(efficiency$scales$get_scales("x")$trans, "transform"))
  expect_identical(efficiency$labels$x, "Runtime (s, log10)")
  expect_match(efficiency$labels$y, "log10")
  labels <- unlist(lapply(
    ggplot2::ggplot_build(efficiency)$data,
    `[[`,
    "label"
  ))
  expect_true(any(grepl("s \\| .*(MB|GB)", labels)))
})

test_that("quality view uses score tracks and explicit direction", {
  quality <- BenchmarkPlot(
    data = make_benchmark_plot_result(),
    plot_type = "quality"
  )
  expect_s3_class(quality, "ggplot")
  expect_null(quality$labels$x)
  expect_identical(quality$theme$plot.title$hjust, 0.5)
  expect_identical(quality$theme$panel.grid.major.x$linetype, "dashed")
  band_layer <- Filter(
    function(layer) {
      inherits(layer$geom, "GeomRect") && !inherits(layer$geom, "GeomCol")
    },
    quality$layers
  )
  expect_length(band_layer, 1L)
  expect_equal(band_layer[[1L]]$data$ymin, 1.5)
  expect_true(any(vapply(
    quality$layers,
    function(layer) {
      inherits(layer$geom, "GeomCol") || inherits(layer$geom, "GeomBar")
    },
    logical(1)
  )))
})

test_that("heatmap normalization respects metric direction", {
  expect_equal(benchmark_normalize_metric(c(1, 3), "higher"), c(0, 1))
  expect_equal(benchmark_normalize_metric(c(1, 3), "lower"), c(1, 0))
  expect_equal(benchmark_normalize_metric(c(2, 2), "higher"), c(0.5, 0.5))

  heatmap <- BenchmarkPlot(
    data = make_benchmark_plot_result(),
    plot_type = "heatmap"
  )
  expect_s3_class(heatmap, "ggplot")
  expect_gte(length(heatmap$layers), 2L)
  expect_null(heatmap$labels$subtitle)
  expect_identical(heatmap$labels$fill, "Relative\nperformance")
  expect_identical(
    levels(heatmap$data$metric),
    c("ARI", "NMI", "Runtime", "Peak memory")
  )
  explicit <- BenchmarkPlot(
    data = make_benchmark_plot_result(),
    plot_type = "heatmap",
    metrics = c("ARI", "NMI", "purity")
  )
  expect_identical(
    levels(explicit$data$metric),
    c("ARI", "NMI", "Purity", "Runtime", "Peak memory")
  )
})

test_that("all-unavailable benchmark results render truthful empty panels", {
  result <- make_benchmark_plot_result(rep("unavailable", 3))
  result$summary[, c(
    "ARI",
    "NMI",
    "purity",
    "runtime_s",
    "baseline_memory_mb",
    "peak_memory_mb",
    "memory_delta_mb"
  )] <- NA_real_
  result$summary$n_evaluated <- 0L
  result$summary$n_clusters <- NA_integer_
  result$summary$error <- "optional backend is unavailable"
  result$metrics$value <- NA_real_

  quality <- BenchmarkPlot(data = result, plot_type = "quality")
  efficiency <- BenchmarkPlot(data = result, plot_type = "efficiency")
  heatmap <- BenchmarkPlot(data = result, plot_type = "heatmap")
  overview <- BenchmarkPlot(data = result, plot_type = "overview")

  expect_s3_class(quality, "ggplot")
  expect_s3_class(efficiency, "ggplot")
  expect_s3_class(heatmap, "ggplot")
  expect_s3_class(overview, "patchwork")
  expect_no_error(ggplot2::ggplot_build(quality))
  expect_no_error(ggplot2::ggplot_build(efficiency))
  expect_no_error(ggplot2::ggplot_build(heatmap))
})

test_that("zero or missing resource measurements do not fabricate efficiency points", {
  result <- make_benchmark_plot_result(rep("success", 3))
  result$summary$runtime_s <- c(0, NA, Inf)
  result$summary$peak_memory_mb <- c(100, NA, 200)
  for (key in c("runtime_s", "peak_memory_mb")) {
    result$metrics$value[result$metrics$metric == key] <- result$summary[[key]]
  }
  plot <- BenchmarkPlot(data = result, plot_type = "efficiency")
  built <- ggplot2::ggplot_build(plot)
  expect_s3_class(plot, "ggplot")
  expect_match(built$data[[1]]$label[[1]], "No successful run")
  expect_match(built$data[[1]]$label[[1]], "both\\nruntime")
})

test_that("a single metric is centered on each method track", {
  result <- make_benchmark_plot_result()
  for (metric in c("ARI", "NMI", "purity")) {
    p <- BenchmarkPlot(
      data = result,
      plot_type = "quality",
      metrics = metric
    )
    expect_identical(sort(p$data$method_position), c(1, 2, 3))
  }
})

test_that("spatial benchmark heatmaps keep square cells and white missing tiles", {
  result <- make_benchmark_plot_result()
  for (metric in list("ARI", c("ARI", "NMI"), c("ARI", "NMI", "purity"))) {
    p <- BenchmarkPlot(
      data = result,
      plot_type = "heatmap",
      metrics = metric
    )
    built <- ggplot2::ggplot_build(p)
    panel <- built$layout$panel_params[[1]]
    expect_equal(
      p$coordinates$aspect(panel),
      nrow(result$summary) / (length(metric) + 2L)
    )
    expect_true(all(built$data[[1]]$fill[is.na(p$data$score)] == "white"))
    expect_equal(p$theme$panel.border$colour, "black")
    expect_identical(p$theme$legend.position, "right")
  }
})

test_that("spatial benchmark plots inherit the standard theme and match the colourbar frame", {
  result <- make_benchmark_plot_result()
  for (type in c("quality", "efficiency", "heatmap")) {
    p <- BenchmarkPlot(data = result, plot_type = type)
    expect_identical(p$theme$axis.text$size, theme_scop()$axis.text$size)
    expect_identical(p$theme$legend.text$size, theme_scop()$legend.text$size)
    expect_identical(p$theme$legend.position, "right")
  }
  p <- BenchmarkPlot(
    data = result,
    plot_type = "heatmap",
    theme_args = list(
      panel.border = ggplot2::element_rect(
        fill = NA,
        colour = "grey30",
        linewidth = 0.5
      )
    )
  )
  fill <- ggplot2::ggplot_build(p)$plot$scales$get_scales("fill")
  expect_equal(
    fill$map(c(0, 1)),
    unname(palette_colors(palette = "Reds")[c(1L, 100L)])
  )
  frame <- fill$guide$params$theme$legend.frame
  expect_identical(frame$colour, p$theme$panel.border$colour)
  expect_identical(frame$linewidth, p$theme$panel.border$linewidth)
  expect_identical(
    benchmark_format_metric(c(0.044, 0.2, NA_real_), "runtime_s"),
    c("44 ms", "0.2 s", "NA")
  )
})
