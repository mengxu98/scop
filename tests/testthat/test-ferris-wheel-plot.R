test_that("FerrisWheelPlot auto-fits center text and expands horizontal bounds for long labels", {
  skip_if_not_installed("ggforce")
  df <- data.frame(
    pathway = c(
      "Modulation of chemical synaptic transmission",
      "Regulation of transmembrane transport and ion flux",
      "Axonogenesis",
      "Synapse assembly",
      "Regulation of membrane potential",
      "Regulation of nervous system development"
    ),
    up = c(55, 24, 29, 28, 36, 24),
    down = c(70, 48, 55, 42, 60, 43),
    stringsAsFactors = FALSE
  )
  p <- FerrisWheelPlot(
    data = df,
    up_label = "EN-IT-Mat",
    down_label = "EN-NonIT-Mat",
    center_label = "Significant Genes"
  )
  expect_s3_class(p, "ggplot")
  x_scale <- p$scales$get_scales("x")
  expect_true(x_scale$limits[1] < -4.5)
  expect_true(x_scale$limits[2] > 4.5)
  built <- ggplot2::ggplot_build(p)
  expect_s3_class(ggplot2::ggplot_gtable(built), "gtable")
})
