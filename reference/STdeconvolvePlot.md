# Plot STdeconvolve topic proportions

Plot stored topic proportions without rerunning the deconvolution.
Multi-topic point maps use one shared proportion scale and reserve title
space above the automatic layout.

## Usage

``` r
STdeconvolvePlot(
  object,
  tool_name = "STdeconvolve",
  topics = NULL,
  prefix = NULL,
  plot_type = c("point", "pie"),
  combine = TRUE,
  nrow = NULL,
  ncol = NULL,
  byrow = TRUE,
  image.scale = c("lowres", "hires"),
  srt = NULL,
  image = NULL,
  ...
)
```

## Arguments

- object:

  A `Seurat` object.

- tool_name:

  Result key written to `srt@tools` by
  [`RunSTdeconvolve()`](https://mengxu98.github.io/scop/reference/RunSTdeconvolve.md).

- topics:

  Topic names, topic numbers, or metadata columns to plot. If `NULL`,
  all topics in the stored result are used.

- prefix:

  Metadata prefix used by
  [`RunSTdeconvolve()`](https://mengxu98.github.io/scop/reference/RunSTdeconvolve.md).
  If `NULL`, the prefix is read from the stored result.

- plot_type:

  `"point"` or `"pie"`. Pie uses numeric `group.by` columns, `values`,
  or `"<prefix>_prop_*"`/`"<prefix>_frac_*"` when `group.by` is
  `"<prefix>_dominant_type"`.

- combine:

  Whether to combine point plots. If `FALSE`, a named list of plots is
  returned.

- nrow, ncol, byrow:

  Point-plot layout controls. When both `nrow` and `ncol` are `NULL`, a
  near-square layout with at most three columns is used.

- image.scale:

  Image scale factor matching the raster stored in the selected image.
  For Visium overlays, a hires request fails if no spot centers fit the
  raster at hires but all fit at lowres.

- srt:

  Deprecated alias for `object`; supply exactly one of the two. It will
  be removed in scop 1.0.0.

- image:

  Spatial image name. Required when multiple images are present; a
  single image is selected automatically when `NULL`.

- ...:

  Arguments passed to other functions.

## Value

A `ggplot`, `patchwork`, or list of `ggplot` objects.

## See also

[`RunSTdeconvolve()`](https://mengxu98.github.io/scop/reference/RunSTdeconvolve.md)
