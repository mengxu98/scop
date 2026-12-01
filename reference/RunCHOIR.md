# Run CHOIR clustering

Runs CHOIR on a single-modality `Seurat` object. CHOIR builds and prunes
a hierarchical clustering tree using random-forest classifiers and
permutation tests to identify statistically distinct cell populations.

The upstream CHOIR records remain available in `srt@misc[[key]]`. This
wrapper also writes a stable cluster column to cell metadata and a
lightweight summary to `srt@tools[[tool_name]]`.

## Usage

``` r
RunCHOIR(
  object,
  assay = NULL,
  layer = NULL,
  key = "CHOIR",
  cluster_colname = "CHOIR_cluster",
  tool_name = "CHOIR",
  alpha = 0.05,
  p_adjust = c("bonferroni", "fdr", "none"),
  feature_set = c("var", "all"),
  exclude_features = NULL,
  n_iterations = 100,
  n_trees = 50,
  min_accuracy = 0.5,
  max_clusters = "auto",
  normalization_method = c("none", "SCTransform"),
  batch.by = NULL,
  batch_correction_method = NULL,
  reduction = NULL,
  var_features = NULL,
  atac = FALSE,
  cores = 1,
  seed = 1,
  store_tool = TRUE,
  verbose = TRUE,
  overwrite = FALSE,
  srt = NULL,
  ...
)
```

## Arguments

- object:

  A `Seurat` object.

- assay:

  Assay used by CHOIR. If `NULL`, the default assay is used.

- layer:

  Assay layer used by CHOIR. If `NULL`, `"data"` is used for `RNA` and
  `sketch` assays, and `"scale.data"` is used for `SCT` and `integrated`
  assays. Other assays require an explicit layer.

- key:

  Name used by CHOIR to store its complete results in `srt@misc`.

- cluster_colname:

  Metadata column used for the final CHOIR clusters.

- tool_name:

  Name used to store the SCOP result summary in `srt@tools`.

- alpha:

  Significance level used for CHOIR permutation tests.

- p_adjust:

  Multiple-testing correction used by CHOIR.

- feature_set:

  Whether CHOIR random forests use variable or all features.

- exclude_features:

  Features excluded from CHOIR random forests.

- n_iterations:

  Number of bootstrap iterations for each permutation test.

- n_trees:

  Number of trees in each random forest.

- min_accuracy:

  Minimum classifier accuracy required to keep clusters separate.

- max_clusters:

  Must be `"auto"`. Numeric limits are rejected because the upstream
  method can fail to terminate when the number of clusters plateaus.

- normalization_method:

  Normalization performed inside CHOIR. Use `"none"` for previously
  normalized data or `"SCTransform"` with a counts layer. The upstream
  method does not support `"SCTransform"` for Seurat v5 `Assay5`
  objects.

- batch.by:

  Optional metadata column containing batch labels.

- batch_correction_method:

  Batch correction performed by CHOIR. If `NULL`, `"Harmony"` is
  selected when `batch.by` is supplied and `"none"` otherwise.

- reduction:

  Optional existing dimensional reduction supplied to CHOIR. This can be
  a reduction name in `object` or a cell-by-dimension matrix.

- var_features:

  Features associated with `reduction`. If `NULL` and a reduction is
  supplied, variable features from `assay` are used.

- atac:

  Whether the selected assay contains ATAC-seq data.

- cores:

  Number of cores used by CHOIR. The upstream package supports macOS and
  Linux; Windows execution is rejected before installation.

- seed:

  Random seed passed to CHOIR.

- store_tool:

  Whether to store a lightweight result summary in
  `srt@tools[[tool_name]]`.

- verbose:

  Whether to print progress messages.

- overwrite:

  Whether to replace existing CHOIR metadata, reduction, and `misc`
  entries, plus the `tools` entry when `store_tool = TRUE`.

- srt:

  Deprecated alias for `object`; supply exactly one of the two. It will
  be removed in scop 1.0.0.

- ...:

  Arguments passed to other functions.

## Value

A `Seurat` object containing CHOIR clusters in `cluster_colname`,
complete upstream records in `srt@misc[[key]]`, and, when
`store_tool = TRUE`, a lightweight summary in `srt@tools[[tool_name]]`.

## Details

Stored results retain a private per-cell identity metadata column for
[`GetSpatialResult()`](https://mengxu98.github.io/scop/reference/GetSpatialResult.md).
Preserve this column when subsetting or renaming cells. The accessor
returns current-cell assignments; stored original results and fit
parameters remain unchanged.

## References

Sant C, Mucke L, Corces MR. (2025). CHOIR improves significance-based
detection of cell types and states from single-cell data. Nature
Genetics, 57(5), 1309-1319. doi:10.1038/s41588-025-02148-8

## Examples

``` r
data(pancreas_sub)
pancreas_sub <- Seurat::NormalizeData(pancreas_sub, verbose = FALSE)
pancreas_sub <- RunCHOIR(
  object = pancreas_sub,
  assay = "RNA",
  seed = 123,
  verbose = FALSE
)
#> 2026-12-01 16:24:38 : Checking for underclustering in 11 clusters.
#> 2026-12-01 16:25:00 : Additional comparisons necessary. 13 clusters remaining.
#> 2026-12-01 16:25:00 : Completed: all clusters compared.
CellDimPlot(pancreas_sub, group.by = "CHOIR_cluster")
```
