# Integration workflow

Integrate single-cell data with one or more methods. For
`ChromatinAssay`, the workflow uses TFIDF + SVD/LSI; `Uncorrected` is
supported directly, `Harmony5` is redirected to `Harmony`, and
`Seurat`/`RPCA` are not supported.

## Usage

``` r
RunIntegration(
  srt_merge = NULL,
  batch,
  append = TRUE,
  srt_list = NULL,
  assay = NULL,
  integration_methods = c("Uncorrected", "Seurat", "CCA", "RPCA", "scVI", "PeakVI",
    "PoissonVI", "WNN", "MultiMAP", "GLUE", "scVI5", "MNN", "fastMNN", "fastMNN5",
    "Harmony", "Harmony5", "Scanorama", "BBKNN", "CSS", "Coralysis", "LIGER", "Conos",
    "ComBat"),
  compute_lisi = FALSE,
  lisi_label_colnames = NULL,
  lisi_reduction = NULL,
  lisi_dims = NULL,
  lisi_prefix = NULL,
  lisi_tool_name = NULL,
  lisi_perplexity = 30,
  lisi_tol = 1e-05,
  lisi_max_iter = 50,
  lisi_knn_algorithm = c("auto", "brute_force", "clustered"),
  lisi_cores = NULL,
  lisi_max_dense_bytes = Inf,
  compute_metrics = FALSE,
  metrics_batch_col = NULL,
  metrics_celltype_col = NULL,
  metrics_reduction = NULL,
  metrics_cluster_col = NULL,
  metrics_tool_name = NULL,
  metrics_k_graph = 15,
  do_normalization = NULL,
  normalization_method = "LogNormalize",
  do_HVF_finding = TRUE,
  HVF_source = "separate",
  HVF_method = "vst",
  nHVF = 2000,
  HVF_min_intersection = 1,
  HVF = NULL,
  do_scaling = TRUE,
  vars_to_regress = NULL,
  regression_model = "linear",
  scale_within_batch = FALSE,
  linear_reduction = "pca",
  linear_reduction_dims = 50,
  linear_reduction_dims_use = NULL,
  linear_reduction_params = list(),
  force_linear_reduction = FALSE,
  nonlinear_reduction = "umap",
  nonlinear_reduction_dims = c(2, 3),
  nonlinear_reduction_params = list(),
  force_nonlinear_reduction = TRUE,
  neighbor_metric = "euclidean",
  neighbor_k = 20L,
  cluster_algorithm = "louvain",
  cluster_resolution = 0.6,
  seed = 11,
  verbose = TRUE,
  integration_method = NULL,
  ...
)
```

## Arguments

- srt_merge:

  A merged \`Seurat\` object that includes the batch information.

- batch:

  Batch variable name.

- append:

  Append integrated results to `srt_merge`.

- srt_list:

  A list of `Seurat` objects to be checked and preprocessed.

- assay:

  Assay to use. `NULL` uses the default assay.

- integration_methods:

  Method(s) to run. Multiple methods require `append = TRUE` and are
  applied sequentially. For `ChromatinAssay`, prefer `"Uncorrected"` or
  `"Harmony5"`.

- compute_lisi, lisi_label_colnames, lisi_reduction, lisi_dims,
  lisi_prefix, lisi_tool_name, lisi_perplexity, lisi_tol, lisi_max_iter,
  lisi_knn_algorithm, lisi_cores, lisi_max_dense_bytes:

  LISI scores. `lisi_label_colnames = NULL` uses `batch` when it is a
  single metadata column; `lisi_reduction = NULL` uses
  [`DefaultReduction()`](https://mengxu98.github.io/scop/reference/DefaultReduction.md).

- compute_metrics, metrics_batch_col, metrics_celltype_col,
  metrics_reduction, metrics_cluster_col, metrics_tool_name,
  metrics_k_graph:

  Integration summary metrics on the selected reduction.

- do_normalization:

  Whether data normalization should be performed.

- normalization_method:

  The normalization method to be used. Possible values are
  `"LogNormalize"`, `"SCT"`, `"TFIDF"`, and `"scran"`.

- do_HVF_finding, HVF_method, nHVF, HVF:

  Highly variable features. `HVF_method` is `"vst"`, `"mvp"`, `"disp"`,
  or `"scran"`.

- HVF_source:

  The source of highly variable features. Possible values are `"global"`
  and `"separate"`.

- HVF_min_intersection:

  The feature needs to be present in batches for a minimum number of
  times in order to be considered as highly variable.

- do_scaling:

  Force scaling via ScaleData.

- vars_to_regress:

  A vector of variable names to include as additional regression
  variables.

- regression_model:

  `"linear"`, `"poisson"`, or `"negativebinomial"`.

- scale_within_batch:

  Scale within each batch. Only used by `"Uncorrected"`, `"Seurat"`,
  `"MNN"`, `"Harmony"`, `"BBKNN"`, `"CSS"`, `"ComBat"`.

- linear_reduction, linear_reduction_dims, linear_reduction_dims_use,
  linear_reduction_params, force_linear_reduction:

  Linear reduction (`"pca"`, `"svd"`, `"ica"`, `"nmf"`, `"mds"`,
  `"glmpca"`). `linear_reduction_dims_use = NULL` uses estimated
  dimensions unless the method specifies a different default; explicit
  values select computed components.

- nonlinear_reduction:

  Nonlinear reduction (`"umap"`, `"umap-naive"`, `"tsne"`, `"dm"`,
  `"phate"`, `"pacmap"`, `"trimap"`, `"largevis"`, `"fr"`).

- nonlinear_reduction_dims:

  Number(s) of nonlinear dimensions to compute.

- nonlinear_reduction_params:

  Shared parameters, optionally overridden by lists named after
  individual nonlinear reduction methods.

- force_nonlinear_reduction:

  Recompute nonlinear reductions even when stored results exist.

- neighbor_metric, neighbor_k:

  Neighbor graph (`"euclidean"`, `"cosine"`, `"manhattan"`,
  `"hamming"`).

- cluster_algorithm, cluster_resolution:

  Clustering (`"louvain"`, `"slm"`, `"leiden"`). Larger
  `cluster_resolution` yields fewer clusters.

- seed:

  Random seed.

- verbose:

  Whether to print the message. Default is `TRUE`.

- integration_method:

  Deprecated alias of `integration_methods`.

- ...:

  Arguments passed to other functions.

## Value

A `Seurat` object. For `ChromatinAssay`, names follow the ATAC
convention (`*lsi`, `*UMAP2D`, cluster aliases, `ATAC_default_*`).

## See also

[Seurat_integrate](https://mengxu98.github.io/scop/reference/Seurat_integrate.md),
[scVI_integrate](https://mengxu98.github.io/scop/reference/scVI_integrate.md),
[MultiMAP_integrate](https://mengxu98.github.io/scop/reference/MultiMAP_integrate.md),
[WNN_integrate](https://mengxu98.github.io/scop/reference/WNN_integrate.md),
[GLUE_integrate](https://mengxu98.github.io/scop/reference/GLUE_integrate.md),
[MNN_integrate](https://mengxu98.github.io/scop/reference/MNN_integrate.md),
[fastMNN_integrate](https://mengxu98.github.io/scop/reference/fastMNN_integrate.md),
[Harmony_integrate](https://mengxu98.github.io/scop/reference/Harmony_integrate.md),
[Scanorama_integrate](https://mengxu98.github.io/scop/reference/Scanorama_integrate.md),
[BBKNN_integrate](https://mengxu98.github.io/scop/reference/BBKNN_integrate.md),
[CSS_integrate](https://mengxu98.github.io/scop/reference/CSS_integrate.md),
[Coralysis_integrate](https://mengxu98.github.io/scop/reference/Coralysis_integrate.md),
[LIGER_integrate](https://mengxu98.github.io/scop/reference/LIGER_integrate.md),
[Conos_integrate](https://mengxu98.github.io/scop/reference/Conos_integrate.md),
[ComBat_integrate](https://mengxu98.github.io/scop/reference/ComBat_integrate.md),
[RunIntegrationBenchmark](https://mengxu98.github.io/scop/reference/RunIntegrationBenchmark.md),
[IntegrationBenchmarkPlot](https://mengxu98.github.io/scop/reference/IntegrationBenchmarkPlot.md)

## Examples

``` r
data(panc8_sub)
panc8_sub <- RunIntegration(
  panc8_sub,
  batch = "tech",
  integration_methods = "Harmony",
  nHVF = 500,
  linear_reduction_dims = 20,
  linear_reduction_dims_use = 1:10,
  nonlinear_reduction_dims = 2,
  compute_lisi = TRUE,
  lisi_label_colnames = "tech",
  lisi_perplexity = 10
)
#> ◌ [2026-12-02 04:14:28] Run integration workflow...
#> ℹ [2026-12-02 04:14:28] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:14:29] Checking a list of <Seurat>...
#> ! [2026-12-02 04:14:29] Data 1/5 of the `srt_list` is "unknown"
#> ℹ [2026-12-02 04:14:29] Perform `NormalizeData()` with `normalization.method = 'LogNormalize'` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:29] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ! [2026-12-02 04:14:29] Data 2/5 of the `srt_list` is "unknown"
#> ℹ [2026-12-02 04:14:29] Perform `NormalizeData()` with `normalization.method = 'LogNormalize'` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:29] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ! [2026-12-02 04:14:29] Data 3/5 of the `srt_list` is "unknown"
#> ℹ [2026-12-02 04:14:29] Perform `NormalizeData()` with `normalization.method = 'LogNormalize'` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:29] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ! [2026-12-02 04:14:29] Data 4/5 of the `srt_list` is "unknown"
#> ℹ [2026-12-02 04:14:29] Perform `NormalizeData()` with `normalization.method = 'LogNormalize'` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:29] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ! [2026-12-02 04:14:29] Data 5/5 of the `srt_list` is "unknown"
#> ℹ [2026-12-02 04:14:29] Perform `NormalizeData()` with `normalization.method = 'LogNormalize'` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:29] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:29] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:14:30] Number of available HVF: 500
#> ℹ [2026-12-02 04:14:30] Finished check
#> ℹ [2026-12-02 04:14:32] Perform `Seurat::ScaleData()`
#> ℹ [2026-12-02 04:14:32] Perform linear dimension reduction("pca")
#> ℹ [2026-12-02 04:14:32] Perform Harmony integration
#> ℹ [2026-12-02 04:14:32] Using "Harmonypca" (1:10) as input
#> ℹ [2026-12-02 04:14:33] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:14:33] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:14:33] Reorder clusters...
#> ℹ [2026-12-02 04:14:33] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:14:33] Perform umap nonlinear dimension reduction using Harmony (1:10)
#> ℹ [2026-12-02 04:14:40] Perform umap nonlinear dimension reduction using Harmonypca (1:10)
#> ℹ [2026-12-02 04:14:46] Compute LISI scores from reduction "HarmonypcaUMAP2D"
#> ℹ [2026-12-02 04:14:46] Compute LISI scores from reduction "HarmonyUMAP2D"
#> ✔ [2026-12-02 04:14:46] Stored LISI scores in metadata: "HarmonypcaUMAP2D_tech_LISI" and "HarmonyUMAP2D_tech_LISI"
#> ✔ [2026-12-02 04:14:47] Harmony integration completed
CellDimPlot(
  panc8_sub,
  group.by = c("tech", "celltype"),
  reduction = "HarmonyUMAP2D"
)


IntegrationBenchmarkPlot(panc8_sub, plot_type = "box")


panc8_sub <- RunIntegration(
  panc8_sub,
  batch = "tech",
  integration_methods = "LIGER"
)
#> ◌ [2026-12-02 04:14:48] Run integration workflow...
#> ℹ [2026-12-02 04:14:48] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:14:49] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:14:49] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:14:49] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:49] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:14:49] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:49] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:14:49] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:49] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:14:49] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:49] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:14:49] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:14:50] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:14:50] Number of available HVF: 2000
#> ℹ [2026-12-02 04:14:50] Finished check
#> ℹ [2026-12-02 04:14:50] Prepare rliger layer "ligerScaleData" ...
#> ℹ [2026-12-02 04:14:50] Perform LIGER integration
#> ℹ [2026-12-02 04:14:55] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:14:55] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:14:55] Reorder clusters...
#> ℹ [2026-12-02 04:14:55] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:14:55] Perform umap nonlinear dimension reduction using LIGER (1:20)
#> ℹ [2026-12-02 04:15:02] Perform umap nonlinear dimension reduction using LIGER (1:20)
#> ℹ [2026-12-02 04:15:09] Perform umap nonlinear dimension reduction using LIGER (1:20)
#> ✔ [2026-12-02 04:15:16] LIGER integration completed
panc8_sub <- RunIntegration(
  panc8_sub,
  batch = "tech",
  integration_methods = "Harmony",
  compute_lisi = TRUE,
  lisi_label_colnames = "tech"
)
#> ◌ [2026-12-02 04:15:16] Run integration workflow...
#> ℹ [2026-12-02 04:15:16] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:15:17] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:15:17] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:17] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:17] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:17] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:17] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:17] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:18] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:18] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:18] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:18] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:18] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:15:18] Number of available HVF: 2000
#> ℹ [2026-12-02 04:15:18] Finished check
#> ℹ [2026-12-02 04:15:18] Perform `Seurat::ScaleData()`
#> ℹ [2026-12-02 04:15:18] Perform linear dimension reduction("pca")
#> ℹ [2026-12-02 04:15:19] Perform Harmony integration
#> ℹ [2026-12-02 04:15:19] Using "Harmonypca" (1:20) as input
#> ℹ [2026-12-02 04:15:19] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:15:19] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:15:20] Reorder clusters...
#> ℹ [2026-12-02 04:15:20] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:15:20] Perform umap nonlinear dimension reduction using Harmony (1:20)
#> ℹ [2026-12-02 04:15:26] Perform umap nonlinear dimension reduction using Harmony (1:20)
#> ℹ [2026-12-02 04:15:33] Perform umap nonlinear dimension reduction using Harmonypca (1:20)
#> ℹ [2026-12-02 04:15:39] Compute LISI scores from reduction "HarmonypcaUMAP2D"
#> ℹ [2026-12-02 04:15:39] Compute LISI scores from reduction "HarmonyUMAP2D"
#> ✔ [2026-12-02 04:15:39] Stored LISI scores in metadata: "HarmonypcaUMAP2D_tech_LISI" and "HarmonyUMAP2D_tech_LISI"
#> ✔ [2026-12-02 04:15:40] Harmony integration completed
IntegrationBenchmarkPlot(panc8_sub, plot_type = "box")


data("pbmcmultiome_sub", package = "scop")
pbmcmultiome_sub$batch <- rep(c("batch1", "batch2"), length.out = ncol(pbmcmultiome_sub))
pbmcmultiome_sub <- RunIntegration(
  pbmcmultiome_sub,
  batch = "batch",
  assay = "peaks",
  integration_methods = "Harmony5",
  normalization_method = "TFIDF"
)
#> ◌ [2026-12-02 04:15:40] Run integration workflow...
#> ! [2026-12-02 04:15:40] `integration_method = 'Harmony5'` is not compatible with <ChromatinAssay> in current Seurat v5 workflow. Automatically switch to "Harmony"
#> ℹ [2026-12-02 04:15:41] Split `srt_merge` into `srt_list` by "batch"
#> ℹ [2026-12-02 04:15:41] Checking a list of <Seurat>...
#> ! [2026-12-02 04:15:41] Data 1/2 of the `srt_list` is "raw_counts"
#> ℹ [2026-12-02 04:15:41] Perform `RunTFIDF()` on 1/2 of `srt_list`...
#> ℹ [2026-12-02 04:15:41] Perform `FindTopFeatures()` on 1/2 of `srt_list`...
#> ! [2026-12-02 04:15:41] Data 2/2 of the `srt_list` is "raw_counts"
#> ℹ [2026-12-02 04:15:41] Perform `RunTFIDF()` on 2/2 of `srt_list`...
#> ℹ [2026-12-02 04:15:41] Perform `FindTopFeatures()` on 2/2 of `srt_list`...
#> ℹ [2026-12-02 04:15:41] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:15:41] Number of available HVF: 2000
#> ℹ [2026-12-02 04:15:41] Finished check
#> ℹ [2026-12-02 04:15:42] `normalization_method` is "TFIDF". Use lsi workflow...
#> ℹ [2026-12-02 04:15:42] Perform linear dimension reduction("svd")
#> Running SVD
#> Scaling cell embeddings
#> ℹ [2026-12-02 04:15:42] Perform Harmony integration
#> ℹ [2026-12-02 04:15:42] Using "Harmonysvd" (2:5) as input
#> ℹ [2026-12-02 04:15:42] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:15:42] Reorder clusters...
#> ℹ [2026-12-02 04:15:42] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:15:42] Perform umap nonlinear dimension reduction using Harmony (1:4)
#> ℹ [2026-12-02 04:15:48] Perform umap nonlinear dimension reduction using Harmony (1:4)
#> ✔ [2026-12-02 04:15:54] Harmony integration completed

integration_methods <- c(
  "Uncorrected", "Seurat", "CCA", "RPCA",
  "MNN", "fastMNN", "Harmony", "Harmony5",
  "Coralysis", "LIGER", "Conos", "ComBat"
)
p_list <- list()
for (method in integration_methods) {
  panc8_sub <- RunIntegration(
    panc8_sub,
    batch = "tech",
    integration_methods = method,
    linear_reduction_dims_use = 1:50,
    nonlinear_reduction = "umap",
    RunParallelDivisiveICP_params = list(L = 10L)
  )
  p_list[[method]] <- CellDimPlot(
    panc8_sub,
    group.by = c("tech", "celltype"),
    reduction = paste0(method, "UMAP2D"),
    xlab = "", ylab = "",
    title = method,
    legend.position = "none",
    theme_use = "theme_blank"
  )
}
#> ◌ [2026-12-02 04:15:54] Run integration workflow...
#> ℹ [2026-12-02 04:15:54] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:15:55] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:15:55] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:55] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:55] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:55] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:55] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:55] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:55] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:55] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:56] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:15:56] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:15:56] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:15:56] Number of available HVF: 2000
#> ℹ [2026-12-02 04:15:56] Finished check
#> ℹ [2026-12-02 04:15:56] Perform Uncorrected integration
#> ℹ [2026-12-02 04:15:56] Perform `Seurat::ScaleData()`
#> ℹ [2026-12-02 04:15:56] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:15:57] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:15:57] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:15:57] Reorder clusters...
#> ℹ [2026-12-02 04:15:57] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:15:57] Perform umap nonlinear dimension reduction using Uncorrectedpca (1:50)
#> ℹ [2026-12-02 04:16:04] Perform umap nonlinear dimension reduction using Uncorrectedpca (1:50)
#> ℹ [2026-12-02 04:16:10] Perform umap nonlinear dimension reduction using Uncorrectedpca (1:50)
#> ✔ [2026-12-02 04:16:17] Uncorrected integration completed
#> ◌ [2026-12-02 04:16:17] Run integration workflow...
#> ℹ [2026-12-02 04:16:18] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:16:19] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:16:19] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:16:19] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:16:19] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:16:19] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:16:19] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:16:19] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:16:19] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:16:19] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:16:19] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:16:19] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:16:19] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:16:19] Number of available HVF: 2000
#> ℹ [2026-12-02 04:16:19] Finished check
#> ℹ [2026-12-02 04:16:19] Perform FindIntegrationAnchors
#> ℹ [2026-12-02 04:16:42] Perform Seurat integration
#> ℹ [2026-12-02 04:16:59] Perform ScaleData on `srt_integrated`
#> ℹ [2026-12-02 04:16:59] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:17:00] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:17:00] Reorder clusters...
#> ℹ [2026-12-02 04:17:00] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:17:00] Perform umap nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:17:07] Perform umap nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:17:14] Perform umap nonlinear dimension reduction using Seuratpca (1:50)
#> ✔ [2026-12-02 04:17:24] Seurat integration completed
#> ◌ [2026-12-02 04:17:24] Run integration workflow...
#> Splitting ‘counts’, ‘data’ layers. Not splitting . If you would like to split other layers, set in `layers` argument.
#> ℹ [2026-12-02 04:17:25] Data appears already log-normalized. Skipping `Seurat::NormalizeData()`
#> ℹ [2026-12-02 04:17:25] Perform `Seurat::FindVariableFeatures()` per batch (`HVF_source = 'separate'`)
#> ℹ [2026-12-02 04:17:25] Number of available HVF: 2000
#> ℹ [2026-12-02 04:17:25] Perform `Seurat::ScaleData()` on split layers for Seurat v5 integration
#> ℹ [2026-12-02 04:17:26] Perform PCA on split layers before `Seurat::IntegrateLayers()`
#> ℹ [2026-12-02 04:17:26] Perform Seurat v5 integration with `CCAIntegration()`
#> ℹ [2026-12-02 04:17:33] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:17:33] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:17:33] Reorder clusters...
#> ℹ [2026-12-02 04:17:33] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:17:33] Perform umap nonlinear dimension reduction using CCA (1:50)
#> ℹ [2026-12-02 04:17:40] Perform umap nonlinear dimension reduction using CCA (1:50)
#> ℹ [2026-12-02 04:17:47] Perform umap nonlinear dimension reduction using pca (1:50)
#> ✔ [2026-12-02 04:17:55] CCA integration completed
#> ◌ [2026-12-02 04:17:55] Run integration workflow...
#> Splitting ‘counts’, ‘data’ layers. Not splitting . If you would like to split other layers, set in `layers` argument.
#> ℹ [2026-12-02 04:17:56] Data appears already log-normalized. Skipping `Seurat::NormalizeData()`
#> ℹ [2026-12-02 04:17:56] Perform `Seurat::FindVariableFeatures()` per batch (`HVF_source = 'separate'`)
#> ℹ [2026-12-02 04:17:56] Number of available HVF: 2000
#> ℹ [2026-12-02 04:17:57] Perform `Seurat::ScaleData()` on split layers for Seurat v5 integration
#> ℹ [2026-12-02 04:17:57] Perform PCA on split layers before `Seurat::IntegrateLayers()`
#> ℹ [2026-12-02 04:17:58] Perform Seurat v5 integration with `RPCAIntegration()`
#> ℹ [2026-12-02 04:18:09] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:18:09] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:18:09] Reorder clusters...
#> ℹ [2026-12-02 04:18:09] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:18:09] Perform umap nonlinear dimension reduction using RPCA (1:50)
#> ℹ [2026-12-02 04:18:16] Perform umap nonlinear dimension reduction using RPCA (1:50)
#> ℹ [2026-12-02 04:18:22] Perform umap nonlinear dimension reduction using pca (1:50)
#> ✔ [2026-12-02 04:18:31] RPCA integration completed
#> ◌ [2026-12-02 04:18:31] Run integration workflow...
#> ℹ [2026-12-02 04:18:32] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:18:32] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:18:32] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:18:32] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:18:32] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:18:33] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:18:33] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:18:33] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:18:33] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:18:33] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:18:33] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:18:33] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:18:33] Number of available HVF: 2000
#> ℹ [2026-12-02 04:18:33] Finished check
#> ℹ [2026-12-02 04:18:33] Perform MNN integration
#> ℹ [2026-12-02 04:19:08] Perform ScaleData
#> ℹ [2026-12-02 04:19:08] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:19:09] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:19:09] Reorder clusters...
#> ℹ [2026-12-02 04:19:09] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:19:09] Perform umap nonlinear dimension reduction using MNNpca (1:50)
#> ℹ [2026-12-02 04:19:16] Perform umap nonlinear dimension reduction using MNNpca (1:50)
#> ℹ [2026-12-02 04:19:23] Perform umap nonlinear dimension reduction using MNNpca (1:50)
#> ✔ [2026-12-02 04:19:33] MNN integration completed
#> ◌ [2026-12-02 04:19:34] Run integration workflow...
#> ℹ [2026-12-02 04:19:35] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:19:35] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:19:35] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:19:35] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:19:36] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:19:36] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:19:36] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:19:36] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:19:36] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:19:36] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:19:36] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:19:36] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:19:36] Number of available HVF: 2000
#> ℹ [2026-12-02 04:19:36] Finished check
#> ℹ [2026-12-02 04:19:36] Perform fastMNN integration
#> ℹ [2026-12-02 04:19:40] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:19:40] Reorder clusters...
#> ℹ [2026-12-02 04:19:40] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:19:40] Perform umap nonlinear dimension reduction using fastMNN (1:50)
#> ℹ [2026-12-02 04:19:47] Perform umap nonlinear dimension reduction using fastMNN (1:50)
#> ℹ [2026-12-02 04:19:54] Perform umap nonlinear dimension reduction using fastMNN (1:50)
#> ✔ [2026-12-02 04:20:02] fastMNN integration completed
#> ◌ [2026-12-02 04:20:02] Run integration workflow...
#> ℹ [2026-12-02 04:20:03] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:20:04] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:20:04] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:04] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:05] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:05] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:05] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:05] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:05] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:05] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:05] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:05] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:05] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:20:05] Number of available HVF: 2000
#> ℹ [2026-12-02 04:20:05] Finished check
#> ℹ [2026-12-02 04:20:05] Perform `Seurat::ScaleData()`
#> ℹ [2026-12-02 04:20:05] Perform linear dimension reduction("pca")
#> ℹ [2026-12-02 04:20:06] Perform Harmony integration
#> ℹ [2026-12-02 04:20:06] Using "Harmonypca" (1:50) as input
#> ℹ [2026-12-02 04:20:06] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:20:07] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:20:07] Reorder clusters...
#> ℹ [2026-12-02 04:20:07] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:20:07] Perform umap nonlinear dimension reduction using Harmony (1:50)
#> ℹ [2026-12-02 04:20:14] Perform umap nonlinear dimension reduction using Harmony (1:50)
#> ℹ [2026-12-02 04:20:20] Perform umap nonlinear dimension reduction using Harmonypca (1:50)
#> ✔ [2026-12-02 04:20:29] Harmony integration completed
#> ◌ [2026-12-02 04:20:29] Run integration workflow...
#> Splitting ‘counts’, ‘data’ layers. Not splitting . If you would like to split other layers, set in `layers` argument.
#> ℹ [2026-12-02 04:20:30] Data appears already log-normalized. Skipping `Seurat::NormalizeData()`
#> ℹ [2026-12-02 04:20:30] Perform `Seurat::FindVariableFeatures()` per batch (`HVF_source = 'separate'`)
#> ℹ [2026-12-02 04:20:31] Number of available HVF: 2000
#> ℹ [2026-12-02 04:20:31] Perform `Seurat::ScaleData()` on split layers for Seurat v5 integration
#> ℹ [2026-12-02 04:20:31] Perform PCA on split layers before `Seurat::IntegrateLayers()`
#> ℹ [2026-12-02 04:20:32] Perform Seurat v5 integration with `HarmonyIntegration()`
#> The `features` argument is ignored by `HarmonyIntegration`.
#> This message is displayed once per session.
#> ℹ [2026-12-02 04:20:33] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:20:33] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:20:33] Reorder clusters...
#> ℹ [2026-12-02 04:20:34] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:20:34] Perform umap nonlinear dimension reduction using Harmony5 (1:50)
#> ℹ [2026-12-02 04:20:40] Perform umap nonlinear dimension reduction using Harmony5 (1:50)
#> ℹ [2026-12-02 04:20:47] Perform umap nonlinear dimension reduction using pca (1:50)
#> ✔ [2026-12-02 04:20:55] Harmony5 integration completed
#> ◌ [2026-12-02 04:20:55] Run integration workflow...
#> ℹ [2026-12-02 04:20:57] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:20:58] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:20:58] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:58] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:58] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:58] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:58] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:58] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:58] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:58] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:58] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:20:58] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:20:58] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:20:58] Number of available HVF: 2000
#> ℹ [2026-12-02 04:20:58] Finished check
#> ℹ [2026-12-02 04:20:58] Perform Coralysis integration
#> Data in `logcounts` slot already of `dgCMatrix` class...
#> 2000/2000 features remain after filtering features with only zero values.
#> 
#> Building training set...
#> No. of cells is lower or equal than the no. of 'nclusters': 200 <= 500
#> All the cells will be included and the clustering step will be skipped!
#> Found more than one class "kcca" in cache; using the first, from namespace 'kernlab'
#> Also defined by ‘flexclust’
#> Found more than one class "kcca" in cache; using the first, from namespace 'kernlab'
#> Also defined by ‘flexclust’
#> No. of cells is lower or equal than the no. of 'nclusters': 200 <= 500
#> All the cells will be included and the clustering step will be skipped!
#> No. of cells is lower or equal than the no. of 'nclusters': 200 <= 500
#> All the cells will be included and the clustering step will be skipped!
#> No. of cells is lower or equal than the no. of 'nclusters': 200 <= 500
#> All the cells will be included and the clustering step will be skipped!
#> Training set successfully built.
#> 
#> Computing cluster seed.
#> 
#> Initializing divisive ICP clustering...
#> 
  |                                                                            
  |                                                                      |   0%
  |                                                                            
  |=======                                                               |  10%
  |                                                                            
  |==============                                                        |  20%
  |                                                                            
  |=====================                                                 |  30%
  |                                                                            
  |============================                                          |  40%
  |                                                                            
  |===================================                                   |  50%
  |                                                                            
  |==========================================                            |  60%
  |                                                                            
  |=================================================                     |  70%
  |                                                                            
  |========================================================              |  80%
  |                                                                            
  |===============================================================       |  90%
  |                                                                            
  |======================================================================| 100%
#> 
#> 
#> Divisive ICP clustering completed successfully.
#> 
#> Predicting cell cluster probabilities using ICP models...
#> Prediction of cell cluster probabilities completed successfully.
#> 
#> Multi-level integration completed successfully.
#> Divisive ICP: selecting ICP tables multiple of 4
#> ℹ [2026-12-02 04:22:25] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:22:25] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:22:25] Reorder clusters...
#> ℹ [2026-12-02 04:22:25] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:22:26] Perform umap nonlinear dimension reduction using Coralysis (1:50)
#> ℹ [2026-12-02 04:22:32] Perform umap nonlinear dimension reduction using Coralysis (1:50)
#> ℹ [2026-12-02 04:22:39] Perform umap nonlinear dimension reduction using Coralysis (1:50)
#> ✔ [2026-12-02 04:22:47] Coralysis integration completed
#> ◌ [2026-12-02 04:22:47] Run integration workflow...
#> ℹ [2026-12-02 04:22:49] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:22:50] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:22:50] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:22:50] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:22:50] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:22:50] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:22:50] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:22:50] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:22:50] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:22:50] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:22:50] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:22:50] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:22:50] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:22:50] Number of available HVF: 2000
#> ℹ [2026-12-02 04:22:51] Finished check
#> ℹ [2026-12-02 04:22:51] Prepare rliger layer "ligerScaleData" ...
#> ℹ [2026-12-02 04:22:51] Perform LIGER integration
#> ℹ [2026-12-02 04:22:55] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:22:56] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:22:56] Reorder clusters...
#> ℹ [2026-12-02 04:22:56] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:22:56] Perform umap nonlinear dimension reduction using LIGER (1:20)
#> ℹ [2026-12-02 04:23:03] Perform umap nonlinear dimension reduction using LIGER (1:20)
#> ℹ [2026-12-02 04:23:10] Perform umap nonlinear dimension reduction using LIGER (1:50)
#> ✔ [2026-12-02 04:23:18] LIGER integration completed
#> ◌ [2026-12-02 04:23:18] Run integration workflow...
#> ℹ [2026-12-02 04:23:20] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:23:21] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:23:21] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:21] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:21] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:21] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:21] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:21] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:21] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:21] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:21] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:21] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:21] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:23:22] Number of available HVF: 2000
#> ℹ [2026-12-02 04:23:22] Finished check
#> ℹ [2026-12-02 04:23:22] Perform ScaleData on the data 1 ...
#> ℹ [2026-12-02 04:23:22] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:23:22] Perform ScaleData on the data 2 ...
#> ℹ [2026-12-02 04:23:22] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:23:22] Perform ScaleData on the data 3 ...
#> ℹ [2026-12-02 04:23:22] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:23:23] Perform ScaleData on the data 4 ...
#> ℹ [2026-12-02 04:23:23] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:23:23] Perform ScaleData on the data 5 ...
#> ℹ [2026-12-02 04:23:23] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:23:23]  Perform Conos integration
#> ℹ [2026-12-02 04:23:23] Conos integration using pca (1:50) as input
#> ℹ [2026-12-02 04:23:28] Adjust neighbor k from 20 to 20 for small-sample clustering
#> ℹ [2026-12-02 04:23:28] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:23:29] Reorder clusters...
#> ℹ [2026-12-02 04:23:29] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:23:29] Perform umap nonlinear dimension reduction using Conos
#> ℹ [2026-12-02 04:23:36] Perform umap nonlinear dimension reduction using Conos
#> ℹ [2026-12-02 04:23:42] Perform umap nonlinear dimension reduction using ConosUMAP2D (1:50)
#> ✔ [2026-12-02 04:23:51] Conos integration completed
#> ◌ [2026-12-02 04:23:51] Run integration workflow...
#> ℹ [2026-12-02 04:23:53] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:23:54] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:23:54] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:54] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:54] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:54] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:55] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:55] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:55] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:55] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:55] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:23:55] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:23:55] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:23:55] Number of available HVF: 2000
#> ℹ [2026-12-02 04:23:55] Finished check
#> ℹ [2026-12-02 04:23:55] Perform ComBat integration
#> Found 138 genes with uniform expression within a single batch (all zeros); these will not be adjusted for batch.
#> ℹ [2026-12-02 04:23:56] Perform `Seurat::ScaleData()`
#> ℹ [2026-12-02 04:23:56] Perform linear dimension reduction ("pca")
#> ℹ [2026-12-02 04:23:57] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:23:57] Reorder clusters...
#> ℹ [2026-12-02 04:23:57] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:23:57] Perform umap nonlinear dimension reduction using ComBatpca (1:50)
#> ℹ [2026-12-02 04:24:04] Perform umap nonlinear dimension reduction using ComBatpca (1:50)
#> ℹ [2026-12-02 04:24:11] Perform umap nonlinear dimension reduction using ComBatpca (1:50)
#> ✔ [2026-12-02 04:24:20] ComBat integration completed

# Python-backed methods prepare a scVI/scvi-tools environment and run model
# training, so keep them separate from ordinary example checks.
if (FALSE) { # \dontrun{
panc8_sub <- RunIntegration(
  panc8_sub,
  batch = "tech",
  integration_methods = "scVI",
  train_params = list(max_epochs = 2L),
  nonlinear_reduction = "umap"
)
panc8_sub <- RunIntegration(
  panc8_sub,
  batch = "tech",
  integration_methods = "scVI5",
  IntegrateLayers_params = list(max_epochs = 2L),
  nonlinear_reduction = "umap"
)
} # }

nonlinear_reductions <- c(
  "umap", "tsne", "dm", "phate",
  "pacmap", "trimap", "largevis", "fr"
)
panc8_sub <- RunIntegration(
  panc8_sub,
  batch = "tech",
  integration_methods = "Seurat",
  linear_reduction_dims_use = 1:50,
  nonlinear_reduction = nonlinear_reductions,
  nonlinear_reduction_params = list(largevis = list(n_epochs = 1000L))
)
#> ◌ [2026-12-02 04:24:20] Run integration workflow...
#> ℹ [2026-12-02 04:24:22] Split `srt_merge` into `srt_list` by "tech"
#> ℹ [2026-12-02 04:24:23] Checking a list of <Seurat>...
#> ℹ [2026-12-02 04:24:23] Data 1/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:24:23] Perform `FindVariableFeatures()` on 1/5 of `srt_list`...
#> ℹ [2026-12-02 04:24:23] Data 2/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:24:23] Perform `FindVariableFeatures()` on 2/5 of `srt_list`...
#> ℹ [2026-12-02 04:24:23] Data 3/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:24:23] Perform `FindVariableFeatures()` on 3/5 of `srt_list`...
#> ℹ [2026-12-02 04:24:23] Data 4/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:24:23] Perform `FindVariableFeatures()` on 4/5 of `srt_list`...
#> ℹ [2026-12-02 04:24:23] Data 5/5 of the `srt_list` has been log-normalized
#> ℹ [2026-12-02 04:24:23] Perform `FindVariableFeatures()` on 5/5 of `srt_list`...
#> ℹ [2026-12-02 04:24:23] Use the separate HVF from `srt_list`
#> ℹ [2026-12-02 04:24:23] Number of available HVF: 2000
#> ℹ [2026-12-02 04:24:24] Finished check
#> ℹ [2026-12-02 04:24:24] Perform FindIntegrationAnchors
#> ℹ [2026-12-02 04:25:00] Perform Seurat integration
#> ℹ [2026-12-02 04:25:56] Perform ScaleData on `srt_integrated`
#> ℹ [2026-12-02 04:25:56] Perform "pca" linear dimension reduction
#> ℹ [2026-12-02 04:25:57] Perform `Seurat::FindClusters()` with "louvain"
#> ℹ [2026-12-02 04:25:57] Reorder clusters...
#> ℹ [2026-12-02 04:25:57] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-12-02 04:25:57] Perform umap nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:26:04] Perform umap nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:26:11] Perform tsne nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:26:14] Perform tsne nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:26:19] Perform dm nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:28:24] Perform dm nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:28:25] Perform phate nonlinear dimension reduction using Seuratpca (1:50)
#> ◌ [2026-12-02 04:28:28] Preparing python environment...
#> ℹ [2026-12-02 04:28:28] Environment name: 'scprep_env' and python version: 3.10-1
#> ℹ [2026-12-02 04:28:28] Auto-detecting conda-compatible environment manager...
#> ℹ [2026-12-02 04:28:28] Using micromamba executable: '/home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba'
#> ℹ [2026-12-02 04:28:28] Creating Python environment with python "3.10-1" using micromamba...
#> ℹ [2026-12-02 04:28:28] Skipping conda Terms of Service acceptance for micromamba.
#> + /home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba 'create' '--yes' '--name' 'scprep_env' 'python=3.10-1' 'pip' 'setuptools<81' 'wheel' '--quiet' '-c' 'conda-forge'
#> ✔ [2026-12-02 04:28:31] Environment created successfully: '/home/runner/work/_temp/pkgdown-python/envs/scprep_env'
#> ℹ [2026-12-02 04:28:31] 13 requirements to check, 3 conda requirements and 10 pip requirements
#> ℹ [2026-12-02 04:28:31] Checking 3 conda requirements
#> ℹ [2026-12-02 04:28:31] Installing 3 packages into environment: 'scprep_env' using micromamba
#> ℹ [2026-12-02 04:28:31] Installing packages via micromamba...
#> ℹ [2026-12-02 04:28:31] Using channel: "conda-forge"
#> ℹ [2026-12-02 04:28:31] Installing 3 packages...
#> + /home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba 'install' '--yes' '--name' 'scprep_env' '-c' 'conda-forge' 'leidenalg=0.10.2' 'tbb=2022.2.0' 'python-igraph=0.11.9'
#> Using Cached Shard Index for conda-forge/linux-64                                                   ✔ Done
#> Using Cached Shard Index for conda-forge/noarch                                                     ✔ Done
#> Fetching and Parsing Packages' Shards                                                           ⧖ Starting
#> Fetching and Parsing Packages' Shards                                                     ✔ Done (0.2 sec)
#> 
#> Pinned packages:
#> 
#>   - python=3.10
#> 
#> Resolving Environment                                                                           ⧖ Starting
#> Resolving Environment                                                                     ✔ Done (0.3 sec)
#> 
#> Transaction
#> 
#>   Prefix: /home/runner/work/_temp/pkgdown-python/envs/scprep_env
#> 
#>   Updating specs:
#> 
#>    - leidenalg=0.10.2
#>    - tbb=2022.2.0
#>    - python-igraph=0.11.9
#> 
#> 
#>   Package           Version  Build                  Channel           Size
#> ────────────────────────────────────────────────────────────────────────────
#>   Install:
#> ────────────────────────────────────────────────────────────────────────────
#> 
#>   + arpack            3.9.1  nompi_hf03ea27_102     conda-forge     Cached
#>   + glpk                5.0  h445213a_0             conda-forge     Cached
#>   + gmp               6.3.0  hfd2156b_3             conda-forge     Cached
#>   + igraph          0.10.16  hfe3e89f_1             conda-forge     Cached
#>   + leidenalg        0.10.2  py310hea6c23e_1        conda-forge     Cached
#>   + libblas          3.11.0  12_h4a7cf45_openblas   conda-forge     Cached
#>   + libgfortran      16.2.0  h69a702a_7             conda-forge     Cached
#>   + libgfortran5     16.2.0  h6b99dfc_7             conda-forge     Cached
#>   + libhwloc         2.12.1  default_hafda6a7_1003  conda-forge     Cached
#>   + libiconv           1.18  h0cb94f2_3             conda-forge     Cached
#>   + liblapack        3.11.0  12_h47877c9_openblas   conda-forge     Cached
#>   + libleidenalg     0.11.1  h00ab1b0_0             conda-forge     Cached
#>   + libopenblas      0.3.34  pthreads_hf13c14d_2    conda-forge     Cached
#>   + libstdcxx        16.2.0  h934c35e_7             conda-forge     Cached
#>   + libstdcxx-ng     16.2.0  hdf11a46_7             conda-forge     Cached
#>   + libxml2          2.15.4  ha7a5771_2             conda-forge     Cached
#>   + libxml2-16       2.15.4  hbdfff7e_2             conda-forge     Cached
#>   + libxml2-devel    2.15.4  ha7a5771_2             conda-forge     Cached
#>   + python-igraph    0.11.9  py310hea6c23e_3        conda-forge     Cached
#>   + python_abi         3.10  9_cp310                conda-forge     Cached
#>   + tbb            2022.2.0  hb60516a_1             conda-forge     Cached
#>   + texttable         1.7.0  pyhd8ed1ab_1           conda-forge     Cached
#> 
#>   Summary:
#> 
#>   Install: 22 packages
#> 
#>   Total download: 0 B
#> 
#> ─────────────────────────────────────────────────warning  libmamba Security Warning: This transaction includes executing package scripts (pre/post-link/unlink) if present. These scripts can contain arbitrary code. Please ensure you trust the package sources.
#> ───────────────────────────
#> 
#> 
#> 
#> Transaction starting
#> Linking libstdcxx-16.2.0-h934c35e_7
#> Linking libiconv-1.18-h0cb94f2_3
#> Linking libgfortran5-16.2.0-h6b99dfc_7
#> Linking gmp-6.3.0-hfd2156b_3
#> Linking libstdcxx-ng-16.2.0-hdf11a46_7
#> Linking libxml2-16-2.15.4-hbdfff7e_2
#> Linking libgfortran-16.2.0-h69a702a_7
#> Linking glpk-5.0-h445213a_0
#> Linking libxml2-2.15.4-ha7a5771_2
#> Linking libopenblas-0.3.34-pthreads_hf13c14d_2
#> Linking libhwloc-2.12.1-default_hafda6a7_1003
#> Linking libxml2-devel-2.15.4-ha7a5771_2
#> Linking libblas-3.11.0-12_h4a7cf45_openblas
#> Linking tbb-2022.2.0-hb60516a_1
#> Linking liblapack-3.11.0-12_h47877c9_openblas
#> Linking arpack-3.9.1-nompi_hf03ea27_102
#> Linking igraph-0.10.16-hfe3e89f_1
#> Linking libleidenalg-0.11.1-h00ab1b0_0
#> Linking python_abi-3.10-9_cp310
#> Linking texttable-1.7.0-pyhd8ed1ab_1
#> Linking python-igraph-0.11.9-py310hea6c23e_3
#> Linking leidenalg-0.10.2-py310hea6c23e_1
#> 
#> Transaction finished
#> 
#> ✔ [2026-12-02 04:28:33] micromamba installation completed successfully
#> ℹ [2026-12-02 04:28:33] Checking 12 requirements using uv
#> ℹ [2026-12-02 04:28:33] Installing 12 packages into environment: 'scprep_env' using micromamba
#> ℹ [2026-12-02 04:28:33] Installing packages via uv...
#> + /home/runner/work/_temp/pkgdown-python/envs/scop_env/bin/uv 'pip' 'install' '--python' '/home/runner/work/_temp/pkgdown-python/envs/scprep_env/bin/python3.10' '--force-reinstall' 'setuptools<81' 'matplotlib==3.10.8' 'numba==0.66.0' 'llvmlite==0.48.0' 'numpy==1.26.4' 'packaging>=24.0' 'pandas==2.0.3' 'scikit-learn==1.7.0' 'scipy==1.15.3' 'phate==1.0.11' 'leidenalg==0.10.2' 'igraph==0.11.9'
#> Using Python 3.10.1 environment at: /home/runner/work/_temp/pkgdown-python/envs/scprep_env
#> Resolved 35 packages in 151ms
#> Downloading pygsp (1.8MiB)
#> Downloading pandas (11.7MiB)
#>  Downloaded pygsp
#>  Downloaded pandas
#> Prepared 35 packages in 253ms
#> Uninstalled 5 packages in 15ms
#> Installed 35 packages in 74ms
#>  + cloudpickle==3.1.3
#>  + contourpy==1.3.2
#>  + cycler==0.12.1
#>  + decorator==5.3.2
#>  + deprecated==1.3.1
#>  + fonttools==4.65.0
#>  + future==1.0.0
#>  + graphtools==2.1.0
#>  - igraph==0.11.9 (from file:///home/conda/feedstock_root/build_artifacts/python-igraph_1761728289959/work)
#>  + igraph==0.11.9
#>  + joblib==1.6.0
#>  + kiwisolver==1.5.1
#>  - leidenalg==0.10.2 (from file:///home/conda/feedstock_root/build_artifacts/leidenalg_1756310397572/work)
#>  + leidenalg==0.10.2
#>  + llvmlite==0.48.0
#>  + matplotlib==3.10.8
#>  + numba==0.66.0
#>  + numpy==1.26.4
#>  - packaging==26.4 (from file:///home/conda/feedstock_root/build_artifacts/bld/rattler-build_packaging_hc364b38_1795582404/work)
#>  + packaging==26.4
#>  + pandas==2.0.3
#>  + phate==1.0.11
#>  + pillow==12.3.0
#>  + pygsp==0.6.1
#>  + pyparsing==3.3.3
#>  + python-dateutil==3.0.0
#>  + pytz==2026.6
#>  + s-gd2==1.8.1
#>  + scikit-learn==1.7.0
#>  + scipy==1.15.3
#>  + scprep==1.2.3
#>  ~ setuptools==80.10.2
#>  + six==1.17.0
#>  + tasklogger==1.2.0
#>  - texttable==1.7.0 (from file:///home/conda/feedstock_root/build_artifacts/texttable_1734145585512/work)
#>  + texttable==1.7.4
#>  + threadpoolctl==3.8.0
#>  + tzdata==2026.6
#>  + wrapt==2.5.2
#> ✔ [2026-12-02 04:28:34] uv installation completed
#> + /home/runner/work/_temp/pkgdown-python/envs/scprep_env/bin/python3.10 -m pip check
#> No broken requirements found.
#> ✔ [2026-12-02 04:28:36] Python environment ready
#> ✔                       Until next loading, the environment will be cached
#> Environment manager config:
#>  Manager:       micromamba
#>  Executable:    /home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba
#>  Environment:   /home/runner/work/_temp/pkgdown-python/envs/scprep_env
#> Python config:
#>  python:        /home/runner/work/_temp/pkgdown-python/envs/scprep_env/bin/python3.10
#>  version:       Python 3.10.1
#> 
#> ℹ [2026-12-02 04:28:48] Perform phate nonlinear dimension reduction using Seuratpca (1:50)
#> ◌ [2026-12-02 04:28:52] Preparing python environment...
#> ℹ [2026-12-02 04:28:52] Environment name: 'scprep_env' and python version: 3.10-1
#> ℹ [2026-12-02 04:28:52] Auto-detecting conda-compatible environment manager...
#> ℹ [2026-12-02 04:28:52] Using micromamba executable: '/home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba'
#> ℹ [2026-12-02 04:28:52] Using existing environment: '/home/runner/work/_temp/pkgdown-python/envs/scprep_env'
#> ℹ [2026-12-02 04:28:52] 13 requirements to check, 3 conda requirements and 10 pip requirements
#> ℹ [2026-12-02 04:28:52] Checking 3 conda requirements
#> ℹ [2026-12-02 04:28:53] Checking 12 requirements using uv
#> + /home/runner/work/_temp/pkgdown-python/envs/scprep_env/bin/python3.10 -m pip check
#> No broken requirements found.
#> ✔ [2026-12-02 04:28:55] Python environment ready
#> ✔                       Until next loading, the environment will be cached
#> Environment manager config:
#>  Manager:       micromamba
#>  Executable:    /home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba
#>  Environment:   /home/runner/work/_temp/pkgdown-python/envs/scprep_env
#> Python config:
#>  python:        /home/runner/work/_temp/pkgdown-python/envs/scprep_env/bin/python3.10
#>  version:       Python 3.10.1
#> 
#> ℹ [2026-12-02 04:29:07] Perform pacmap nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:29:07] Perform pacmap nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:29:08] Perform trimap nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:29:08] Perform trimap nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:29:09] Perform largevis nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:29:18] Perform largevis nonlinear dimension reduction using Seuratpca (1:50)
#> ℹ [2026-12-02 04:29:27] Perform fr nonlinear dimension reduction using Seurat_SNN
#> ℹ [2026-12-02 04:29:28] Perform fr nonlinear dimension reduction using Seurat_SNN
#> ℹ [2026-12-02 04:29:31] Perform umap nonlinear dimension reduction using Seuratpca (1:50)
#> ✔ [2026-12-02 04:29:51] Seurat integration completed
for (nr in nonlinear_reductions) {
  print(
    CellDimPlot(
      panc8_sub,
      group.by = c("tech", "celltype"),
      reduction = paste0("Seurat", nr, "2D"),
      xlab = "", ylab = "", title = nr,
      legend.position = "none", theme_use = "theme_blank"
    )
  )
}







```
