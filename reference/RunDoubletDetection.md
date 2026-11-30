# Run doublet-calling with DoubletDetection

Run doublet-calling with DoubletDetection

## Usage

``` r
RunDoubletDetection(
  object,
  assay = "RNA",
  db_rate = ncol(srt)/1000 * 0.01,
  cores = 1,
  data_type = NULL,
  verbose = TRUE,
  srt = NULL,
  ...
)
```

## Arguments

- object:

  A `Seurat` object.

- assay:

  Assay used for doublet calling.

- db_rate:

  Expected doublet rate.

- cores:

  The number of CPU cores to use for `doubletdetection`.

- data_type:

  Optional
  [CheckDataType](https://mengxu98.github.io/scop/reference/CheckDataType.md)
  result, used internally to avoid rescanning the count matrix.

- verbose:

  Whether to print messages.

- srt:

  Deprecated alias for `object`; supply exactly one of the two. It will
  be removed in scop 1.0.0.

- ...:

  Arguments passed to other functions.

## Examples

``` r
PrepareEnv(modules = "doubletdetection")
#> ◌ [2026-11-30 10:40:50] Preparing python environment...
#> ℹ [2026-11-30 10:40:50] Environment name: scop_env and python version: 3.10-1
#> ℹ [2026-11-30 10:40:50] Auto-detecting conda-compatible environment manager...
#> ℹ [2026-11-30 10:40:50] Using micromamba executable: /home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba
#> ℹ [2026-11-30 10:40:50] Using existing environment: /home/runner/work/_temp/pkgdown-python/envs/scop_env
#> ℹ [2026-11-30 10:40:50] 14 requirements to check, 3 conda requirements and 11 pip requirements
#> ℹ [2026-11-30 10:40:50] Checking 3 conda requirements
#> ℹ [2026-11-30 10:40:51] Checking 13 requirements using uv
#> + /home/runner/work/_temp/pkgdown-python/envs/scop_env/bin/python3.10 -m pip check
#> ✔ [2026-11-30 10:40:54] Python environment ready
#> ✔                       Until next loading, the environment will be cached
#> Environment manager config:
#>  Manager:       micromamba
#>  Executable:    /home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba
#>  Environment:   /home/runner/work/_temp/pkgdown-python/envs/scop_env
#> Python config:
#>  python:        /home/runner/work/_temp/pkgdown-python/envs/scop_env/bin/python3.10
#>  version:       Python 3.10.1
data(pancreas_sub)
pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#> ℹ [2026-11-30 10:40:56] Start standard processing workflow...
#> ℹ [2026-11-30 10:40:56] Checking a list of <Seurat>...
#> ! [2026-11-30 10:40:56] Data 1/1 of the `srt_list` is "unknown"
#> ℹ [2026-11-30 10:40:56] Perform `NormalizeData()` with `normalization.method = 'LogNormalize'` on 1/1 of `srt_list`...
#> ℹ [2026-11-30 10:40:56] Perform `FindVariableFeatures()` on 1/1 of `srt_list`...
#> ℹ [2026-11-30 10:40:57] Use the separate HVF from `srt_list`
#> ℹ [2026-11-30 10:40:57] Number of available HVF: 2000
#> ℹ [2026-11-30 10:40:57] Finished check
#> ℹ [2026-11-30 10:40:57] Perform `ScaleData()`
#> ℹ [2026-11-30 10:40:57] Perform pca linear dimension reduction
#> ℹ [2026-11-30 10:40:57] Use stored estimated dimensions 1:23 for Standardpca
#> ℹ [2026-11-30 10:40:57] Perform `Seurat::FindClusters()` with `cluster_algorithm = 'louvain'` and `cluster_resolution = 0.6`
#> ℹ [2026-11-30 10:40:58] Reorder clusters...
#> ℹ [2026-11-30 10:40:58] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-11-30 10:40:58] Perform umap nonlinear dimension reduction
#> ✔ [2026-11-30 10:41:06] Standard processing workflow completed
pancreas_sub <- RunDoubletDetection(pancreas_sub)
#> ℹ [2026-11-30 10:41:06] Running DoubletDetection
#> ✔ [2026-11-30 10:41:06] Python environment completed
#> ✔                       Until next loading, the environment will be cached
#> ℹ [2026-11-30 10:41:07] Data type is raw counts
#> ℹ [2026-11-30 10:41:07] Checking 1 package in environment: scop_env
#> ℹ [2026-11-30 10:41:07] Retrieving package list for environment: scop_env
#> ℹ [2026-11-30 10:41:08] Found 102 packages installed
#> ✔ [2026-11-30 10:41:08] doubletdetection == 4.3.0.post1
#> ℹ [2026-11-30 10:41:08] Checking 1 package in environment: scop_env
#> ℹ [2026-11-30 10:41:08] Retrieving package list for environment: scop_env
#> ℹ [2026-11-30 10:41:09] Found 102 packages installed
#> ✔ [2026-11-30 10:41:09] louvain == 0.8.2
#> ! [2026-11-30 10:41:28] Found 1 cells with unexpected DoubletDetection labels; setting to "doublet"
#> ✔ [2026-11-30 10:41:28] DoubletDetection doublet calling completed
CellDimPlot(
  pancreas_sub,
  reduction = "umap",
  group.by = "db.DoubletDetection_class"
)


FeatureDimPlot(
  pancreas_sub,
  reduction = "umap",
  features = "db.DoubletDetection_score"
)
```
