# Run doublet-calling with Scrublet

Run doublet-calling with Scrublet

## Usage

``` r
RunScrublet(
  object,
  assay = "RNA",
  db_rate = ncol(srt)/1000 * 0.01,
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
PrepareEnv(modules = "scrublet")
#> ◌ [2026-11-30 11:08:58] Preparing python environment...
#> ℹ [2026-11-30 11:08:58] Environment name: scop_env and python version: 3.10-1
#> ℹ [2026-11-30 11:08:58] Auto-detecting conda-compatible environment manager...
#> ℹ [2026-11-30 11:08:58] Using micromamba executable: /home/runner/.cache/R/scop/micromamba/linux-64/bin/micromamba
#> ℹ [2026-11-30 11:08:58] Using existing environment: /home/runner/work/_temp/pkgdown-python/envs/scop_env
#> ℹ [2026-11-30 11:08:58] 13 requirements to check, 3 conda requirements and 10 pip requirements
#> ℹ [2026-11-30 11:08:58] Checking 3 conda requirements
#> ℹ [2026-11-30 11:08:59] Checking 12 requirements using uv
#> + /home/runner/work/_temp/pkgdown-python/envs/scop_env/bin/python3.10 -m pip check
#> ✔ [2026-11-30 11:09:02] Python environment ready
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
#> ℹ [2026-11-30 11:09:02] Start standard processing workflow...
#> ℹ [2026-11-30 11:09:02] Checking a list of <Seurat>...
#> ! [2026-11-30 11:09:02] Data 1/1 of the `srt_list` is "unknown"
#> ℹ [2026-11-30 11:09:02] Perform `NormalizeData()` with `normalization.method = 'LogNormalize'` on 1/1 of `srt_list`...
#> ℹ [2026-11-30 11:09:02] Perform `FindVariableFeatures()` on 1/1 of `srt_list`...
#> ℹ [2026-11-30 11:09:02] Use the separate HVF from `srt_list`
#> ℹ [2026-11-30 11:09:02] Number of available HVF: 2000
#> ℹ [2026-11-30 11:09:02] Finished check
#> ℹ [2026-11-30 11:09:02] Perform `ScaleData()`
#> ℹ [2026-11-30 11:09:02] Perform pca linear dimension reduction
#> ℹ [2026-11-30 11:09:03] Use stored estimated dimensions 1:23 for Standardpca
#> ℹ [2026-11-30 11:09:03] Perform `Seurat::FindClusters()` with `cluster_algorithm = 'louvain'` and `cluster_resolution = 0.6`
#> ℹ [2026-11-30 11:09:03] Reorder clusters...
#> ℹ [2026-11-30 11:09:03] Skip `log1p()` because `layer = data` is not "counts"
#> ℹ [2026-11-30 11:09:03] Perform umap nonlinear dimension reduction
#> ✔ [2026-11-30 11:09:13] Standard processing workflow completed
pancreas_sub <- RunScrublet(pancreas_sub)
#> ℹ [2026-11-30 11:09:13] Running Scrublet
#> ✔ [2026-11-30 11:09:13] Python environment completed
#> ✔                       Until next loading, the environment will be cached
#> ℹ [2026-11-30 11:09:13] Data type is raw counts
#> ✔ [2026-11-30 11:09:15] Scrublet doublet calling completed
CellDimPlot(
  pancreas_sub,
  reduction = "umap",
  group.by = "db.Scrublet_class"
)


FeatureDimPlot(
  pancreas_sub,
  reduction = "umap",
  features = "db.Scrublet_score"
)
```
