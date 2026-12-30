# scop: Single-cell and Spatial omics analysis pipeline

<!-- badges: start -->

[![version](https://img.shields.io/github/r-package/v/mengxu98/scop?label=version&color=blue)](https://github.com/mengxu98/scop/blob/main/DESCRIPTION) [![R-CMD-check](https://github.com/mengxu98/scop/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mengxu98/scop/actions/workflows/R-CMD-check.yaml) [![Code coverage](https://codecov.io/gh/mengxu98/scop/branch/main/graph/badge.svg)](https://app.codecov.io/gh/mengxu98/scop) [![pkgdown](https://github.com/mengxu98/scop/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/mengxu98/scop/actions/workflows/pkgdown.yaml) [![stars](https://img.shields.io/github/stars/mengxu98/scop?style=flat&logo=github)](https://github.com/mengxu98/scop) [![issues](https://img.shields.io/github/issues/mengxu98/scop?color=%23ff0000)](https://github.com/mengxu98/scop/issues) [![issues-closed](https://img.shields.io/github/issues-closed/mengxu98/scop?color=brightgreen)](https://github.com/mengxu98/scop/issues?q=is%3Aissue+is%3Aclosed) [![license](https://img.shields.io/github/license/mengxu98/scop?color=%23bd0000)](https://github.com/mengxu98/scop/blob/main/LICENSE.md)

<!-- badges: end -->

## **Introduction**
[scop](https://github.com/mengxu98/scop) is an *R* package for comprehensive single-cell and spatial omics analysis, providing modular workflows for analyzing, integrating, visualizing, and interactively exploring single-cell and spatial omics data.

> Documentation: https://mengxu98.github.io/scop/
>
> Function reference and examples: https://mengxu98.github.io/scop/reference/
>
> Changelog: https://mengxu98.github.io/scop/news/index.html

- Integrated quality control methods for single-cell RNA-seq and single-cell ATAC-seq, including cell cycle analysis: Seurat gene-set scoring, [scran::cyclone](https://bioconductor.org/packages/release/bioc/html/scran.html), and [tricycle](https://bioconductor.org/packages/release/bioc/html/tricycle.html) for discrete or continuous cell cycle state estimation, doublet detection methods ([scDblFinder](https://github.com/plger/scDblFinder), [scds](https://github.com/kostkalab/scds), [Scrublet](https://github.com/swolock/scrublet), [DoubletDetection](https://github.com/JonathanShor/DoubletDetection)) and ambient RNA decontamination via [decontX](https://github.com/campbio/decontX).
- Pipelines embedded with multiple methods for normalization, highly variable feature selection, feature reduction (PCA, ICA, NMF, MDS, [GLMPCA](https://github.com/willtownes/glmpca), [UMAP](https://github.com/lmcinnes/umap), [TriMap](https://github.com/eamid/trimap), [LargeVis](https://github.com/lferry007/LargeVis), [PaCMAP](https://github.com/YingfanWang/PaCMAP), [PHATE](https://github.com/KrishnaswamyLab/PHATE), [DM](https://bioconductor.org/packages/release/bioc/html/destiny.html), FR), and cell population identification, including optional [scran](https://bioconductor.org/packages/release/bioc/html/scran.html)-based deconvolution normalization and HVF modeling.
- Pipelines embedded with multiple integration methods for scRNA-seq data, including Uncorrected, [Seurat](https://github.com/satijalab/seurat) CCA/RPCA workflows, [scVI](https://github.com/scverse/scvi-tools), [MNN](http://www.bioconductor.org/packages/release/bioc/html/batchelor.html), [fastMNN](http://www.bioconductor.org/packages/release/bioc/html/batchelor.html), [Harmony](https://github.com/immunogenomics/harmony), [Scanorama](https://github.com/brianhie/scanorama), [BBKNN](https://github.com/Teichlab/bbknn), [CSS](https://github.com/quadbiolab/simspec), [Coralysis](https://github.com/elolab/Coralysis), [LIGER](https://github.com/welch-lab/liger), [Conos](https://github.com/kharchenkolab/conos), and [ComBat](https://bioconductor.org/packages/release/bioc/html/sva.html).
- Pipelines embedded with RNA + ATAC and multimodal integration methods, including Seurat v5 integration, WNN-based integration, [GLUE](https://github.com/gao-lab/GLUE), [MultiMAP](https://github.com/Teichlab/MultiMAP), and cross-modality co-embedding workflows.
- Multiple methods for automatic annotation of single-cell data ([CellTypist](https://github.com/Teichlab/celltypist), [SciBet](https://github.com/PaulingLiu/scibet), [SingleR](https://github.com/dviraran/SingleR), [Scmap](https://github.com/hemberg-lab/scmap), KNNPredict), significance-based hierarchical clustering with [CHOIR](https://github.com/immunogenomics/CHOIR), and methods for projection between single-cell datasets (CSSMap, PCAMap, SeuratMap, [SymphonyMap](https://github.com/immunogenomics/symphony)).
- Bulk transcriptomics and cellular composition workflows, including differential expression via [DESeq2](https://bioconductor.org/packages/release/bioc/html/DESeq2.html), [edgeR](https://bioconductor.org/packages/release/bioc/html/edgeR.html), [limma-voom](https://bioconductor.org/packages/release/bioc/html/limma.html), and [dream](https://bioconductor.org/packages/release/bioc/html/variancePartition.html), deconvolution via [MuSiC](https://github.com/xuranw/MuSiC), [BisqueRNA](https://cran.r-project.org/package=BisqueRNA), [BayesPrism](https://github.com/Danko-Lab/BayesPrism), and [Cell2location](https://github.com/BayraktarLab/cell2location), cell-type-specific differential expression via [TOAST](https://bioconductor.org/packages/release/bioc/html/TOAST.html), and composition analysis with [Milo](https://bioconductor.org/packages/release/bioc/html/miloR.html), [propeller](https://bioconductor.org/packages/release/bioc/html/speckle.html), [scCODA](https://github.com/theislab/scCODA), permutation-based tests, and [scProportionTest](https://github.com/rpolicastro/scProportionTest).
- Multiple single-cell downstream analyses:
  - Differential expression and perturbation analysis: identification of differential features, expressed marker identification, rare-cell population detection with [RareQ](https://github.com/xiaolab-xjtu/RareQ), phenotype-associated cell selection with [Scissor](https://github.com/sunduanchen/Scissor), feature-weight phenotype scoring with [FWP](https://github.com/jumphone/FWP), network comparison with [scTenifoldNet](https://github.com/cailab-tamu/scTenifoldNet), and in-silico perturbation analysis with [scTenifoldKnk 2.0](https://github.com/cailab-tamu/scTenifoldKnk).
  - Enrichment, and functional scoring: over-representation analysis, [GSEA](https://www.gsea-msigdb.org/gsea/index.jsp) analysis, [GSVA](https://github.com/rcastelo/GSVA), [AUCell](https://bioconductor.org/packages/release/bioc/html/AUCell.html), [UCell](https://github.com/carmonalab/UCell), metabolic pathway activity inference via [scMetabolism](https://github.com/wu-yc/scMetabolism), and metabolic flux estimation via [scFEA](https://github.com/changwn/scFEA).
  - Gene regulatory network inference through `RunGRN(methods = ...)`, with `GetGRN` and `GRNPlot` for native evidence, network layers, and visualization. The unified interface includes transcriptomic and paired multiome methods. Transcription factor activity workflows include [DoRothEA](https://github.com/saezlab/dorothea), [SCENIC](https://github.com/aertslab/SCENIC), [SCENIC+](https://github.com/aertslab/scenicplus), and [cisTarget](https://github.com/aertslab/RcisTarget).
  - Infer copy number changes with [CopyKAT](https://github.com/navinlabcode/copykat), [inferCNV](https://github.com/broadinstitute/infercnv), [SCEVAN](https://github.com/AntonioDeFalco/SCEVAN), [fastCNV](https://github.com/must-bioinfo/fastCNV), or [Numbat](https://github.com/kharchenkolab/numbat). [RunCNV](https://mengxu98.github.io/scop/reference/RunCNV.html) can retain only cell summaries and window annotations. Keep the matrix for heatmaps and trees with [CNVPlot](https://mengxu98.github.io/scop/reference/CNVPlot.html).
  - Score the tumor microenvironment with [ESTIMATE](https://github.com/mengxu98/estimate).
  - Cellular potency: [CytoTRACE 2](https://github.com/digitalcytometry/cytotrace2) and a [FitDevo-inspired score](https://mengxu98.github.io/scop/reference/RunFitDevo.html) for predicting cellular differentiation potential.
  - RNA velocity: [RNA velocity](https://github.com/theislab/scvelo), [Cell2fate](https://github.com/petruccigroup/cell2fate), [PAGA](https://github.com/theislab/paga), [Palantir](https://github.com/dpeerlab/Palantir), [CellRank](https://github.com/theislab/cellrank), [WOT](https://github.com/broadinstitute/wot).
  - Trajectory inference: [Slingshot](https://bioconductor.org/packages/release/bioc/html/slingshot.html), [Monocle2](https://github.com/mengxu98/monocle), [Monocle3](https://github.com/cole-trapnell-lab/monocle3), developmental direction inference with [VECTOR](https://github.com/jumphone/Vector), and identification of dynamic features.
  - Cell-cell communication: [CellChat](https://github.com/jinworks/CellChat), spatially constrained [SpatialCellChat](https://github.com/jinworks/SpatialCellChat), [CellphoneDB](https://github.com/ventolab/CellphoneDB), [NicheNet](https://github.com/saeyslab/nichenetr), [MultiNicheNet](https://github.com/saeyslab/multinichenetr), and [LIANA](https://github.com/saezlab/liana).
  - Cellular composition analysis: differential abundance and proportion testing across conditions.
- Spatial analysis: modular domain ([Banksy](https://github.com/prabhakarlab/Banksy), [BayesSpace](https://github.com/edward130603/BayesSpace), [PRECAST](https://github.com/feiyoung/PRECAST)), feature, neighborhood, integration, deconvolution ([SPOTlight](https://github.com/MarcElosua/SPOTlight), [SpaNorm](https://github.com/sdtemple/SpaNorm), [CARDspa](https://github.com/yelabucsf/CARD)), spot QC ([SpotSweeper](https://github.com/pfizer-opensource/SpotSweeper)), and [SpatialCellChat](https://github.com/jinworks/SpatialCellChat) communication workflows; native spatial networks and cell-boundary visualization; and a lightweight bridge to [Giotto](https://github.com/drieslab/Giotto) without wrapping its full framework.
- Method comparison on held-out data with task-specific controls, reproducible splits, tuning, diagnostics and offline reports.
- High-quality data visualization methods.
- Fast deployment of single-cell data into SCExplorer, a [shiny](https://shiny.rstudio.com/) app that provides an interactive visualization interface.

## **Table of Contents**

- [scop: Single-cell and Spatial omics analysis pipeline](#scop-single-cell-and-spatial-omics-analysis-pipeline)
  - [Introduction](#introduction)
  - [Table of Contents](#table-of-contents)
  - [Credits](#credits)
  - [Installation](#installation)
    - [R requirement](#r-requirement)
    - [Installing from GitHub](#installing-from-github)
    - [Python environment](#python-environment)
  - [Method comparison](#method-comparison)
  - [Pipeline](#pipeline)
    - [Data exploration](#data-exploration)
    - [Quality control](#quality-control)
    - [Integration pipeline](#integration-pipeline)
    - [Cell annotation](#cell-annotation)
      - [Cell projection between single-cell datasets](#cell-projection-between-single-cell-datasets)
      - [Cell annotation using bulk RNA-seq datasets](#cell-annotation-using-bulk-rna-seq-datasets)
      - [Cell annotation using single-cell datasets](#cell-annotation-using-single-cell-datasets)
    - [Cellular potency](#cellular-potency)
      - [CytoTRACE 2](#cytotrace-2)
    - [Trajectory inference](#trajectory-inference)
      - [RNA Velocity analysis](#rna-velocity-analysis)
      - [PAGA](#paga)
      - [Slingshot](#slingshot)
      - [Monocle3](#monocle3)
    - [Dynamic features](#dynamic-features)
    - [Differential expression analysis](#differential-expression-analysis)
    - [Enrichment analysis](#enrichment-analysis)
      - [Over-representation](#over-representation)
      - [GSEA](#gsea)
    - [Unified RNA gene regulatory networks](https://mengxu98.github.io/scop/articles/grn-framework.html)
    - [Layered networks from paired RNA and ATAC](https://mengxu98.github.io/scop/articles/grn-multiome.html)
    - [Gene regulatory network analysis with SCENIC (optional recipe)](https://mengxu98.github.io/scop/articles/reproduce-pancreatic-endocrinogenesis.html#infer-tf-links-and-regulatory-activity)
    - [Interactive data visualization with SCExplorer](#interactive-data-visualization-with-scexplorer)
    - [Other visualization examples](#other-visualization-examples)

## **Credits**

The [scop](https://github.com/mengxu98/scop) package is developed based on the [SCP](https://github.com/zhanghao-njmu/SCP) package, with the following major improvements:

1. Compatibility: full support for [Seurat v5](https://github.com/satijalab/seurat).
2. Stability: compatibility repairs and automated package checks. Optional backends require separate runtime validation; a successful package check does not establish that every backend has executed.
3. Usability: the *Python* environment setup workflow has been improved, with support for conda-compatible managers including conda, mamba, and micromamba; standardized console messages via `thisutils::log_message` for consistent, readable function outputs.
4. Performance: a new parallel framework has been developed based on `thisutils::parallelize_fun`, providing a consistent experience across *Linux*, *macOS*, and *Windows*.
5. Functionality: more analysis methods have been added.

## **Installation**

### **R requirement**

-   R \>= 4.1.0
-   Seurat \>= 5.0.0 and SeuratObject \>= 5.0.1

### **Installing from GitHub**

Start a fresh R session and install `scop` with its dependencies.

```r
if (!requireNamespace("pak", quietly = TRUE)) {
  install.packages("pak")
}
pak::pkg_install("mengxu98/scop")
library(scop)
```

The [thismatrix](https://github.com/mengxu98/thismatrix) package provides
disk-backed sparse matrices for RNA and ATAC workflows. The GitHub installation
resolves it automatically. For development, `renv::restore()` uses the package
revisions recorded in `renv.lock`.

### **Python environment**

To run functions such as `RunPAGA()`, `RunSCVELO()`, [scop](https://github.com/mengxu98/scop) requires a conda-compatible environment manager ([conda](https://docs.conda.io/en/latest/miniconda.html), [mamba](https://mamba.readthedocs.io/), or [micromamba](https://mamba.readthedocs.io/en/latest/user_guide/micromamba.html)) to create a separate environment. The default environment name is `"scop_env"`. You can specify the environment name for scop by setting `options(scop_envname = "new_name")`.

Now, you can run `PrepareEnv()` to create the python environment for [scop](https://github.com/mengxu98/scop). If no conda-compatible executable is found, it will automatically download and install miniconda. If you explicitly request `conda = "micromamba"` and micromamba is not available on `PATH`, [scop](https://github.com/mengxu98/scop) downloads a package-managed micromamba automatically.

``` r
scop::PrepareEnv()
```

To force [scop](https://github.com/mengxu98/scop) to use a specific environment manager, pass the executable path or command name to `PrepareEnv()` or set the `reticulate.conda_binary` R option:

``` r
scop::PrepareEnv(conda = "mamba")
scop::PrepareEnv(conda = "micromamba")

options(reticulate.conda_binary = "/path/to/conda")
scop::PrepareEnv()
```

If the download of miniconda or pip packages is slow, you can specify the miniconda repo and PyPI mirror according to your network region.

``` r
scop::PrepareEnv(
  miniconda_repo = "https://mirrors.bfsu.edu.cn/anaconda/miniconda",
  pip_options = "-i https://pypi.tuna.tsinghua.edu.cn/simple"
)
```

- Available miniconda repositories:
  - <https://repo.anaconda.com/miniconda> (default)
  - <http://mirrors.aliyun.com/anaconda/miniconda>
  - <https://mirrors.bfsu.edu.cn/anaconda/miniconda>
  - <https://mirrors.pku.edu.cn/anaconda/miniconda>
  - <https://mirror.nju.edu.cn/anaconda/miniconda>
  - <https://mirrors.sustech.edu.cn/anaconda/miniconda>
  - <https://mirrors.xjtu.edu.cn/anaconda/miniconda>
  - <https://mirrors.hit.edu.cn/anaconda/miniconda>

- Available PyPI mirrors:
  - <https://pypi.python.org/simple> (default)
  - <https://mirrors.aliyun.com/pypi/simple>
  - <https://pypi.tuna.tsinghua.edu.cn/simple>
  - <https://mirrors.pku.edu.cn/pypi/simple>
  - <https://mirror.nju.edu.cn/pypi/web/simple>
  - <https://mirrors.sustech.edu.cn/pypi/simple>
  - <https://mirrors.xjtu.edu.cn/pypi/simple>
  - <https://mirrors.hit.edu.cn/pypi/web/simple>

See the [DiskMatrix support matrix](https://mengxu98.github.io/scop/articles/disk-matrix-support.html) for
RNA, peak-count ATAC, paired WNN, and the memory requirements of downstream methods.

## **Method comparison**

Start with [the framework overview](https://mengxu98.github.io/scop/articles/scop-framework-overview.html)
to fit a model, locate its native output and score it against a reference.
The example below uses the bundled human pancreas data. Smart-seq2 cells
are held out for evaluation, and Fluidigm C1 cells are reserved for tuning.
Cell identifiers are disjoint across the splits. Donor independence is unknown.

```r
library(scop)
ListMethods("annotation", benchmark_only = TRUE)
study <- PrepareDB(db = "Benchmark", dataset = "panc8_sub", task = "annotation", offline = TRUE)$Benchmark
comparison <- RunBenchmark(
  study, methods = c("Majority", "SciBet", "KNNPredict"),
  seed = 42L, verbose = FALSE
)
comparison$runs[, c("method", "execution_status", "evaluation_status")]
comparison$summary[, c("method", "accuracy", "macro_f1", "coverage")]
BenchmarkPlot(comparison, plot_type = "per_class")
replay <- EvaluateBenchmark(comparison)
report <- BenchmarkReport(replay, tempfile(fileext = ".html"))
```

[RunBenchmark()](https://mengxu98.github.io/scop/reference/RunBenchmark.html)
covers annotation, integration, spatial domains, deconvolution, regulatory
networks, cell communication, copy-number variation, metabolism, ATAC and
multiome analysis. Use `ListMethods()` to check what each method requires.
Prepare optional dependencies before benchmarking.

- Use `ListResults()` and `GetResult()` to locate a stored fit. Score retained
  or external predictions with `EvaluateBenchmark()`. Replay a collection or
  the held-out fits of a tuning record without repeating model selection.
- Choose settings on validation samples with `TuneBenchmark()`. Use
  `c(first, second)` to compare compatible studies while accounting for
  folds and repeated seeds.
- Inspect failures and coverage next to scores. A completed fit can have
  no usable reference overlap. Gene expression support, simulated mixtures
  and physical measurements answer different questions.

See the [evaluation walkthrough](https://mengxu98.github.io/scop/articles/benchmark-workflow.html)
and [migration guide](https://mengxu98.github.io/scop/articles/migrating-to-scop-1-0.html)
for examples of repeated runs, reporting and analysis of existing results.

## **Pipeline**

### **Data exploration**

The analysis is based on a subsetted version of [mouse pancreas data](https://doi.org/10.1242/dev.173849).

``` r
library(scop)
data(pancreas_sub)
print(pancreas_sub)
#> An object of class Seurat 
#> 47994 features across 1000 samples within 3 assays 
#> Active assay: RNA (15998 features, 0 variable features)
#>  1 layer present: counts
#>  2 other assays present: spliced, unspliced
```

``` r
pancreas_sub <- RunStandardWorkflow(pancreas_sub)
print(pancreas_sub)
#>  An object of class Seurat 
#>  47994 features across 1000 samples within 3 assays 
#>  Active assay: RNA (15998 features, 2000 variable features)
#>   3 layers present: counts, data, scale.data
#>   2 other assays present: spliced, unspliced
#>   5 dimensional reductions calculated: Standardpca, StandardpcaUMAP2D, StandardpcaUMAP3D, StandardUMAP2D, StandardUMAP3D
```

```r
CellDimPlot(
  pancreas_sub,
  group.by = c("CellType", "SubCellType"),
  reduction = "UMAP",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
CellDimPlot(
  pancreas_sub,
  group.by = "SubCellType",
  stat.by = "Phase",
  reduction = "UMAP",
  theme_use = "theme_blank",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-2.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-2-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
FeatureDimPlot(
  pancreas_sub,
  features = c("Sox9", "Neurog3", "Fev", "Rbp4"),
  reduction = "UMAP",
  theme_use = "theme_blank",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-3.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-3-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
FeatureDimPlot(
  pancreas_sub,
  features = c("Ins1", "Gcg", "Sst", "Ghrl"),
  compare_features = TRUE,
  label = TRUE,
  label_insitu = TRUE,
  reduction = "UMAP",
  theme_use = "theme_blank",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-4.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-4-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
ht <- GroupHeatmap(
  pancreas_sub,
  features = c(
    "Sox9", "Anxa2", # Ductal
    "Neurog3", "Hes6", # EPs
    "Fev", "Neurod1", # Pre-endocrine
    "Rbp4", "Pyy", # Endocrine
    "Ins1", "Gcg", "Sst", "Ghrl" # Beta, Alpha, Delta, Epsilon
  ),
  group.by = c("CellType", "SubCellType"),
  heatmap_palette = "Spectral",
  cell_annotation = c("Phase", "G2M_score", "Cdh2"),
  cell_annotation_palette = c("Dark2", "Chinese", "Chinese"),
  show_row_names = TRUE,
  nlabel = 0,
  row_names_side = "left",
  add_dot = TRUE,
  add_reticle = TRUE,
  width = 2.2,
  height = 2.5
)
print(ht$plot)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-5.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/EDA-5-dark.svg#gh-dark-mode-only" width="100%"/>

### **Quality control**

``` r
pancreas_sub <- RunCellQC(pancreas_sub)
CellDimPlot(
  pancreas_sub,
  group.by = "CellQC",
  reduction = "UMAP"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunCellQC-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunCellQC-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
CellStatPlot(
  pancreas_sub,
  stat.by = "CellQC",
  group.by = "CellType"
) + ggplot2::theme(aspect.ratio = 1 / 2)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunCellQC-2.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunCellQC-2-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
CellStatPlot(
  pancreas_sub,
  stat.by = c(
    "db_qc", "decontX_qc", "outlier_qc",
    "umi_qc", "gene_qc",
    "mito_qc", "ribo_qc",
    "ribo_mito_ratio_qc", "species_qc"
  ),
  plot_type = "upset",
  stat_level = "Fail"
) + ggplot2::theme(aspect.ratio = 1 / 2)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunCellQC-3.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunCellQC-3-dark.svg#gh-dark-mode-only" width="100%"/>

### **Integration pipeline**

Example data for integration is a subsetted version of [panc8(eight human pancreas datasets)](https://github.com/satijalab/seurat-data)

``` r
data(panc8_sub)
panc8_sub <- RunIntegration(
  srt_merge = panc8_sub,
  batch = "tech",
  integration_methods = "Harmony"
)
CellDimPlot(
  panc8_sub,
  group.by = c("tech", "celltype"),
  reduction = "HarmonyUMAP",
  theme_use = "theme_blank"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/integration_scop-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/integration_scop-1-dark.svg#gh-dark-mode-only" width="100%"/>

### **Cell annotation**

#### **Cell projection between single-cell datasets**

This example holds out all `celseq2` cells from the bundled human pancreas
object as query and uses the other technologies as reference. The inputs have
no shared cells and use the same species and gene identifiers. Changing gene
name capitalization is not cross-species ortholog mapping.

``` r
data(panc8_sub)
query_ids <- colnames(panc8_sub)[panc8_sub$tech == "celseq2"]
reference_ids <- setdiff(colnames(panc8_sub), query_ids)
stopifnot(length(intersect(query_ids, reference_ids)) == 0,
          length(query_ids) + length(reference_ids) == ncol(panc8_sub))
annotation_query <- RunStandardWorkflow(
  panc8_sub[, query_ids], assay = "RNA", seed = 11, cores = 1,
  verbose = FALSE
)
annotation_reference <- RunStandardWorkflow(
  panc8_sub[, reference_ids], assay = "RNA", seed = 11, cores = 1,
  verbose = FALSE
)
shared_features <- intersect(SeuratObject::VariableFeatures(annotation_query),
                             SeuratObject::VariableFeatures(annotation_reference))
stopifnot(length(shared_features) > 30)
label_colors <- stats::setNames(
  grDevices::hcl.colors(length(unique(annotation_reference$celltype)), "Dark 3"),
  sort(unique(as.character(annotation_reference$celltype)))
)
annotation_query <- RunKNNMap(
  srt_query = annotation_query,
  srt_ref = annotation_reference,
  features = shared_features,
  ref_umap = DefaultReduction(annotation_reference, pattern = "UMAP"),
  projection_method = "knn"
)
ProjectionPlot(
  srt_query = annotation_query,
  srt_ref = annotation_reference,
  query_group = "celltype",
  ref_group = "celltype",
  query_param = list(palcolor = label_colors, cells.highlight = TRUE),
  ref_param = list(palcolor = label_colors, xlab = "UMAP_1", ylab = "UMAP_2")
)
```

<img src="man/figures/readme-human-projection.png" alt="Held-out human pancreas cells projected onto a disjoint human reference" width="100%"/>

The query colours here are the supplied held-out labels, not predictions.
Projection is neighbour-weighted placement in the reference UMAP; it is not a
new joint embedding or evidence of successful batch correction.

#### **Cell annotation using bulk RNA-seq datasets**

``` r
data(ref_scMCA)
pancreas_sub <- RunKNNPredict(
  srt_query = pancreas_sub,
  bulk_ref = ref_scMCA,
  filter_lowfreq = 20
)
CellDimPlot(
  pancreas_sub,
  group.by = "KNNPredict_classification",
  reduction = "UMAP",
  label = TRUE,
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunKNNPredict-bulk-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunKNNPredict-bulk-1-dark.svg#gh-dark-mode-only" width="100%"/>

#### **Cell annotation using single-cell datasets**

Reuse the disjoint human query/reference above. Reference labels train the
predictor; the query labels are used only to inspect agreement. Individual
reference cells are used explicitly rather than collapsed group averages.

``` r
annotation_query <- RunKNNPredict(
  srt_query = annotation_query,
  srt_ref = annotation_reference,
  ref_group = "celltype",
  query_assay = "RNA", ref_assay = "RNA", features = shared_features,
  ref_collapsing = FALSE, k = 30, filter_lowfreq = 0,
  prefix = "CellKNN"
)
table(observed = annotation_query$celltype,
      predicted = annotation_query$CellKNN_classification)
CellDimPlot(
  annotation_query,
  group.by = c("celltype", "CellKNN_classification"),
  reduction = "UMAP",
  label = FALSE,
  theme_use = "theme_blank",
  xlab = "UMAP_1", ylab = "UMAP_2",
  palcolor = label_colors
)
```

<img src="man/figures/readme-human-prediction.png" alt="Supplied and predicted labels for the held-out human pancreas query" width="100%"/>

Agreement is descriptive for this related pancreas subset. Similarity scores
are not calibrated probabilities, and rare predictions remain visible.

``` r
ht <- CellCorHeatmap(
  srt_query = annotation_query,
  srt_ref = annotation_reference,
  query_group = "celltype",
  ref_group = "celltype",
  features = shared_features,
  query_group_palcolor = label_colors[unique(as.character(annotation_query$celltype))],
  ref_group_palcolor = label_colors[unique(as.character(annotation_reference$celltype))],
  nlabel = 1,
  label_by = "row",
  label_size = 8,
  show_row_names = TRUE,
  show_column_names = TRUE
)
print(ht$plot)
```

<img src="man/figures/readme-human-correlation.png" alt="Group-level expression similarity between disjoint human query and reference cells" width="100%"/>

See the [cell annotation workflow](https://mengxu98.github.io/scop/articles/cell-annotation-workflow.html)
for prediction tables, marker checks and the saved analysis provenance.

### **Cellular potency**

#### **CytoTRACE 2**

``` r
pancreas_sub <- RunCytoTRACE(
  pancreas_sub,
  species = "Mus_musculus"
)
CytoTRACEPlot(
  pancreas_sub,
  group.by = "CellType",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunCytoTRACE.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunCytoTRACE-dark.svg#gh-dark-mode-only" width="100%"/>

### **Trajectory inference**

#### **RNA Velocity analysis**

To estimate RNA velocity, both "spliced" and "unspliced" assays are required in the Seurat object. You can generate these matrices using [velocyto](http://velocyto.org/velocyto.py/index.html), [bustools](https://bustools.github.io/BUS_notebooks_R/velocity.html), or [alevin](https://combine-lab.github.io/alevin-fry-tutorials/2021/alevin-fry-velocity/).

``` r
pancreas_sub <- RunSCVELO(
  pancreas_sub,
  group.by = "SubCellType",
  linear_reduction = "PCA",
  nonlinear_reduction = "UMAP"
)
VelocityPlot(
  pancreas_sub,
  reduction = "UMAP",
  group.by = "SubCellType",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunSCVELO-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunSCVELO-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
VelocityPlot(
  pancreas_sub,
  reduction = "UMAP",
  plot_type = "stream",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunSCVELO-2.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunSCVELO-2-dark.svg#gh-dark-mode-only" width="100%"/>

#### **PAGA**

``` r
pancreas_sub <- RunPAGA(
  pancreas_sub,
  group.by = "SubCellType",
  linear_reduction = "PCA",
  nonlinear_reduction = "UMAP"
)
PAGAPlot(
  pancreas_sub,
  reduction = "UMAP",
  label = TRUE,
  label_insitu = TRUE,
  label_repel = TRUE,
  edge_size = c(0.5, 1),
  edge_color = "black",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunPAGA-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunPAGA-1-dark.svg#gh-dark-mode-only" width="100%"/>

#### **Slingshot**

``` r
pancreas_sub <- RunSlingshot(
  pancreas_sub,
  group.by = "SubCellType",
  reduction = "UMAP",
  start = "Ductal",
  end = c("Alpha", "Beta")
)
CellDimPlot(
  pancreas_sub,
  group.by = "SubCellType",
  lineages = paste0("Lineage", 1:2),
  reduction = "UMAP",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunSlingshot-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunSlingshot-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
FeatureDimPlot(
  pancreas_sub,
  features = paste0("Lineage", 1:2),
  reduction = "UMAP",
  theme_use = "theme_blank",
  xlab = "UMAP_1",
  ylab = "UMAP_2"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunSlingshot-2.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunSlingshot-2-dark.svg#gh-dark-mode-only" width="100%"/>

#### **Monocle3**

``` r
pancreas_sub <- RunMonocle3(
  pancreas_sub,
  group.by = "SubCellType"
)
trajectory <- pancreas_sub@tools$Monocle3$trajectory
milestones <- pancreas_sub@tools$Monocle3$milestones
CellDimPlot(
  pancreas_sub,
  group.by = "Monocle3_partitions",
  reduction = "UMAP",
  label = TRUE,
  xlab = "UMAP_1",
  ylab = "UMAP_2"
) +
  trajectory +
  milestones +
  CellDimPlot(
    pancreas_sub,
    group.by = "Monocle3_clusters",
    reduction = "UMAP",
    label = TRUE,
    xlab = "UMAP_1",
    ylab = "UMAP_2"
  ) +
  trajectory +
  CellDimPlot(
    pancreas_sub,
    group.by = "SubCellType",
    reduction = "UMAP",
    label = TRUE,
    xlab = "UMAP_1",
    ylab = "UMAP_2"
  ) +
  trajectory +
  FeatureDimPlot(
    pancreas_sub,
    features = "Monocle3_Pseudotime",
    reduction = "UMAP",
    xlab = "UMAP_1",
    ylab = "UMAP_2"
  ) +
  trajectory
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunMonocle3.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunMonocle3-dark.svg#gh-dark-mode-only" width="100%"/>

### **Dynamic features**

``` r
pancreas_sub <- RunDynamicFeatures(
  pancreas_sub,
  lineages = c("Lineage1", "Lineage2"),
  n_candidates = 200
)
# Annotate features with transcription factors and surface proteins
pancreas_sub <- AnnotateFeatures(
  pancreas_sub,
  species = "Mus_musculus",
  db = c("TF", "CSPA")
)
ht <- DynamicHeatmap(
  pancreas_sub,
  lineages = c("Lineage1", "Lineage2"),
  use_fitted = TRUE,
  n_split = 6,
  reverse_ht = "Lineage1",
  species = "Mus_musculus",
  db = "GO_BP",
  anno_terms = TRUE,
  anno_keys = TRUE,
  anno_features = TRUE,
  exp_legend_title = "Z-score",
  heatmap_palette = "viridis",
  cell_annotation = "SubCellType",
  separate_annotation = list(
    "SubCellType", c("Nnat", "Irx1")
  ),
  separate_annotation_palette = c("Chinese", "Set1"),
  feature_annotation = c("TF", "CSPA"),
  feature_annotation_palcolor = list(
    c("gold", "steelblue"), c("forestgreen")
  ),
  pseudotime_label = 25,
  pseudotime_label_color = "red",
  cores = 6,
  height = 5,
  width = 2
)
print(ht$plot)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/DynamicHeatmap-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/DynamicHeatmap-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
DynamicPlot(
  pancreas_sub,
  lineages = c("Lineage1", "Lineage2"),
  group.by = "SubCellType",
  features = c(
    "Plk1", "Hes1", "Neurod2",
    "Ghrl", "Gcg", "Ins2"
  )
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/DynamicPlot-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/DynamicPlot-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
FeatureStatPlot(
  pancreas_sub,
  group.by = "SubCellType",
  bg.by = "CellType",
  stat.by = c("Sox9", "Neurod2", "Isl1", "Rbp4"),
  add_box = TRUE,
  comparisons = list(
    c("Ductal", "Ngn3 low EP"),
    c("Ngn3 high EP", "Pre-endocrine"),
    c("Alpha", "Beta")
  )
) + patchwork::plot_layout(
  guides = "collect"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/FeatureStatPlot-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/FeatureStatPlot-1-dark.svg#gh-dark-mode-only" width="100%"/>

### **Differential expression analysis**

``` r
pancreas_sub <- RunDEtest(
  pancreas_sub,
  group.by = "CellType",
  fc.threshold = 1,
  only.pos = FALSE
)
DEtestPlot(
  pancreas_sub,
  group.by = "CellType",
  plot_type = "volcano",
  label.size = 2
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunDEtest-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunDEtest-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
# Hyperbolic volcano with enrichment annotation
pancreas_sub <- RunEnrichment(
  pancreas_sub,
  group.by = "CellType",
  db = "GO_BP",
  species = "Mus_musculus"
)
DEtestPlot(
  pancreas_sub,
  group.by = "CellType",
  plot_type = "volcano",
  threshold_method = "hyperbolic",
  hyperbola_c = 6,
  annotate_enrichment = TRUE,
  enrich_from = "Enrichment",
  enrich_db = "GO_BP",
  enrich_top_terms = 3,
  enrich_nlabel = 15,
  label.size = 2
)
```

``` r
DEtestPlot(
  pancreas_sub,
  group.by = "CellType",
  plot_type = "manhattan",
  label.size = 2
) + ggplot2::theme(aspect.ratio = 1 / 2)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunDEtest-2.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunDEtest-2-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
DEtestPlot(
  pancreas_sub,
  group.by = "CellType",
  plot_type = "ring",
  label.size = 2
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunDEtest-3.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunDEtest-3-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
DEGs <- pancreas_sub@tools$DEtest_CellType$AllMarkers_wilcox
DEGs <- DEGs[with(DEGs, avg_log2FC > 1 & p_val_adj < 0.05), ]

ht <- FeatureHeatmap(
  pancreas_sub,
  group.by = "CellType",
  features = DEGs$gene,
  feature_split = DEGs$group1,
  exp_legend_title = "Z-score",
  species = "Mus_musculus",
  db = c("GO_BP", "KEGG", "WikiPathway"),
  anno_terms = TRUE,
  feature_annotation = c("TF", "CSPA"),
  feature_annotation_palcolor = list(
    c("gold", "steelblue"), c("forestgreen")
  ),
  height = 5,
  width = 3
)
print(ht$plot)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/FeatureHeatmap-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/FeatureHeatmap-1-dark.svg#gh-dark-mode-only" width="100%"/>

### **Enrichment analysis**

#### **Over-representation**

``` r
pancreas_sub <- RunEnrichment(
  pancreas_sub,
  group.by = "CellType",
  db = "GO_BP",
  species = "Mus_musculus",
  DE_threshold = "avg_log2FC > log2(1.5) & p_val_adj < 0.05"
)
EnrichmentPlot(
  pancreas_sub,
  group.by = "CellType",
  group_use = c("Ductal", "Endocrine"),
  plot_type = "bar"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunEnrichment-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunEnrichment-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
EnrichmentPlot(
  pancreas_sub,
  group.by = "CellType",
  group_use = c("Ductal", "Endocrine"),
  plot_type = "wordcloud"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunEnrichment-2.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunEnrichment-2-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
EnrichmentPlot(
  pancreas_sub,
  group.by = "CellType",
  group_use = c("Ductal", "Endocrine"),
  plot_type = "wordcloud",
  word_type = "feature"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunEnrichment-3.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunEnrichment-3-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
EnrichmentPlot(
  pancreas_sub,
  group.by = "CellType",
  group_use = "Ngn3-low-EP",
  plot_type = "network"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunEnrichment-4.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunEnrichment-4-dark.svg#gh-dark-mode-only" width="100%"/>

To ensure that labels are visible, you can adjust the size of the viewer panel on Rstudio IDE.

``` r
EnrichmentPlot(
  pancreas_sub,
  group.by = "CellType",
  group_use = "Ductal",
  plot_type = "enrichmap"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Enrichment_enrichmap-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Enrichment_enrichmap-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
EnrichmentPlot(
  pancreas_sub,
  group.by = "CellType",
  plot_type = "comparison",
  topTerm = 3
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Enrichment_comparison-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Enrichment_comparison-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
EnrichmentPlot(
  pancreas_sub,
  group.by = "CellType",
  group_use = "Ductal",
  plot_type = "lollipop"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Enrichment_lollipop-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Enrichment_lollipop-1-dark.svg#gh-dark-mode-only" width="100%"/>

#### **GSEA**

``` r
pancreas_sub <- RunGSEA(
  pancreas_sub,
  group.by = "CellType",
  db = "GO_BP",
  species = "Mus_musculus",
  DE_threshold = "p_val_adj < 0.05"
)
GSEAPlot(
  pancreas_sub,
  group.by = "CellType",
  group_use = "Endocrine",
  id_use = "GO:0007186"
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunGSEA-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/RunGSEA-1-dark.svg#gh-dark-mode-only" width="100%"/>

``` r
GSEAPlot(
  pancreas_sub,
  group.by = "CellType",
  group_use = "Endocrine",
  plot_type = "bar",
  direction = "both",
  topTerm = 10
)
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/GSEA_bar-1.svg#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/GSEA_bar-1-dark.svg#gh-dark-mode-only" width="100%"/>

### **Interactive data visualization with SCExplorer**

``` r
PrepareSCExplorer(
  list(
    mouse_pancreas = pancreas_sub,
    human_pancreas = panc8_sub
  ),
  base_dir = "./SCExplorer"
)
app <- RunSCExplorer(base_dir = "./SCExplorer")
list.files("./SCExplorer") # This directory can be used as site directory for Shiny Server.

if (interactive()) {
  shiny::runApp(app)
}
```

<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/SCExplorer-1.png#gh-light-mode-only" width="100%"/>
<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/SCExplorer-1-dark.png#gh-dark-mode-only" width="100%"/>

### **Other visualization examples**

[**CellDimPlot**](https://mengxu98.github.io/scop/reference/CellDimPlot.html)<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Example-1.svg#gh-light-mode-only" alt="Example1" width="100%"/><img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Example-1-dark.svg#gh-dark-mode-only" alt="Example1" width="100%"/>

[**CellStatPlot**](https://mengxu98.github.io/scop/reference/CellStatPlot.html)<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Example-2.svg#gh-light-mode-only" alt="Example2" width="100%"/><img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Example-2-dark.svg#gh-dark-mode-only" alt="Example2" width="100%"/>

[**FeatureStatPlot**](https://mengxu98.github.io/scop/reference/FeatureStatPlot.html)<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Example-3.svg#gh-light-mode-only" alt="Example3" width="100%"/><img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Example-3-dark.svg#gh-dark-mode-only" alt="Example3" width="100%"/>

[**GroupHeatmap**](https://mengxu98.github.io/scop/reference/GroupHeatmap.html)<img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Example-4.svg#gh-light-mode-only" alt="Example3" width="100%"/><img src="https://raw.githubusercontent.com/mengxu98/figures/main/scop/Example-4-dark.svg#gh-dark-mode-only" alt="Example3" width="100%"/>

You can also find more examples in the documentation of the function: [RunIntegration](https://mengxu98.github.io/scop/reference/RunIntegration.html), [RunKNNMap](https://mengxu98.github.io/scop/reference/RunKNNMap.html), [RunPalantir](https://mengxu98.github.io/scop/reference/RunPalantir.html), etc.
