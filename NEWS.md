# scop (development version)

* Accelerate supported CNV workflows with indexed CopyKAT windows, shared
  SCEVAN ranks, compiled inferCNV and fastCNV kernels, and parallel Numbat
  expression posteriors. Use `RunCNV(backend = "original")` for the original
  backend and `cores = 1` to disable Numbat socket workers in automatic mode.

* `RunCNV()` preserves fastCNV windows across samples, uses current scores on
  reruns and aligns SCEVAN annotations and CopyKAT chromosome coordinates.
  Rerun affected analyses to replace previously stored results.
* `store_matrix = FALSE` avoids assembling multi-sample fastCNV and Numbat
  matrices. Compute fallback scores directly on sparse or dense values.
* `CNVPlot()` respects subsets, stored result prefixes, group order and named
  colors. Use `sample_by` to retain small groups or `aggregate_by` for group
  means. Compare fastCNV windows across samples with a pooled reference.

# scop 0.9.3

* **compatibility**:
  * In `RunGRN()`, replace `grn_method` with `methods`. Seurat inputs now return the updated
    object. Set `return_type = "edges"` to get an edge table, which remains the default for matrix
    inputs.
  * Use `Seurat::SCTransform()` in place of `scop::SCTransform()`. Set `cores` to control
    parallelism in supported workflows.
  * In `RunscTenifoldKnk()`, remove `backend` and replace `qc_min_cells` with `qc_min_pct`. Remove
    `allow_approximate` from calls to `RunCellRank()`, `RunPalantir()` and `RunSCENICPlus()`.
  * For views removed from `CellRankPlot()`, use `DynamicHeatmap()`, `DynamicPlot()` or
    `EnrichmentPlot()`.
  * FOV plots now show y increasing downwards. Set `flip.y = FALSE` to restore the previous
    display. Stored coordinates are unchanged. Rerun earlier spatial analyses if you cannot verify
    the coordinate source.

* **feat**:
  * Import ATAC and multiome data, call and annotate peaks, quantify regions, link peaks to genes
    and visualize transcription factor footprints. `RunChromVAR()` measures motif activity.
    `ATACQCPlot()` combines fragment lengths, TSS profiles, depth correlations, peak detection and
    cell quality.
  * `RunGRN()` supports transcriptomic, time-resolved and paired RNA–ATAC data. New methods
    include LEAP, LINGER, PIDC, PPCOR, Pando, SCODE, SCORPION and SINCERITIES. Prepare LINGER and
    SCENIC+ references with `PrepareDB()`, then inspect and plot networks with `GetGRN()` and
    `GRNPlot()`.
  * Run and visualize CellOracle analyses with `RunCellOracle()` and `CellOraclePlot()`. Explore
    cell relationships with `CellTreePlot()` and `CellStatePlot()`.
  * Set `qc_params = list()` in `RunStandardWorkflow()` to detect RNA doublets before decontX. The
    workflow warns when doublets are removed before fitting
    ([study](https://doi.org/10.64898/2026.10.13.758369)).
  * `CellScoring(method = "AUCell")` accepts dense or sparse matrices, lists of blocks and
    functions that supply blocks. These inputs use the C++ backend and return scores in `$scores`.
  * Support Atera and mixed Visium HD inputs. Retrieve stored results with `GetSpatialResult()`.
  * `CCCNetworkPlot()` adds hierarchy views for pathways and ligand–receptor pairs. Circle plots
    remain the default.
  * `RunEnrichment()` accepts a custom gene background via `universe`. In `EnrichmentPlot()`, use
    `plot_type = "mirror"` to compare two groups or `plot_type = "rank"` to rank terms.
  * ATAC region plots share axes, colours and legends. `IREAPlot()` uses consistent colours for
    signed effects in heatmaps, dot plots and compass plots. Colour bars align in `IREAPlot()` and
    `GeneImmuneCorPlot()`.
  * Heatmap legends default to the right. `GroupHeatmap()` lets you configure expression and
    percentage legends separately.

* **fix**:
  * `CellDimPlot()` keeps fitted curves in view and preserves cell IDs in subsets.
    `RunSlingshot()` plots only numeric pseudotime columns and retains cell IDs when reversing
    individual lineages.
  * Spatial network borders stay visible, and communication plots export without extra blank
    pages.
  * `FeatureHeatmap()` preserves numeric annotations with missing values.
  * Sparse AUCell top-k scores now match full rankings for overlapping gene sets, non-finite
    values and both normalization modes.
  * Fix neighbour searches on large datasets in `RunPAGA()`.
  * Correct Palantir, CellRank and scVelo calculations. The sparse CellRank solver now uses
    deterministic restarts. Results from earlier versions may differ.
  * `RunGSEA()` defaults to `BiocParallel::SerialParam()` when available to avoid worker failures
    in fgsea. Custom `BPPARAM` settings remain supported. GSEA weights stay finite when reported P
    values are zero.
  * Check for RcppPlanc before LIGER integration and reuse installed PRECAST packages for spatial
    integration.
  * Preserve cell indices when exporting unnamed matrices to Python GRNBoost2. RegDiffusion uses a
    separate Python environment. SCENIC with `backend = "cpp"` runs without Python.
  * Prevent conflicting pandas installations in `PrepareEnv()`
    ([#561](https://github.com/mengxu98/scop/issues/561),
    [@River366](https://github.com/River366), [#562](https://github.com/mengxu98/scop/pull/562),
    [@mengxu98](https://github.com/mengxu98)).

* **perf**:
  * AUCell processes rankings in blocks to reduce peak memory.
  * Speed up sparse neighbour searches, CellChat probability calculations and marker testing.

* **docs**:
  * Add a walkthrough for analysing and plotting single-cell and spatial cell communication.

# scop 0.9.2

* **compatibility**:
  * `RunSpatialGradientFeatures()` drops older arguments such as `sample_name`, `platform`, `distance`,
    and `annotation_ids`. Use `image`, `coord.cols`, `coordinate_space`, and the documented screening
    options.
  * `RunMonocle2()` ignores the deprecated `backend` and `n_neighbors` arguments. Supply a trajectory
    State to `root_state`, not a `group.by` label.
  * Use `object` instead of `srt`. The deprecated alias is accepted until 1.0.0 where supported;
    `RunVECTOR()`, `VECTORPlot()`, `RuntAge()`, `tAgePlot()`, `RunscTenifoldNet()`, and
    `PrepareSCExplorer()` take `object` only.
  * Remove `RunSpatialDWLS()`. Use `RunRCTD()`, `RunCARD()`, or `RunSPOTlight()` with
    `SpatialDeconvolutionPlot()`.
  * Remove `SpatialEcoTyperCompositionPlot()` and `SpatialEcoTyperSpatialPlot()`. Use `CellStatPlot()`
    and `SpatialSpotPlot()`.
  * `SpatialGradientPlot()` now reads only stored `summary`, `line`, and `model` views.
    `surface`/`combined` plot types and current-assay/layer refetch are removed.
  * Remove `GetSpatialResult()`, `ListSpatialMethods()`, `SpatialBackendStatus()`, and
    `SpatialResultInfo()`. Use the result documented by each analysis function.
  * `ReadSpatialData()` uses Seurat for Visium, Visium HD, and Xenium and records the selected image,
    assay, and coordinate units.
  * Preprocessing respects `do_normalization = FALSE`, including for externally normalized input.

* **feat**:
  * `RunSpatialIntegration(store_object = FALSE)` omits the complete PRECAST object but retains
    summaries and plotting data.
  * `SpatialNeighborhoodProfile()` reports observed neighbor counts and fractions at multiple distances
    without changing the input object.
  * `RunDEtest()` excludes pseudobulk samples with fewer than 10 cells per group by default. Set
    `min.cells.sample = 1` to retain the previous behavior.
  * `RunNichenetr()` and `RunMultiNichenetr()` can export merged interaction and activity tables with
    `merged_table_file`; existing files are not overwritten.
  * Add BANKSY, SmoothClust, SpotSweeper QC, and SpaNorm to the spatial workflow. SpaNorm keeps original
    counts separate from normalized expression.

* **fix**:
  * Preserve network weights in the C++ backend of `RunscTenifoldKnk()` when
    a subsample omits an all-zero gene ([#427](https://github.com/mengxu98/scop/issues/427)).
  * Cell2location retains all original spots, marking filtered ones as missing. Results with unknown or
    inconsistent spot IDs are rejected.
  * Spatial and deconvolution maps respect cutoffs, quantiles, and `combine = FALSE`, keep comparable
    legends for constant values, and retain factor order and named colors.
  * Spatial plots preserve coordinate aspect ratios and accept metadata names containing spaces.
    `SpatialCellPlot()` gains layout and legend controls and respects the selected assay and layer.
  * Spatial integration maps use each sample’s matching image. Aligned views do not overlay raw images.
  * Deconvolution reports unassigned spots separately rather than assigning zero-weight spots to a cell
    type.
  * Restore `cores` support for SpatialEcoTyper and MERINGUE; the deprecated `ncores` alias still works.
  * SpaTalk and COMMOT plots honor custom themes.
  * Fix duplicate data-object arguments in doublet calling and prevent R-only arguments from being
    passed to Python wrappers.
  * `srt_to_adata()` retains velocity layers such as `spliced` and `unspliced` in Seurat v5 objects and
    reports missing layers.
  * `MistyRPlot(measure =)` selects the numeric result column explicitly (`gain.R2`/`gain.RMSE` or
    `contribution`/`importance`).
  * PRECAST outputs must match Seurat cell identities.
  * Spatial coordinate contract v3 preserves axis settings across subsetting and renaming. Rerun
    coordinate-dependent results created with v2.
  * Spatial point and pie plots match network and boundary orientation by default. SpatialExperiment
    exports use raw coordinates.
  * Spatial integration and SpatialEcoTyper match images to samples, and SpotSweeper restores the
    original cell order.
  * Neighborhood summaries distinguish zero counts from untested cells and honor the saved analysis
    scope.
  * `RunMonocle2()` skips dispersion fitting unless requested by `feature_type = "Disp"` or `show_plot =
    TRUE`. Monocle 2.9.3 fixes the sparse-matrix limit in dispersion fitting.

* **perf**:
  * Speed up `RunMonocle2()` ordering without changing pseudotime, trajectory states, or the root cell.
  * `ScaleData()` supports Assay5 cell subsets; SPARK-X retains sparse input.

* **data**:
  * Remove `pbmc_celltypist_sub`, `visium_human_pancreas_results_sub`, `visium_human_pancreas_pair_sub`,
    and `xenium_human_pancreas_boundaries_sub`. The examples now reuse `pbmcmultiome_sub` and
    `visium_human_pancreas_sub` and compute results when needed.

* **docs**:
  * Refresh Spatial Analysis tutorials with a Visium example, platform-specific imports, and
    SpatialExperiment/Giotto conversion.

# scop 0.9.1

* **compatibility**:
  * Remove the `CaSpER` option from `RunCNV()` because it crashes on R >= 4.5. Use `copykat`, `fastCNV`,
    `scevan`, `infercnv`, or `numbat`.
  * `RunBenchmark()` / `BenchmarkPlot()` are replaced by `RunSpatialBenchmark()` /
    `SpatialBenchmarkPlot()`. The old names are removed.
  * Replace `ListLIANAResources()` with `ListCCCDB()`. Move CellTalk and CellChat database preparation
    from `PrepareDB()` to `PrepareCCCDB()`.
  * Reuse Scanpy and scVelo results from converted AnnData objects in plotting and downstream analyses.

* **feat**:
  * Speed up Seurat-compatible preprocessing and integration while retaining Seurat fallbacks.
    `SCTransform(vst.flavor = "v2")` accepts additional regression designs and `latent.data`.
  * Added `CellScoringPlot()` for paired group/score UMAPs, score distributions, threshold proportions,
    and complete multi-program layouts from `CellScoring()` results.
  * Extend CellRank and Palantir workflows with MAGIC, fate and transition summaries, trend modules, and
    module enrichment.
  * Add `RunCOMMOT()`, `COMMOTPlot()`, `RunSpaTalk()`, and `SpaTalkPlot()` for spatial communication
    analysis and visualization.
  * Add spatial network overlays for SpatialCellChat, SpaTalk, and COMMOT.
  * Remove `RunSpatialQM()`, the `RunSemla*()` wrappers, and the BASS and SpatialMNN options in
    `RunSpatialIntegration()`. PRECAST remains available. Remove the SPATA2 option and converters;
    `RunSpatialGradientFeatures()` retains its C++ backend.
  * `RunMERINGUE()` supports `backend = "cpp"` for faster permutation tests; use `backend = "r"` to run
    the MERINGUE implementation.
  * Extend `DorotheaPlot()` with comparison, activity, and target-gene views.
  * Add `RunIntegrationBenchmark()` and `IntegrationBenchmarkPlot()`. Replace `LISIPlot()` with
    `IntegrationBenchmarkPlot(plot_type = "box")`.
  * Extend SCENIC and SCENICPlus plots with activity, coverage, regulatory networks, and overlap views.

* **fix**:
  * `RunCellRank()` retries fate calculations without PETSc and defaults to `schur_method = "brandts"`.
    `"krylov"` remains available when its dependencies are installed
    ([#380](https://github.com/mengxu98/scop/issues/380),
    [@christinejay990202-dev](https://github.com/christinejay990202-dev)).
  * CellRank plots can use saved transitions and trend modules; driver enrichment selects the gene-ID
    column that matches the input.
  * Coordinate-contract validation now covers unified CCC plots for SpatialCellChat, COMMOT, and SpaTalk
    without rejecting coordinate-independent SpatialDWLS proportions. Explicit `coordinate_space =
    "legacy_display"` analysis preserves its historical lowres-to-hires fallback; current display
    plotting remains strict about the selected scale.
  * Spatial coordinate contract v2 now reads full-resolution VisiumV1/VisiumV2 coordinates, restores the
    `imagerow`/`imagecol` order that Seurat's standard VisiumV2 loader stores positionally as centroid
    `x`/`y`, preserves explicit generic FOV `x`/`y`, normalizes only explicitly named legacy image
    row/column coordinates, and applies exactly one selected `lowres` or `hires` display transform.
    `SpatialCoordinates()`, HE-overlay point/pie/network plots, and their public wrappers gain an
    appended `image.scale` argument; variadic wrappers keep it named-only after `...`. Raw
    SpatialCellChat analysis no longer requires an available display scale, and coordinate-independent
    producers no longer claim a coordinate-contract version. Users no longer need to modify Seurat
    `@scale.factors` slots. Coordinate-dependent stored results created under an older or unknown
    contract must be rerun.
  * `RunSlingshot()` / `CellDimPlot(lineages=)` no longer fail with `scale$guide == "none"` on ggplot2
    >= 3.5 when `ggnewscale` is older than 0.5.0. Colour/fill scales now keep a character `guide`,
    legend overrides go through `guides()`, `ggnewscale` is pinned to >= 0.5.2, and a failed lineage
    plot no longer discards the Slingshot result.
  * `RunGSEA()` / `RunEnrichment()` no longer fail with "replacement has 0 rows, data has N" when the
    cached database carries an empty version. The KEGG REST API dropped the `Release` line from
    `/info/<org>`, so `PrepareDB()` now resolves the KEGG version from the release-notes page when the
    info endpoint does not report it (retrieval-date fallback; HPO hardened the same way), and the
    enrichment writers tolerate missing versions.
  * `RunSpaTalk()` now reuses stored `RunRCTD()` weights through SpaTalk method 2 and records the
    deconvolution source.
  * `RunLIANA()` now preserves the field set returned by LIANA's official consensus mode: rank consensus
    no longer gains all-`NA` aggregate/significance placeholders, aggregate consensus no longer gains
    all-`NA` magnitude/specificity placeholders, and deterministic ligand-receptor display identifiers
    are completed during SCOP/LIANA export.
  * `RunCNV()` resolves bundled backend annotations for copykat, fastCNV and numbat.
  * `RunCNV(numbat)` prefers the plain `seg` column over `seg_label` when reading `joint_post` output,
    so segment identifiers are not polluted with the `(loh)` suffix.
  * Speed up extraction of segment and bin statistics from numbat results in `RunCNV()`.
  * `visium_mouse_brain_slices_sub` rebuilt with the current `SeuratObject` so bundled `VisiumV2` images
    can be subset again.
  * `RunRCTD()` extracts per-spot `all_weights` from `spacexr` >= 2.2 `doublet_mode = "multi"` results.
  * `RunSpotSweeper()` detects upstream `SpotSweeper::localVariance` breakage on `SpatialExperiment`
    colData and degrades gracefully.
  * `RunSpatialIntegration(PRECAST)` writes the raw coordinates expected by `CreatePRECASTObject`.
  * `RunLIANA()` recognizes `logfc_comb` (and other liana method score columns) as the interaction
    score.
  * `DorotheaPlot(plot_type = "volcano")` plots every tested TF, caps Wilcoxon underflow on the y-axis,
    colors points by direction, and labels significant TFs. `"targets"` labels only significant genes so
    leader lines no longer pile at x = 0.

# scop 0.9.0

* **feat**:
  * New optional-backend wrappers: `RunCHOIR()` for significance-based hierarchical clustering and
    `RunCell2fate()` for RNA-velocity modeling, both with pinned backend provenance, strict result
    validation, metadata writeback, and resumable artifacts.
  * Added `RunCell2location()` for official Python cell2location reference-signature learning and
    spatial abundance mapping, with manifest-validated resume, signature reuse, and
    `Cell2locationPlot()` visualizations.
  * Added `RunCNV()` as a unified CNV workflow with optional `copykat`, `infercnv`, `SCEVAN`, and
    `fastCNV` backends, standardized `srt@tools[["CNV"]]` storage, and `CNVPlot()` visualizations; added
    `RunESTIMATE()` for stromal/immune/tumor-purity scoring with `EstimateScorePlot()` /
    `EstimateGenePlot()`.
  * GRN analysis extended: `RunSCENICPlus()` for SCENIC+ multi-omics workflows, plus standalone
    `RunGRNBoost2()`, `RunGENIE3()`, and `RunCisTarget()` modules sharing the SCENIC regulon
    infrastructure.
  * Added `RunSpatialCellChat()` as a SpatialCellChat v3 producer for cell-, spot-, and
    composition-level communication, with raw-to-micron coordinate contracts and schema-v1 provenance;
    `GetCCCObject()` and `SpatialCellChatPlot()` provide stored-result access.
  * Spatial analysis framework: added spatial contract schema v1 (`SpatialCoordinates()`,
    `GetSpatialResult()`, `GetSpatialGraph()`), a shared spatial method registry
    (`ListSpatialMethods()`, `SpatialBackendStatus()`, `SpatialResultInfo()`), strict raw-coordinate
    defaults, and sparse `BiocNeighbors`-backed graph kernels for SmoothClust, spatial-variable-feature,
    and spatial-neighborhood paths.
  * Added `RunSpatialBenchmark()` and `SpatialBenchmarkPlot()` for failure-tolerant comparison of stable
    spatial-domain clustering methods (ARI/NMI/purity, runtime, peak memory); added `ClusterTreePlot()`
    for multi-resolution clustering trees.
  * Visualization improvements: `FeatureStatPlot()`/`ExpressionStatPlot()` gain `auto_comparison`;
    `GSVAPlot()` gains a `mode = "diff"` two-group pathway test; `FeatureHeatmap()`, `DynamicHeatmap()`,
    and `GroupHeatmap()` compact long multi-term annotations; `CellCorHeatmap()` gains
    `legend.position`.
  * Speed up preprocessing, marker detection, reduction, trajectory inference, gene-set scoring, and
    spatial graph calculations.
  * `RunMetabolism()` now builds gene sets via `PrepareDB()` by default with species-aware conversion;
    `PrepareDB()` accepts local single-file database sources (MSigDB, CORUM, JASPAR, TRRUST, CellChat,
    and more); `RunSCENIC()` gained a `genome` parameter for hg38/hg19 reference selection.
  * `RunSpatialNeighborhood()` defaults to observed-neighborhood summaries; the standard spatial
    workflow records per-stage requested/completed/skipped/failed state and reports partial completion.

* **compatibility**:
  * Renamed `standard_scop()` to `RunStandardWorkflow()` and `integration_scop()` to `RunIntegration()`
    (multi-method support via `integration_methods`); renamed `db_scDblFinder()`, `db_scds()`,
    `db_Scrublet()`, and `db_DoubletDetection()` to `RunscDblFinder()`, `Runscds()`, `RunScrublet()`,
    and `RunDoubletDetection()`. Old entry points emit deprecation warnings and will be removed in
    version 1.0.0.
  * Spatial analysis, plotting, and framework conversion now require explicit `image` selection for
    multi-image objects; distance-sensitive producers default to raw acquisition coordinates
    (`coordinate_space = "legacy_display"` remains available).

* **data**:
  * Added `visium_human_pancreas_sub`, a Visium human pancreas spatial example dataset
    ([GSE254829](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254829)) with spatial image data
    and CODA-derived annotations, for spatial analysis.

# scop 0.8.9

* **feat**:
  * Add `loom_to_srt()` without requiring Python, preserving velocity layers, and `loom_to_adata()` for
    AnnData output.
  * Add `RunBulk()` for differential expression, deconvolution, and cell-type-specific differential
    expression, with method-specific settings and standard result storage.
  * Bulk results work with existing enrichment and GSEA plots.
  * `RunLIANA()` stores consensus alongside earlier results and aggregates resources separately.
  * `RunCCC()` adds more methods while keeping CellChat, CellphoneDB, and LIANA as defaults. Plot
    methods separately or compare support and within-method ranks.
  * Unified communication results respect context filters and significance thresholds. `skip_failed =
    TRUE` records errors and continues with available methods.

* **fix**:
  * Reduce memory use in gene-set scoring, cell QC, graph operations, reductions, and standard workflows
    by keeping sparse data or accessing only needed features.
  * Fix Seurat v4 layer selection and PCA centering. Reject integration methods that require a v5 assay
    when given a v4 object.
  * `RunIntegration()`: Added early detection for v5-only integration methods (`CCA`, `RPCA`,
    `fastMNN5`, `Harmony5`, `scVI5`) to provide a clear, actionable error message when used with Seurat
    v4 `Assay` objects, rather than failing deep in the call stack.

# scop 0.8.8

* **fix**:
  * Added optional wrappers for `RunDorothea()`, `RunBayesSpace()`, and `RunscTenifoldKnk()`.
  * `PrepareEnv()` supports mamba and micromamba. It checks for Python conflicts before switching
    interpreters and keeps support for packages that require older setuptools.
  * `PrepareEnv()`: The default `modules = NULL` environment no longer includes `scomm`; install it
    explicitly with `modules = "scomm"` because the TensorFlow/scOMM stack conflicts with the default
    JAX/scVI stack through incompatible `ml-dtypes` requirements.
  * Reduce memory use during preprocessing, cluster reordering, and marker filtering; retain feature
    selection from the requested layer.
  * Use `backend = "cpp"` by default for metabolism, GSVA, cell scoring, and enrichment where supported.
    Use `backend = "r"` for the previous behavior.
  * Expand C++ scoring to ssGSEA, Z-score, PLAGE, GSVA and optional AUCell; `cpp_chunk_size` controls
    GSVA memory use.
  * `CellScoring(method = "AUCell")`: Fixed score-name assignment when only one feature list is scored,
    avoiding vector dropping before metadata column names are applied.
  * `RunMetabolism(method = "VISION")`: Fixed signature construction so in-memory gene sets are passed
    as `VISION::Signature` objects instead of being interpreted as file paths.
  * `DynamicHeatmap()` shows term names for custom enrichment databases instead of fallback IDs
    ([#160](https://github.com/mengxu98/scop/issues/160),
    [@mengxu98](https://github.com/mengxu98); thanks to `@Pineapple-wen6`).
  * `RunIntegration()`: Improved `ChromatinAssay` handling by standardizing ATAC reductions after
    integration, avoiding non-interactive small-batch blocking, clipping `TFIDF/rlsi` anchor dims to
    available cells, auto-switching `Harmony5` to legacy `Harmony`, and rejecting unsupported `Seurat` /
    `RPCA` ATAC paths with explicit messages.

# scop 0.8.7

* **feat**:
  * Added `RunDimsEstimate()` and `DimsEstimatePlot()` for intrinsic dimensionality estimation from
    reductions, integrated into `RunDimsReduction()` and `RunStandardWorkflow()` to automatically select
    useful dimensions when `linear_reduction_dims_use = NULL`.
  * Rename `RunDimReduction()` to `RunDimsReduction()`.
  * Added Seurat v5 integration methods: `CCA_integrate()`, `RPCA_integrate()`, `fastMNN5_integrate()`,
    `Harmony5_integrate()`, and `scVI5_integrate()` via `Seurat::IntegrateLayers()`, and exposed them
    through `RunIntegration()`.
  * Added `Coralysis_integrate()` and exposed Coralysis through `RunIntegration()`, following the
    official Seurat v5 compatible workflow via `SingleCellExperiment`.
  * Added `h5ad_to_srt()` for reading `.h5ad` files directly into `Seurat` objects via
    `scanpy.read_h5ad()`, with automatic CSR/float64 coercion to avoid reticulate conversion issues.
    Layers that fail conversion are gracefully skipped and reported.
  * `adata_to_srt()`: Improved robustness of layer conversion — each layer is now wrapped in
    `tryCatch()` so that individual failures no longer abort the entire conversion; skipped layers are
    reported as warnings.
  * `RunCellChat()`: Enhanced to support condition-specific analyses and pairwise merged comparisons via
    `group_column` and `group_cmp` parameters.
  * Added `RunCellphoneDB()` for running CellphoneDB cell-cell communication analysis on a `Seurat`
    object through the official Python package, with support for species conversion and results stored
    in `srt@tools[["CellphoneDB"]]`.
  * Added `RunNichenetr()` and `RunMultiNichenetr()` for running NicheNet and MultiNicheNet analysis on
    `Seurat` objects with standardized result storage.
  * Added unified cell-cell communication plotting functions `CCCStatPlot()`, `CCCHeatmap()`, and
    `CCCNetworkPlot()` for CellChat, CellphoneDB, NicheNet, and MultiNicheNet results.
  * Remove `CellChatPlot()`.

* **fix**:
  * `RunUMAP2()`: Fixed reduction lookup to check existing reduction names before falling back to
    `DefaultReduction()`, avoiding errors when the exact reduction name is already present.

# scop 0.8.6

* **feat**:
  * Added `RunGSVA()` for gene set variation analysis and `GSVAPlot()` for visualization of
    [GSVA](https://github.com/rcastelo/GSVA) results.
    ([#146](https://github.com/mengxu98/scop/issues/146), [@mengxu98](https://github.com/mengxu98)).
  * Add `RunMetabolism()` and `MetabolismPlot()` for single-cell metabolism scoring
    and visualization using pathway definitions from
    [scMetabolism](https://github.com/wu-yc/scMetabolism)
    ([#146](https://github.com/mengxu98/scop/issues/146), [@mengxu98](https://github.com/mengxu98)).
  * Added `RunDecontX()` and integrated optional `decontX` ambient RNA decontamination into
    `RunCellQC()`, including contamination metadata, optional decontaminated assay output, and
    threshold-based QC filtering. ([#147](https://github.com/mengxu98/scop/issues/147),
    [@mengxu98](https://github.com/mengxu98)).

* **fix**:
  * Fix repeated titles and axis labels in stacked `FeatureStatPlot()` views
    ([#145](https://github.com/mengxu98/scop/issues/145), [@mengxu98](https://github.com/mengxu98);
    thanks to
    [@PanSX-Dr](https://github.com/PanSX-Dr)).

* **data**:
  * Removed the example datasets `ifnb_sub`, `ref_scHCL`, and `ref_scZCL`.

# scop 0.8.5

* **feat**:
  * Default palette changed from `"Paired"` to `"Chinese"`. See `thisplot::ChineseColors()` for details.
  * Unified the `cores` parameter across multiple functions (`DynamicHeatmap()`, `FeatureHeatmap()`,
    `GroupHeatmap()`, and `heatmap_enrichment()`), ensuring `cores` is correctly threaded through to
    `RunEnrichment()`.
  * `RunMonocle2()` and `RunMonocle3()`: Added `xlab` and `ylab` parameters, passed through to internal
    `CellDimPlot()` and `FeatureDimPlot()` calls.
  * `ListDB()`: Now supports multiple species in the `species` parameter simultaneously and adds
    `Species` and `DB` columns to the output data frame for clearer identification.
  * Improve Python environment support on Apple Silicon.
  * `scVI_integrate()`: Unified parameter naming by renaming `num_threads` to `cores` for consistency
    across integration functions.

* **fix**:
  * `PrepareDB()` uses [AnimalTFDB4](https://github.com/mengxu98/datasets/tree/main/AnimalTFDB4) for TF
    annotations and resolves a consistent MP archive date from the server index. Update
    [hTFtarget](https://guolab.wchscu.cn/static/hTFtarget/file_download/tf-target-infomation.txt) and
    [CSPA](https://raw.githubusercontent.com/mengxu98/datasets/main/CSPA/S1_File.xlsx) download
    sources. ([#76](https://github.com/mengxu98/scop/issues/76),
    [@hwa2Hu](https://github.com/hwa2Hu); [#139](https://github.com/mengxu98/scop/issues/139),
    [@pengding774-dot](https://github.com/pengding774-dot);
    [#140](https://github.com/mengxu98/scop/issues/140), [@mengxu98](https://github.com/mengxu98)).
  * `LIGER_integrate()` * Migrated to the `rliger` 2.x workflow (`rliger::runIntegration()` +
    `rliger::quantileNorm()` on `Seurat` object) and now prepares/uses the `ligerScaleData` layer via
    `rliger::scaleNotCenter()` before integration. * Updated argument naming from `LIGER_dims_use` to
    `liger_dims_use`, and removed legacy quantile-normalization parameter compatibility mapping
    (`ref_dataset`), keeping `reference` as the supported interface.

# scop 0.8.4

* **fix**:
  * Align box and violin plots with grouped comparisons
    ([#123](https://github.com/mengxu98/scop/issues/123), [@oranges7](https://github.com/oranges7)).

# scop 0.8.3

* **feat**:
  * Fit dynamic features with [PreTSA](https://github.com/haotian-zhuang/PreTSA/)
    using `RunDynamicFeatures(fit_method = "pretsa")` and configurable spline knots
    ([paper](https://doi.org/10.1186/s13059-026-03994-3)).
  * Add `legend.title` to `CellDimPlot()`, `FeatureDimPlot()`, `ExpressionStatPlot()`, and
    `FeatureStatPlot()`.
  * Moved `StatPlot` function to `thisplot::StatPlot`.

* **fix**:
  * Differential expression plots (`VolcanoPlot()`, `DEtestManhattanPlot()`, `DEtestRingPlot()`): added
    `only.pos = TRUE` for positive-only visualization. `DEtestManhattanPlot()` now keeps the cell-type
    track centered at y = 0 and sizes the track from the nearest point distance around zero.
  * Handle custom databases in `DynamicHeatmap()` and `heatmap_enrichment()` without discarding valid
    enrichment results ([#133](https://github.com/mengxu98/scop/issues/133),
    [@1228849000](https://github.com/1228849000)).

# scop 0.8.2

* **feat**:
  * Add `DEtestPlot()` with volcano, Manhattan, and ring views
    ([#121](https://github.com/mengxu98/scop/issues/121), [@mengxu98](https://github.com/mengxu98);
    thanks to
    [@ericavalentini](https://github.com/ericavalentini)).
  * DE plots accept a stored result table through `res`
    ([#129](https://github.com/mengxu98/scop/issues/129), [@mengxu98](https://github.com/mengxu98)).
  * `PrepareEnv()`: Update `version` parameter to specify the *Python* version of the conda environment.
    Default is `"3.11-1"` on *Windows* and `"3.10-1"` on *macOS* and *Unix*.
    ([#103](https://github.com/mengxu98/scop/issues/103), [@PanSX-Dr](https://github.com/PanSX-Dr)).
  * `RunNMF()`: Add the `cores` parameter for `RunNMF()` and optimize the printed message.

* **fix**:
  * Stop forwarding the unsupported `plot_format` parameter in `RunPalantir()`
    ([#126](https://github.com/mengxu98/scop/issues/126),
    [@christinejay990202-dev](https://github.com/christinejay990202-dev)).

# scop 0.8.1

* **fix**:
  * Respect named `group_palcolor` vectors in `FeatureHeatmap()` and `GroupHeatmap()` and expand
    colours correctly when `within_groups = TRUE`.

* **compatibility**:
  * Rename `group_by` to `group.by` in `RunCellRank()`, `RunDEtest()`, `VolcanoPlot()`, `RunEnrichment()`,
    `EnrichmentPlot()`, `RunGSEA()`, `GSEAPlot()`, `RunPalantir()`, `RunPAGA()`, `RunWOT()` and
    `RunSCVELO()` ([#120](https://github.com/mengxu98/scop/issues/120),
    [@mengxu98](https://github.com/mengxu98)).

# scop 0.8.0

* **feat**:
  * `RunMonocle2()`: New function for performing [Monocle2](https://github.com/mengxu98/monocle)
    trajectory analysis with support for various dimensionality reduction methods (DDRTree, ICA, tSNE,
    SimplePPT, L1-graph, SGL-tree).
  * `RunMonocle3()`: New function for performing
    [Monocle3](https://github.com/cole-trapnell-lab/monocle3) trajectory analysis with support for cell
    ordering, trajectory learning, and pseudotime computation.
  * `RunCytoTRACE()`: New `scop` implementation for running CytoTRACE 2 analysis to predict cellular
    potency scores and categories (Differentiated, Unipotent, Oligopotent, Multipotent, Pluripotent,
    Totipotent) with support for human and mouse species.
  * `CytoTRACEPlot()`: New function for visualizing CytoTRACE 2 analysis results.

# scop 0.7.9

* **compatibility**:
  * Rename `group_by` to `group.by`
    in `RunMonocle3()`, `RunPalantir()`, `RunSCVELO()`, `RunWOT()`, `CellCorHeatmap()`, and
    `RunDynamicFeatures()`.

# scop 0.7.8

* **feat**:
  * `adata_to_srt()`: Removed automatic removal of "X_" prefix from dimensionality reduction names in
    `obsm` keys. The function now preserves original reduction names as they are stored in AnnData
    objects.

* **fix**:
  * Stop forwarding the unsupported `plot_format` parameter in `RunPalantir()`
    ([#114](https://github.com/mengxu98/scop/issues/114), [@Moonerss](https://github.com/Moonerss)).
  * `RunSCVELO()`: Fixed PAGA computation error by replacing `scv.tl.paga` with `sc.tl.paga` (scanpy
    implementation) for better stability. The function now uses the same PAGA implementation as
    `RunPAGA()` function.
  * `RunCellRank()`: Fixed GPCCA Schur decomposition error by adding fallback mechanism. When `brandts`
    method fails with "subspace_angles" error, the function automatically tries `krylov` method. If both
    methods fail, it automatically switches to CFLARE estimator for more robust computation.
  * `RunCellRank()`: Fixed `recover_dynamics` error by ensuring `velocity_graph` and
    `velocity_graph_neg` are properly set before calling `scv.tl.recover_dynamics()` for latent time
    computation.

* **data**:
  * Reducing the size of `pancreas_sub` example dataset.

# scop 0.7.7

* **feat**:
  * `adata_to_srt()` supports Python AnnData, AnnDataR6, and anndataR inputs
    ([#67](https://github.com/mengxu98/scop/issues/67), [@lisch7](https://github.com/lisch7);
    [#91](https://github.com/mengxu98/scop/issues/91),
    [@mengxu98](https://github.com/mengxu98); [follow-up
    comment](https://github.com/mengxu98/scop/issues/91#issuecomment-3659404993)).

* **fix**:
  * `RunDEtest()`: Fixed error when comparing one cluster against multiple clusters using `group1` and
    `group2` parameters. ([#111](https://github.com/mengxu98/scop/issues/111),
    [@zhaoxiaoyan9225](https://github.com/zhaoxiaoyan9225)).
  * `AnnotateFeatures()`: Fixed bug where the function would fail when processing GTF file annotations
    due to column name matching issues during data naming. The function now correctly handles column
    name intersections when merging annotation data.

# scop 0.7.6

* **feat**:
  * `RunDM()`: Added automatic PCA-based dimensionality reduction when using many features (>1000) to
    speed up diffusion map computation. The `npcs` parameter can be used to control the number of
    principal components used for pre-processing.

# scop 0.7.5

* **feat**:
  * `RunDEtest()`: Fixed compatibility issue with
    [SeuratObject](https://satijalab.github.io/seurat-object/) 5.0.0+ by replacing deprecated `Assays()`
    `slot` argument with `LayerData()`. (`#100`, `@mattizecos`).

* **fix**:
  * `CellScoring()`: Fixed bug where the function failed to build results.
    ([#98](https://github.com/mengxu98/scop/issues/98),
    [@SuperrNaruto](https://github.com/SuperrNaruto)).

# scop 0.7.3

* **feat**:
  * `RunCellTypist()`: New function for cell type annotation using the CellTypist method.
  * `CellTypistModels()`: New function for downloading and managing CellTypist pre-trained models.

# scop 0.7.2

Maintenance release.

# scop 0.7.1

* **fix**:
  * `CellDimPlot()`: Fixed issue where NA values appeared in labels.
    ([#93](https://github.com/mengxu98/scop/issues/93), [@12345nkjil](https://github.com/12345nkjil)).

# scop 0.7.0

* **feat**:
  * `PrepareEnv()` uses uv for Python packages, with pip as a fallback.

# scop 0.6.6

Maintenance release.

# scop 0.6.5

* **feat**:
  * `PrepareEnv()` configures Python thread limits and accepts required conda Terms of Service
    automatically, improving environment stability and setup.
    ([#85](https://github.com/mengxu98/scop/issues/85), [@SJTU-wyk](https://github.com/SJTU-wyk)).
  * Fix `PrepareSCExplorer()` theme compatibility across supported Shiny versions
    ([#87](https://github.com/mengxu98/scop/issues/87), [@SiLangJH](https://github.com/SiLangJH)).

# scop 0.6.2

* **feat**:
  * `CellChatPlot()`: Adjusted the size of saved figures for better file size optimization.

# scop 0.6.1

* **fix**:
  * `RunSCExplorer()`: Updated to use `thisplot::palette_list` and `thisplot::slim_data()` instead of
    `scop::palette_list` and `scop::slim_data()`.

# scop 0.6.0

* **feat**:
  * Cache Python environment setup and prepare the environment automatically for trajectory workflows.
  * `cluster_within_group2()`: New function for clustering within groups.

* **compatibility**:
  * Remove `RunMonocle()` and `palette_list`. Use `theme_scop()`, a re-export of `thisplot::theme_this()`.

# scop 0.5.5

* **fix**:
  * Fix arrow sizes in grid-mode `VelocityPlot()` ([#74](https://github.com/mengxu98/scop/issues/74),
    [@zhicungaoyuan18](https://github.com/zhicungaoyuan18)).

# scop 0.5.4

* **fix**:
  * Fixed parameter name error in `CheckDataType()` function calls: changed `data` parameter to `object`
    in `RunKNNMap()`, `RunSymphonyMap()`, `RunScmap()`, `RunPCAMap()`, and `RunSingleR()` functions.
    ([#68](https://github.com/mengxu98/scop/issues/68),
    [@zhicungaoyuan18](https://github.com/zhicungaoyuan18)).
  * Fixed `SingleCellExperiment` object creation in `RunScmap()` and `RunSingleR()` functions: changed
    from coercing `SummarizedExperiment` to directly constructing `SingleCellExperiment` objects.

# scop 0.5.3

* **feat**:
  * `PrepareDB()`: Changed default `Ensembl_version` parameter from `103` to `NULL` for more flexible
    version handling.

# scop 0.5.1

Maintenance release.

# scop 0.5.0

* **feat**:
  * Analyze and visualize cell communication in human, mouse and zebrafish data
    with [CellChat](https://github.com/jinworks/CellChat) via `RunCellChat()` and
    `CellChatPlot()`.

# scop 0.4.0

* **feat**:
  * Compare cell proportions across conditions with `RunProportionTest()` and visualize permutation
    test results with `ProportionTestPlot()`.

# scop 0.3.4

Maintenance release.

# scop 0.3.3

Maintenance release.

# scop 0.3.2

* **feat**:
  * `GetFeaturesData()` and `AddFeaturesData()`: Enhanced argument clarity, added input validation, and
    standardized return values for `Seurat`, `Assay`, and `Assay5` objects.
  * `CellCorHeatmap()`: - Renamed parameters: `query_cell_annotation` → `query_annotation`,
    `ref_cell_annotation` → `ref_annotation`. - Improved error message formatting through cli
    formatting. - Simplified variable assignments and improved readability.

# scop 0.3.1

* **feat**:
  * `EnrichmentPlot()` and `GSEAPlot()`: Removed conditional font face styling (`face = ifelse()` logic)
    for better text rendering consistency. Set the default value of `lineheight` from `0.5` to `0.7`.

# scop 0.3.0

* **fix**:
  * Fix crashes and improve Apple Silicon support for Python-based trajectory, embedding, and doublet
    detection workflows.

# scop 0.2.9

Maintenance release.

# scop 0.2.7

* **feat**:
  * Update `CheckDataType()` to *S4* class function.

* **data**:
  * Delete `lifemap` data, including: `lifemap_cell`, `lifemap_compartment` and `lifemap_organ`.
  * Reconstructed the sample data for both `panc8_sub` and `pancreas_sub`, retaining only the basic
    `Seurat` object.

# scop 0.2.6

* **feat**:
  * Added `remove_r()` function for easy remove *R* packages.
  * Rename function: `RemovePackages()` to `remove_python()`.
  * Delete useless import packages: `BBmisc`, `BiocManager`, `covr`, `devtools`, `promises` and `withr`.

# scop 0.2.5

* **feat**:
  * Rename function: `palette_scop()` to `palette_colors()`.

# scop 0.2.4

* **feat**:
  * Rename functions: `check_srt_merge()` to `CheckDataMerge()`, `check_srt_list()` to `CheckDataList`
    and `check_data_type()` to `CheckDataType`.

# scop 0.2.2

Maintenance release.

# scop 0.2.0

* **feat**:
  * Added `remove_python()` function for easy remove *Python* packages.

* **fix**:
  * Corrected an issue in `py_to_r2()` function (intrinsic function), which ensures that
    Python-dependent functions like `RunPAGA()` and `RunSCVELO()` function run correctly.

# scop 0.1.9

* **feat**:
  * Update `CellScoring()` and `AddModuleScore2()` functions. Now, new parameters `cores` and `verbose`
    have been added.

# scop 0.1.5

* **fix**:
  * Fix an error in `RunPalantir()` ([#23](https://github.com/mengxu98/scop/issues/23),
    [@HUI950319](https://github.com/HUI950319)).

# scop 0.1.4

* **feat**:
  * Manage conda environments and Python packages with `PrepareEnv()`, `ListEnv()` and `RemoveEnv()`.

# scop 0.1.3

* **feat**:
  * Added `TACSPlot()` function for creating FACS-like plots. Please refer to [Kernfeld et al.
    paper](https://doi.org/10.1016/j.immuni.2018.04.015) and
    [Github](https://github.com/maehrlab/thymusatlastools2/blob/f8b51ad684d56b2eeda780787eb9ad4ff3003eef/R/data_handling_seurat.R#L271)
    for specific information.

# scop 0.0.9

* **fix**:
  * The default *Python* version is now set to `3.10-1`.

# scop 0.0.6

* **feat**:
  * Add `GetAssayData5()` function, a reimplementation of `GetAssayData()`, for compatibility with
    Seurat v5 `Assay` objects.
  * Updated `GetFeaturesData()` and `AddFeaturesData()` function to support retrieving and adding
    feature metadata.

# scop 0.0.5

* **data**:
  * Updated the `pancreas_sub` and `panc8_sub` test datasets to the Seurat v5 object format.

# scop 0.0.1

* **feat**:
  * Initial release.
