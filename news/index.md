# Changelog

## scop (development version)

- **compatibility**:
  - Select network methods with `RunGRN(methods = ...)` rather than
    `grn_method`. Seurat calls return the updated object; use
    `return_type = "edges"` for an edge table. Matrix calls still return
    an edge table by default.
  - Use `object` instead of `srt` (`srt` still works where deprecated)
    and `cores` for thread counts. Use Seurat’s `SCTransform()` in place
    of scop’s SCT helpers.
  - [`RunscTenifoldKnk()`](https://mengxu98.github.io/scop/reference/RunScTenifoldKnk.md)
    drops `backend` and replaces `qc_min_cells` with `qc_min_pct`.
    [`RunCellRank()`](https://mengxu98.github.io/scop/reference/RunCellRank.md),
    [`RunPalantir()`](https://mengxu98.github.io/scop/reference/RunPalantir.md),
    and
    [`RunSCENICPlus()`](https://mengxu98.github.io/scop/reference/RunSCENICPlus.md)
    drop `allow_approximate`. Use
    [`DynamicHeatmap()`](https://mengxu98.github.io/scop/reference/DynamicHeatmap.md),
    [`DynamicPlot()`](https://mengxu98.github.io/scop/reference/DynamicPlot.md),
    or
    [`EnrichmentPlot()`](https://mengxu98.github.io/scop/reference/EnrichmentPlot.md)
    for views removed from
    [`CellRankPlot()`](https://mengxu98.github.io/scop/reference/CellRankPlot.md).
  - FOV plots show y increasing downwards by default; use
    `flip.y = FALSE` to restore the previous display. Stored coordinates
    do not change. Rerun old spatial results if their coordinate source
    cannot be verified.
- **feat**:
  - Run transcriptomic, time-resolved, and paired RNA–ATAC network
    methods with
    [`RunGRN()`](https://mengxu98.github.io/scop/reference/RunGRN.md).
    Use
    [`GetGRN()`](https://mengxu98.github.io/scop/reference/GetGRN.md) to
    inspect results and
    [`GRNPlot()`](https://mengxu98.github.io/scop/reference/GRNPlot.md)
    to draw them.
    [`PrepareDB()`](https://mengxu98.github.io/scop/reference/PrepareDB.md)
    can prepare references for LINGER and SCENIC+.
  - Add pathway and ligand–receptor hierarchy views to
    [`CCCNetworkPlot()`](https://mengxu98.github.io/scop/reference/CCCNetworkPlot.md).
    The circle remains the default.
  - Support Atera and mixed Visium HD inputs, and extend ATAC and
    multiome workflows with region counts, motif plots, and footprint
    analysis.
  - Add
    [`CellTreePlot()`](https://mengxu98.github.io/scop/reference/CellTreePlot.md)
    and CellOracle workflows.
    [`RunEnrichment()`](https://mengxu98.github.io/scop/reference/RunEnrichment.md)
    accepts a gene background via `universe`;
    [`GroupHeatmap()`](https://mengxu98.github.io/scop/reference/GroupHeatmap.md)
    accepts separate expression and percentage legend settings.
- **fix**:
  - RegDiffusion uses a separate Python environment. SCENIC with
    `backend = "cpp"` does not require a Python environment.
  - Fix extra blank pages in exported communication plots. Keep heatmap
    legends on the right by default and simplify bubble legends.
  - Prevent conflicting pandas installs in
    [`PrepareEnv()`](https://mengxu98.github.io/scop/reference/PrepareEnv.md)
    ([\#561](https://github.com/mengxu98/scop/issues/561),
    [@River366](https://github.com/River366);
    [\#562](https://github.com/mengxu98/scop/issues/562),
    1.  and fix large-data neighbor searches in
        [`RunPAGA()`](https://mengxu98.github.io/scop/reference/RunPAGA.md).
  - Preserve numeric annotations with missing values in
    [`FeatureHeatmap()`](https://mengxu98.github.io/scop/reference/FeatureHeatmap.md).
    Keep GSEA weights finite when reported P values are zero.
  - Correct Palantir, CellRank, and scVelo calculations. Previously
    computed results may change.
- **docs**:
  - Add a walkthrough for single-cell and spatial communication analysis
    and plotting.

## scop 0.9.2

- **compatibility**:
  - [`RunSpatialGradientFeatures()`](https://mengxu98.github.io/scop/reference/RunSpatialGradientFeatures.md)
    drops older arguments such as `sample_name`, `platform`, `distance`,
    and `annotation_ids`. Use `image`, `coord.cols`, `coordinate_space`,
    and the documented screening options.
  - [`RunMonocle2()`](https://mengxu98.github.io/scop/reference/RunMonocle2.md)
    ignores the deprecated `backend` and `n_neighbors` arguments. Supply
    a trajectory State to `root_state`, not a `group.by` label.
  - Use `object` instead of `srt`. The deprecated alias is accepted
    until 1.0.0 where supported;
    [`RunVECTOR()`](https://mengxu98.github.io/scop/reference/RunVECTOR.md),
    [`VECTORPlot()`](https://mengxu98.github.io/scop/reference/VECTORPlot.md),
    [`RuntAge()`](https://mengxu98.github.io/scop/reference/RuntAge.md),
    [`tAgePlot()`](https://mengxu98.github.io/scop/reference/tAgePlot.md),
    [`RunscTenifoldNet()`](https://mengxu98.github.io/scop/reference/RunscTenifoldNet.md),
    and
    [`PrepareSCExplorer()`](https://mengxu98.github.io/scop/reference/PrepareSCExplorer.md)
    take `object` only.
  - Remove `RunSpatialDWLS()`. Use
    [`RunRCTD()`](https://mengxu98.github.io/scop/reference/RunRCTD.md),
    [`RunCARD()`](https://mengxu98.github.io/scop/reference/RunCARD.md),
    or
    [`RunSPOTlight()`](https://mengxu98.github.io/scop/reference/RunSPOTlight.md)
    with
    [`SpatialDeconvolutionPlot()`](https://mengxu98.github.io/scop/reference/SpatialDeconvolutionPlot.md).
  - Remove `SpatialEcoTyperCompositionPlot()` and
    `SpatialEcoTyperSpatialPlot()`. Use
    [`CellStatPlot()`](https://mengxu98.github.io/scop/reference/CellStatPlot.md)
    and
    [`SpatialSpotPlot()`](https://mengxu98.github.io/scop/reference/SpatialSpotPlot.md).
  - [`SpatialGradientPlot()`](https://mengxu98.github.io/scop/reference/SpatialGradientPlot.md)
    now reads only stored `summary`, `line`, and `model` views.
    `surface`/`combined` plot types and current-assay/layer refetch are
    removed.
  - Remove
    [`GetSpatialResult()`](https://mengxu98.github.io/scop/reference/GetSpatialResult.md),
    `ListSpatialMethods()`, `SpatialBackendStatus()`, and
    `SpatialResultInfo()`. Use the result documented by each analysis
    function.
- **feat**:
  - `RunSpatialIntegration(store_object = FALSE)` omits the complete
    PRECAST object but retains summaries and plotting data.
  - [`SpatialNeighborhoodProfile()`](https://mengxu98.github.io/scop/reference/SpatialNeighborhoodProfile.md)
    reports observed neighbor counts and fractions at multiple distances
    without changing the input object.
  - [`RunDEtest()`](https://mengxu98.github.io/scop/reference/RunDEtest.md)
    excludes pseudobulk samples with fewer than 10 cells per group by
    default. Set `min.cells.sample = 1` to retain the previous behavior.
  - [`RunNichenetr()`](https://mengxu98.github.io/scop/reference/RunNichenetr.md)
    and
    [`RunMultiNichenetr()`](https://mengxu98.github.io/scop/reference/RunMultiNichenetr.md)
    can export merged interaction and activity tables with
    `merged_table_file`; existing files are not overwritten.
  - Add BANKSY, SmoothClust, SpotSweeper QC, and SpaNorm to the spatial
    workflow. SpaNorm keeps original counts separate from normalized
    expression.
- **change**:
  - [`ReadSpatialData()`](https://mengxu98.github.io/scop/reference/ReadSpatialData.md)
    uses Seurat for Visium, Visium HD, and Xenium and records the
    selected image, assay, and coordinate units.
  - Preprocessing respects `do_normalization = FALSE`, including for
    externally normalized input.
- **fix**:
  - Cell2location retains all original spots, marking filtered ones as
    missing. Results with unknown or inconsistent spot IDs are rejected.
  - Spatial and deconvolution maps respect cutoffs, quantiles, and
    `combine = FALSE`, keep comparable legends for constant values, and
    retain factor order and named colors.
  - Spatial plots preserve coordinate aspect ratios and accept metadata
    names containing spaces.
    [`SpatialCellPlot()`](https://mengxu98.github.io/scop/reference/SpatialCellPlot.md)
    gains layout and legend controls and respects the selected assay and
    layer.
  - Spatial integration maps use each sample’s matching image. Aligned
    views do not overlay raw images.
  - Deconvolution reports unassigned spots separately rather than
    assigning zero-weight spots to a cell type.
  - Restore `cores` support for SpatialEcoTyper and MERINGUE; the
    deprecated `ncores` alias still works.
  - SpaTalk and COMMOT plots honor custom themes.
  - Fix duplicate data-object arguments in doublet calling and prevent
    R-only arguments from being passed to Python wrappers.
  - [`srt_to_adata()`](https://mengxu98.github.io/scop/reference/srt_to_adata.md)
    retains velocity layers such as `spliced` and `unspliced` in Seurat
    v5 objects and reports missing layers.
  - `MistyRPlot(measure =)` selects the numeric result column explicitly
    (`gain.R2`/`gain.RMSE` or `contribution`/`importance`).
  - PRECAST outputs must match Seurat cell identities.
  - Spatial coordinate contract v3 preserves axis settings across
    subsetting and renaming. Rerun coordinate-dependent results created
    with v2.
  - Spatial point and pie plots match network and boundary orientation
    by default. SpatialExperiment exports use raw coordinates.
  - Spatial integration and SpatialEcoTyper match images to samples, and
    SpotSweeper restores the original cell order.
  - Neighborhood summaries distinguish zero counts from untested cells
    and honor the saved analysis scope.
  - [`RunMonocle2()`](https://mengxu98.github.io/scop/reference/RunMonocle2.md)
    skips dispersion fitting unless requested by `feature_type = "Disp"`
    or `show_plot = TRUE`. Monocle 2.9.3 fixes the sparse-matrix limit
    in dispersion fitting.
- **perf**:
  - Speed up
    [`RunMonocle2()`](https://mengxu98.github.io/scop/reference/RunMonocle2.md)
    ordering without changing pseudotime, trajectory states, or the root
    cell.
  - [`ScaleData()`](https://mengxu98.github.io/scop/reference/ScaleData.md)
    supports Assay5 cell subsets; SPARK-X retains sparse input.
- **deps**:
  - Require thisutils \>= 0.5.2.
- **data**:
  - Remove `pbmc_celltypist_sub`, `visium_human_pancreas_results_sub`,
    `visium_human_pancreas_pair_sub`, and
    `xenium_human_pancreas_boundaries_sub`. The examples now reuse
    `pbmcmultiome_sub` and `visium_human_pancreas_sub` and compute
    results when needed.
- **docs**:
  - Refresh Spatial Analysis tutorials with a Visium example,
    platform-specific imports, and SpatialExperiment/Giotto conversion.

## scop 0.9.1

- **compatibility**:
  - Remove the `CaSpER` option from
    [`RunCNV()`](https://mengxu98.github.io/scop/reference/RunCNV.md)
    because it crashes on R \>= 4.5. Use `copykat`, `fastCNV`, `scevan`,
    `infercnv`, or `numbat`.
- **feat**:
  - Speed up Seurat-compatible preprocessing and integration while
    retaining Seurat fallbacks. `SCTransform(vst.flavor = "v2")` accepts
    additional regression designs and `latent.data`.
  - Added
    [`CellScoringPlot()`](https://mengxu98.github.io/scop/reference/CellScoringPlot.md)
    for paired group/score UMAPs, score distributions, threshold
    proportions, and complete multi-program layouts from
    [`CellScoring()`](https://mengxu98.github.io/scop/reference/CellScoring.md)
    results.
  - Extend CellRank and Palantir workflows with MAGIC, fate and
    transition summaries, trend modules, and module enrichment.
  - Add
    [`RunCOMMOT()`](https://mengxu98.github.io/scop/reference/RunCOMMOT.md),
    [`COMMOTPlot()`](https://mengxu98.github.io/scop/reference/COMMOTPlot.md),
    [`RunSpaTalk()`](https://mengxu98.github.io/scop/reference/RunSpaTalk.md),
    and
    [`SpaTalkPlot()`](https://mengxu98.github.io/scop/reference/SpaTalkPlot.md)
    for spatial communication analysis and visualization.
  - Add spatial network overlays for SpatialCellChat, SpaTalk, and
    COMMOT.
  - Validate the five supported
    [`RunCNV()`](https://mengxu98.github.io/scop/reference/RunCNV.md)
    methods against their reference workflows.
  - Remove `RunSpatialQM()`, the `RunSemla*()` wrappers, and the BASS
    and SpatialMNN options in
    [`RunSpatialIntegration()`](https://mengxu98.github.io/scop/reference/RunSpatialIntegration.md).
    PRECAST remains available. Remove the SPATA2 option and converters;
    [`RunSpatialGradientFeatures()`](https://mengxu98.github.io/scop/reference/RunSpatialGradientFeatures.md)
    retains its C++ backend.
  - [`RunMERINGUE()`](https://mengxu98.github.io/scop/reference/RunMERINGUE.md)
    supports `backend = "cpp"` for faster permutation tests; use
    `backend = "r"` to run the MERINGUE implementation.
  - Extend
    [`DorotheaPlot()`](https://mengxu98.github.io/scop/reference/DorotheaPlot.md)
    with comparison, activity, and target-gene views.
  - Add
    [`RunIntegrationBenchmark()`](https://mengxu98.github.io/scop/reference/RunIntegrationBenchmark.md)
    and
    [`IntegrationBenchmarkPlot()`](https://mengxu98.github.io/scop/reference/IntegrationBenchmarkPlot.md).
    Replace `LISIPlot()` with
    `IntegrationBenchmarkPlot(plot_type = "box")`.
  - Extend SCENIC and SCENICPlus plots with activity, coverage,
    regulatory networks, and overlap views.
- **change**:
  - `RunBenchmark()` / `BenchmarkPlot()` are replaced by
    [`RunSpatialBenchmark()`](https://mengxu98.github.io/scop/reference/RunSpatialBenchmark.md)
    /
    [`SpatialBenchmarkPlot()`](https://mengxu98.github.io/scop/reference/SpatialBenchmarkPlot.md).
    The old names are removed.
  - Replace `ListLIANAResources()` with
    [`ListCCCDB()`](https://mengxu98.github.io/scop/reference/ListCCCDB.md).
    Move CellTalk and CellChat database preparation from
    [`PrepareDB()`](https://mengxu98.github.io/scop/reference/PrepareDB.md)
    to
    [`PrepareCCCDB()`](https://mengxu98.github.io/scop/reference/PrepareCCCDB.md).
  - Reuse Scanpy and scVelo results from converted AnnData objects in
    plotting and downstream analyses.
- **fix**:
  - [`RunCellRank()`](https://mengxu98.github.io/scop/reference/RunCellRank.md)
    retries fate calculations without PETSc and defaults to
    `schur_method = "brandts"`. `"krylov"` remains available when its
    dependencies are installed
    ([\#380](https://github.com/mengxu98/scop/issues/380),
    [@christinejay990202-dev](https://github.com/christinejay990202-dev)).
  - CellRank plots can use saved transitions and trend modules; driver
    enrichment selects the gene-ID column that matches the input.
  - Coordinate-contract validation now covers unified CCC plots for
    SpatialCellChat, COMMOT, and SpaTalk without rejecting
    coordinate-independent SpatialDWLS proportions. Explicit
    `coordinate_space = "legacy_display"` analysis preserves its
    historical lowres-to-hires fallback; current display plotting
    remains strict about the selected scale.
  - Spatial coordinate contract v2 now reads full-resolution
    VisiumV1/VisiumV2 coordinates, restores the `imagerow`/`imagecol`
    order that Seurat’s standard VisiumV2 loader stores positionally as
    centroid `x`/`y`, preserves explicit generic FOV `x`/`y`, normalizes
    only explicitly named legacy image row/column coordinates, and
    applies exactly one selected `lowres` or `hires` display transform.
    [`SpatialCoordinates()`](https://mengxu98.github.io/scop/reference/SpatialCoordinates.md),
    HE-overlay point/pie/network plots, and their public wrappers gain
    an appended `image.scale` argument; variadic wrappers keep it
    named-only after `...`. Raw SpatialCellChat analysis no longer
    requires an available display scale, and coordinate-independent
    producers no longer claim a coordinate-contract version. Users no
    longer need to modify Seurat `@scale.factors` slots.
    Coordinate-dependent stored results created under an older or
    unknown contract must be rerun.
  - [`RunSlingshot()`](https://mengxu98.github.io/scop/reference/RunSlingshot.md)
    / `CellDimPlot(lineages=)` no longer fail with
    `scale$guide == "none"` on ggplot2 \>= 3.5 when `ggnewscale` is
    older than 0.5.0. Colour/fill scales now keep a character `guide`,
    legend overrides go through `guides()`, `ggnewscale` is pinned to
    \>= 0.5.2, and a failed lineage plot no longer discards the
    Slingshot result.
  - [`RunGSEA()`](https://mengxu98.github.io/scop/reference/RunGSEA.md)
    /
    [`RunEnrichment()`](https://mengxu98.github.io/scop/reference/RunEnrichment.md)
    no longer fail with “replacement has 0 rows, data has N” when the
    cached database carries an empty version. The KEGG REST API dropped
    the `Release` line from `/info/<org>`, so
    [`PrepareDB()`](https://mengxu98.github.io/scop/reference/PrepareDB.md)
    now resolves the KEGG version from the release-notes page when the
    info endpoint does not report it (retrieval-date fallback; HPO
    hardened the same way), and the enrichment writers tolerate missing
    versions.
  - [`RunSpaTalk()`](https://mengxu98.github.io/scop/reference/RunSpaTalk.md)
    now reuses stored
    [`RunRCTD()`](https://mengxu98.github.io/scop/reference/RunRCTD.md)
    weights through SpaTalk method 2 and records the deconvolution
    source.
  - [`RunLIANA()`](https://mengxu98.github.io/scop/reference/RunLIANA.md)
    now preserves the field set returned by LIANA’s official consensus
    mode: rank consensus no longer gains all-`NA` aggregate/significance
    placeholders, aggregate consensus no longer gains all-`NA`
    magnitude/specificity placeholders, and deterministic
    ligand-receptor display identifiers are completed during SCOP/LIANA
    export.
  - [`RunCNV()`](https://mengxu98.github.io/scop/reference/RunCNV.md)
    resolves bundled backend annotations for copykat, fastCNV and
    numbat.
  - `RunCNV(numbat)` prefers the plain `seg` column over `seg_label`
    when reading `joint_post` output, so segment identifiers are not
    polluted with the `(loh)` suffix.
  - [`RunCNV()`](https://mengxu98.github.io/scop/reference/RunCNV.md)
    numbat extraction is vectorized (direct index assignment with
    duplicate averaging instead of row-by-row `aggregate`/`strsplit`,
    plus [`split()`](https://rdrr.io/r/base/split.html)-partitioned bin
    statistics): a 300-seg x 2000-cell `joint_post` extraction drops
    from ~16s to ~1.3s (~12x) with bit-identical results.
  - `visium_mouse_brain_slices_sub` rebuilt with the current
    `SeuratObject` so bundled `VisiumV2` images can be subset again.
  - [`RunRCTD()`](https://mengxu98.github.io/scop/reference/RunRCTD.md)
    extracts per-spot `all_weights` from `spacexr` \>= 2.2
    `doublet_mode = "multi"` results.
  - [`RunSpotSweeper()`](https://mengxu98.github.io/scop/reference/RunSpotSweeper.md)
    detects upstream `SpotSweeper::localVariance` breakage on
    `SpatialExperiment` colData and degrades gracefully.
  - `RunSpatialIntegration(PRECAST)` writes the raw coordinates expected
    by `CreatePRECASTObject`.
  - [`RunLIANA()`](https://mengxu98.github.io/scop/reference/RunLIANA.md)
    recognizes `logfc_comb` (and other liana method score columns) as
    the interaction score.
  - Exported `theme_scop` / `theme_spatial` are listed in the pkgdown
    reference index.
  - `DorotheaPlot(plot_type = "volcano")` plots every tested TF, caps
    Wilcoxon underflow on the y-axis, colors points by direction, and
    labels significant TFs. `"targets"` labels only significant genes so
    leader lines no longer pile at x = 0.

## scop 0.9.0

- **feat**:
  - New optional-backend wrappers:
    [`RunCHOIR()`](https://mengxu98.github.io/scop/reference/RunCHOIR.md)
    for significance-based hierarchical clustering and
    [`RunCell2fate()`](https://mengxu98.github.io/scop/reference/RunCell2fate.md)
    for RNA-velocity modeling, both with pinned backend provenance,
    strict result validation, metadata writeback, and resumable
    artifacts.
  - Added
    [`RunCell2location()`](https://mengxu98.github.io/scop/reference/RunCell2location.md)
    for official Python cell2location reference-signature learning and
    spatial abundance mapping, with manifest-validated resume, signature
    reuse, and
    [`Cell2locationPlot()`](https://mengxu98.github.io/scop/reference/Cell2locationPlot.md)
    visualizations.
  - Added
    [`RunCNV()`](https://mengxu98.github.io/scop/reference/RunCNV.md) as
    a unified CNV workflow with optional `copykat`, `infercnv`,
    `SCEVAN`, and `fastCNV` backends, standardized `srt@tools[["CNV"]]`
    storage, and
    [`CNVPlot()`](https://mengxu98.github.io/scop/reference/CNVPlot.md)
    visualizations; added
    [`RunESTIMATE()`](https://mengxu98.github.io/scop/reference/RunESTIMATE.md)
    for stromal/immune/tumor-purity scoring with
    [`EstimateScorePlot()`](https://mengxu98.github.io/scop/reference/EstimateScorePlot.md)
    /
    [`EstimateGenePlot()`](https://mengxu98.github.io/scop/reference/EstimateGenePlot.md).
  - GRN analysis extended:
    [`RunSCENICPlus()`](https://mengxu98.github.io/scop/reference/RunSCENICPlus.md)
    for SCENIC+ multi-omics workflows, plus standalone
    [`RunGRNBoost2()`](https://mengxu98.github.io/scop/reference/RunGRNBoost2.md),
    [`RunGENIE3()`](https://mengxu98.github.io/scop/reference/RunGENIE3.md),
    and
    [`RunCisTarget()`](https://mengxu98.github.io/scop/reference/RunCisTarget.md)
    modules sharing the SCENIC regulon infrastructure.
  - Added
    [`RunSpatialCellChat()`](https://mengxu98.github.io/scop/reference/RunSpatialCellChat.md)
    as a SpatialCellChat v3 producer for cell-, spot-, and
    composition-level communication, with raw-to-micron coordinate
    contracts and schema-v1 provenance;
    [`GetCCCObject()`](https://mengxu98.github.io/scop/reference/GetCCCObject.md)
    and
    [`SpatialCellChatPlot()`](https://mengxu98.github.io/scop/reference/SpatialCellChatPlot.md)
    provide stored-result access.
  - Spatial analysis framework: added spatial contract schema v1
    ([`SpatialCoordinates()`](https://mengxu98.github.io/scop/reference/SpatialCoordinates.md),
    [`GetSpatialResult()`](https://mengxu98.github.io/scop/reference/GetSpatialResult.md),
    [`GetSpatialGraph()`](https://mengxu98.github.io/scop/reference/GetSpatialGraph.md)),
    a shared spatial method registry (`ListSpatialMethods()`,
    `SpatialBackendStatus()`, `SpatialResultInfo()`), strict
    raw-coordinate defaults, and sparse `BiocNeighbors`-backed graph
    kernels for SmoothClust, spatial-variable-feature, and
    spatial-neighborhood paths.
  - Added
    [`RunSpatialBenchmark()`](https://mengxu98.github.io/scop/reference/RunSpatialBenchmark.md)
    and
    [`SpatialBenchmarkPlot()`](https://mengxu98.github.io/scop/reference/SpatialBenchmarkPlot.md)
    for failure-tolerant comparison of stable spatial-domain clustering
    methods (ARI/NMI/purity, runtime, peak memory); added
    [`ClusterTreePlot()`](https://mengxu98.github.io/scop/reference/ClusterTreePlot.md)
    for multi-resolution clustering trees.
  - Visualization improvements:
    [`FeatureStatPlot()`](https://mengxu98.github.io/scop/reference/FeatureStatPlot.md)/`ExpressionStatPlot()`
    gain `auto_comparison`;
    [`GSVAPlot()`](https://mengxu98.github.io/scop/reference/GSVAPlot.md)
    gains a `mode = "diff"` two-group pathway test;
    [`FeatureHeatmap()`](https://mengxu98.github.io/scop/reference/FeatureHeatmap.md),
    [`DynamicHeatmap()`](https://mengxu98.github.io/scop/reference/DynamicHeatmap.md),
    and
    [`GroupHeatmap()`](https://mengxu98.github.io/scop/reference/GroupHeatmap.md)
    compact long multi-term annotations;
    [`CellCorHeatmap()`](https://mengxu98.github.io/scop/reference/CellCorHeatmap.md)
    gains `legend.position`.
  - Speed up preprocessing, marker detection, reduction, trajectory
    inference, gene-set scoring, and spatial graph calculations.
  - [`RunMetabolism()`](https://mengxu98.github.io/scop/reference/RunMetabolism.md)
    now builds gene sets via
    [`PrepareDB()`](https://mengxu98.github.io/scop/reference/PrepareDB.md)
    by default with species-aware conversion;
    [`PrepareDB()`](https://mengxu98.github.io/scop/reference/PrepareDB.md)
    accepts local single-file database sources (MSigDB, CORUM, JASPAR,
    TRRUST, CellChat, and more);
    [`RunSCENIC()`](https://mengxu98.github.io/scop/reference/RunSCENIC.md)
    gained a `genome` parameter for hg38/hg19 reference selection.
  - [`RunSpatialNeighborhood()`](https://mengxu98.github.io/scop/reference/RunSpatialNeighborhood.md)
    defaults to observed-neighborhood summaries; the standard spatial
    workflow records per-stage requested/completed/skipped/failed state
    and reports partial completion.
- **change**:
  - Renamed
    [`standard_scop()`](https://mengxu98.github.io/scop/reference/deprecated-workflows.md)
    to
    [`RunStandardWorkflow()`](https://mengxu98.github.io/scop/reference/RunStandardWorkflow.md)
    and
    [`integration_scop()`](https://mengxu98.github.io/scop/reference/deprecated-workflows.md)
    to
    [`RunIntegration()`](https://mengxu98.github.io/scop/reference/RunIntegration.md)
    (multi-method support via `integration_methods`); renamed
    [`db_scDblFinder()`](https://mengxu98.github.io/scop/reference/deprecated-doublet-callers.md),
    [`db_scds()`](https://mengxu98.github.io/scop/reference/deprecated-doublet-callers.md),
    [`db_Scrublet()`](https://mengxu98.github.io/scop/reference/deprecated-doublet-callers.md),
    and
    [`db_DoubletDetection()`](https://mengxu98.github.io/scop/reference/deprecated-doublet-callers.md)
    to
    [`RunscDblFinder()`](https://mengxu98.github.io/scop/reference/RunscDblFinder.md),
    [`Runscds()`](https://mengxu98.github.io/scop/reference/Runscds.md),
    [`RunScrublet()`](https://mengxu98.github.io/scop/reference/RunScrublet.md),
    and
    [`RunDoubletDetection()`](https://mengxu98.github.io/scop/reference/RunDoubletDetection.md).
    Old entry points emit deprecation warnings and will be removed in
    version 1.0.0.
  - Spatial analysis, plotting, and framework conversion now require
    explicit `image` selection for multi-image objects;
    distance-sensitive producers default to raw acquisition coordinates
    (`coordinate_space = "legacy_display"` remains available).
- **data**:
  - Added `visium_human_pancreas_sub`, a Visium human pancreas spatial
    example dataset
    ([GSE254829](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254829))
    with spatial image data and CODA-derived annotations, for spatial
    analysis.

## scop 0.8.9

- **feat**:
  - Add
    [`loom_to_srt()`](https://mengxu98.github.io/scop/reference/loom_to_srt.md)
    without requiring Python, preserving velocity layers, and
    [`loom_to_adata()`](https://mengxu98.github.io/scop/reference/loom_to_adata.md)
    for AnnData output.
  - Add `RunBulk()` for differential expression, deconvolution, and
    cell-type-specific differential expression, with method-specific
    settings and standard result storage.
  - Bulk results work with existing enrichment and GSEA plots.
  - Added explicit `Remotes` entries for `mengxu98/thisplot` and
    `mengxu98/thisutils` so source installs can resolve the minimum
    imported versions required by SCOP.
  - [`RunLIANA()`](https://mengxu98.github.io/scop/reference/RunLIANA.md)
    stores consensus alongside earlier results and aggregates resources
    separately.
  - [`RunCCC()`](https://mengxu98.github.io/scop/reference/RunCCC.md)
    adds more methods while keeping CellChat, CellphoneDB, and LIANA as
    defaults. Plot methods separately or compare support and
    within-method ranks.
  - Unified communication results respect context filters and
    significance thresholds. `skip_failed = TRUE` records errors and
    continues with available methods.
- **fix**:
  - Reduce memory use in gene-set scoring, cell QC, graph operations,
    reductions, and standard workflows by keeping sparse data or
    accessing only needed features.
  - Fix Seurat v4 layer selection and PCA centering. Reject integration
    methods that require a v5 assay when given a v4 object.
  - [`RunIntegration()`](https://mengxu98.github.io/scop/reference/RunIntegration.md):
    Added early detection for v5-only integration methods (`CCA`,
    `RPCA`, `fastMNN5`, `Harmony5`, `scVI5`) to provide a clear,
    actionable error message when used with Seurat v4 `Assay` objects,
    rather than failing deep in the call stack.

## scop 0.8.8

- **fix**:
  - Added optional wrappers for
    [`RunDorothea()`](https://mengxu98.github.io/scop/reference/RunDorothea.md),
    [`RunBayesSpace()`](https://mengxu98.github.io/scop/reference/RunBayesSpace.md),
    and
    [`RunscTenifoldKnk()`](https://mengxu98.github.io/scop/reference/RunScTenifoldKnk.md).
  - [`PrepareEnv()`](https://mengxu98.github.io/scop/reference/PrepareEnv.md)
    supports mamba and micromamba. It checks for Python conflicts before
    switching interpreters and keeps support for packages that require
    older setuptools.
  - [`PrepareEnv()`](https://mengxu98.github.io/scop/reference/PrepareEnv.md):
    The default `modules = NULL` environment no longer includes `scomm`;
    install it explicitly with `modules = "scomm"` because the
    TensorFlow/scOMM stack conflicts with the default JAX/scVI stack
    through incompatible `ml-dtypes` requirements.
  - Reduce memory use during preprocessing, cluster reordering, and
    marker filtering; retain feature selection from the requested layer.
  - Use `backend = "cpp"` by default for metabolism, GSVA, cell scoring,
    and enrichment where supported. Use `backend = "r"` for the previous
    behavior.
  - Expand C++ scoring to ssGSEA, Z-score, PLAGE, GSVA and optional
    AUCell; `cpp_chunk_size` controls GSVA memory use.
  - `CellScoring(method = "AUCell")`: Fixed score-name assignment when
    only one feature list is scored, avoiding vector dropping before
    metadata column names are applied.
  - `RunMetabolism(method = "VISION")`: Fixed signature construction so
    in-memory gene sets are passed as
    [`VISION::Signature`](https://yoseflab.github.io/VISION/reference/Signature.html)
    objects instead of being interpreted as file paths.
  - [`DynamicHeatmap()`](https://mengxu98.github.io/scop/reference/DynamicHeatmap.md)
    shows term names for custom enrichment databases instead of fallback
    IDs ([\#160](https://github.com/mengxu98/scop/issues/160), 1; thanks
    to [@Pineapple-wen6](https://github.com/Pineapple-wen6)).
  - [`RunIntegration()`](https://mengxu98.github.io/scop/reference/RunIntegration.md):
    Improved `ChromatinAssay` handling by standardizing ATAC reductions
    after integration, avoiding non-interactive small-batch blocking,
    clipping `TFIDF/rlsi` anchor dims to available cells, auto-switching
    `Harmony5` to legacy `Harmony`, and rejecting unsupported `Seurat` /
    `RPCA` ATAC paths with explicit messages.
- **deps**:
  - Require thisplot \>= 0.3.8 and thisutils \>= 0.4.5.

## scop 0.8.7

- **feat**:
  - Added
    [`RunDimsEstimate()`](https://mengxu98.github.io/scop/reference/RunDimsEstimate.md)
    and
    [`DimsEstimatePlot()`](https://mengxu98.github.io/scop/reference/DimsEstimatePlot.md)
    for intrinsic dimensionality estimation from reductions, integrated
    into
    [`RunDimsReduction()`](https://mengxu98.github.io/scop/reference/RunDimsReduction.md)
    and
    [`RunStandardWorkflow()`](https://mengxu98.github.io/scop/reference/RunStandardWorkflow.md)
    to automatically select useful dimensions when
    `linear_reduction_dims_use = NULL`.
  - Renamed `RunDimReduction()` to
    [`RunDimsReduction()`](https://mengxu98.github.io/scop/reference/RunDimsReduction.md)
    and updated downstream callers/documentation accordingly.
  - Added Seurat v5 integration methods:
    [`CCA_integrate()`](https://mengxu98.github.io/scop/reference/CCA_integrate.md),
    [`RPCA_integrate()`](https://mengxu98.github.io/scop/reference/RPCA_integrate.md),
    [`fastMNN5_integrate()`](https://mengxu98.github.io/scop/reference/fastMNN5_integrate.md),
    [`Harmony5_integrate()`](https://mengxu98.github.io/scop/reference/Harmony5_integrate.md),
    and
    [`scVI5_integrate()`](https://mengxu98.github.io/scop/reference/scVI5_integrate.md)
    via
    [`Seurat::IntegrateLayers()`](https://satijalab.org/seurat/reference/IntegrateLayers.html),
    and exposed them through
    [`RunIntegration()`](https://mengxu98.github.io/scop/reference/RunIntegration.md).
  - Added
    [`Coralysis_integrate()`](https://mengxu98.github.io/scop/reference/Coralysis_integrate.md)
    and exposed Coralysis through
    [`RunIntegration()`](https://mengxu98.github.io/scop/reference/RunIntegration.md),
    following the official Seurat v5 compatible workflow via
    `SingleCellExperiment`.
  - Added
    [`h5ad_to_srt()`](https://mengxu98.github.io/scop/reference/h5ad_to_srt.md)
    for reading `.h5ad` files directly into `Seurat` objects via
    `scanpy.read_h5ad()`, with automatic CSR/float64 coercion to avoid
    reticulate conversion issues. Layers that fail conversion are
    gracefully skipped and reported.
  - [`adata_to_srt()`](https://mengxu98.github.io/scop/reference/adata_to_srt.md):
    Improved robustness of layer conversion — each layer is now wrapped
    in [`tryCatch()`](https://rdrr.io/r/base/conditions.html) so that
    individual failures no longer abort the entire conversion; skipped
    layers are reported as warnings.
  - [`RunCellChat()`](https://mengxu98.github.io/scop/reference/RunCellChat.md):
    Enhanced to support condition-specific analyses and pairwise merged
    comparisons via `group_column` and `group_cmp` parameters.
  - Added
    [`RunCellphoneDB()`](https://mengxu98.github.io/scop/reference/RunCellphoneDB.md)
    for running CellphoneDB cell-cell communication analysis on a
    `Seurat` object through the official Python package, with support
    for species conversion and results stored in
    `srt@tools[["CellphoneDB"]]`.
  - Added
    [`RunNichenetr()`](https://mengxu98.github.io/scop/reference/RunNichenetr.md)
    and
    [`RunMultiNichenetr()`](https://mengxu98.github.io/scop/reference/RunMultiNichenetr.md)
    for running NicheNet and MultiNicheNet analysis on `Seurat` objects
    with standardized result storage.
  - Added unified cell-cell communication plotting functions
    [`CCCStatPlot()`](https://mengxu98.github.io/scop/reference/CCCStatPlot.md),
    [`CCCHeatmap()`](https://mengxu98.github.io/scop/reference/CCCHeatmap.md),
    and
    [`CCCNetworkPlot()`](https://mengxu98.github.io/scop/reference/CCCNetworkPlot.md)
    for CellChat, CellphoneDB, NicheNet, and MultiNicheNet results.
  - Remove `CellChatPlot()`.
- **fix**:
  - [`RunUMAP2()`](https://mengxu98.github.io/scop/reference/RunUMAP2.md):
    Fixed reduction lookup to check existing reduction names before
    falling back to
    [`DefaultReduction()`](https://mengxu98.github.io/scop/reference/DefaultReduction.md),
    avoiding errors when the exact reduction name is already present.

## scop 0.8.6

- **feat**:
  - Added
    [`RunGSVA()`](https://mengxu98.github.io/scop/reference/RunGSVA.md)
    for gene set variation analysis and
    [`GSVAPlot()`](https://mengxu98.github.io/scop/reference/GSVAPlot.md)
    for visualization of [GSVA](https://github.com/rcastelo/GSVA)
    results. ([\#146](https://github.com/mengxu98/scop/issues/146) (1)).
  - Add
    [`RunMetabolism()`](https://mengxu98.github.io/scop/reference/RunMetabolism.md)
    and
    [`MetabolismPlot()`](https://mengxu98.github.io/scop/reference/MetabolismPlot.md)
    for single-cell metabolism scoring and visualization
    ([\#146](https://github.com/mengxu98/scop/issues/146), 1).
  - Added
    [`RunDecontX()`](https://mengxu98.github.io/scop/reference/RunDecontX.md)
    and integrated optional `decontX` ambient RNA decontamination into
    [`RunCellQC()`](https://mengxu98.github.io/scop/reference/RunCellQC.md),
    including contamination metadata, optional decontaminated assay
    output, and threshold-based QC filtering.
    ([\#147](https://github.com/mengxu98/scop/issues/147) (1)).
- **fix**:
  - Fix repeated titles and axis labels in stacked
    [`FeatureStatPlot()`](https://mengxu98.github.io/scop/reference/FeatureStatPlot.md)
    views ([\#145](https://github.com/mengxu98/scop/issues/145), 1;
    thanks to [@PanSX-Dr](https://github.com/PanSX-Dr)).
- **data**:
  - Removed the example datasets `ifnb_sub`, `ref_scHCL`, and
    `ref_scZCL`.

## scop 0.8.5

- **feat**:
  - Default palette changed from `"Paired"` to `"Chinese"`. See
    [`thisplot::ChineseColors()`](https://mengxu98.github.io/thisplot/reference/ChineseColors.html)
    for details.
  - Unified the `cores` parameter across multiple functions
    ([`DynamicHeatmap()`](https://mengxu98.github.io/scop/reference/DynamicHeatmap.md),
    [`FeatureHeatmap()`](https://mengxu98.github.io/scop/reference/FeatureHeatmap.md),
    [`GroupHeatmap()`](https://mengxu98.github.io/scop/reference/GroupHeatmap.md),
    and `heatmap_enrichment()`), ensuring `cores` is correctly threaded
    through to
    [`RunEnrichment()`](https://mengxu98.github.io/scop/reference/RunEnrichment.md).
  - [`RunMonocle2()`](https://mengxu98.github.io/scop/reference/RunMonocle2.md)
    and
    [`RunMonocle3()`](https://mengxu98.github.io/scop/reference/RunMonocle3.md):
    Added `xlab` and `ylab` parameters, passed through to internal
    [`CellDimPlot()`](https://mengxu98.github.io/scop/reference/CellDimPlot.md)
    and
    [`FeatureDimPlot()`](https://mengxu98.github.io/scop/reference/FeatureDimPlot.md)
    calls.
  - [`ListDB()`](https://mengxu98.github.io/scop/reference/ListDB.md):
    Now supports multiple species in the `species` parameter
    simultaneously and adds `Species` and `DB` columns to the output
    data frame for clearer identification.
  - Improve Python environment support on Apple Silicon.
  - [`scVI_integrate()`](https://mengxu98.github.io/scop/reference/scVI_integrate.md):
    Unified parameter naming by renaming `num_threads` to `cores` for
    consistency across integration functions.
- **fix**:
  - [`PrepareDB()`](https://mengxu98.github.io/scop/reference/PrepareDB.md)
    uses
    [AnimalTFDB4](https://github.com/mengxu98/datasets/tree/main/AnimalTFDB4)
    for TF annotations and resolves a consistent MP archive date from
    the server index. Update
    [hTFtarget](https://guolab.wchscu.cn/static/hTFtarget/file_download/tf-target-infomation.txt)
    and
    [CSPA](https://raw.githubusercontent.com/mengxu98/CSPA/main/S1_File.xlsx)
    download sources.
    ([\#76](https://github.com/mengxu98/scop/issues/76)
    ([@hwa2Hu](https://github.com/hwa2Hu));
    [\#139](https://github.com/mengxu98/scop/issues/139)
    ([@pengding774-dot](https://github.com/pengding774-dot));
    [\#140](https://github.com/mengxu98/scop/issues/140) (1)).
  - [`LIGER_integrate()`](https://mengxu98.github.io/scop/reference/LIGER_integrate.md)
    \* Migrated to the `rliger` 2.x workflow
    ([`rliger::runIntegration()`](https://welch-lab.github.io/liger/reference/runIntegration.html) +
    [`rliger::quantileNorm()`](https://welch-lab.github.io/liger/reference/quantileNorm.html)
    on `Seurat` object) and now prepares/uses the `ligerScaleData` layer
    via
    [`rliger::scaleNotCenter()`](https://welch-lab.github.io/liger/reference/scaleNotCenter.html)
    before integration. \* Updated argument naming from `LIGER_dims_use`
    to `liger_dims_use`, and removed legacy quantile-normalization
    parameter compatibility mapping (`ref_dataset`), keeping `reference`
    as the supported interface.

## scop 0.8.4

- **fix**:
  - Align box and violin plots with grouped comparisons
    ([\#123](https://github.com/mengxu98/scop/issues/123),
    [@oranges7](https://github.com/oranges7)).

## scop 0.8.3

- **feat**:
  - Add PreTSA support in
    [`RunDynamicFeatures()`](https://mengxu98.github.io/scop/reference/RunDynamicFeatures.md)
    via `fit_method = "pretsa"`, with configurable spline knots.
  - Add `legend.title` to
    [`CellDimPlot()`](https://mengxu98.github.io/scop/reference/CellDimPlot.md),
    [`FeatureDimPlot()`](https://mengxu98.github.io/scop/reference/FeatureDimPlot.md),
    `ExpressionStatPlot()`, and
    [`FeatureStatPlot()`](https://mengxu98.github.io/scop/reference/FeatureStatPlot.md).
  - Moved `StatPlot` function to
    [`thisplot::StatPlot`](https://mengxu98.github.io/thisplot/reference/StatPlot.html).
- **fix**:
  - Differential expression plots
    ([`VolcanoPlot()`](https://mengxu98.github.io/scop/reference/VolcanoPlot.md),
    [`DEtestManhattanPlot()`](https://mengxu98.github.io/scop/reference/DEtestManhattanPlot.md),
    [`DEtestRingPlot()`](https://mengxu98.github.io/scop/reference/DEtestRingPlot.md)):
    added `only.pos = TRUE` for positive-only visualization.
    [`DEtestManhattanPlot()`](https://mengxu98.github.io/scop/reference/DEtestManhattanPlot.md)
    now keeps the cell-type track centered at y = 0 and sizes the track
    from the nearest point distance around zero.
  - Handle custom databases in
    [`DynamicHeatmap()`](https://mengxu98.github.io/scop/reference/DynamicHeatmap.md)
    and `heatmap_enrichment()` without discarding valid enrichment
    results ([\#133](https://github.com/mengxu98/scop/issues/133),
    [@1228849000](https://github.com/1228849000)).

## scop 0.8.2

- **feat**:
  - Add
    [`DEtestPlot()`](https://mengxu98.github.io/scop/reference/DEtestPlot.md)
    with volcano, Manhattan, and ring views
    ([\#121](https://github.com/mengxu98/scop/issues/121), 1; thanks to
    [@ericavalentini](https://github.com/ericavalentini)).
  - DE plots accept a stored result table through `res`
    ([\#129](https://github.com/mengxu98/scop/issues/129), 1).
  - [`PrepareEnv()`](https://mengxu98.github.io/scop/reference/PrepareEnv.md):
    Update `version` parameter to specify the *Python* version of the
    conda environment. Default is `"3.11-1"` on *Windows* and `"3.10-1"`
    on *macOS* and *Unix*.
    ([\#103](https://github.com/mengxu98/scop/issues/103)
    ([@PanSX-Dr](https://github.com/PanSX-Dr))).
  - [`RunNMF()`](https://mengxu98.github.io/scop/reference/RunNMF.md):
    Add the `cores` parameter for
    [`RunNMF()`](https://mengxu98.github.io/scop/reference/RunNMF.md)
    and optimize the printed message.
- **fix**:
  - Stop forwarding the unsupported `plot_format` parameter in
    [`RunPalantir()`](https://mengxu98.github.io/scop/reference/RunPalantir.md)
    ([\#126](https://github.com/mengxu98/scop/issues/126),
    [@christinejay990202-dev](https://github.com/christinejay990202-dev)).

## scop 0.8.1

- **fix**:
  - [`FeatureHeatmap()`](https://mengxu98.github.io/scop/reference/FeatureHeatmap.md):
    Fixed `group_palcolor` when a named vector is passed: the function
    previously used only the first color for all groups because
    `group_palcolor[[1]]` on a vector returns a single element. Now when
    `group.by` has length 1, a vector is automatically wrapped as a
    list; when `within_groups = TRUE`, `group_palcolor` is expanded in
    line with `group_palette`.
  - [`GroupHeatmap()`](https://mengxu98.github.io/scop/reference/GroupHeatmap.md):
    Same `group_palcolor` fix as
    [`FeatureHeatmap()`](https://mengxu98.github.io/scop/reference/FeatureHeatmap.md):
    support for named-vector input and correct expansion when
    `within_groups = TRUE`.
- **docs**:
  - `group_by` modified to `group.by` to unify documentation, involving
    functions:
    [`RunCellRank()`](https://mengxu98.github.io/scop/reference/RunCellRank.md),
    [`RunDEtest()`](https://mengxu98.github.io/scop/reference/RunDEtest.md),
    [`VolcanoPlot()`](https://mengxu98.github.io/scop/reference/VolcanoPlot.md),
    [`RunEnrichment()`](https://mengxu98.github.io/scop/reference/RunEnrichment.md),
    [`EnrichmentPlot()`](https://mengxu98.github.io/scop/reference/EnrichmentPlot.md),
    [`RunGSEA()`](https://mengxu98.github.io/scop/reference/RunGSEA.md),
    [`GSEAPlot()`](https://mengxu98.github.io/scop/reference/GSEAPlot.md),
    [`RunPalantir()`](https://mengxu98.github.io/scop/reference/RunPalantir.md),
    [`RunPAGA()`](https://mengxu98.github.io/scop/reference/RunPAGA.md),
    [`RunWOT()`](https://mengxu98.github.io/scop/reference/RunWOT.md),
    [`RunSCVELO()`](https://mengxu98.github.io/scop/reference/RunSCVELO.md).
    ([\#120](https://github.com/mengxu98/scop/issues/120) (1)).

## scop 0.8.0

- **feat**:
  - [`RunMonocle2()`](https://mengxu98.github.io/scop/reference/RunMonocle2.md):
    New function for performing
    [Monocle2](https://github.com/mengxu98/monocle) trajectory analysis
    with support for various dimensionality reduction methods (DDRTree,
    ICA, tSNE, SimplePPT, L1-graph, SGL-tree). Uses the fixed version of
    monocle2 from
    [mengxu98/monocle](https://github.com/mengxu98/monocle).
  - [`RunMonocle3()`](https://mengxu98.github.io/scop/reference/RunMonocle3.md):
    New function for performing
    [Monocle3](https://github.com/cole-trapnell-lab/monocle3) trajectory
    analysis with support for cell ordering, trajectory learning, and
    pseudotime computation.
  - [`RunCytoTRACE()`](https://mengxu98.github.io/scop/reference/RunCytoTRACE.md):
    New `scop` implementation for running CytoTRACE 2 analysis to
    predict cellular potency scores and categories (Differentiated,
    Unipotent, Oligopotent, Multipotent, Pluripotent, Totipotent) with
    support for human and mouse species.
  - [`CytoTRACEPlot()`](https://mengxu98.github.io/scop/reference/CytoTRACEPlot.md):
    New function for visualizing CytoTRACE 2 analysis results.

## scop 0.7.9

- **docs**:
  - Unified parameter naming: renamed `group_by` to `group.by` for
    consistency with Seurat conventions in
    [`RunMonocle3()`](https://mengxu98.github.io/scop/reference/RunMonocle3.md),
    [`RunPalantir()`](https://mengxu98.github.io/scop/reference/RunPalantir.md),
    [`RunSCVELO()`](https://mengxu98.github.io/scop/reference/RunSCVELO.md),
    [`RunWOT()`](https://mengxu98.github.io/scop/reference/RunWOT.md),
    [`CellCorHeatmap()`](https://mengxu98.github.io/scop/reference/CellCorHeatmap.md),
    and
    [`RunDynamicFeatures()`](https://mengxu98.github.io/scop/reference/RunDynamicFeatures.md).

## scop 0.7.8

- **feat**:
  - [`adata_to_srt()`](https://mengxu98.github.io/scop/reference/adata_to_srt.md):
    Removed automatic removal of “X\_” prefix from dimensionality
    reduction names in `obsm` keys. The function now preserves original
    reduction names as they are stored in AnnData objects.
- **fix**:
  - Stop forwarding the unsupported `plot_format` parameter in
    [`RunPalantir()`](https://mengxu98.github.io/scop/reference/RunPalantir.md)
    ([\#114](https://github.com/mengxu98/scop/issues/114),
    [@Moonerss](https://github.com/Moonerss)).
  - [`RunSCVELO()`](https://mengxu98.github.io/scop/reference/RunSCVELO.md):
    Fixed PAGA computation error by replacing `scv.tl.paga` with
    `sc.tl.paga` (scanpy implementation) for better stability. The
    function now uses the same PAGA implementation as
    [`RunPAGA()`](https://mengxu98.github.io/scop/reference/RunPAGA.md)
    function.
  - [`RunCellRank()`](https://mengxu98.github.io/scop/reference/RunCellRank.md):
    Fixed GPCCA Schur decomposition error by adding fallback mechanism.
    When `brandts` method fails with “subspace_angles” error, the
    function automatically tries `krylov` method. If both methods fail,
    it automatically switches to CFLARE estimator for more robust
    computation.
  - [`RunCellRank()`](https://mengxu98.github.io/scop/reference/RunCellRank.md):
    Fixed `recover_dynamics` error by ensuring `velocity_graph` and
    `velocity_graph_neg` are properly set before calling
    `scv.tl.recover_dynamics()` for latent time computation.
- **data**:
  - Reducing the size of `pancreas_sub` example dataset.

## scop 0.7.7

- **feat**:
  - [`adata_to_srt()`](https://mengxu98.github.io/scop/reference/adata_to_srt.md)
    supports Python AnnData, AnnDataR6, and anndataR inputs
    ([\#67](https://github.com/mengxu98/scop/issues/67),
    [@lisch7](https://github.com/lisch7);
    [\#91](https://github.com/mengxu98/scop/issues/91), 1; follow-up in
    [\#91](https://github.com/mengxu98/scop/issues/91)).
- **fix**:
  - [`RunDEtest()`](https://mengxu98.github.io/scop/reference/RunDEtest.md):
    Fixed error when comparing one cluster against multiple clusters
    using `group1` and `group2` parameters.
    ([\#111](https://github.com/mengxu98/scop/issues/111)
    ([@zhaoxiaoyan9225](https://github.com/zhaoxiaoyan9225))).
  - [`AnnotateFeatures()`](https://mengxu98.github.io/scop/reference/AnnotateFeatures.md):
    Fixed bug where the function would fail when processing GTF file
    annotations due to column name matching issues during data naming.
    The function now correctly handles column name intersections when
    merging annotation data.

## scop 0.7.6

- **feat**:
  - [`RunDM()`](https://mengxu98.github.io/scop/reference/RunDM.md):
    Added automatic PCA-based dimensionality reduction when using many
    features (\>1000) to speed up diffusion map computation. The `npcs`
    parameter can be used to control the number of principal components
    used for pre-processing.

## scop 0.7.5

- **feat**:
  - [`RunDEtest()`](https://mengxu98.github.io/scop/reference/RunDEtest.md):
    Fixed compatibility issue with
    [SeuratObject](https://satijalab.github.io/seurat-object/) 5.0.0+ by
    replacing deprecated `Assays()` `slot` argument with `LayerData()`.
    ([\#100](https://github.com/mengxu98/scop/issues/100)
    ([@mattizecos](https://github.com/mattizecos))).
- **fix**:
  - [`CellScoring()`](https://mengxu98.github.io/scop/reference/CellScoring.md):
    Fixed bug where the function failed to build results.
    ([\#98](https://github.com/mengxu98/scop/issues/98)
    ([@SuperrNaruto](https://github.com/SuperrNaruto))).

## scop 0.7.3

- **feat**:
  - [`RunCellTypist()`](https://mengxu98.github.io/scop/reference/RunCellTypist.md):
    New function for cell type annotation using the CellTypist method.
  - [`CellTypistModels()`](https://mengxu98.github.io/scop/reference/CellTypistModels.md):
    New function for downloading and managing CellTypist pre-trained
    models.

## scop 0.7.2

Maintenance release.

## scop 0.7.1

- **fix**:
  - [`CellDimPlot()`](https://mengxu98.github.io/scop/reference/CellDimPlot.md):
    Fixed issue where NA values appeared in labels.
    ([\#93](https://github.com/mengxu98/scop/issues/93)
    ([@12345nkjil](https://github.com/12345nkjil))).

## scop 0.7.0

- **feat**:
  - [`PrepareEnv()`](https://mengxu98.github.io/scop/reference/PrepareEnv.md)
    uses uv for Python packages, with pip as a fallback.

## scop 0.6.6

Maintenance release.

## scop 0.6.5

- **feat**:
  - [`PrepareEnv()`](https://mengxu98.github.io/scop/reference/PrepareEnv.md)
    configures Python thread limits and accepts required conda Terms of
    Service automatically, improving environment stability and setup.
    ([\#85](https://github.com/mengxu98/scop/issues/85)
    ([@SJTU-wyk](https://github.com/SJTU-wyk))).
  - Fix
    [`PrepareSCExplorer()`](https://mengxu98.github.io/scop/reference/PrepareSCExplorer.md)
    theme compatibility across supported Shiny versions
    ([\#87](https://github.com/mengxu98/scop/issues/87),
    [@SiLangJH](https://github.com/SiLangJH)).

## scop 0.6.2

- **feat**:
  - `CellChatPlot()`: Adjusted the size of saved figures for better file
    size optimization.

## scop 0.6.1

- **fix**:
  - [`RunSCExplorer()`](https://mengxu98.github.io/scop/reference/RunSCExplorer.md):
    Updated to use
    [`thisplot::palette_list`](https://mengxu98.github.io/thisplot/reference/palette_list.html)
    and
    [`thisplot::slim_data()`](https://mengxu98.github.io/thisplot/reference/slim_data.html)
    instead of `scop::palette_list` and `scop::slim_data()`.

## scop 0.6.0

- **feat**:
  - Cache Python environment setup and prepare the environment
    automatically for trajectory workflows.
  - `cluster_within_group2()`: New function for clustering within
    groups.
- **fix**:
  - Removed `RunMonocle()` function and related documentation
    (`RunMonocle2.Rd`, `RunMonocle3.Rd`).
  - Replaced custom theme functions with
    [`thisplot::theme_this()`](https://mengxu98.github.io/thisplot/reference/theme_this.html)
    (exported as
    [`theme_scop()`](https://mengxu98.github.io/scop/reference/theme_scop.md)).
  - Removed `palette_list` data object.
- **deps**:
  - Added `thisplot` to `Imports` for theme and utility functions.
  - Added `ggsankey` to `Suggests` for Sankey diagram support.
  - Removed unused dependencies: `Biobase`, `BiocGenerics`,
    `concaveman`, `DDRTree`, `glmGamPoi`, `hexbin`, `monocle`, `png`,
    `ragg`, `tidyr`.

## scop 0.5.5

- **fix**:
  - Fix arrow sizes in grid-mode
    [`VelocityPlot()`](https://mengxu98.github.io/scop/reference/VelocityPlot.md)
    ([\#74](https://github.com/mengxu98/scop/issues/74),
    [@zhicungaoyuan18](https://github.com/zhicungaoyuan18)).

## scop 0.5.4

- **fix**:
  - Fixed parameter name error in
    [`CheckDataType()`](https://mengxu98.github.io/scop/reference/CheckDataType.md)
    function calls: changed `data` parameter to `object` in
    [`RunKNNMap()`](https://mengxu98.github.io/scop/reference/RunKNNMap.md),
    [`RunSymphonyMap()`](https://mengxu98.github.io/scop/reference/RunSymphonyMap.md),
    [`RunScmap()`](https://mengxu98.github.io/scop/reference/RunScmap.md),
    [`RunPCAMap()`](https://mengxu98.github.io/scop/reference/RunPCAMap.md),
    and
    [`RunSingleR()`](https://mengxu98.github.io/scop/reference/RunSingleR.md)
    functions. ([\#68](https://github.com/mengxu98/scop/issues/68)
    ([@zhicungaoyuan18](https://github.com/zhicungaoyuan18))).
  - Fixed `SingleCellExperiment` object creation in
    [`RunScmap()`](https://mengxu98.github.io/scop/reference/RunScmap.md)
    and
    [`RunSingleR()`](https://mengxu98.github.io/scop/reference/RunSingleR.md)
    functions: changed from coercing `SummarizedExperiment` to directly
    constructing `SingleCellExperiment` objects.

## scop 0.5.3

- **feat**:
  - [`PrepareDB()`](https://mengxu98.github.io/scop/reference/PrepareDB.md):
    Changed default `Ensembl_version` parameter from `103` to `NULL` for
    more flexible version handling.

## scop 0.5.1

Maintenance release.

## scop 0.5.0

- **feat**:
  - [`RunCellChat()`](https://mengxu98.github.io/scop/reference/RunCellChat.md):
    New function to perform CellChat analysis for investigating
    cell-to-cell communication with support for human, mouse, and
    zebrafish species.
  - `CellChatPlot()`: New function to visualize CellChat analysis
    results with various plot types and customization options.
- **deps**:
  - Added [CellChat](https://github.com/jinworks/CellChat) package
    dependency with remote repository `jinworks/CellChat`.

## scop 0.4.0

- **feat**:
  - [`RunProportionTest()`](https://mengxu98.github.io/scop/reference/RunProportionTest.md):
    New function to perform Monte-carlo permutation test for quantifying
    cell proportion differences between conditions.
  - [`ProportionTestPlot()`](https://mengxu98.github.io/scop/reference/ProportionTestPlot.md):
    New function to generate proportion test plots with customizable
    significance thresholds and visualization options.

## scop 0.3.4

Maintenance release.

## scop 0.3.3

Maintenance release.

## scop 0.3.2

- **feat**:
  - [`GetFeaturesData()`](https://mengxu98.github.io/scop/reference/GetFeaturesData.md)
    and
    [`AddFeaturesData()`](https://mengxu98.github.io/scop/reference/AddFeaturesData.md):
    Enhanced argument clarity, added input validation, and standardized
    return values for `Seurat`, `Assay`, and `Assay5` objects.
  - [`CellCorHeatmap()`](https://mengxu98.github.io/scop/reference/CellCorHeatmap.md): -
    Renamed parameters: `query_cell_annotation` → `query_annotation`,
    `ref_cell_annotation` → `ref_annotation`. - Improved error message
    formatting through cli formatting. - Simplified variable assignments
    and improved readability.

## scop 0.3.1

- **feat**:
  - [`EnrichmentPlot()`](https://mengxu98.github.io/scop/reference/EnrichmentPlot.md)
    and
    [`GSEAPlot()`](https://mengxu98.github.io/scop/reference/GSEAPlot.md):
    Removed conditional font face styling (`face = ifelse()` logic) for
    better text rendering consistency. Set the default value of
    `lineheight` from `0.5` to `0.7`.

## scop 0.3.0

- **feat**:
  - Fix crashes and improve Apple Silicon support for Python-based
    trajectory, embedding, and doublet detection workflows.

## scop 0.2.9

Maintenance release.

## scop 0.2.7

- **feat**:
  - Update
    [`CheckDataType()`](https://mengxu98.github.io/scop/reference/CheckDataType.md)
    to *S4* class function.
- **data**:
  - Delete `lifemap` data, including: `lifemap_cell`,
    `lifemap_compartment` and `lifemap_organ`.
  - Reconstructed the sample data for both `panc8_sub` and
    `pancreas_sub`, retaining only the basic `Seurat` object.

## scop 0.2.6

- **feat**:
  - Added `remove_r()` function for easy remove *R* packages.
  - Rename function: `RemovePackages()` to
    [`remove_python()`](https://mengxu98.github.io/scop/reference/remove_python.md).
  - Delete useless import packages: `BBmisc`, `BiocManager`, `covr`,
    `devtools`, `promises` and `withr`.

## scop 0.2.5

- **feat**:
  - Rename function: `palette_scop()` to `palette_colors()`.

## scop 0.2.4

- **feat**:
  - Rename functions: `check_srt_merge()` to
    [`CheckDataMerge()`](https://mengxu98.github.io/scop/reference/CheckDataMerge.md),
    `check_srt_list()` to `CheckDataList` and `check_data_type()` to
    `CheckDataType`.

## scop 0.2.2

Maintenance release.

## scop 0.2.0

- **feat**:
  - Added
    [`remove_python()`](https://mengxu98.github.io/scop/reference/remove_python.md)
    function for easy remove *Python* packages.
- **fix**:
  - Corrected an issue in `py_to_r2()` function (intrinsic function),
    which ensures that Python-dependent functions like
    [`RunPAGA()`](https://mengxu98.github.io/scop/reference/RunPAGA.md)
    and
    [`RunSCVELO()`](https://mengxu98.github.io/scop/reference/RunSCVELO.md)
    function run correctly.

## scop 0.1.9

- **feat**:
  - Update
    [`CellScoring()`](https://mengxu98.github.io/scop/reference/CellScoring.md)
    and `AddModuleScore2()` functions. Now, new parameters `cores` and
    `verbose` have been added.

## scop 0.1.5

- **fix**:
  - Fix error for
    [`RunPalantir()`](https://mengxu98.github.io/scop/reference/RunPalantir.md)
    function. ([\#23](https://github.com/mengxu98/scop/issues/23)
    ([@HUI950319](https://github.com/HUI950319))).

## scop 0.1.4

- **feat**:
  - Update
    [`PrepareEnv()`](https://mengxu98.github.io/scop/reference/PrepareEnv.md)
    function for easy add or update a conda environments and install
    *Python* packages.
  - Added
    [`ListEnv()`](https://mengxu98.github.io/scop/reference/ListEnv.md)
    and
    [`RemoveEnv()`](https://mengxu98.github.io/scop/reference/RemoveEnv.md)
    functions for easy management of *conda* environment and *Python*
    packages.

## scop 0.1.3

- **feat**:
  - Added
    [`TACSPlot()`](https://mengxu98.github.io/scop/reference/TACSPlot.md)
    function for creating FACS-like plots. Please refer to [Kernfeld et
    al. paper](https://doi.org/10.1016/j.immuni.2018.04.015) and
    [Github](https://github.com/maehrlab/thymusatlastools2/blob/f8b51ad684d56b2eeda780787eb9ad4ff3003eef/R/data_handling_seurat.R#L271)
    for specific information.

## scop 0.0.9

- **fix**:
  - The default *Python* version is now set to `3.10-1`.

## scop 0.0.6

- **feat**:
  - Add
    [`GetAssayData5()`](https://mengxu98.github.io/scop/reference/GetAssayData5.md)
    function, a reimplementation of `GetAssayData()`, for compatibility
    with Seurat v5 `Assay` objects.
  - Updated
    [`GetFeaturesData()`](https://mengxu98.github.io/scop/reference/GetFeaturesData.md)
    and
    [`AddFeaturesData()`](https://mengxu98.github.io/scop/reference/AddFeaturesData.md)
    function to support retrieving and adding feature metadata.

## scop 0.0.5

- **data**:
  - Updated the `pancreas_sub` and `panc8_sub` test datasets to the
    Seurat v5 object format.

## scop 0.0.1

- **feat**:
  - Initial release.
