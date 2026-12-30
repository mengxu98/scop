#' @title Import or approximate SCENIC+ networks
#'
#' @md
#' @inheritParams scop-params
#' @inheritParams RunSCENIC
#' @param atac_assay Chromatin assay. A peak matrix also works when tf_region_prior and either region_gene_prior or region_gene_search_space are supplied.
#' @param rna_assay RNA assay name.
#' @param rna_layer RNA count layer used for TF-gene inference and AUC scoring.
#' @param atac_layer ATAC count layer used for peak-gene correlations.
#' @param backend `"python"` imports official results. `"cpp"` fits an approximation
#'   using motif annotations or supplied priors. To run official SCENIC+,
#'   use [RunGRN()] with `methods = "scenicplus"`.
#' @param grn_method TF-gene inference method for `backend = "cpp"`.
#' @param regulators Candidate transcription factors. If `NULL`, motif TF names
#' are used when available; otherwise all RNA genes are considered.
#' @param rna_expr,atac_expr RNA expression and chromatin accessibility matrices
#'   for the C++ workflow. Use features as rows and cells as columns.
#' @param tf_gene_prior Precomputed TF-gene table (`TF`, `target`, `importance`).
#' @param region_gene_prior Precomputed region-gene table (`region`, `gene`, `score`).
#' @param tf_region_prior Precomputed TF-region table (`TF`, `region`, `score`). A sparse or disk-backed cistrome matrix can also supply region rows and TF columns. For a direct motif union, supply a named list with motif_to_tf (motifs by TFs) and either hits (peaks by motifs) or pfm and genome for motifmatchr on zero-based half-open peaks. Positive entries indicate membership. For enrichment instead, give motif_to_tf, foreground region IDs and either scores plus background IDs (DEM) or zero-based rankings (cisTarget). Matrix inputs have regions in rows and motifs in columns. Alternatively, supply an official regions_vs_motifs Feather path with a motifs ID column. Up to two projections of at most 64 MiB each are reused within the session. The optional motifs vector restricts the tested universe for file inputs. For a ranking subset, supply total_regions from the full database. An optional regions_to_db table maps Query database regions to Target peaks. Enrichment uses the C++ backend and the native result includes motif_enrichment.
#' @param triplets_prior Precomputed TF-region-gene table (`TF`, `region`, `gene`, `score`).
#' @param eregulons_prior Precomputed eRegulon table (`regulon`, `target`).
#'   Direct signatures with SCENIC+ names are matched to retained triplets
#'   for the same TF and both correlation signs.
#' @param auc_expr Gene-by-cell expression matrix for eRegulon AUC. DiskMatrix scoring processes cells in blocks with one continuous tie-breaking stream.
#' @param auc_rankings Cell-by-gene matrix of zero-based ranks for gene AUC.
#'   Supply rankings for all RNA AUC cells. The rank cutoff uses the supplied
#'   feature universe, even when only some genes match the AUC expression matrix.
#' @param region_auc_rankings Cell-by-region matrix of zero-based ranks for region AUC.
#'   Peak IDs can use either `chr:start-end` or `chr-start-end`. Results keep
#'   the supplied order of overlapping cells and use the supplied feature universe.
#' @param region_gene_window Maximum peak-to-gene distance in base pairs.
#' @param region_gene_search_space Candidate pairs as a table or file with `region`/`Name`
#'   and `gene`/`Gene` columns. Alternatively supply a gene annotation data frame with Chromosome, Start, End, Gene and Strand, using one zero-based half-open interval per gene. The window extends both ends of each gene. Generated candidates follow chromosome, strand, gene and region order.
#' @param region_gene_method `"gbm"` combines boosting and correlation. Batches keep all candidate peaks for each gene together. `"correlation"` uses correlation alone.
#' @param region_gene_n_rounds Number of boosting rounds for C++
#' region-gene importance scoring.
#' @param max_region_gene Maximum region-gene links retained per gene. Set both link limits to Inf to retain all candidates.
#' @param max_tf_region Maximum motif-supported regions retained per TF.
#' @param min_eregulon_size Minimum genes per eRegulon retained for AUC scoring.
#' @param egrn_rho_threshold Absolute correlation threshold for signed modules. The default uses Pearson for TF-gene and Spearman for region-gene links.
#' @param egrn_quantiles Region-gene importance quantiles for candidate modules.
#' @param egrn_top_n_region_gene Top region-gene links per gene for candidate modules.
#' @param egrn_min_target_genes Minimum leading-edge genes per eRegulon.
#' @param egrn_method Module filter: `"gsea"` or `"leading_edge"`.
#' @param egrn_n_perm Number of gene-set permutations per GSEA module.
#' @param group.by Optional metadata column used to calculate eRegulon
#' specificity scores.
#' @param grn_top_targets Maximum TF-gene edges per target. `Inf` keeps all positive edges.
#' @param max_grn_targets Maximum target genes. `Inf` keeps the full target set.
#' @param grn_target_scope `"all"` uses all RNA genes. `"region_gene"` uses genes with region links,
#'   ranked by absolute peak-gene correlation.
#' @param grn_n_rounds Boosting rounds for TF-gene inference.
#' @param grn_learning_rate C++ tree boosting learning rate.
#' @param grn_max_depth Maximum depth of each C++ TF-gene regression tree.
#' @param grn_max_features Fraction of candidate TFs sampled at each C++
#' tree split.
#' @param grn_subsample Fraction of cells sampled for each C++ boosting
#' round.
#' @param grn_early_stop_window_length Out-of-bag early stopping window. `0` disables it.
#' @param cores CPU cores for C++ inference. `NULL` uses the OpenMP team.
#' @param assay_name Assay used to store eRegulon AUC scores.
#' @param python_result_dir Directory of official SCENIC+ result tables. Accepts TSV, CSV,
#'   or TXT, optionally compressed with gzip, bzip2, or xz.
#' @param scplus_object Official SCENIC+ `.h5mu`, `.pkl`, or `.pickle` file to extract.
#' @param auto_prepare Look for local results when paths are omitted. The search checks
#'   `scenicplus`, `scplus`, `scenic`, `outs`, and the current directory.
#' @param work_dir Directory for tables extracted from a SCENIC+ object.
#' @param envname Python environment. By default, `.h5mu` uses `scenicplus_io_env`
#'   and pickle uses `scenicplus_env`.
#'
#' @return A Seurat object with eRegulon activity in `assay_name` and the network in `tools`.
#' @seealso [RunGRN()], [SCENICPlusPlot()]
#' @export
#'
#' @examples
#' \dontrun{
#' data(pancreas_sub)
#' pancreas_sub <- RunStandardWorkflow(pancreas_sub)
#' pancreas_sub <- RunSCENICPlus(
#'   pancreas_sub,
#'   backend = "python",
#'   python_result_dir = "test/scenicplus"
#' )
#' scenicplus_dot <- SCENICPlusPlot(
#'   pancreas_sub,
#'   group.by = "CellType"
#' )
#' example_regulons <- head(rownames(pancreas_sub[["scenicplus"]]), 6)
#' GroupHeatmap(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   features = example_regulons,
#'   assay = "scenicplus",
#'   layer = "data",
#'   exp_method = "raw",
#'   lib_normalize = FALSE
#' )$plot
#' FeatureStatPlot(
#'   pancreas_sub,
#'   stat.by = example_regulons,
#'   group.by = "CellType",
#'   assay = "scenicplus",
#'   layer = "data",
#'   plot_type = "violin"
#' )
#' FeatureDimPlot(
#'   pancreas_sub,
#'   features = example_regulons,
#'   assay = "scenicplus",
#'   layer = "data",
#'   reduction = "UMAP"
#' )
#' SCENICPlusPlot(
#'   pancreas_sub,
#'   group.by = "CellType",
#'   plot_type = "eregulon_dim",
#'   features = example_regulons
#' )
#' }
RunSCENICPlus <- function(
  object,
  rna_assay = "RNA",
  atac_assay = "peaks",
  rna_layer = "counts",
  atac_layer = "counts",
  backend = c("python", "cpp"),
  grn_method = c("grnboost2", "regdiffusion", "genie3", "gniplr"),
  regulators = NULL,
  rna_expr = NULL,
  atac_expr = NULL,
  tf_gene_prior = NULL,
  region_gene_prior = NULL,
  tf_region_prior = NULL,
  triplets_prior = NULL,
  eregulons_prior = NULL,
  auc_expr = NULL,
  auc_rankings = NULL,
  region_gene_window = 250000,
  region_gene_search_space = NULL,
  region_gene_method = c("gbm", "correlation"),
  region_gene_n_rounds = 500,
  max_region_gene = 5,
  max_tf_region = 500,
  min_eregulon_size = 5,
  egrn_rho_threshold = 0.05,
  egrn_quantiles = c(0.85, 0.9, 0.95),
  egrn_top_n_region_gene = c(5L, 10L, 15L),
  egrn_min_target_genes = 10L,
  group.by = NULL,
  grn_top_targets = Inf,
  max_grn_targets = Inf,
  grn_target_scope = c("all", "region_gene"),
  grn_n_rounds = 5000,
  grn_learning_rate = 0.01,
  grn_max_depth = 3,
  grn_max_features = 0.1,
  grn_subsample = 0.9,
  grn_early_stop_window_length = 25,
  seed = 666,
  cores = NULL,
  assay_name = "scenicplus",
  tool_name = "SCENICPlus",
  python_result_dir = NULL,
  scplus_object = NULL,
  auto_prepare = TRUE,
  work_dir = "scenicplus_output/",
  envname = NULL,
  conda = "auto",
  verbose = TRUE,
  srt = NULL,
  egrn_method = c("gsea", "leading_edge"),
  egrn_n_perm = 1000L,
  region_auc_rankings = NULL
) {
  srt <- resolve_deprecated_srt(object, srt, missing(object))
  if (!inherits(srt, "Seurat")) {
    log_message(
      "{.arg srt} must be a {.cls Seurat} object",
      message_type = "error"
    )
  }
  backend <- match.arg(backend)
  grn_method <- match.arg(grn_method)
  region_gene_method <- match.arg(region_gene_method)
  grn_target_scope <- match.arg(grn_target_scope)
  if (identical(backend, "cpp")) {
    warn_cpp_approximation(
      "RunSCENICPlus(backend = \"cpp\")",
      reference_backend = "python"
    )
  }
  if (identical(backend, "python")) {
    return(run_scenicplus_python(
      srt = srt,
      envname = envname,
      conda = conda,
      python_result_dir = python_result_dir,
      scplus_object = scplus_object,
      auto_prepare = auto_prepare,
      work_dir = work_dir,
      rna_assay = rna_assay,
      atac_assay = atac_assay,
      assay_name = assay_name,
      tool_name = tool_name,
      group.by = group.by,
      verbose = verbose
    ))
  }
  egrn_method <- match.arg(egrn_method)
  if (
    length(egrn_n_perm) != 1L ||
      !is.finite(egrn_n_perm) ||
      egrn_n_perm < 1 ||
      egrn_n_perm > .Machine$integer.max ||
      egrn_n_perm != as.integer(egrn_n_perm)
  ) {
    stop("egrn_n_perm must be a positive integer", call. = FALSE)
  }
  if (!rna_assay %in% names(srt@assays)) {
    log_message(
      "{.arg rna_assay} is not present in {.arg srt}",
      message_type = "error"
    )
  }
  if (!atac_assay %in% names(srt@assays)) {
    log_message(
      "{.arg atac_assay} is not present in {.arg srt}",
      message_type = "error"
    )
  }
  if (
    !inherits(srt[[atac_assay]], "ChromatinAssay") &&
      (is.null(tf_region_prior) ||
        (is.null(region_gene_prior) && is.null(region_gene_search_space)))
  ) {
    log_message(
      "Supply a {.cls ChromatinAssay} or provide {.arg tf_region_prior} and either {.arg region_gene_prior} or {.arg region_gene_search_space}",
      message_type = "error"
    )
  }

  rna_counts <- GetAssayData5(srt, assay = rna_assay, layer = rna_layer)
  atac_counts <- GetAssayData5(srt, assay = atac_assay, layer = atac_layer)
  shared_cells <- intersect(colnames(rna_counts), colnames(atac_counts))
  if (length(shared_cells) < 3L) {
    log_message(
      "{.fn RunSCENICPlus} requires at least three shared cells between RNA and ATAC assays",
      message_type = "error"
    )
  }
  rna_counts <- scenicplus_prepare_rna_expr(
    rna_expr = rna_expr,
    fallback = rna_counts,
    cells = shared_cells
  )
  atac_counts <- scenicplus_prepare_atac_expr(
    atac_expr = atac_expr,
    fallback = atac_counts,
    cells = shared_cells
  )
  if (!is.null(rna_expr) || !is.null(atac_expr)) {
    shared_cells <- intersect(colnames(rna_counts), colnames(atac_counts))
  }
  if (!identical(colnames(rna_counts), shared_cells)) {
    rna_counts <- rna_counts[, shared_cells, drop = FALSE]
  }
  if (!identical(colnames(atac_counts), shared_cells)) {
    atac_counts <- atac_counts[, shared_cells, drop = FALSE]
  }
  auc_counts <- scenicplus_prepare_auc_expr(
    auc_expr = auc_expr,
    fallback = rna_counts,
    cells = shared_cells
  )
  auc_rankings <- scenicplus_prep_auc_rank(
    auc_rankings = auc_rankings,
    auc_counts = auc_counts
  )
  region_auc_rankings <- scenicplus_prep_auc_rank(
    auc_rankings = region_auc_rankings,
    auc_counts = atac_counts,
    regions = TRUE
  )

  enrichment <- NULL
  if (
    is.list(tf_region_prior) &&
      !is.data.frame(tf_region_prior) &&
      !is_disk_matrix(tf_region_prior)
  ) {
    if (
      !is.null(tf_region_prior[["scores"]]) ||
        !is.null(tf_region_prior[["rankings"]])
    ) {
      tf_region_prior <- motif_enrichment(tf_region_prior)
      enrichment <- tf_region_prior$statistics
      if (!nrow(enrichment)) stop("No enriched motifs passed the thresholds.")
    }
    tf_region_prior <- motif_cistromes(tf_region_prior, rownames(atac_counts))
  }
  if (
    inherits(tf_region_prior, "sparseMatrix") || is_disk_matrix(tf_region_prior)
  ) {
    tf_region_prior <- scenicplus_cistrome_links(
      tf_region_prior,
      rownames(atac_counts)
    )
  }
  tf_region_prior <- scenicplus_standardize_prior(
    tf_region_prior,
    cols = c("TF", "region", "score"),
    label = "tf_region_prior"
  )
  region_gene_prior <- scenicplus_standardize_prior(
    region_gene_prior,
    cols = c("region", "gene", "score"),
    label = "region_gene_prior"
  )
  tf_gene_prior <- scenicplus_standardize_prior(
    tf_gene_prior,
    cols = c("TF", "target", "importance"),
    label = "tf_gene_prior"
  )
  triplets_prior <- scenicplus_standardize_prior(
    triplets_prior,
    cols = c("TF", "region", "gene", "score"),
    label = "triplets_prior"
  )
  eregulons_prior <- scenicplus_standardize_prior(
    eregulons_prior,
    cols = c("regulon", "target"),
    label = "eregulons_prior"
  )

  motif_links <- if (!is.null(tf_region_prior)) {
    scenicplus_filter_tfr_prior(
      tf_region_prior = tf_region_prior,
      peak_names = rownames(atac_counts),
      max_tf_region = max_tf_region
    )
  } else {
    scenicplus_tfr_motifs(
      srt = srt,
      atac_assay = atac_assay,
      peak_names = rownames(atac_counts),
      max_tf_region = max_tf_region
    )
  }
  motif_tfs <- unique(motif_links[["TF"]])
  regulators <- regulators %||% motif_tfs
  regulators <- intersect(regulators, rownames(rna_counts))
  if (length(regulators) == 0L) {
    log_message(
      "No candidate TFs are shared between RNA genes and motif annotations",
      message_type = "error"
    )
  }

  region_gene <- if (!is.null(region_gene_prior)) {
    scenicplus_filter_rg_prior(
      region_gene_prior = region_gene_prior,
      rna_counts = rna_counts,
      atac_counts = atac_counts,
      max_region_gene = max_region_gene
    )
  } else {
    scenicplus_region_gene(
      srt = srt,
      rna_counts = rna_counts,
      atac_counts = atac_counts,
      atac_assay = atac_assay,
      window = region_gene_window,
      max_region_gene = max_region_gene,
      search_space = region_gene_search_space,
      method = region_gene_method,
      n_rounds = region_gene_n_rounds,
      max_features = grn_max_features,
      cores = cores,
      seed = seed
    )
  }
  grn_targets <- scenicplus_select_grn_targets(
    region_gene = region_gene,
    rna_counts = rna_counts,
    max_grn_targets = max_grn_targets,
    target_scope = grn_target_scope
  )
  if (length(grn_targets) == 0L) {
    log_message(
      "No region-linked genes are available for TF-gene inference",
      message_type = "error"
    )
  }
  tf_gene <- if (!is.null(tf_gene_prior)) {
    scenicplus_filter_tfg_prior(
      tf_gene_prior = tf_gene_prior,
      regulators = regulators,
      targets = grn_targets,
      max_edges_per_target = grn_top_targets
    )
  } else {
    scenicplus_tf_gene(
      rna_counts = rna_counts,
      regulators = regulators,
      targets = grn_targets,
      grn_method = grn_method,
      max_edges_per_target = grn_top_targets,
      n_rounds = grn_n_rounds,
      learning_rate = grn_learning_rate,
      max_depth = grn_max_depth,
      max_features = grn_max_features,
      subsample = grn_subsample,
      early_stop_window_length = grn_early_stop_window_length,
      seed = seed,
      cores = cores,
      envname = envname,
      conda = conda,
      verbose = verbose
    )
  }
  if (identical(egrn_method, "gsea") && is.null(eregulons_prior)) {
    if (!"rho" %in% colnames(tf_gene)) {
      tf_gene <- scenicplus_add_tfg_cor(tf_gene, rna_counts, cores = cores)
    }
    if (!"rho" %in% colnames(region_gene)) {
      region_gene[["rho"]] <- scenicplus_edge_blocks(
        atac_counts,
        rna_counts,
        region_gene[["region"]],
        region_gene[["gene"]],
        method = "spearman",
        cores = cores
      )
    }
  }
  tf_region <- motif_links[
    motif_links[["TF"]] %in% unique(tf_gene[["TF"]]),
    ,
    drop = FALSE
  ]
  triplets <- if (!is.null(triplets_prior)) {
    scenicplus_filter_tri_prior(
      triplets_prior = triplets_prior,
      tf_gene = tf_gene,
      region_gene = region_gene,
      tf_region = tf_region
    )
  } else {
    scenicplus_triplets(tf_gene, region_gene, tf_region)
  }
  if (is.null(eregulons_prior)) {
    eregulon_info <- scenicplus_eregulon_build(
      triplets = triplets,
      tf_gene = tf_gene,
      region_gene = region_gene,
      rna_counts = rna_counts,
      min_size = min_eregulon_size,
      rho_threshold = egrn_rho_threshold,
      quantiles = egrn_quantiles,
      top_n_region_gene = egrn_top_n_region_gene,
      min_target_genes = egrn_min_target_genes,
      method = egrn_method,
      n_perm = egrn_n_perm,
      seed = seed,
      cores = cores
    )
    triplets <- eregulon_info[["triplets"]]
  }
  signature_groups <- scenicplus_signature_groups(
    triplets,
    tf_gene,
    region_gene
  )
  if (!is.null(eregulons_prior)) {
    eregulon_info <- scenicplus_ereg_prior(
      eregulons_prior = eregulons_prior,
      signature_groups = signature_groups,
      triplet_genes = triplets[["gene"]],
      min_size = min_eregulon_size
    )
    eregulons <- eregulon_info[["regulon_list"]]
    eregulon_table <- eregulon_info[["eregulons"]]
  } else {
    eregulons <- eregulon_info[["regulon_list"]]
    eregulon_table <- data.frame(
      regulon = rep(names(eregulons), lengths(eregulons)),
      target = unlist(eregulons, use.names = FALSE),
      target_count = rep(as.integer(lengths(eregulons)), lengths(eregulons)),
      stringsAsFactors = FALSE
    )
  }
  if (length(eregulons) == 0L) {
    log_message(
      "No eRegulons remain after integrating TF-gene, region-gene, and TF-region links",
      message_type = "error"
    )
  }

  auc <- if (!is.null(auc_rankings)) {
    run_aucell_scores_from_rankings(
      rankings = auc_rankings$rankings,
      gene_sets = eregulons,
      n_ranked = auc_rankings$n_ranked
    )
  } else {
    scenicplus_auc(auc_counts, eregulons, cores = cores)
  }
  auc <- as.data.frame(auc, check.names = FALSE)[
    colnames(auc_counts),
    ,
    drop = FALSE
  ]
  region_sets <- scenicplus_region_signatures(eregulons, signature_groups)
  region_auc <- if (length(region_sets) == 0L) {
    data.frame(row.names = colnames(atac_counts))
  } else if (!is.null(region_auc_rankings)) {
    as.data.frame(
      run_aucell_scores_from_rankings(
        rankings = region_auc_rankings$rankings,
        gene_sets = region_sets,
        n_ranked = region_auc_rankings$n_ranked
      ),
      check.names = FALSE
    )
  } else {
    as.data.frame(
      scenicplus_auc(atac_counts, region_sets, cores = cores),
      check.names = FALSE
    )
  }
  scores <- Matrix::t(thisutils::as_dgc_matrix(auc))
  rss <- scenicplus_calc_rss(
    auc = auc,
    srt = srt,
    cells = rownames(auc),
    group.by = group.by
  )

  result <- list(
    tf_gene = tf_gene,
    region_gene = region_gene,
    tf_region = tf_region,
    triplets = triplets,
    eregulons = eregulon_table,
    regulon_list = eregulons,
    auc = auc,
    region_auc = region_auc,
    region_regulon_list = region_sets,
    gsea_statistics = eregulon_info[["statistics"]],
    rss = rss[["rss"]],
    rss_matrix = rss[["rss_matrix"]],
    scores = scores,
    parameters = list(
      backend = backend,
      method = "scenicplus_approximation",
      execution_status = "completed",
      exact_reference = FALSE,
      scope = "package eGRN approximation",
      grn_method = grn_method,
      grn_n_rounds = grn_n_rounds,
      grn_learning_rate = grn_learning_rate,
      grn_max_depth = grn_max_depth,
      grn_max_features = grn_max_features,
      grn_subsample = grn_subsample,
      grn_early_stop_window_length = grn_early_stop_window_length,
      rna_assay = rna_assay,
      atac_assay = atac_assay,
      region_gene_window = region_gene_window,
      region_gene_method = region_gene_method,
      region_gene_n_rounds = region_gene_n_rounds,
      max_region_gene = max_region_gene,
      max_tf_region = max_tf_region,
      min_eregulon_size = min_eregulon_size,
      egrn_rho_threshold = egrn_rho_threshold,
      egrn_quantiles = egrn_quantiles,
      egrn_top_n_region_gene = egrn_top_n_region_gene,
      egrn_min_target_genes = egrn_min_target_genes,
      egrn_method = match.arg(egrn_method),
      egrn_n_perm = egrn_n_perm,
      egrn_used_fallback = isTRUE(eregulon_info[["used_fallback"]]),
      max_grn_targets = max_grn_targets,
      grn_target_scope = grn_target_scope,
      grn_target_count = length(grn_targets),
      seed = seed,
      prior_layers = c(
        if (!is.null(tf_gene_prior)) "tf_gene",
        if (!is.null(region_gene_prior)) "region_gene",
        if (!is.null(tf_region_prior)) "tf_region",
        if (!is.null(triplets_prior)) "triplets",
        if (!is.null(eregulons_prior)) "eregulons"
      ),
      auc_expr = if (is.null(auc_expr)) "rna_counts" else "custom",
      auc_rankings = !is.null(auc_rankings),
      region_auc_rankings = !is.null(region_auc_rankings),
      auc_ranking_seed = 123L,
      group.by = group.by
    )
  )
  if (!is.null(enrichment)) {
    result$motif_enrichment <- enrichment
  }
  srt <- scenicplus_store_result(
    srt = srt,
    result = result,
    assay_name = assay_name,
    tool_name = tool_name
  )
  log_message(
    "Approximate {.pkg SCENICPlus} results stored in assay {.val {assay_name}} and tools slot {.val {tool_name}}",
    verbose = verbose
  )
  srt
}

run_scenicplus_python <- function(
  srt,
  envname,
  conda,
  python_result_dir = NULL,
  scplus_object = NULL,
  auto_prepare = TRUE,
  work_dir = "scenicplus_output/",
  rna_assay = "RNA",
  atac_assay = "peaks",
  assay_name = "scenicplus",
  tool_name = "SCENICPlus",
  group.by = NULL,
  verbose = TRUE
) {
  resolved <- scenicplus_resolve_python_inputs(
    python_result_dir = python_result_dir,
    scplus_object = scplus_object,
    work_dir = work_dir,
    auto_prepare = auto_prepare,
    verbose = verbose
  )
  python_result_dir <- resolved[["python_result_dir"]]
  scplus_object <- resolved[["scplus_object"]]
  needs_python_runtime <- !is.null(scplus_object)
  if (isTRUE(needs_python_runtime)) {
    h5mu <- grepl("[.]h5mu$", scplus_object, ignore.case = TRUE)
    module <- if (h5mu) "scenicplus_io" else "scenicplus"
    envname <- envname %||% env_module_environment(module)
    old_kmp <- Sys.getenv("KMP_DUPLICATE_LIB_OK", unset = NA_character_)
    on.exit(
      {
        if (is.na(old_kmp)) {
          Sys.unsetenv("KMP_DUPLICATE_LIB_OK")
        } else {
          Sys.setenv(KMP_DUPLICATE_LIB_OK = old_kmp)
        }
      },
      add = TRUE
    )
    PrepareEnv(
      envname = envname,
      conda = conda,
      modules = module,
      configure_runtime = FALSE,
      verbose = verbose
    )
    check_python(
      packages = if (h5mu) "mudata" else "scenicplus",
      envname = envname,
      conda = conda,
      verbose = verbose
    )
  }
  if (!is.null(scplus_object)) {
    if (is.null(python_result_dir)) {
      python_result_dir <- file.path(tempdir(), "scenicplus_export")
    }
    conda_resolved <- resolve_conda(conda)
    python_path <- conda_python(conda = conda_resolved, envname = envname)
    scenicplus_extract_python_tables(
      python_path = python_path,
      scplus_object = scplus_object,
      output_dir = python_result_dir,
      verbose = isTRUE(verbose)
    )
  }
  if (is.null(python_result_dir)) {
    detail <- c(
      "{.arg backend} = {.val python} reads official SCENIC+ results; it does not run the SCENIC+ pipeline.",
      "i" = "Supply {.arg python_result_dir} containing the exported standardized tables ({.file tf_gene.tsv}, {.file region_gene.tsv}, {.file tf_region.tsv}, {.file triplets.tsv} and {.file auc.tsv}).",
      "i" = "Or supply {.arg scplus_object} (a {.file .pkl}, {.file .pickle} or {.file .h5mu} SCENIC+ object) to extract those tables first.",
      "i" = "To run scop's approximate C++ workflow instead, use {.code backend = \"cpp\"}."
    )
    if (isTRUE(auto_prepare)) {
      detail <- c(
        detail,
        "i" = "Automatic discovery checked {.file scenicplus}, {.file scplus}, {.file scenic}, {.file outs} and the current directory."
      )
    }
    cli::cli_abort(detail)
  }
  result <- scenicplus_read_python_result(
    result_dir = python_result_dir,
    srt = srt,
    cells = colnames(srt),
    group.by = group.by,
    parameters = list(
      backend = "python",
      method = "official_scenicplus_standardized",
      execution_status = "imported",
      rna_assay = rna_assay,
      atac_assay = atac_assay,
      python_result_dir = normalizePath(python_result_dir, mustWork = FALSE),
      scplus_object = scplus_object,
      auto_prepare = auto_prepare,
      work_dir = normalizePath(resolved[["work_dir"]], mustWork = FALSE),
      group.by = group.by
    )
  )
  scenicplus_store_result(
    srt = srt,
    result = result,
    assay_name = assay_name,
    tool_name = tool_name
  )
}

scenicplus_extract_python_tables <- function(
  python_path,
  scplus_object,
  output_dir,
  verbose = TRUE
) {
  workdir <- tempfile("scenicplus_export_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE, force = TRUE), add = TRUE)
  stdout_path <- file.path(workdir, "stdout.log")
  stderr_path <- file.path(workdir, "stderr.log")
  python_dir <- dirname(runner_script_path("functions.py", "SCENIC+"))
  code <- paste(
    "import sys; sys.path.insert(0, sys.argv[1]); from functions import ExtractSCENICPlusTables;",
    "ExtractSCENICPlusTables(sys.argv[2], sys.argv[3], verbose=sys.argv[4] == 'TRUE')"
  )
  status <- runner_system2(
    command = python_path,
    args = shQuote(c(
      "-c",
      code,
      python_dir,
      scplus_object,
      output_dir,
      as.character(isTRUE(verbose))
    )),
    env = c(
      PYTHONNOUSERSITE = "1",
      PYTHONPATH = "",
      KMP_DUPLICATE_LIB_OK = "FALSE",
      OMP_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1"
    ),
    stdout = stdout_path,
    stderr = stderr_path
  )
  if (!identical(status, 0L)) {
    runner_error(status, stdout_path, stderr_path, backend = "SCENIC+")
  }
  log_message(
    "Exported SCENIC+ standardized tables to {.file {output_dir}}",
    message_type = "success",
    verbose = verbose
  )
  invisible(NULL)
}

scenicplus_auc <- function(counts, signatures, cores = 1L) {
  cutoff <- as.integer(round(0.05 * nrow(counts)))
  indices <- ranked_signature_indices(signatures, rownames(counts))
  stream <- numeric(7L)
  blocks <- if (is_disk_matrix(counts)) {
    disk_column_chunks(counts)
  } else {
    list(NULL)
  }
  scores <- lapply(blocks, function(cells) {
    rankings <- scenicplus_rank_cpp(
      disk_ensure_dense(counts, cells = cells),
      random_seed = 123L,
      cores = normalize_thread_count(cores),
      rank_limit = max(0L, cutoff - 1L),
      stream = stream
    )
    dimnames(rankings) <- list(
      if (is.null(cells)) colnames(counts) else colnames(counts)[cells],
      rownames(counts)
    )
    score_ranked_signatures(rankings, indices, cutoff)
  })
  do.call(rbind, scores)
}

scenicplus_store_result <- function(srt, result, assay_name, tool_name) {
  scores <- result[["scores"]]
  if (is.null(scores)) {
    auc <- result[["auc"]]
    scores <- Matrix::t(thisutils::as_dgc_matrix(auc))
    result[["scores"]] <- scores
  }
  regulon_list <- result[["regulon_list"]]
  target_count <- if (!is.null(regulon_list)) {
    lengths(regulon_list)[rownames(scores)]
  } else if (
    !is.null(result[["eregulons"]]) &&
      "target_count" %in% colnames(result[["eregulons"]])
  ) {
    stats::setNames(
      result[["eregulons"]][["target_count"]],
      result[["eregulons"]][["regulon"]]
    )[rownames(scores)]
  } else {
    rep(NA_integer_, nrow(scores))
  }
  score_termnames <- rownames(scores)
  srt[[assay_name]] <- Seurat::CreateAssayObject(data = scores)
  assay_features <- rownames(srt[[assay_name]])
  srt[[assay_name]] <- Seurat::AddMetaData(
    object = srt[[assay_name]],
    metadata = data.frame(
      termnames = score_termnames,
      target_count = as.integer(target_count),
      row.names = assay_features,
      stringsAsFactors = FALSE
    )
  )
  srt@tools[[tool_name]] <- result
  srt
}

scenicplus_read_python_result <- function(
  result_dir,
  srt,
  cells,
  group.by = NULL,
  parameters = list()
) {
  if (!dir.exists(result_dir)) {
    log_message(
      "Cannot find {.arg python_result_dir}: {.file {result_dir}}",
      message_type = "error"
    )
  }
  table_dir <- scenicplus_table_dir(result_dir)
  if (is.null(table_dir)) {
    cli::cli_abort(c(
      "Missing official SCENIC+ standardized tables in a single unambiguous directory under {.file {result_dir}}.",
      "i" = "Set {.arg python_result_dir} to one directory containing {.file tf_gene.tsv}, {.file region_gene.tsv}, {.file tf_region.tsv}, {.file triplets.tsv} and {.file auc.tsv}. Tables from different result directories are not combined."
    ))
  }
  result_dir <- table_dir
  tf_gene <- scenicplus_read_required_table(
    result_dir,
    "tf_gene",
    c("TF", "target", "importance")
  )
  region_gene <- scenicplus_read_required_table(
    result_dir,
    "region_gene",
    c("region", "gene", "score")
  )
  tf_region <- scenicplus_read_required_table(
    result_dir,
    "tf_region",
    c("TF", "region", "score")
  )
  triplets <- scenicplus_read_required_table(
    result_dir,
    "triplets",
    c("TF", "region", "gene", "score")
  )
  eregulons_path <- scenicplus_table_path(
    result_dir,
    "eregulons",
    recursive = FALSE
  )
  eregulons <- if (is.null(eregulons_path)) {
    NULL
  } else {
    scenicplus_read_delim(eregulons_path)
  }
  auc <- scenicplus_read_required_table(result_dir, "auc", character())
  auc <- scenicplus_normalize_auc_table(auc, cells = cells)
  regulon_list <- scenicplus_regulon_tbl(
    auc = auc,
    triplets = triplets,
    eregulons = eregulons
  )
  if (
    is.null(eregulons) ||
      !all(c("regulon", "target_count") %in% colnames(eregulons))
  ) {
    eregulons <- data.frame(
      regulon = names(regulon_list),
      target_count = lengths(regulon_list),
      stringsAsFactors = FALSE
    )
  }
  rss <- scenicplus_calc_rss(
    auc = auc,
    srt = srt,
    cells = rownames(auc),
    group.by = group.by
  )
  scores <- Matrix::t(thisutils::as_dgc_matrix(auc))
  list(
    tf_gene = tf_gene,
    region_gene = region_gene,
    tf_region = tf_region,
    triplets = triplets,
    eregulons = eregulons,
    regulon_list = regulon_list,
    auc = auc,
    rss = rss[["rss"]],
    rss_matrix = rss[["rss_matrix"]],
    scores = scores,
    parameters = parameters
  )
}

scenicplus_table_path <- function(result_dir, name, recursive = TRUE) {
  hits <- scenicplus_table_files(result_dir, name)
  if (length(hits) > 0L) {
    return(hits[[1L]])
  }
  if (!isTRUE(recursive)) {
    return(NULL)
  }
  nested <- scenicplus_table_files(result_dir, name, recursive = TRUE)
  if (length(nested) == 1L) {
    return(nested[[1L]])
  }
  NULL
}

scenicplus_table_files <- function(result_dir, name, recursive = FALSE) {
  if (!dir.exists(result_dir)) {
    return(character())
  }
  pattern <- paste0("^", name, "\\.(tsv|csv|txt)(\\.(gz|bz2|xz))?$")
  dirs <- result_dir
  if (isTRUE(recursive)) {
    dirs <- list.dirs(result_dir, recursive = FALSE, full.names = TRUE)
  }
  files <- unlist(
    lapply(dirs, function(dir) {
      list.files(
        dir,
        pattern = pattern,
        full.names = TRUE,
        ignore.case = TRUE
      )
    }),
    use.names = FALSE
  )
  scenicplus_order_table_files(files)
}

scenicplus_order_table_files <- function(files) {
  if (length(files) == 0L) {
    return(character())
  }
  suffix <- tolower(basename(files))
  suffix <- sub("\\.(gz|bz2|xz)$", "", suffix)
  suffix <- sub("^.*\\.", "", suffix)
  files[order(match(suffix, c("tsv", "csv", "txt")), tolower(basename(files)))]
}

scenicplus_dir_entries <- function(result_dir) {
  if (!dir.exists(result_dir)) {
    return(list(dirs = character(), files = character()))
  }
  files <- list.files(
    result_dir,
    full.names = TRUE,
    all.files = FALSE,
    no.. = TRUE
  )
  files <- sort(basename(files[!dir.exists(files)]))
  dirs <- list.dirs(result_dir, recursive = FALSE, full.names = FALSE)
  dirs <- sort(dirs[nzchar(dirs) & !grepl("^\\.", dirs)])
  if (length(dirs) > 0L) {
    dirs <- paste0(dirs, "/")
  }
  list(dirs = dirs, files = files)
}

scenicplus_read_required_table <- function(result_dir, name, required_cols) {
  path <- scenicplus_table_path(result_dir, name)
  if (is.null(path)) {
    detail <- scenicplus_missing_table_message(
      result_dir = result_dir,
      name = name,
      required_cols = required_cols
    )
    cli::cli_abort(detail$message, .envir = detail$envir)
  }
  out <- scenicplus_read_delim(path)
  missing_cols <- setdiff(required_cols, colnames(out))
  if (length(missing_cols) > 0L) {
    cli::cli_abort(c(
      "SCENIC+ table {.file {basename(path)}} is missing column{?s} {.val {missing_cols}}.",
      "i" = "Required columns: {.val {required_cols}}."
    ))
  }
  out
}

scenicplus_missing_table_message <- function(result_dir, name, required_cols) {
  expected <- paste0(name, ".tsv")
  top <- scenicplus_table_files(result_dir, name)
  nested <- setdiff(
    scenicplus_table_files(result_dir, name, recursive = TRUE),
    top
  )
  entries <- scenicplus_dir_entries(result_dir)
  message <- c(
    "Missing official SCENIC+ standardized table {.file {expected}} in {.arg python_result_dir} {.file {result_dir}}."
  )
  if (length(nested) > 1L) {
    message <- c(
      message,
      "i" = "Multiple {.file {name}} tables were found: {.file {nested}}. Set {.arg python_result_dir} to the directory holding the table to use."
    )
  }
  message <- c(
    message,
    "i" = "The standardized tables are {.file tf_gene.tsv}, {.file region_gene.tsv}, {.file tf_region.tsv}, {.file triplets.tsv} and {.file auc.tsv}."
  )
  raw_files <- entries$files[
    grepl(
      "^(tf_to_gene_adj|region_to_gene_adj|eRegulon|AUCell|scplus.*mdata)",
      entries$files,
      ignore.case = TRUE
    )
  ]
  if (length(raw_files) > 0L) {
    message <- c(
      message,
      "i" = "This looks like raw SCENIC+ output; {.arg python_result_dir} needs the exported standardized tables, not pipeline intermediates."
    )
  }
  object_files <- entries$files[
    grepl("\\.(pkl|pickle|h5mu)$", entries$files, ignore.case = TRUE)
  ]
  if (length(object_files) > 0L) {
    object_path <- file.path(result_dir, object_files[[1L]])
    message <- c(
      message,
      "i" = "Found SCENIC+ object {.file {object_files[[1L]]}}; pass {.arg scplus_object} = {.file {object_path}} to extract the standardized tables first."
    )
  }
  shown <- utils::head(c(entries$dirs, entries$files), 10L)
  remaining <- length(entries$dirs) + length(entries$files) - length(shown)
  more <- if (remaining > 0L) paste0(" (+", remaining, " more)") else ""
  if (length(shown) > 0L) {
    message <- c(
      message,
      "i" = "Directory contains: {.file {shown}}{more}."
    )
  } else {
    message <- c(message, "i" = "The directory is empty.")
  }
  if (length(required_cols) > 0L) {
    message <- c(
      message,
      "i" = "Required columns: {.val {required_cols}}."
    )
  }
  list(message = message, envir = environment())
}

scenicplus_read_delim <- function(path) {
  uncompressed <- sub("\\.(gz|bz2|xz)$", "", path, ignore.case = TRUE)
  sep <- if (grepl("\\.csv$", uncompressed, ignore.case = TRUE)) "," else "\t"
  header <- utils::read.delim(path, sep = sep, nrows = 0L, check.names = FALSE)
  col_classes <- rep(NA_character_, ncol(header))
  if (
    length(col_classes) &&
      tolower(colnames(header)[[1L]]) %in%
        c("", "cell", "cell_id", "barcode", "index", "unnamed: 0")
  ) {
    col_classes[[1L]] <- "character"
  }
  utils::read.delim(
    path,
    sep = sep,
    colClasses = col_classes,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

scenicplus_resolve_python_inputs <- function(
  python_result_dir = NULL,
  scplus_object = NULL,
  work_dir = "scenicplus_output/",
  auto_prepare = TRUE,
  verbose = TRUE
) {
  extraction_dir <- if (is.null(work_dir)) {
    file.path(tempdir(), "scenicplus_export")
  } else {
    work_dir
  }
  if (!is.null(scplus_object)) {
    scplus_object <- scenicplus_resolve_object(scplus_object)
  }
  if (
    !is.null(python_result_dir) &&
      !dir.exists(python_result_dir) &&
      file.exists(python_result_dir)
  ) {
    if (is.null(scplus_object)) {
      scplus_object <- scenicplus_resolve_object(python_result_dir)
    }
    python_result_dir <- NULL
  }
  if (
    is.null(python_result_dir) &&
      is.null(scplus_object) &&
      isTRUE(auto_prepare)
  ) {
    for (candidate in c("scenicplus", "scplus", "scenic", "outs", ".")) {
      if (!dir.exists(candidate)) {
        next
      }
      if (scenicplus_has_all_tables(candidate)) {
        python_result_dir <- candidate
        log_message(
          "Using SCENIC+ standardized tables found in {.file {candidate}}",
          verbose = verbose
        )
        break
      }
      object <- scenicplus_find_object(candidate)
      if (!is.null(object)) {
        scplus_object <- object
        python_result_dir <- extraction_dir
        log_message(
          "Found SCENIC+ object {.file {basename(object)}} in {.file {candidate}}; standardized tables will be extracted to {.file {extraction_dir}}",
          verbose = verbose
        )
        break
      }
    }
  }
  if (
    !is.null(python_result_dir) &&
      dir.exists(python_result_dir) &&
      is.null(scplus_object) &&
      isTRUE(auto_prepare) &&
      !scenicplus_has_all_tables(python_result_dir)
  ) {
    object <- scenicplus_find_object(python_result_dir)
    if (!is.null(object)) {
      scplus_object <- object
      python_result_dir <- extraction_dir
      log_message(
        "Found SCENIC+ object {.file {basename(object)}} in {.arg python_result_dir}; standardized tables will be extracted to {.file {extraction_dir}}",
        verbose = verbose
      )
    }
  }
  if (!is.null(scplus_object)) {
    python_result_dir <- extraction_dir
  }
  list(
    python_result_dir = python_result_dir,
    scplus_object = scplus_object,
    work_dir = extraction_dir
  )
}

scenicplus_has_all_tables <- function(result_dir) {
  !is.null(scenicplus_table_dir(result_dir))
}

scenicplus_table_dir <- function(result_dir) {
  required <- c("tf_gene", "region_gene", "tf_region", "triplets", "auc")
  complete <- function(dir) {
    all(vapply(
      required,
      function(name) {
        length(scenicplus_table_files(dir, name)) > 0L
      },
      logical(1)
    ))
  }
  if (complete(result_dir)) {
    return(result_dir)
  }
  dirs <- list.dirs(result_dir, recursive = FALSE, full.names = TRUE)
  dirs <- dirs[vapply(dirs, complete, logical(1))]
  if (length(dirs) == 1L) {
    return(dirs[[1L]])
  }
  NULL
}

scenicplus_find_object <- function(result_dir, strict = TRUE) {
  files <- list.files(
    result_dir,
    pattern = "\\.(pkl|pickle|h5mu)$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  if (isTRUE(strict)) {
    files <- files[
      grepl(
        "(scplus|scenicplus|mdata|eregulon)",
        basename(files),
        ignore.case = TRUE
      )
    ]
  }
  if (length(files) != 1L) {
    return(NULL)
  }
  files[[1L]]
}

scenicplus_resolve_object <- function(path) {
  if (dir.exists(path)) {
    candidates <- list.files(
      path,
      pattern = "\\.(pkl|pickle|h5mu)$",
      full.names = TRUE,
      ignore.case = TRUE
    )
    if (length(candidates) == 1L) {
      return(candidates[[1L]])
    }
    if (length(candidates) == 0L) {
      cli::cli_abort(
        "No {.file .pkl}, {.file .pickle} or {.file .h5mu} SCENIC+ object was found in {.arg scplus_object} {.file {path}}."
      )
    }
    cli::cli_abort(c(
      "{.arg scplus_object} must point to one SCENIC+ object, but {.file {path}} contains multiple object files.",
      "i" = "Candidates: {.file {candidates}}."
    ))
  }
  if (!file.exists(path)) {
    cli::cli_abort("Cannot find {.arg scplus_object}: {.file {path}}")
  }
  if (!grepl("\\.(pkl|pickle|h5mu)$", path, ignore.case = TRUE)) {
    cli::cli_abort(c(
      "{.arg scplus_object} supports {.file .pkl}, {.file .pickle} and {.file .h5mu} SCENIC+ objects, not {.file {basename(path)}}.",
      "i" = "Export the eRegulon metadata and AUC matrices to {.arg python_result_dir} first."
    ))
  }
  path
}

scenicplus_prepare_expression <- function(x, fallback, cells, arg) {
  if (is.null(x)) {
    return(fallback)
  }
  regions <- identical(arg, "atac_expr")
  feature <- if (regions) "region" else "gene"
  assay <- if (regions) "ATAC" else "RNA"
  if (is.null(rownames(x)) || is.null(colnames(x))) {
    log_message(
      "{.arg {arg}} must have {feature} and cell dimnames",
      message_type = "error"
    )
  }
  hits <- intersect(colnames(x), cells)
  transpose <- !length(hits)
  if (transpose) {
    hits <- intersect(rownames(x), cells)
  }
  if (!length(hits)) {
    log_message(
      "{.arg {arg}} has no cells matching the RNA/ATAC assays",
      message_type = "error"
    )
  }
  ids <- if (transpose) colnames(x) else rownames(x)
  available <- rownames(fallback)
  if (regions) {
    ids <- sub(":", "-", ids, fixed = TRUE)
    available <- sub(":", "-", available, fixed = TRUE)
  }
  common <- intersect(ids, available)
  if (!length(common)) {
    log_message(
      "{.arg {arg}} has no {feature}s matching the {assay} assay",
      message_type = "error"
    )
  }
  if (!is_disk_matrix(x)) {
    x <- disk_ensure_dgc(x)
  }
  take <- if (identical(arg, "auc_expr")) match(common, ids) else seq_along(ids)
  out <- if (transpose) {
    Matrix::t(disk_ensure_dgc(x, features = hits, cells = take))
  } else {
    disk_slice_view(x, features = take, cells = hits)
  }
  rownames(out) <- ids[take]
  out
}

scenicplus_prepare_rna_expr <- function(rna_expr, fallback, cells) {
  scenicplus_prepare_expression(rna_expr, fallback, cells, "rna_expr")
}

scenicplus_prepare_atac_expr <- function(atac_expr, fallback, cells) {
  scenicplus_prepare_expression(atac_expr, fallback, cells, "atac_expr")
}

scenicplus_standardize_prior <- function(x, cols, label) {
  if (is.null(x)) {
    return(NULL)
  }
  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) {
      log_message(
        "{.arg {label}} file does not exist: {.file {x}}",
        message_type = "error"
      )
    }
    x <- scenicplus_read_delim(x)
  }
  if (!is.data.frame(x)) {
    log_message(
      "{.arg {label}} must be a data frame or delimited file path",
      message_type = "error"
    )
  }
  missing_cols <- setdiff(cols, colnames(x))
  if (length(missing_cols) > 0L) {
    log_message(
      "{.arg {label}} is missing column{?s} {.val {missing_cols}}",
      message_type = "error"
    )
  }
  x <- x[, unique(c(cols, colnames(x))), drop = FALSE]
  for (col in intersect(cols, c("TF", "target", "region", "gene", "regulon"))) {
    x[[col]] <- as.character(x[[col]])
  }
  for (col in intersect(cols, c("importance", "score"))) {
    x[[col]] <- suppressWarnings(as.numeric(x[[col]]))
  }
  x <- x[stats::complete.cases(x[cols]), , drop = FALSE]
  rownames(x) <- NULL
  x
}

scenicplus_prior_head <- function(x, groups, n) {
  by_group <- split(seq_len(nrow(x)), groups)
  rows <- unlist(by_group, use.names = FALSE)
  sizes <- lengths(by_group)
  if (n < 0) {
    n <- rep.int(pmax(0, sizes + as.integer(n)), sizes)
  }
  keep <- sequence(sizes) <= n
  x[rows[keep], , drop = FALSE]
}

scenicplus_filter_rg_prior <- function(
  region_gene_prior,
  rna_counts,
  atac_counts,
  max_region_gene = 5
) {
  out <- region_gene_prior[
    region_gene_prior[["region"]] %in%
      rownames(atac_counts) &
      region_gene_prior[["gene"]] %in% rownames(rna_counts) &
      is.finite(region_gene_prior[["score"]]),
    ,
    drop = FALSE
  ]
  if (nrow(out) == 0L) {
    log_message(
      "{.arg region_gene_prior} has no links matching the RNA/ATAC assays",
      message_type = "error"
    )
  }
  max_region_gene <- suppressWarnings(as.numeric(max_region_gene))
  if (length(max_region_gene) == 1L && is.finite(max_region_gene)) {
    max_region_gene <- max(1L, as.integer(max_region_gene))
    out <- out[
      order(out[["gene"]], -abs(out[["score"]]), out[["region"]]),
      ,
      drop = FALSE
    ]
    out <- scenicplus_prior_head(out, out[["gene"]], max_region_gene)
  }
  first_cols <- c("region", "gene", "score")
  out <- out[,
    unique(c(first_cols, setdiff(colnames(out), first_cols))),
    drop = FALSE
  ]
  rownames(out) <- NULL
  out
}

scenicplus_filter_tfr_prior <- function(
  tf_region_prior,
  peak_names,
  max_tf_region = 500
) {
  out <- tf_region_prior[
    tf_region_prior[["region"]] %in%
      peak_names &
      is.finite(tf_region_prior[["score"]]),
    ,
    drop = FALSE
  ]
  if (nrow(out) == 0L) {
    log_message(
      "{.arg tf_region_prior} has no regions matching the ATAC assay",
      message_type = "error"
    )
  }
  max_tf_region <- suppressWarnings(as.numeric(max_tf_region))
  if (length(max_tf_region) == 1L && is.finite(max_tf_region)) {
    max_tf_region <- max(1L, as.integer(max_tf_region))
    out <- out[
      order(out[["TF"]], -out[["score"]], out[["region"]]),
      ,
      drop = FALSE
    ]
    out <- scenicplus_prior_head(out, out[["TF"]], max_tf_region)
  }
  first_cols <- c("TF", "region", "score")
  out <- out[,
    unique(c(first_cols, setdiff(colnames(out), first_cols))),
    drop = FALSE
  ]
  rownames(out) <- NULL
  out
}

scenicplus_filter_tfg_prior <- function(
  tf_gene_prior,
  regulators,
  targets,
  max_edges_per_target = Inf
) {
  out <- tf_gene_prior[
    tf_gene_prior[["TF"]] %in%
      regulators &
      tf_gene_prior[["target"]] %in% targets &
      is.finite(tf_gene_prior[["importance"]]),
    ,
    drop = FALSE
  ]
  if (nrow(out) == 0L) {
    log_message(
      "{.arg tf_gene_prior} has no links matching candidate TFs and targets",
      message_type = "error"
    )
  }
  max_edges_per_target <- suppressWarnings(as.numeric(max_edges_per_target))
  if (length(max_edges_per_target) == 1L && is.finite(max_edges_per_target)) {
    max_edges_per_target <- max(1L, as.integer(max_edges_per_target))
    out <- out[
      order(out[["target"]], -out[["importance"]], out[["TF"]]),
      ,
      drop = FALSE
    ]
    out <- scenicplus_prior_head(out, out[["target"]], max_edges_per_target)
  }
  first_cols <- c("TF", "target", "importance")
  out <- out[,
    unique(c(first_cols, setdiff(colnames(out), first_cols))),
    drop = FALSE
  ]
  rownames(out) <- NULL
  out
}

scenicplus_filter_tri_prior <- function(
  triplets_prior,
  tf_gene,
  region_gene,
  tf_region
) {
  tf_gene_keys <- paste(tf_gene[["TF"]], tf_gene[["target"]], sep = "\r")
  region_gene_keys <- paste(
    region_gene[["region"]],
    region_gene[["gene"]],
    sep = "\r"
  )
  tf_region_keys <- paste(tf_region[["TF"]], tf_region[["region"]], sep = "\r")
  out <- triplets_prior[
    paste(triplets_prior[["TF"]], triplets_prior[["gene"]], sep = "\r") %in%
      tf_gene_keys &
      paste(
        triplets_prior[["region"]],
        triplets_prior[["gene"]],
        sep = "\r"
      ) %in%
        region_gene_keys &
      paste(triplets_prior[["TF"]], triplets_prior[["region"]], sep = "\r") %in%
        tf_region_keys &
      is.finite(triplets_prior[["score"]]),
    c("TF", "region", "gene", "score"),
    drop = FALSE
  ]
  if (nrow(out) == 0L) {
    log_message(
      "{.arg triplets_prior} has no triplets matching the selected evidence layers",
      message_type = "error"
    )
  }
  out <- out[order(out[["TF"]], out[["gene"]], out[["region"]]), , drop = FALSE]
  rownames(out) <- NULL
  out
}

scenicplus_prepare_auc_expr <- function(auc_expr, fallback, cells) {
  scenicplus_prepare_expression(auc_expr, fallback, cells, "auc_expr")
}

scenicplus_prep_auc_rank <- function(
  auc_rankings,
  auc_counts,
  regions = FALSE
) {
  if (is.null(auc_rankings)) {
    return(NULL)
  }
  if (!is.matrix(auc_rankings)) {
    auc_rankings <- as_matrix(auc_rankings)
  }
  if (is.null(rownames(auc_rankings)) || is.null(colnames(auc_rankings))) {
    log_message(
      "{.arg auc_rankings} must have cell and gene dimnames",
      message_type = "error"
    )
  }
  cell_hits <- intersect(rownames(auc_rankings), colnames(auc_counts))
  transposed_cell_hits <- intersect(
    colnames(auc_rankings),
    colnames(auc_counts)
  )
  if (length(cell_hits) == 0L && length(transposed_cell_hits) > 0L) {
    auc_rankings <- t(auc_rankings)
    cell_hits <- intersect(rownames(auc_rankings), colnames(auc_counts))
  }
  if (length(cell_hits) == 0L) {
    log_message(
      "{.arg auc_rankings} has no cells matching the AUC expression matrix",
      message_type = "error"
    )
  }
  if (anyDuplicated(rownames(auc_rankings))) {
    log_message(
      "AUC ranking cell names must be unique",
      message_type = "error"
    )
  }
  if (!regions && length(cell_hits) != ncol(auc_counts)) {
    log_message(
      "{.arg auc_rankings} must cover all cells in the RNA AUC expression matrix",
      message_type = "error"
    )
  }
  ranked_features <- colnames(auc_rankings)
  expression_features <- rownames(auc_counts)
  if (regions) {
    ranked_features <- sub(":", "-", ranked_features, fixed = TRUE)
    expression_features <- sub(":", "-", expression_features, fixed = TRUE)
  }
  if (anyDuplicated(ranked_features) || anyDuplicated(expression_features)) {
    log_message(
      "AUC ranking and expression feature names must be unique",
      message_type = "error"
    )
  }
  matches <- match(ranked_features, expression_features)
  keep <- which(!is.na(matches))
  if (length(keep) == 0L) {
    log_message(
      "{.arg auc_rankings} has no genes matching the AUC expression matrix",
      message_type = "error"
    )
  }
  rankings <- auc_rankings[cell_hits, keep, drop = FALSE]
  colnames(rankings) <- rownames(auc_counts)[matches[keep]]
  list(rankings = rankings, n_ranked = ncol(auc_rankings))
}

scenicplus_ereg_prior <- function(
  eregulons_prior,
  signature_groups,
  triplet_genes,
  min_size = 5
) {
  keys <- sub("_\\([0-9]+g\\)$", "", eregulons_prior[["regulon"]])
  scoped <- grepl("_direct_[+-]/[+-]$", keys)
  targets <- eregulons_prior[["target"]]
  keep <- !scoped & targets %in% triplet_genes
  for (i in split(which(scoped), keys[scoped])) {
    keep[i] <- targets[i] %in% signature_groups[[keys[i[1L]]]][["gene"]]
  }
  out <- eregulons_prior[keep, c("regulon", "target"), drop = FALSE]
  if (nrow(out) == 0L) {
    log_message(
      "{.arg eregulons_prior} has no targets matching assembled triplets",
      message_type = "error"
    )
  }
  regulon_list <- lapply(split(out[["target"]], out[["regulon"]]), unique)
  regulon_list <- regulon_list[lengths(regulon_list) >= min_size]
  if (length(regulon_list) == 0L) {
    log_message(
      "No eRegulons remain after applying {.arg min_eregulon_size}",
      message_type = "error"
    )
  }
  out <- out[out[["regulon"]] %in% names(regulon_list), , drop = FALSE]
  counts <- stats::aggregate(
    out[["target"]],
    list(regulon = out[["regulon"]]),
    function(x) length(unique(x))
  )
  colnames(counts) <- c("regulon", "target_count")
  out <- merge(out, counts, by = "regulon", all.x = TRUE)
  out <- out[order(out[["regulon"]], out[["target"]]), , drop = FALSE]
  rownames(out) <- NULL
  list(regulon_list = regulon_list, eregulons = out)
}

scenicplus_normalize_auc_table <- function(auc, cells) {
  unlabeled <- .row_names_info(auc, type = 1L) < 0L
  first_col <- colnames(auc)[[1L]]
  if (
    !is.null(first_col) &&
      !first_col %in% cells &&
      (!is.numeric(auc[[1L]]) || !nzchar(first_col))
  ) {
    rownames(auc) <- as.character(auc[[1L]])
    auc[[1L]] <- NULL
    unlabeled <- FALSE
  }
  auc <- as.data.frame(auc, check.names = FALSE, stringsAsFactors = FALSE)
  auc[] <- lapply(auc, as.numeric)
  common_cells <- intersect(cells, rownames(auc))
  if (
    length(common_cells) == 0L &&
      length(cells) == nrow(auc) &&
      isTRUE(unlabeled)
  ) {
    rownames(auc) <- cells
    common_cells <- cells
  }
  if (length(common_cells) == 0L) {
    log_message(
      "SCENIC+ AUC table must have cell row names matching {.arg srt}",
      message_type = "error"
    )
  }
  auc[common_cells, , drop = FALSE]
}

scenicplus_regulon_tbl <- function(
  auc,
  triplets,
  eregulons = NULL
) {
  regulons <- colnames(auc)
  if (
    !is.null(eregulons) && all(c("regulon", "target") %in% colnames(eregulons))
  ) {
    out <- lapply(regulons, function(regulon) {
      unique(eregulons[eregulons[["regulon"]] == regulon, "target"])
    })
    names(out) <- regulons
    return(out)
  }
  if (!"TF" %in% colnames(triplets) || !"gene" %in% colnames(triplets)) {
    return(stats::setNames(vector("list", length(regulons)), regulons))
  }
  genes_by_tf <- lapply(split(triplets, triplets[["TF"]]), function(df) {
    unique(df[["gene"]])
  })
  out <- lapply(regulons, function(regulon) {
    tf <- sub("\\(.*$", "", regulon)
    genes_by_tf[[tf]] %||% character()
  })
  names(out) <- regulons
  out
}

scenicplus_signature_groups <- function(triplets, tf_gene, region_gene) {
  if (nrow(triplets) == 0L) {
    return(list())
  }
  signed <- scenicplus_add_eregulon_signs(triplets, tf_gene, region_gene)
  keys <- paste0(signed$TF, "_direct_", signed$tf_sign, "/", signed$r2g_sign)
  split(signed[c("region", "gene")], keys)
}

scenicplus_region_signatures <- function(eregulons, signature_groups) {
  if (!length(signature_groups) || !length(eregulons)) {
    return(list())
  }
  out <- lapply(names(eregulons), function(name) {
    base <- sub("_\\([0-9]+g\\)$", "", name)
    group <- signature_groups[[base]]
    unique(group$region[group$gene %in% eregulons[[name]]])
  })
  keep <- lengths(out) > 0L
  names(out) <- paste0(
    sub("_\\([0-9]+g\\)$", "", names(eregulons)),
    "_(",
    lengths(out),
    "r)"
  )
  out[keep]
}

scenicplus_calc_rss <- function(auc, srt, cells, group.by = NULL) {
  empty <- list(
    rss = data.frame(
      regulon = character(),
      group = character(),
      rss = numeric(),
      stringsAsFactors = FALSE
    ),
    rss_matrix = NULL
  )
  if (is.null(group.by)) {
    return(empty)
  }
  if (!group.by %in% colnames(srt@meta.data)) {
    log_message(
      "{.arg group.by} column {.val {group.by}} is not present in {.arg srt}",
      message_type = "error"
    )
  }
  groups <- as.character(srt@meta.data[cells, group.by, drop = TRUE])
  auc_mat <- t(as_matrix(auc[cells, , drop = FALSE]))
  rss_matrix <- scenic_calc_rss_matrix(
    auc_mat = auc_mat,
    cell_annotation = groups
  )
  rss <- as.data.frame(as.table(rss_matrix), stringsAsFactors = FALSE)
  colnames(rss) <- c("regulon", "group", "rss")
  list(rss = rss, rss_matrix = rss_matrix)
}

scenicplus_tf_gene <- function(
  rna_counts,
  regulators,
  targets = NULL,
  grn_method = c("grnboost2", "regdiffusion", "genie3", "gniplr"),
  max_edges_per_target = Inf,
  n_rounds = 5000,
  learning_rate = 0.01,
  max_depth = 3,
  max_features = 0.1,
  subsample = 0.9,
  early_stop_window_length = 25,
  seed = 666,
  cores = 1,
  envname = "scenic_env",
  conda = "auto",
  verbose = TRUE
) {
  grn_method <- match.arg(grn_method)
  # Feature sampling depends on matrix order, not on the order of the TF filter.
  regulators <- intersect(rownames(rna_counts), regulators)
  method_args <- if (identical(grn_method, "grnboost2")) {
    list(
      n_rounds = n_rounds,
      learning_rate = learning_rate,
      max_depth = max_depth,
      max_features = max_features,
      subsample = subsample,
      early_stop_window_length = early_stop_window_length,
      exclude_self = TRUE
    )
  } else {
    list()
  }
  adjacency <- RunGRN(
    object = rna_counts,
    regulators = regulators,
    targets = targets,
    methods = grn_method,
    backend = if (identical(grn_method, "genie3")) "r" else "cpp",
    return_type = "edges",
    max_edges_per_target = max_edges_per_target,
    method_args = method_args,
    seed = seed,
    cores = max(1L, normalize_thread_count(cores)),
    envname = envname,
    conda = conda,
    verbose = verbose
  )
  if (!identical(grn_method, "grnboost2")) {
    return(adjacency)
  }
  adjacency <- scenicplus_order_tf_edges(
    adjacency,
    rownames(rna_counts),
    regulators
  )
  adjacency <- scenicplus_add_tfg_cor(
    adjacency,
    rna_counts = rna_counts,
    cores = normalize_thread_count(cores)
  )
  scenicplus_inject_tf_self(
    adjacency,
    rna_counts = rna_counts,
    cores = normalize_thread_count(cores)
  )
}

scenicplus_order_tf_edges <- function(adjacency, targets, regulators) {
  if (nrow(adjacency) == 0L) {
    return(adjacency)
  }
  target_index <- match(adjacency[["target"]], targets)
  regulator_index <- match(adjacency[["TF"]], regulators)
  if (anyNA(target_index) || anyNA(regulator_index)) {
    stop("TF edge names must match the fitted input", call. = FALSE)
  }
  # Reconstruct model output order before the two reference table sorts. Equal
  # weights depend on this order when GSEA uses an unstable descending sort.
  base_order <- order(target_index, regulator_index)
  adjacency <- adjacency[base_order, , drop = FALSE]
  groups <- split(seq_len(nrow(adjacency)), target_index[base_order])
  per_model <- lapply(groups, function(index) {
    index[scenicplus_order_cpp(
      adjacency[["importance"]][index],
      decreasing = TRUE
    )]
  })
  adjacency <- adjacency[unlist(per_model, use.names = FALSE), , drop = FALSE]
  adjacency <- adjacency[
    scenicplus_order_cpp(adjacency[["importance"]], decreasing = TRUE),
    ,
    drop = FALSE
  ]
  adjacency <- adjacency[
    scenicplus_order_cpp(adjacency[["TF"]]),
    ,
    drop = FALSE
  ]
  rownames(adjacency) <- NULL
  adjacency
}

scenicplus_add_tfg_cor <- function(
  adjacency,
  rna_counts,
  rho_threshold = 0.03,
  cores = NULL
) {
  if (nrow(adjacency) == 0L) {
    return(adjacency)
  }
  genes <- intersect(
    unique(c(adjacency[["TF"]], adjacency[["target"]])),
    rownames(rna_counts)
  )
  if (length(genes) == 0L) {
    adjacency[["regulation"]] <- NA_integer_
    adjacency[["rho"]] <- NA_real_
    return(adjacency)
  }
  matched <- adjacency[["TF"]] %in% genes & adjacency[["target"]] %in% genes
  rho <- rep(NA_real_, nrow(adjacency))
  rho[matched] <- scenicplus_edge_blocks(
    rna_counts,
    rna_counts,
    adjacency[["TF"]][matched],
    adjacency[["target"]][matched],
    method = "tf",
    cores = cores
  )
  adjacency[["regulation"]] <- ifelse(
    is.finite(rho) & rho > rho_threshold,
    1L,
    ifelse(is.finite(rho) & rho < -rho_threshold, -1L, 0L)
  )
  adjacency[["rho"]] <- rho
  adjacency[["importance_x_rho"]] <- as.numeric(adjacency[["importance"]]) * rho
  adjacency[["importance_x_abs_rho"]] <- as.numeric(adjacency[["importance"]]) *
    abs(rho)
  adjacency
}

scenicplus_inject_tf_self <- function(
  adjacency,
  rna_counts,
  increase_importance_by = 0.00001,
  cores = NULL
) {
  adjacency <- adjacency[
    adjacency[["TF"]] != adjacency[["target"]],
    ,
    drop = FALSE
  ]
  if (nrow(adjacency) == 0L) {
    return(adjacency)
  }
  tfs <- intersect(unique(adjacency[["TF"]]), rownames(rna_counts))
  if (length(tfs) == 0L) {
    return(adjacency)
  }
  max_importance <- tapply(
    as.numeric(adjacency[["importance"]]),
    adjacency[["TF"]],
    max,
    na.rm = TRUE
  )
  self <- data.frame(
    TF = tfs,
    target = tfs,
    importance = as.numeric(max_importance[tfs]) + increase_importance_by,
    stringsAsFactors = FALSE
  )
  self <- scenicplus_add_tfg_cor(
    self,
    rna_counts = rna_counts,
    cores = cores
  )
  out <- rbind(adjacency, self[, colnames(adjacency), drop = FALSE])
  rownames(out) <- NULL
  out
}

scenicplus_region_gene <- function(
  srt,
  rna_counts,
  atac_counts,
  atac_assay,
  window = 250000,
  max_region_gene = 5,
  search_space = NULL,
  method = c("gbm", "correlation"),
  n_rounds = 500,
  max_features = 0.1,
  cores = 1,
  seed = 666
) {
  method <- match.arg(method)
  hits <- if (!is.null(search_space)) {
    scenicplus_rg_search(
      search_space = search_space,
      window = window,
      rna_counts = rna_counts,
      atac_counts = atac_counts
    )
  } else {
    peaks <- scenicplus_peak_ranges(rownames(atac_counts))
    genes <- scenicplus_gene_ranges(srt, atac_assay, rownames(rna_counts))
    scenicplus_peak_gene_hits(peaks, genes, window = window)
  }
  if (nrow(hits) == 0L) {
    log_message(
      "No peak-gene pairs are available within {.arg region_gene_window}",
      message_type = "error"
    )
  }
  if (identical(method, "gbm")) {
    return(scenicplus_rg_gbm(
      hits = hits,
      rna_counts = rna_counts,
      atac_counts = atac_counts,
      max_region_gene = max_region_gene,
      n_rounds = n_rounds,
      max_features = max_features,
      cores = cores,
      seed = seed
    ))
  }
  hits[["score"]] <- scenicplus_edge_blocks(
    atac_counts,
    rna_counts,
    hits[["region"]],
    hits[["gene"]],
    method = "pearson",
    cores = cores
  )
  hits <- hits[is.finite(hits[["score"]]), , drop = FALSE]
  if (nrow(hits) == 0L) {
    log_message(
      "No finite peak-gene correlations are available for {.fn RunSCENICPlus}",
      message_type = "error"
    )
  }
  hits <- hits[
    order(hits[["gene"]], -abs(hits[["score"]]), hits[["region"]]),
    ,
    drop = FALSE
  ]
  hits <- scenicplus_prior_head(hits, hits[["gene"]], max_region_gene)
  rownames(hits) <- NULL
  hits[, c("region", "gene", "score"), drop = FALSE]
}

scenicplus_cistrome_links <- function(x, peaks) {
  if (
    is.null(rownames(x)) ||
      is.null(colnames(x)) ||
      anyDuplicated(rownames(x)) ||
      anyDuplicated(colnames(x))
  ) {
    stop("Expected unique region rows and TF columns.")
  }
  rows <- match(
    sub(":", "-", rownames(x), fixed = TRUE),
    sub(":", "-", peaks, fixed = TRUE)
  )
  if (!any(!is.na(rows))) {
    stop("Cistrome rows must match ATAC regions.")
  }
  blocks <- split(seq_len(ncol(x)), ceiling(seq_len(ncol(x)) / 256L))
  do.call(
    rbind,
    lapply(blocks, function(cols) {
      block <- disk_ensure_dgc(x, features = which(!is.na(rows)), cells = cols)
      nz <- Matrix::summary(Matrix::drop0(block))
      if (any(!is.finite(nz$x) | nz$x < 0)) {
        stop("Invalid cistrome weights.")
      }
      data.frame(
        TF = colnames(block)[nz$j],
        region = peaks[rows[!is.na(rows)][nz$i]],
        score = nz$x
      )
    })
  )
}

scenicplus_gene_body_search <- function(peaks, annotation, genes, window) {
  if (
    length(window) != 1L ||
      !is.numeric(window) ||
      !is.finite(window) ||
      window < 0 ||
      window != floor(window)
  ) {
    stop("Invalid region_gene_window.")
  }
  a <- annotation[annotation$Gene %in% genes, , drop = FALSE]
  if (
    !nrow(a) ||
      any(!a$Strand %in% c("+", "-")) ||
      !is.numeric(a$Start) ||
      !is.numeric(a$End) ||
      any(
        !is.finite(a$Start) | !is.finite(a$End) | a$Start < 0 | a$End <= a$Start
      )
  ) {
    stop("Expected stranded, zero-based half-open gene intervals.")
  }
  a <- a[
    !duplicated(a[c("Chromosome", "Start", "End", "Strand")]),
    ,
    drop = FALSE
  ]
  a <- a[!duplicated(a$Gene), , drop = FALSE]
  if (
    any(a$Start != floor(a$Start) | a$End != floor(a$End)) ||
      anyNA(a$Chromosome) ||
      any(!nzchar(as.character(a$Chromosome)))
  ) {
    stop("Invalid gene coordinates.")
  }
  b <- scenic_parse_genomic_region(peaks)
  if (anyNA(b) || any(b$start < 0 | b$end <= b$start)) {
    stop("Invalid peak coordinates.")
  }
  chrom <- stringr::str_sort(unique(b$seqnames), numeric = TRUE, locale = "en")
  hits <- Rcpp::Module("scop_native", PACKAGE = "scop")$interval_pairs(
    match(b$seqnames, chrom),
    b$start,
    b$end,
    match(a$Chromosome, chrom, nomatch = 0L),
    pmax(0, a$Start - window),
    a$End + window
  )
  i <- hits$query
  j <- hits$subject
  mid <- round((b$start[i] + b$end[i]) / 2)
  distance <- (pmax(a$Start[j] - mid, 0) + pmin(a$End[j] - mid, 0)) *
    ifelse(a$Strand[j] == "-", -1, 1)
  idx <- order(
    match(b$seqnames[i], chrom),
    as.character(a$Strand[j]),
    as.character(a$Gene[j]),
    peaks[i],
    method = "radix"
  )
  data.frame(
    region = peaks[i[idx]],
    gene = as.character(a$Gene[j[idx]]),
    distance = distance[idx]
  )
}

scenicplus_rg_search <- function(
  search_space,
  rna_counts,
  atac_counts,
  window = 250000
) {
  if (
    is.data.frame(search_space) &&
      all(
        c("Chromosome", "Start", "End", "Gene", "Strand") %in%
          names(search_space)
      ) &&
      !any(c("region", "Region", "Name", "peak") %in% names(search_space))
  ) {
    return(scenicplus_gene_body_search(
      rownames(atac_counts),
      search_space,
      rownames(rna_counts),
      window
    ))
  }
  search_space <- scenicplus_std_search(search_space)
  out <- search_space[
    search_space[["region"]] %in%
      rownames(atac_counts) &
      search_space[["gene"]] %in% rownames(rna_counts),
    ,
    drop = FALSE
  ]
  if (nrow(out) == 0L) {
    log_message(
      "{.arg region_gene_search_space} has no candidate pairs matching RNA/ATAC assays",
      message_type = "error"
    )
  }
  out[, intersect(c("region", "gene", "distance"), colnames(out)), drop = FALSE]
}

scenicplus_std_search <- function(search_space) {
  if (is.character(search_space) && length(search_space) == 1L) {
    if (!file.exists(search_space)) {
      log_message(
        "{.arg region_gene_search_space} file does not exist: {.file {search_space}}",
        message_type = "error"
      )
    }
    search_space <- scenicplus_read_delim(search_space)
  }
  if (!is.data.frame(search_space)) {
    log_message(
      "{.arg region_gene_search_space} must be a data frame or delimited file path",
      message_type = "error"
    )
  }
  region_col <- intersect(
    c("region", "Region", "Name", "peak"),
    colnames(search_space)
  )
  gene_col <- intersect(
    c("gene", "Gene", "target", "Target"),
    colnames(search_space)
  )
  if (length(region_col) == 0L || length(gene_col) == 0L) {
    log_message(
      "{.arg region_gene_search_space} must contain region/Name and gene/Gene columns",
      message_type = "error"
    )
  }
  out <- data.frame(
    region = as.character(search_space[[region_col[[1L]]]]),
    gene = as.character(search_space[[gene_col[[1L]]]]),
    stringsAsFactors = FALSE
  )
  out[["region"]] <- sub(":", "-", out[["region"]], fixed = TRUE)
  distance_col <- intersect(c("distance", "Distance"), colnames(search_space))
  if (length(distance_col) > 0L) {
    out[["distance"]] <- search_space[[distance_col[[1L]]]]
  }
  out <- out[stats::complete.cases(out[c("region", "gene")]), , drop = FALSE]
  unique(out)
}

scenicplus_rank_with_zeros <- function(values) {
  nonzero <- which(values != 0)
  zeros <- length(values) - length(nonzero)
  observed <- values[nonzero]
  if (
    length(observed) &&
      min(observed) > 0 &&
      max(observed) <= length(values) &&
      all(observed == floor(observed))
  ) {
    bins <- as.integer(observed)
    counts <- tabulate(bins)
    ranked <- rep((zeros + 1) / 2, length(values))
    ranked[nonzero] <- zeros + (cumsum(counts) - (counts - 1L) / 2)[bins]
  } else {
    if (length(nonzero) > length(values) / 2) {
      return(rank(values, ties.method = "average"))
    }
    ranked <- rep(sum(observed < 0) + (zeros + 1) / 2, length(values))
    ranked[nonzero] <- rank(observed, ties.method = "average") +
      zeros * (observed > 0)
  }
  names(ranked) <- names(values)
  ranked
}

scenicplus_feature_batches <- function(cost, cells) {
  limit <- max(1, floor(2^22 / max(1, cells)))
  batch <- integer(length(cost))
  used <- 0
  group <- 1L
  for (i in seq_along(cost)) {
    if (used && used + cost[i] > limit) {
      group <- group + 1L
      used <- 0
    }
    used <- used + cost[i]
    batch[i] <- group
  }
  unname(split(seq_along(cost), batch))
}

scenicplus_ordered_rows <- function(x, features) {
  rows <- match(unique(features), rownames(x))
  if (anyNA(rows)) {
    stop("Unknown peak or gene in SCENIC+ edges.", call. = FALSE)
  }
  if (is_disk_matrix(x)) {
    physical <- if (length(x@row_idx)) x@row_idx[rows] else rows
    rows <- rows[order(physical, method = "radix")]
  }
  rows
}

scenicplus_edge_matrix <- function(x, features) {
  rows <- scenicplus_ordered_rows(x, features)
  out <- disk_transpose(x, features = rows)
  if (is_disk_matrix(x) && is.logical(out)) {
    storage.mode(out) <- "double"
  }
  out
}

scenicplus_edge_blocks <- function(x, y, source, target, method, cores = NULL) {
  out <- numeric(length(source))
  samples <- if (method == "tf_columns") nrow(x) else ncol(x)
  limit <- max(1L, floor(2^22 / max(1L, samples)))
  if (method == "pearson" && is_disk_matrix(y) && length(source) > limit) {
    genes <- scenicplus_ordered_rows(y, target)
    if (length(genes) <= limit / 4 && length(genes) < nrow(y)) {
      y <- disk_ensure_dgc(y, features = genes)
    }
  }
  end <- 0L
  while (end < length(source)) {
    start <- end + 1L
    end <- min(length(source), end + limit)
    repeat {
      idx <- seq.int(start, end)
      n <- length(unique(source[idx])) + length(unique(target[idx]))
      if (n <= limit || end == start) {
        break
      }
      end <- start + max(1L, floor(length(idx) * limit / n)) - 1L
    }
    from <- source[idx]
    to <- target[idx]
    if (method %in% c("tf", "log_spearman", "tf_columns", "tf_rows")) {
      expr <- if (method == "tf_columns") {
        disk_ensure_dense(x, cells = unique(c(from, to)))
      } else {
        scenicplus_edge_matrix(x, c(from, to))
      }
      i <- match(from, colnames(expr))
      j <- match(to, colnames(expr))
      out[idx] <- if (method == "log_spearman") {
        expr <- log1p(expr)
        vapply(
          seq_along(i),
          function(k) {
            suppressWarnings(stats::cor(
              expr[, i[k]],
              expr[, j[k]],
              method = "spearman",
              use = "complete.obs"
            ))
          },
          numeric(1L)
        )
      } else {
        use <- if (method %in% c("tf_columns", "tf_rows")) {
          "everything"
        } else {
          "pairwise.complete.obs"
        }
        scenic_edge_correlations(expr, i, j, cores, use = use)
      }
    } else {
      a <- disk_ensure_dense(x, features = scenicplus_ordered_rows(x, from))
      b <- disk_ensure_dense(y, features = scenicplus_ordered_rows(y, to))
      i <- match(from, rownames(a))
      j <- match(to, rownames(b))
      out[idx] <- if (method == "spearman") {
        scenicplus_edge_spearman(t(a), t(b), i, j, cores)
      } else {
        scenicplus_region_gene_cor(
          a,
          b,
          i,
          j,
          cores = normalize_thread_count(cores)
        )
      }
    }
  }
  out
}

scenicplus_edge_spearman <- function(
  accessibility,
  expression,
  edge_regions,
  edge_genes,
  cores = 1L,
  complete = FALSE
) {
  if (
    !complete && all(is.finite(accessibility)) && all(is.finite(expression))
  ) {
    ranked <- cbind(
      apply(accessibility, 2L, scenicplus_rank_with_zeros),
      apply(expression, 2L, scenicplus_rank_with_zeros)
    )
    scenic_edge_correlation_cpp(
      expr = ranked,
      tf_index = as.integer(edge_regions),
      target_index = as.integer(ncol(accessibility) + edge_genes),
      n_threads = normalize_thread_count(cores)
    )
  } else {
    vapply(
      seq_along(edge_regions),
      function(index) {
        suppressWarnings(stats::cor(
          accessibility[, edge_regions[index]],
          expression[, edge_genes[index]],
          method = "spearman",
          use = "complete.obs"
        ))
      },
      numeric(1)
    )
  }
}

scenicplus_rg_gbm <- function(
  hits,
  rna_counts,
  atac_counts,
  max_region_gene = 5,
  n_rounds = 500,
  max_features = 0.1,
  cores = 1,
  seed = 666
) {
  hits <- hits[
    hits[["region"]] %in%
      rownames(atac_counts) &
      hits[["gene"]] %in% rownames(rna_counts),
    ,
    drop = FALSE
  ]
  if (nrow(hits) == 0L) {
    log_message(
      "No region-gene candidates remain for C++ GBM scoring",
      message_type = "error"
    )
  }
  hits <- hits[scenicplus_order_cpp(hits[["gene"]]), , drop = FALSE]
  groups <- split(hits[["region"]], hits[["gene"]], drop = TRUE)
  groups <- lapply(groups, unique)
  genes <- names(groups)
  weights <- rho_by_gene <- vector("list", length(groups))
  for (batch in scenicplus_feature_batches(
    lengths(groups) + 1,
    ncol(atac_counts)
  )) {
    regions <- unique(unlist(groups[batch], use.names = FALSE))
    candidates <- lapply(groups[batch], match, table = regions)
    expression <- disk_transpose(rna_counts, features = genes[batch])
    streamed <- length(batch) == 1L &&
      length(regions) * as.double(ncol(atac_counts)) > 2^22
    if (streamed) {
      width <- max(1L, floor(2^19 / ncol(atac_counts)))
      rho <- numeric(length(regions))
      complete <- !all(is.finite(expression))
      accessibility <- function(start) {
        idx <- seq.int(start, min(length(regions), start + width - 1))
        block <- disk_transpose(atac_counts, features = regions[idx])
        if (!all(is.finite(block))) {
          complete <<- TRUE
        }
        rho[idx] <<- scenicplus_edge_spearman(
          block,
          expression,
          seq_along(idx),
          rep.int(1L, length(idx)),
          cores,
          complete = complete
        )
        block
      }
    } else {
      accessibility <- disk_transpose(atac_counts, features = regions)
    }
    weights[batch] <- scenicplus_region_gbm_cpp(
      accessibility = accessibility,
      expression = expression,
      candidates = candidates,
      n_rounds = as.integer(max(1L, n_rounds)),
      max_features = max_features,
      random_seed = as.integer(seed),
      cores = normalize_thread_count(cores)
    )
    if (streamed) {
      if (complete && all(is.finite(expression))) {
        for (start in seq.int(1L, length(regions), by = width)) {
          accessibility(start)
        }
      }
      rho_by_gene[[batch]] <- rho
      next
    }
    edge_regions <- unlist(candidates, use.names = FALSE)
    edge_genes <- rep(seq_along(batch), lengths(candidates))
    rho <- scenicplus_edge_spearman(
      accessibility,
      expression,
      edge_regions,
      edge_genes,
      cores = cores
    )
    rho_by_gene[batch] <- split(rho, edge_genes)
  }
  rows <- lapply(seq_along(groups), function(index) {
    regions <- groups[[index]]
    gene <- genes[[index]]
    importance <- stats::setNames(weights[[index]], regions)
    rho <- rho_by_gene[[index]]
    score <- as.numeric(importance) * abs(as.numeric(rho))
    out <- data.frame(
      region = regions,
      gene = gene,
      score = score,
      importance = as.numeric(importance),
      rho = as.numeric(rho),
      stringsAsFactors = FALSE
    )
    out[is.finite(out[["score"]]), , drop = FALSE]
  })
  out <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
  if (is.null(out) || nrow(out) == 0L) {
    log_message(
      "C++ GBM region-gene scoring returned no finite links",
      message_type = "error"
    )
  }
  max_region_gene <- suppressWarnings(as.numeric(max_region_gene))
  if (length(max_region_gene) == 1L && is.finite(max_region_gene)) {
    max_region_gene <- max(1L, as.integer(max_region_gene))
    out <- out[
      order(out[["gene"]], -out[["score"]], out[["region"]]),
      ,
      drop = FALSE
    ]
    out <- scenicplus_prior_head(out, out[["gene"]], max_region_gene)
  }
  rownames(out) <- NULL
  out
}

scenicplus_select_grn_targets <- function(
  region_gene,
  rna_counts,
  max_grn_targets = Inf,
  target_scope = c("all", "region_gene")
) {
  target_scope <- match.arg(target_scope)
  genes <- if (identical(target_scope, "all")) {
    rownames(rna_counts)
  } else {
    intersect(unique(region_gene[["gene"]]), rownames(rna_counts))
  }
  if (length(genes) == 0L) {
    return(character())
  }
  max_grn_targets <- suppressWarnings(as.numeric(max_grn_targets))
  if (
    length(max_grn_targets) != 1L ||
      is.na(max_grn_targets) ||
      is.infinite(max_grn_targets)
  ) {
    return(genes)
  }
  max_grn_targets <- max(1L, as.integer(max_grn_targets))
  if (length(genes) <= max_grn_targets) {
    return(genes)
  }
  if (identical(target_scope, "all")) {
    return(genes[seq_len(min(max_grn_targets, length(genes)))])
  }
  score_by_gene <- tapply(
    abs(region_gene[["score"]]),
    region_gene[["gene"]],
    max,
    na.rm = TRUE
  )
  score_by_gene <- score_by_gene[intersect(names(score_by_gene), genes)]
  score_by_gene[!is.finite(score_by_gene)] <- 0
  names(sort(score_by_gene, decreasing = TRUE))[seq_len(min(
    max_grn_targets,
    length(score_by_gene)
  ))]
}

scenicplus_tfr_motifs <- function(
  srt,
  atac_assay,
  peak_names,
  max_tf_region = 500
) {
  check_r("Signac", verbose = FALSE)

  motif_mat <- tryCatch(
    get_namespace_fun("Signac", "GetMotifData")(
      object = srt[[atac_assay]],
      slot = "data"
    ),
    error = function(...) NULL
  )
  if (is.null(motif_mat) || nrow(motif_mat) == 0L || ncol(motif_mat) == 0L) {
    log_message(
      "{.fn RunSCENICPlus} with {.arg backend = 'cpp'} requires existing motif annotations in the chromatin assay; de novo motif scanning is not performed.",
      message_type = "error"
    )
  }

  peak_rows <- intersect(rownames(motif_mat), peak_names)
  peak_cols <- intersect(colnames(motif_mat), peak_names)
  if (length(peak_rows) > 0L) {
    motif_mat <- motif_mat[peak_rows, , drop = FALSE]
    regions <- rownames(motif_mat)
    motifs <- colnames(motif_mat)
    motif_by_region <- Matrix::t(motif_mat)
  } else if (length(peak_cols) > 0L) {
    motif_mat <- motif_mat[, peak_cols, drop = FALSE]
    regions <- colnames(motif_mat)
    motifs <- rownames(motif_mat)
    motif_by_region <- motif_mat
  } else {
    log_message(
      "No motif peaks overlap the ATAC assay peaks",
      message_type = "error"
    )
  }

  motif_names <- tryCatch(
    get_namespace_fun("Signac", "GetMotifData")(
      object = srt[[atac_assay]],
      slot = "motif.names"
    ),
    error = function(...) NULL
  )
  if (is.null(motif_names) || length(motif_names) == 0L) {
    tf_names <- as.character(motifs)
  } else {
    motif_names <- unlist(motif_names, use.names = TRUE)
    tf_names <- motif_names[as.character(motifs)]
    tf_names[is.na(tf_names) | !nzchar(tf_names)] <- as.character(motifs)[
      is.na(tf_names) | !nzchar(tf_names)
    ]
    tf_names <- as.character(tf_names)
  }
  rownames(motif_by_region) <- tf_names
  colnames(motif_by_region) <- regions

  motif_by_region <- Matrix::Matrix(motif_by_region, sparse = TRUE)
  nz <- as.data.frame(Matrix::summary(motif_by_region))
  if (nrow(nz) == 0L) {
    log_message(
      "No TF-region motif links are available",
      message_type = "error"
    )
  }
  colnames(nz)[1:3] <- c("tf_idx", "region_idx", "score")
  nz <- nz[is.finite(nz[["score"]]) & nz[["score"]] > 0, , drop = FALSE]
  if (nrow(nz) == 0L) {
    log_message(
      "No positive TF-region motif links are available",
      message_type = "error"
    )
  }
  nz <- nz[
    order(nz[["tf_idx"]], -nz[["score"]], nz[["region_idx"]]),
    ,
    drop = FALSE
  ]
  nz <- do.call(
    rbind,
    lapply(split(nz, nz[["tf_idx"]]), utils::head, max_tf_region)
  )
  links <- data.frame(
    TF = tf_names[nz[["tf_idx"]]],
    region = colnames(motif_by_region)[nz[["region_idx"]]],
    score = nz[["score"]],
    stringsAsFactors = FALSE
  )
  if (is.null(links) || nrow(links) == 0L) {
    log_message(
      "No TF-region motif links are available",
      message_type = "error"
    )
  }
  rownames(links) <- NULL
  links
}

scenicplus_peak_ranges <- function(peak_names) {
  check_r("Signac", verbose = FALSE)

  peaks <- tryCatch(
    get_namespace_fun("Signac", "StringToGRanges")(
      peak_names,
      sep = c("-", "-")
    ),
    error = function(err) {
      log_message(
        "Cannot parse ATAC peak names as genomic ranges: {conditionMessage(err)}",
        message_type = "error"
      )
    }
  )
  names(peaks) <- peak_names
  peaks
}

scenicplus_gene_ranges <- function(srt, atac_assay, genes_use) {
  check_r("Signac", verbose = FALSE)

  check_r(c("GenomicRanges", "IRanges"), verbose = FALSE)
  annotation <- get_namespace_fun("Signac", "Annotation")(srt[[atac_assay]])
  if (is.null(annotation) || length(annotation) == 0L) {
    log_message(
      "{.fn RunSCENICPlus} requires gene annotations on the chromatin assay",
      message_type = "error"
    )
  }
  gene_col <- intersect(
    c("gene_name", "gene", "symbol", "external_gene_name"),
    colnames(S4Vectors::mcols(annotation))
  )
  if (length(gene_col) == 0L) {
    log_message(
      "Chromatin assay annotation must contain a gene name column",
      message_type = "error"
    )
  }
  gene_names <- as.character(S4Vectors::mcols(annotation)[[gene_col[[1L]]]])
  keep <- gene_names %in% genes_use
  annotation <- annotation[keep]
  gene_names <- gene_names[keep]
  if (length(annotation) == 0L) {
    log_message(
      "No RNA genes overlap chromatin assay annotations",
      message_type = "error"
    )
  }
  starts <- ifelse(
    as.character(GenomicRanges::strand(annotation)) == "-",
    GenomicRanges::end(annotation),
    GenomicRanges::start(annotation)
  )
  genes <- GenomicRanges::GRanges(
    seqnames = GenomicRanges::seqnames(annotation),
    ranges = get_namespace_fun("IRanges", "IRanges")(start = starts, width = 1),
    strand = GenomicRanges::strand(annotation)
  )
  names(genes) <- gene_names
  genes <- genes[!duplicated(names(genes))]
  genes
}

scenicplus_peak_gene_hits <- function(peaks, genes, window = 250000) {
  genes_window <- GenomicRanges::resize(genes, width = 1)
  genes_window <- suppressWarnings(GenomicRanges::flank(
    genes_window,
    width = window,
    both = TRUE
  ))
  hits <- GenomicRanges::findOverlaps(peaks, genes_window, ignore.strand = TRUE)
  data.frame(
    region = names(peaks)[S4Vectors::queryHits(hits)],
    gene = names(genes)[S4Vectors::subjectHits(hits)],
    stringsAsFactors = FALSE
  )
}

scenicplus_triplets <- function(tf_gene, region_gene, tf_region) {
  out <- scenicplus_triplets_cpp(
    tf_gene_tf = as.character(tf_gene[["TF"]]),
    tf_gene_target = as.character(tf_gene[["target"]]),
    tf_gene_importance = as.numeric(tf_gene[["importance"]]),
    region_gene_region = as.character(region_gene[["region"]]),
    region_gene_gene = as.character(region_gene[["gene"]]),
    region_gene_score = as.numeric(region_gene[["score"]]),
    tf_region_tf = as.character(tf_region[["TF"]]),
    tf_region_region = as.character(tf_region[["region"]]),
    tf_region_score = as.numeric(tf_region[["score"]])
  )
  if (is.null(out) || nrow(out) == 0L) {
    log_message(
      "No SCENICPlus-style TF-region-gene triplets could be assembled",
      message_type = "error"
    )
  }
  rownames(out) <- NULL
  out
}

scenicplus_eregulon_build <- function(
  triplets,
  tf_gene = NULL,
  region_gene = NULL,
  rna_counts = NULL,
  min_size = 5,
  rho_threshold = 0.05,
  quantiles = c(0.85, 0.90, 0.95),
  top_n_region_gene = c(5L, 10L, 15L),
  min_target_genes = 10L,
  method = c("gsea", "leading_edge"),
  n_perm = 1000L,
  seed = 666L,
  cores = 1L
) {
  method <- match.arg(method)
  triplets <- scenicplus_add_eregulon_signs(
    triplets = triplets,
    tf_gene = tf_gene,
    region_gene = region_gene,
    rna_counts = rna_counts
  )
  filtered_triplets <- scenicplus_le_triplets(
    triplets = triplets,
    tf_gene = tf_gene,
    region_gene = region_gene,
    rho_threshold = rho_threshold,
    quantiles = quantiles,
    top_n_region_gene = top_n_region_gene,
    min_target_genes = min_target_genes,
    method = method,
    n_perm = n_perm,
    seed = seed,
    cores = cores
  )
  statistics <- attr(filtered_triplets, "gsea_statistics")
  used_fallback <- isTRUE(attr(filtered_triplets, "used_fallback")) ||
    (nrow(filtered_triplets) == 0L && identical(method, "leading_edge"))
  if (nrow(filtered_triplets) == 0L && used_fallback) {
    filtered_triplets <- triplets
  }
  split_key <- paste(
    filtered_triplets[["TF"]],
    filtered_triplets[["tf_sign"]],
    filtered_triplets[["r2g_sign"]],
    sep = "\r"
  )
  genes_by_key <- lapply(split(filtered_triplets, split_key), function(df) {
    unique(df[["gene"]])
  })
  genes_by_key <- genes_by_key[lengths(genes_by_key) >= min_size]
  if (length(genes_by_key) == 0L) {
    return(list(
      triplets = filtered_triplets[
        FALSE,
        c("TF", "region", "gene", "score"),
        drop = FALSE
      ],
      regulon_list = genes_by_key,
      statistics = statistics,
      used_fallback = used_fallback
    ))
  }
  retained_keys <- names(genes_by_key)
  names(genes_by_key) <- vapply(
    names(genes_by_key),
    function(key) {
      parts <- strsplit(key, "\r", fixed = TRUE)[[1L]]
      genes <- genes_by_key[[key]]
      sprintf(
        "%s_direct_%s/%s_(%dg)",
        parts[[1L]],
        parts[[2L]],
        parts[[3L]],
        length(genes)
      )
    },
    character(1)
  )
  keep_keys <- paste(
    filtered_triplets[["TF"]],
    filtered_triplets[["tf_sign"]],
    filtered_triplets[["r2g_sign"]],
    sep = "\r"
  ) %in%
    retained_keys
  filtered_triplets <- unique(filtered_triplets[
    keep_keys,
    c("TF", "region", "gene", "score"),
    drop = FALSE
  ])
  rownames(filtered_triplets) <- NULL
  list(
    triplets = filtered_triplets,
    regulon_list = genes_by_key,
    statistics = statistics,
    used_fallback = used_fallback
  )
}

scenicplus_le_triplets <- function(
  triplets,
  tf_gene,
  region_gene,
  rho_threshold = 0.05,
  quantiles = c(0.85, 0.90, 0.95),
  top_n_region_gene = c(5L, 10L, 15L),
  min_target_genes = 10L,
  method = c("gsea", "leading_edge"),
  n_perm = 1000L,
  seed = 666L,
  cores = 1L
) {
  method <- match.arg(method)
  unfiltered <- function() {
    attr(triplets, "used_fallback") <- TRUE
    triplets
  }
  if (
    is.null(tf_gene) ||
      is.null(region_gene) ||
      !"rho" %in% colnames(tf_gene) ||
      !"rho" %in% colnames(region_gene)
  ) {
    if (identical(method, "gsea")) {
      stop(
        "Native GSEA requires TF-gene and region-gene correlations",
        call. = FALSE
      )
    }
    return(unfiltered())
  }
  region_gene <- region_gene[is.finite(region_gene[["rho"]]), , drop = FALSE]
  if (nrow(region_gene) == 0L) {
    return(
      if (identical(method, "gsea")) {
        triplets[FALSE, , drop = FALSE]
      } else {
        unfiltered()
      }
    )
  }
  if (!"importance" %in% colnames(region_gene)) {
    region_gene[["importance"]] <- abs(as.numeric(region_gene[["score"]]))
  }
  tf_gene <- tf_gene[
    is.finite(tf_gene[["rho"]]) & is.finite(tf_gene[["importance"]]),
    ,
    drop = FALSE
  ]
  region_levels <- unique(region_gene[["region"]])
  tf_regions <- split(
    match(triplets[["region"]], region_levels, nomatch = 0L),
    triplets[["TF"]]
  )
  tf_pos <- split(
    tf_gene[tf_gene[["rho"]] > rho_threshold, , drop = FALSE],
    tf_gene[tf_gene[["rho"]] > rho_threshold, "TF"]
  )
  tf_neg <- split(
    tf_gene[tf_gene[["rho"]] < -rho_threshold, , drop = FALSE],
    tf_gene[tf_gene[["rho"]] < -rho_threshold, "TF"]
  )
  tf_pos <- tf_pos[vapply(tf_pos, nrow, integer(1)) >= min_target_genes]
  tf_neg <- tf_neg[vapply(tf_neg, nrow, integer(1)) >= min_target_genes]
  if (length(tf_pos) == 0L && length(tf_neg) == 0L) {
    return(
      if (identical(method, "gsea")) {
        triplets[FALSE, , drop = FALSE]
      } else {
        unfiltered()
      }
    )
  }
  prepare_ranking <- function(df) {
    ranking <- stats::setNames(df[["importance"]], df[["target"]])
    if (identical(method, "gsea")) {
      ranking <- ranking[scenicplus_order_cpp(
        unname(ranking),
        decreasing = TRUE
      )]
    }
    ranking
  }
  tf_pos <- lapply(tf_pos, prepare_ranking)
  tf_neg <- lapply(tf_neg, prepare_ranking)

  modules <- scenicplus_region_gene_modules(
    region_gene = region_gene,
    rho_threshold = rho_threshold,
    quantiles = quantiles,
    top_n_region_gene = top_n_region_gene
  )
  if (length(modules) == 0L) {
    return(
      if (identical(method, "gsea")) {
        triplets[FALSE, , drop = FALSE]
      } else {
        unfiltered()
      }
    )
  }

  for (i in seq_along(modules)) {
    region <- match(modules[[i]]$data[["region"]], region_levels)
    modules[[i]]$region_rows <- split(
      seq_along(region),
      factor(region, levels = seq_along(region_levels))
    )
  }

  out <- vector("list", 0L)
  jobs <- vector("list", 0L)
  for (tf in intersect(names(tf_regions), unique(tf_gene[["TF"]]))) {
    regions <- unique(tf_regions[[tf]])
    for (module in modules) {
      rows <- unlist(module[["region_rows"]][regions], use.names = FALSE)
      if (length(rows) == 0L) {
        next
      }
      rows <- sort.int(rows, method = "radix")
      gene_set <- unique(module[["data"]][["gene"]][rows])
      if (!identical(method, "gsea")) {
        emodule <- module[["data"]][rows, , drop = FALSE]
      }
      for (sign in c("+", "-")) {
        ranking <- if (sign == "+") tf_pos[[tf]] else tf_neg[[tf]]
        if (is.null(ranking)) {
          next
        }
        if (identical(method, "gsea")) {
          jobs[[length(jobs) + 1L]] <- list(
            tf = tf,
            sign = sign,
            module = module,
            rows = rows,
            ranking = ranking,
            hits = which(names(ranking) %in% gene_set)
          )
        } else {
          leading_edge <- scenicplus_gsea_leading_edge(ranking, gene_set)
          if (length(leading_edge) >= min_target_genes) {
            out[[length(out) + 1L]] <- scenicplus_fmt_le_tri(
              tf,
              sign,
              module[["sign"]],
              emodule,
              leading_edge
            )
          }
        }
      }
    }
  }
  if (identical(method, "gsea") && length(jobs) > 0L) {
    statistics <- scenicplus_gsea_cpp(
      rankings = lapply(jobs, function(job) unname(job$ranking)),
      hits = lapply(jobs, function(job) as.integer(job$hits)),
      n_perm = as.integer(n_perm),
      random_seed = as.integer(seed),
      cores = normalize_thread_count(cores)
    )
    valid <- is.finite(statistics$NES) & is.finite(statistics$pval)
    adjusted <- rep(NA_real_, length(jobs))
    adjusted[valid] <- stats::p.adjust(statistics$pval[valid], method = "BH")
    module_statistics <- data.frame(
      TF = vapply(jobs, function(job) job$tf, character(1)),
      tf_sign = vapply(jobs, function(job) job$sign, character(1)),
      r2g_sign = vapply(jobs, function(job) job$module$sign, character(1)),
      ES = statistics$ES,
      NES = statistics$NES,
      pval = statistics$pval,
      padj = adjusted,
      leading_edge_genes = lengths(statistics$leading_edge)
    )
    passing <- which(valid & adjusted < 1 & statistics$NES > 0)
    for (index in passing) {
      job <- jobs[[index]]
      leading_edge <- unique(names(job$ranking)[statistics$leading_edge[[
        index
      ]]])
      if (length(leading_edge) >= min_target_genes) {
        emodule <- job$module$data[job$rows, , drop = FALSE]
        out[[length(out) + 1L]] <- scenicplus_fmt_le_tri(
          job$tf,
          job$sign,
          job$module$sign,
          emodule,
          leading_edge
        )
      }
    }
  }
  if (length(out) == 0L) {
    out <- triplets[FALSE, , drop = FALSE]
    if (exists("module_statistics", inherits = FALSE)) {
      attr(out, "gsea_statistics") <- module_statistics
    }
    return(out)
  }
  out <- unique(do.call(rbind, out))
  out <- out[
    order(
      out[["TF"]],
      out[["tf_sign"]],
      out[["r2g_sign"]],
      out[["gene"]],
      out[["region"]]
    ),
    ,
    drop = FALSE
  ]
  rownames(out) <- NULL
  if (exists("module_statistics", inherits = FALSE)) {
    attr(out, "gsea_statistics") <- module_statistics
  }
  out
}

scenicplus_region_gene_modules <- function(
  region_gene,
  rho_threshold = 0.05,
  quantiles = c(0.85, 0.90, 0.95),
  top_n_region_gene = c(5L, 10L, 15L)
) {
  modules <- vector("list", 0L)
  for (r2g_sign in c("-", "+")) {
    adj <- if (identical(r2g_sign, "+")) {
      region_gene[region_gene[["rho"]] > rho_threshold, , drop = FALSE]
    } else {
      region_gene[region_gene[["rho"]] < -rho_threshold, , drop = FALSE]
    }
    if (!nrow(adj)) {
      next
    }
    top <- as.integer(top_n_region_gene)
    keep <- Rcpp::Module("scop_native", PACKAGE = "scop")$grouped_links(
      as.numeric(adj[["importance"]]),
      match(adj[["gene"]], unique(adj[["gene"]])),
      as.numeric(quantiles),
      top[!is.na(top) & top > 0L]
    )
    for (rows in keep) {
      if (length(rows)) {
        modules[[length(modules) + 1L]] <- list(
          sign = r2g_sign,
          data = adj[rows, , drop = FALSE]
        )
      }
    }
  }
  modules
}

scenicplus_gsea_leading_edge <- function(ranking, gene_set) {
  ranking <- ranking[is.finite(ranking)]
  ranking <- sort(ranking, decreasing = TRUE)
  if (length(ranking) < 2L) {
    return(character())
  }
  hits <- names(ranking) %in% unique(gene_set)
  n_hits <- sum(hits)
  if (n_hits == 0L || n_hits == length(ranking)) {
    return(character())
  }
  hit_weights <- abs(as.numeric(ranking))
  hit_weights[!hits] <- 0
  total_hit_weight <- sum(hit_weights[hits])
  if (!is.finite(total_hit_weight) || total_hit_weight <= 0) {
    hit_weights[hits] <- 1 / n_hits
  } else {
    hit_weights[hits] <- hit_weights[hits] / total_hit_weight
  }
  miss_weights <- ifelse(hits, 0, 1 / (length(ranking) - n_hits))
  running_score <- cumsum(hit_weights - miss_weights)
  max_score <- max(running_score)
  min_score <- min(running_score)
  if (!is.finite(max_score) || max_score <= 0 || max_score < abs(min_score)) {
    return(character())
  }
  max_idx <- which.max(running_score)
  unique(names(ranking)[hits & seq_along(hits) <= max_idx])
}

scenicplus_fmt_le_tri <- function(
  tf,
  tf_sign,
  r2g_sign,
  emodule,
  leading_edge
) {
  out <- emodule[
    emodule[["gene"]] %in% leading_edge,
    c("region", "gene", "score"),
    drop = FALSE
  ]
  if (nrow(out) == 0L) {
    return(out)
  }
  data.frame(
    TF = tf,
    region = out[["region"]],
    gene = out[["gene"]],
    score = abs(as.numeric(out[["score"]])),
    tf_sign = tf_sign,
    r2g_sign = r2g_sign,
    stringsAsFactors = FALSE
  )
}

scenicplus_add_eregulon_signs <- function(
  triplets,
  tf_gene = NULL,
  region_gene = NULL,
  rna_counts = NULL
) {
  triplets[["tf_sign"]] <- "+"
  triplets[["r2g_sign"]] <- "+"
  if (
    !is.null(region_gene) &&
      all(c("region", "gene", "rho") %in% colnames(region_gene))
  ) {
    r2g_rho <- stats::setNames(
      as.numeric(region_gene[["rho"]]),
      paste(region_gene[["region"]], region_gene[["gene"]], sep = "\r")
    )
    rho <- r2g_rho[paste(triplets[["region"]], triplets[["gene"]], sep = "\r")]
    triplets[["r2g_sign"]] <- ifelse(is.finite(rho) & rho < 0, "-", "+")
  } else if (
    !is.null(region_gene) &&
      all(c("region", "gene", "score") %in% colnames(region_gene))
  ) {
    score <- stats::setNames(
      as.numeric(region_gene[["score"]]),
      paste(region_gene[["region"]], region_gene[["gene"]], sep = "\r")
    )
    r2g_score <- score[paste(
      triplets[["region"]],
      triplets[["gene"]],
      sep = "\r"
    )]
    triplets[["r2g_sign"]] <- ifelse(
      is.finite(r2g_score) & r2g_score < 0,
      "-",
      "+"
    )
  }
  tf_rho <- NULL
  if (
    !is.null(tf_gene) && all(c("TF", "target", "rho") %in% colnames(tf_gene))
  ) {
    tf_rho <- stats::setNames(
      as.numeric(tf_gene[["rho"]]),
      paste(tf_gene[["TF"]], tf_gene[["target"]], sep = "\r")
    )
  } else if (!is.null(rna_counts)) {
    tf_rho <- scenicplus_tf_gene_rho(
      pairs = unique(triplets[c("TF", "gene")]),
      rna_counts = rna_counts
    )
  }
  if (!is.null(tf_rho)) {
    rho <- tf_rho[paste(triplets[["TF"]], triplets[["gene"]], sep = "\r")]
    triplets[["tf_sign"]] <- ifelse(is.finite(rho) & rho < 0, "-", "+")
  }
  triplets
}

scenicplus_tf_gene_rho <- function(pairs, rna_counts) {
  pairs <- pairs[
    pairs[["TF"]] %in%
      rownames(rna_counts) &
      pairs[["gene"]] %in% rownames(rna_counts),
    ,
    drop = FALSE
  ]
  if (nrow(pairs) == 0L) {
    return(NULL)
  }
  out <- scenicplus_edge_blocks(
    rna_counts,
    rna_counts,
    pairs[["TF"]],
    pairs[["gene"]],
    "log_spearman"
  )
  stats::setNames(out, paste(pairs[["TF"]], pairs[["gene"]], sep = "\r"))
}

grn_run_scenicplus <- function(input, config) {
  if (identical(config$backend, "cpp")) {
    return(grn_scenicplus_cpp(input, config))
  }
  required <- grn_scenicplus_check_resources(config$resources)
  resume_dir <- config$method_args$resume_dir
  if (!is.null(resume_dir)) {
    if (
      !is.character(resume_dir) ||
        length(resume_dir) != 1L ||
        is.na(resume_dir) ||
        !dir.exists(resume_dir)
    ) {
      stop("SCENIC+ resume_dir must be an existing directory.", call. = FALSE)
    }
    resume_dir <- normalizePath(resume_dir, winslash = "/", mustWork = TRUE)
  }
  script <- system.file(
    "grn",
    "scenicplus.py",
    package = "scop",
    mustWork = TRUE
  )
  dir.create(config$work_dir, recursive = TRUE, showWarnings = FALSE)
  directory <- normalizePath(config$work_dir, winslash = "/", mustWork = TRUE)
  expression_path <- file.path(directory, "scenicplus-expression.mtx")
  feature_path <- file.path(directory, "scenicplus-features.tsv")
  if (any(grepl("[\r\n]", rownames(input$expression)))) {
    stop(
      "SCENIC+ feature identifiers cannot contain line breaks.",
      call. = FALSE
    )
  }
  disk_write_mtx(input$expression, expression_path)
  writeLines(rownames(input$expression), feature_path, useBytes = TRUE)
  request_path <- file.path(directory, "scenicplus-request.json")
  output <- resume_dir %||% file.path(directory, "official")
  resources <- config$resources[intersect(
    c(required, "workflow"),
    names(config$resources)
  )]
  resources <- lapply(resources, normalizePath, winslash = "/", mustWork = TRUE)
  method_args <- config$method_args
  if (!length(method_args)) {
    method_args <- stats::setNames(list(), character())
  }
  jsonlite::write_json(
    list(
      resources = resources,
      cells = I(unname(input$cells)),
      group = input$group,
      cores = config$cores,
      seed = config$seed,
      method_args = method_args,
      expression = expression_path,
      features = feature_path,
      output_dir = output
    ),
    request_path,
    auto_unbox = TRUE,
    pretty = TRUE,
    null = "null",
    digits = NA
  )
  launcher <- "import runpy,sys; sys.path.pop(0) if sys.path[:1] == [''] else None; sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')"
  python <- config$runtime$python %||%
    conda_python(
      envname = config$envname %||% env_module_environment("scenicplus"),
      conda = config$conda %||% "auto"
    )
  process <- runner_run_process(
    python,
    c("-c", launcher, script, request_path),
    work_dir = config$work_dir,
    timeout = config$runtime$timeout %||% Inf,
    env = c(
      PYTHONHASHSEED = as.character(config$seed),
      OMP_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1"
    )
  )
  grn_scenicplus_group(output, input, process)
}

grn_scenicplus_check_resources <- function(resources) {
  required <- c(
    "cistopic",
    "gex",
    "region_sets",
    "ranking_db",
    "scores_db",
    "motif_annotation",
    "genome_annotation",
    "chromsizes"
  )
  absent <- required[
    !vapply(
      required,
      function(name) {
        path <- resources[[name]]
        is.character(path) &&
          length(path) == 1L &&
          !is.na(path) &&
          file.exists(path)
      },
      logical(1)
    )
  ]
  if (length(absent)) {
    stop(
      "Missing SCENIC+ resources: ",
      paste(absent, collapse = ", "),
      call. = FALSE
    )
  }
  files <- setdiff(required, "region_sets")
  info <- file.info(unlist(resources[files], use.names = FALSE))
  invalid <- files[is.na(info$size) | info$isdir | info$size < 1]
  if (length(invalid)) {
    stop(
      "SCENIC+ resources must be nonempty files: ",
      paste(invalid, collapse = ", "),
      call. = FALSE
    )
  }
  if (!dir.exists(resources$region_sets)) {
    stop("SCENIC+ region_sets must be a directory.", call. = FALSE)
  }
  beds <- Sys.glob(file.path(resources$region_sets, "*", "*.bed"))
  if (sum(!dir.exists(beds)) < 2L) {
    stop(
      "Official SCENIC+ DEM requires at least two region sets to define foreground and background.",
      call. = FALSE
    )
  }
  if (!is.null(resources$workflow)) {
    workflow <- resources$workflow
    files <- if (
      is.character(workflow) && length(workflow) == 1L && !is.na(workflow)
    ) {
      file.info(file.path(workflow, c("Snakefile", "config.yaml")))
    }
    if (is.null(files) || anyNA(files$isdir) || any(files$isdir)) {
      stop(
        "SCENIC+ workflow must contain the official Snakefile and config.yaml.",
        call. = FALSE
      )
    }
  }
  invisible(required)
}

grn_scenicplus_group <- function(directory, input, process = list()) {
  manifest <- file.path(directory, "execution.json")
  if (!file.exists(manifest)) {
    stop(
      "Official SCENIC+ did not produce its execution receipt.",
      call. = FALSE
    )
  }
  receipt <- jsonlite::read_json(manifest, simplifyVector = TRUE)
  if (
    !identical(receipt$status, "completed") ||
      !setequal(receipt$cells, input$cells)
  ) {
    stop(
      "Official SCENIC+ execution is incomplete or has different cells.",
      call. = FALSE
    )
  }
  filenames <- c(
    tf_gene = "tf_gene.tsv",
    tf_region = "tf_region.tsv",
    region_gene = "region_gene.tsv",
    direct = "direct.tsv",
    extended = "extended.tsv",
    chains = "chains.tsv"
  )
  native <- lapply(filenames, function(filename) {
    path <- file.path(directory, filename)
    if (!file.exists(path)) {
      stop("Missing official SCENIC+ result: ", filename, call. = FALSE)
    }
    header <- names(utils::read.delim(path, nrows = 0L, check.names = FALSE))
    identifiers <- intersect(
      header,
      c(
        "TF",
        "target",
        "region",
        "Region",
        "Gene",
        "eRegulon_name",
        "Gene_signature_name",
        "Region_signature_name",
        "annotation_type"
      )
    )
    classes <- rep(NA_character_, length(header))
    classes[header %in% identifiers] <- "character"
    utils::read.delim(
      path,
      check.names = FALSE,
      colClasses = classes,
      na.strings = NULL
    )
  })
  native$gene_sets <- jsonlite::read_json(
    file.path(directory, "gene_sets.json"),
    simplifyVector = TRUE
  )
  native$auc <- lapply(receipt$auc_files, function(filename) {
    path <- file.path(directory, filename)
    header <- names(utils::read.delim(path, nrows = 0L, check.names = FALSE))
    classes <- c("character", rep(NA_character_, length(header) - 1L))
    table <- utils::read.delim(
      path,
      colClasses = classes,
      check.names = FALSE,
      na.strings = NULL
    )
    rownames(table) <- table[[1L]]
    table <- table[-1L]
    if (!setequal(rownames(table), input$cells)) {
      stop(
        "Official SCENIC+ AUC cells differ from the requested cells.",
        call. = FALSE
      )
    }
    table[input$cells, , drop = FALSE]
  })
  names(native$auc) <- tools::file_path_sans_ext(receipt$auc_files)
  native$parameters <- receipt$parameters
  native$execution <- receipt
  grn_scenicplus_layers(
    native,
    input,
    receipt$parameters$params_inference$region_to_gene_correlation_method,
    implementation = "SCENIC+::official_snakemake",
    package_versions = unlist(receipt$package_versions, use.names = TRUE),
    execution = c(
      list(
        status = "completed",
        artifacts = list(
          object = file.path(directory, "scplusmdata.h5mu"),
          manifest = manifest,
          stdout = file.path(directory, "snakemake.stdout.log"),
          stderr = file.path(directory, "snakemake.stderr.log")
        )
      ),
      process[setdiff(names(process), "status")]
    )
  )
}

grn_scenicplus_cpp <- function(input, config) {
  if (length(config$resources)) {
    stop("Pass C++ SCENIC+ priors and search space in method_args.")
  }
  object <- input$object
  if (!identical(input$cells, colnames(object))) {
    object <- object[, input$cells]
  }
  assay_name <- utils::tail(make.unique(c(names(object), "scenicplus")), 1L)
  fit <- do.call(
    RunSCENICPlus,
    c(
      list(
        object = object,
        rna_assay = config$assay,
        atac_assay = config$atac_assay,
        rna_layer = config$layer,
        atac_layer = config$atac_layer,
        backend = "cpp",
        regulators = if (input$regulators_supplied) input$regulators,
        cores = config$cores,
        seed = config$seed,
        assay_name = assay_name,
        tool_name = assay_name,
        verbose = config$verbose
      ),
      config$method_args
    )
  )
  native <- fit@tools[[assay_name]]
  if (!identical(rownames(native$auc), input$cells)) {
    stop("SCENIC+ requires matching RNA and ATAC cells within each group.")
  }
  native$chains <- data.frame(
    TF = native$triplets$TF,
    Region = native$triplets$region,
    Gene = native$triplets$gene,
    score = native$triplets$score
  )
  native$gene_sets <- native$regulon_list
  native$tf_region$Region <- native$tf_region$region
  native$tf_region$membership <- native$tf_region$score
  native$region_gene$target <- native$region_gene$gene
  correlation <- if ("region_gene" %in% native$parameters$prior_layers) {
    NULL
  } else if (native$parameters$region_gene_method == "gbm") {
    "SR"
  } else {
    "PR"
  }
  grn_scenicplus_layers(
    native,
    input,
    correlation,
    implementation = "SCENIC+::cpp",
    package_versions = c(scop = as.character(utils::packageVersion("scop"))),
    execution = list(status = "completed", artifacts = list())
  )
}

grn_scenicplus_layers <- function(
  native,
  input,
  correlation,
  implementation,
  package_versions,
  execution
) {
  cpp <- identical(implementation, "SCENIC+::cpp")
  regulators <- input$regulators %||% unique(native$tf_gene$TF)
  targets <- input$targets %||% unique(native$tf_gene$target)
  selected_rows <- list(
    tf_gene = which(
      native$tf_gene$TF %in% regulators & native$tf_gene$target %in% targets
    ),
    tf_region = which(native$tf_region$TF %in% regulators),
    region_gene = which(native$region_gene$target %in% targets)
  )
  chain_rows <- which(
    native$chains$TF %in% regulators & native$chains$Gene %in% targets
  )
  native$gene_sets_view <- if (
    "Gene_signature_name" %in% names(native$chains)
  ) {
    lapply(
      split(
        native$chains$Gene[chain_rows],
        native$chains$Gene_signature_name[chain_rows]
      ),
      unique
    )
  } else {
    lapply(native$gene_sets, intersect, targets)
  }
  native$candidate_scope <- list(
    selection = if (cpp && input$regulators_supplied) {
      "regulators_prefit_targets_postfit"
    } else {
      "postfit_view"
    },
    requested_regulators = regulators,
    requested_targets = targets,
    fitted_regulators = unique(native$tf_gene$TF),
    fitted_targets = unique(native$tf_gene$target)
  )
  sign_basis <- c(
    tf_gene = "pearson_correlation",
    tf_region = "unknown",
    region_gene = switch(
      correlation %||% "",
      SR = "spearman_correlation",
      PR = "pearson_correlation",
      "correlation"
    )
  )
  columns <- list(
    tf_gene = c(
      "TF",
      "target",
      "importance",
      "TF",
      "gene",
      "rho",
      "feature_importance"
    ),
    tf_region = c(
      "TF",
      "Region",
      "membership",
      "TF",
      "region",
      "",
      "membership"
    ),
    region_gene = c(
      "region",
      "target",
      "importance",
      "region",
      "gene",
      "rho",
      "feature_importance"
    )
  )
  if (cpp && !"importance" %in% names(native$region_gene)) {
    columns$region_gene[c(3L, 7L)] <- c("score", "link_score")
  }
  specs <- lapply(names(columns), function(layer) {
    fields <- columns[[layer]]
    if (!all(fields[1:3] %in% names(native[[layer]]))) {
      stop("Invalid SCENIC+ ", layer, " schema.", call. = FALSE)
    }
    membership <- identical(layer, "tf_region")
    list(
      status = "computed",
      table_path = layer,
      rows = selected_rows[[layer]],
      source = fields[[1L]],
      target = fields[[2L]],
      score = fields[[3L]],
      source_type = fields[[4L]],
      target_type = fields[[5L]],
      score_type = fields[[7L]],
      directed = TRUE,
      sign_column = if (
        !membership && fields[[6L]] %in% names(native[[layer]])
      ) {
        fields[[6L]]
      },
      sign_basis = sign_basis[[layer]],
      rank_by = "score"
    )
  })
  names(specs) <- names(columns)
  list(
    cells = input$cells,
    native = native,
    layer_specs = specs,
    chains = list(
      status = "computed",
      table_path = "chains",
      rows = chain_rows,
      source = "TF",
      region = "Region",
      target = "Gene",
      score = if (cpp) "score" else "triplet_rank",
      rank_by = if (cpp) "score" else "ascending_score"
    ),
    gene_sets = list(status = "computed", table_path = "gene_sets_view"),
    parameters = native$parameters,
    implementation = implementation,
    package_versions = package_versions,
    execution = execution
  )
}
