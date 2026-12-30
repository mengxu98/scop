test_that("full low-memory DiskMatrix scop workflow matches in-memory dgCMatrix end-to-end", {
  set.seed(2026)
  nr <- 160L
  nc <- 240L
  groups <- factor(
    rep(c("T", "B", "Mono", "NK"), each = 60L),
    levels = c("T", "B", "Mono", "NK")
  )
  samples <- factor(rep(paste0("S", seq_len(6L)), length.out = nc))

  mat <- matrix(stats::rpois(nr * nc, lambda = 0.6), nrow = nr, ncol = nc)
  mat[1:12, groups == "T"] <- mat[1:12, groups == "T"] +
    stats::rpois(12L * 60L, 4.5)
  mat[13:24, groups == "B"] <- mat[13:24, groups == "B"] +
    stats::rpois(12L * 60L, 4.5)
  mat[25:36, groups == "Mono"] <- mat[25:36, groups == "Mono"] +
    stats::rpois(12L * 60L, 4.5)
  mat[37:48, groups == "NK"] <- mat[37:48, groups == "NK"] +
    stats::rpois(12L * 60L, 4.5)
  counts <- methods::as(Matrix::Matrix(mat, sparse = TRUE), "dgCMatrix")
  rownames(counts) <- c(
    paste0("MT-G", seq_len(4L)),
    paste0("Gene", seq.int(5L, nr))
  )
  colnames(counts) <- paste0("Cell", seq_len(nc))

  tmp_root <- tempfile("scop_disk_e2e_")
  dir.create(tmp_root, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  mtx_file <- file.path(tmp_root, "counts.mtx")
  Matrix::writeMM(counts, mtx_file)
  dm_dir1 <- file.path(tmp_root, "dm_store1")
  dm_dir2 <- file.path(tmp_root, "dm_store2")
  dm <- import_mtx(
    mtx_file,
    out_dir = dm_dir1,
    features = rownames(counts),
    barcodes = colnames(counts),
    block_cols = 32L,
    overwrite = TRUE
  )
  srt_disk <- SeuratObject::CreateSeuratObject(counts = dm, assay = "RNA")
  srt_disk$CellType <- groups
  srt_disk$Sample <- samples
  srt_disk$Condition <- factor(ifelse(
    as.integer(samples) <= 3L,
    "Ctrl",
    "Stim"
  ))
  SeuratObject::Idents(srt_disk) <- srt_disk$CellType

  srt_mem <- SeuratObject::CreateSeuratObject(counts = counts, assay = "RNA")
  srt_mem$CellType <- groups
  srt_mem$Sample <- samples
  srt_mem$Condition <- srt_disk$Condition
  SeuratObject::Idents(srt_mem) <- srt_mem$CellType

  conv_dir <- file.path(tmp_root, "conv_a")
  conv_dir2 <- file.path(tmp_root, "conv_b")
  srt_conv <- as_disk_seurat(
    srt_mem,
    path = conv_dir,
    layers = "counts",
    block_cols = 32L,
    overwrite = TRUE
  )
  file.rename(conv_dir, conv_dir2)
  srt_conv <- relocate_disk_matrix(srt_conv, conv_dir2)
  expect_s4_class(GetAssayData5(srt_conv, layer = "counts"), "DiskMatrix")
  expect_equal(
    as.matrix(GetAssayData5(srt_conv, layer = "counts")),
    as.matrix(counts)
  )

  expect_identical(
    CheckDataType(srt_disk, layer = "counts", verbose = FALSE),
    "raw_counts"
  )
  qc_d <- RunCellQC(
    srt_disk,
    qc_metrics = c("umi", "gene", "mito"),
    species = "Homo_sapiens",
    species_gene_prefix = "",
    mito_pattern = "^MT-",
    return_filtered = FALSE,
    verbose = FALSE
  )
  qc_m <- RunCellQC(
    srt_mem,
    qc_metrics = c("umi", "gene", "mito"),
    species = "Homo_sapiens",
    species_gene_prefix = "",
    mito_pattern = "^MT-",
    return_filtered = FALSE,
    verbose = FALSE
  )
  expect_s4_class(GetAssayData5(qc_d, layer = "counts"), "DiskMatrix")
  expect_equal(
    qc_d$percent.mito.Homo_sapiens,
    qc_m$percent.mito.Homo_sapiens,
    tolerance = 1e-12
  )
  expect_identical(qc_d$CellQC, qc_m$CellQC)

  srt_disk <- NormalizeData(srt_disk, verbose = FALSE)
  srt_mem <- NormalizeData(srt_mem, verbose = FALSE)
  expect_s4_class(GetAssayData5(srt_disk, layer = "data"), "DiskMatrix")
  expect_identical(
    CheckDataType(srt_disk, layer = "data", verbose = FALSE),
    "log_normalized_counts"
  )

  srt_disk <- RunStandardWorkflow(
    srt_disk,
    nHVF = 80,
    linear_reduction_dims = 10,
    nonlinear_reduction = NULL,
    cluster_algorithm = "louvain",
    seed = 11,
    verbose = FALSE
  )
  expect_false(
    "scale.data" %in% SeuratObject::Layers(srt_disk[["RNA"]], search = NA)
  )
  expect_s4_class(GetAssayData5(srt_disk, layer = "data"), "DiskMatrix")
  expect_true("Standardpca" %in% SeuratObject::Reductions(srt_disk))

  srt_mem <- FindVariableFeatures(srt_mem, nfeatures = 80, verbose = FALSE)
  srt_mem <- ScaleData(
    srt_mem,
    features = SeuratObject::VariableFeatures(srt_mem),
    verbose = FALSE
  )
  srt_mem <- RunPCA(
    srt_mem,
    features = SeuratObject::VariableFeatures(srt_mem),
    npcs = 10,
    reduction.name = "Standardpca",
    reduction.key = "StandardPC_",
    seed.use = 11,
    verbose = FALSE
  )
  emb_d <- SeuratObject::Embeddings(srt_disk, "Standardpca")
  emb_m <- SeuratObject::Embeddings(srt_mem, "Standardpca")
  cors <- vapply(
    seq_len(5L),
    function(k) abs(stats::cor(emb_d[, k], emb_m[, k])),
    numeric(1L)
  )
  expect_true(all(cors > 0.9999))

  mk_w_disk <- FindAllMarkers(
    srt_disk,
    group.by = "CellType",
    test.use = "wilcox",
    only.pos = TRUE,
    min.pct = 0.05,
    logfc.threshold = 0.1,
    verbose = FALSE
  )
  mk_w_mem <- FindAllMarkers(
    srt_mem,
    group.by = "CellType",
    test.use = "wilcox",
    only.pos = TRUE,
    min.pct = 0.05,
    logfc.threshold = 0.1,
    verbose = FALSE
  )
  expect_s4_class(GetAssayData5(srt_disk, layer = "data"), "DiskMatrix")
  expect_identical(mk_w_disk$gene, mk_w_mem$gene)
  expect_identical(
    as.character(mk_w_disk$cluster),
    as.character(mk_w_mem$cluster)
  )
  expect_equal(mk_w_disk$avg_log2FC, mk_w_mem$avg_log2FC, tolerance = 1e-10)
  expect_equal(mk_w_disk$p_val, mk_w_mem$p_val, tolerance = 1e-10)

  mk_t_disk <- FindAllMarkers(
    srt_disk,
    group.by = "CellType",
    test.use = "t",
    only.pos = TRUE,
    min.pct = 0.05,
    logfc.threshold = 0.1,
    verbose = FALSE
  )
  mk_t_mem <- FindAllMarkers(
    srt_mem,
    group.by = "CellType",
    test.use = "t",
    only.pos = TRUE,
    min.pct = 0.05,
    logfc.threshold = 0.1,
    verbose = FALSE
  )
  expect_identical(mk_t_disk$gene, mk_t_mem$gene)
  expect_identical(
    as.character(mk_t_disk$cluster),
    as.character(mk_t_mem$cluster)
  )
  expect_equal(mk_t_disk$avg_log2FC, mk_t_mem$avg_log2FC, tolerance = 1e-10)
  expect_equal(mk_t_disk$p_val, mk_t_mem$p_val, tolerance = 1e-10)

  SeuratObject::Idents(srt_disk) <- srt_disk$CellType
  SeuratObject::Idents(srt_mem) <- srt_mem$CellType
  fm_disk <- FindMarkers(
    srt_disk,
    ident.1 = "T",
    ident.2 = "B",
    test.use = "wilcox",
    verbose = FALSE
  )
  fm_mem <- FindMarkers(
    srt_mem,
    ident.1 = "T",
    ident.2 = "B",
    test.use = "wilcox",
    verbose = FALSE
  )
  expect_identical(rownames(fm_disk), rownames(fm_mem))
  expect_equal(fm_disk$p_val, fm_mem$p_val, tolerance = 1e-6)
  expect_equal(fm_disk$avg_log2FC, fm_mem$avg_log2FC, tolerance = 1e-10)

  de_disk <- RunDEtest(
    srt_disk,
    group.by = "CellType",
    test.use = "wilcox",
    fc.threshold = 1.2,
    verbose = FALSE
  )
  de_mem <- RunDEtest(
    srt_mem,
    group.by = "CellType",
    test.use = "wilcox",
    fc.threshold = 1.2,
    verbose = FALSE
  )
  res_d <- de_disk@tools$DEtest_CellType$AllMarkers_wilcox
  res_m <- de_mem@tools$DEtest_CellType$AllMarkers_wilcox
  expect_identical(res_d$gene, res_m$gene)
  expect_equal(res_d$p_val, res_m$p_val, tolerance = 1e-6)
  expect_equal(res_d$avg_log2FC, res_m$avg_log2FC, tolerance = 1e-10)

  pb_disk <- aggregate_counts_by_group(
    GetAssayData5(srt_disk, layer = "counts"),
    srt_disk$Sample
  )
  pb_mem <- aggregate_counts_by_group(
    GetAssayData5(srt_mem, layer = "counts"),
    srt_mem$Sample
  )
  expect_equal(pb_disk, pb_mem, tolerance = 1e-12)

  gene_sets <- list(
    T_sig = rownames(counts)[1:12],
    B_sig = rownames(counts)[13:24]
  )
  for (meth in c("Seurat", "AUCell", "UCell")) {
    sc_d <- CellScoring(
      srt_disk,
      features = gene_sets,
      method = meth,
      backend = "cpp",
      seed = 11,
      verbose = FALSE
    )
    sc_m <- CellScoring(
      srt_mem,
      features = gene_sets,
      method = meth,
      backend = "cpp",
      seed = 11,
      verbose = FALSE
    )
    expect_equal(sc_d$T_sig, sc_m$T_sig, tolerance = 1e-10)
    expect_equal(sc_d$B_sig, sc_m$B_sig, tolerance = 1e-10)
  }

  gm_disk <- GetAssayData5(
    srt_disk,
    layer = "data",
    features = rownames(counts)[1:10]
  )
  gm_mem <- GetAssayData5(
    srt_mem,
    layer = "data",
    features = rownames(counts)[1:10]
  )
  grp_named <- stats::setNames(srt_disk$CellType, colnames(srt_disk))
  expect_equal(
    group_heatmap_aggregate_matrix(gm_disk, grp_named),
    group_heatmap_aggregate_matrix(gm_mem, grp_named),
    tolerance = 1e-12
  )
  expect_equal(
    group_heatmap_expression_fraction(gm_disk, grp_named, exp_cutoff = 0),
    group_heatmap_expression_fraction(gm_mem, grp_named, exp_cutoff = 0),
    tolerance = 1e-12
  )

  rot <- srt_mem[["Standardpca"]]@feature.loadings
  feats_c <- rownames(rot)
  ref_d <- GetAssayData5(srt_disk, layer = "data", features = feats_c)
  mu_ref <- Matrix::rowMeans(ref_d)
  sd_ref <- sqrt(row_vars(ref_d))
  proj_disk <- thismatrix::disk_pca_project(
    ref_d,
    mu = mu_ref,
    sd = sd_ref,
    loadings = rot,
    scale_max = Inf
  )
  proj_mem <- scale(
    Matrix::t(GetAssayData5(srt_mem, layer = "data", features = feats_c)),
    mu_ref,
    sd_ref
  ) %*%
    rot
  expect_equal(
    unname(proj_disk),
    unname(as.matrix(proj_mem)),
    tolerance = 1e-10
  )

  srt_disk[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb_d[, 1:2, drop = FALSE],
    key = "UMAP_",
    assay = "RNA"
  )
  p_feat <- FeatureDimPlot(
    srt_disk,
    features = rownames(counts)[1:2],
    reduction = "umap",
    verbose = FALSE
  )
  expect_true(inherits(p_feat, c("ggplot", "patchwork", "list")))
})
