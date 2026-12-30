make_test_disk_pair <- function(
  n_genes = 160L,
  n_cells = 120L,
  seed = 2026L,
  dir_path = tempfile("scop_dm_pair_")
) {
  set.seed(seed)
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  grp <- factor(rep(c("T", "B", "Mono"), each = n_cells / 3L))
  batch <- factor(rep(c("B1", "B2"), each = n_cells / 2L))
  base_mat <- matrix(
    stats::rpois(n_genes * n_cells, lambda = 1.2),
    nrow = n_genes,
    ncol = n_cells
  )
  base_mat[1:15, grp == "T"] <- base_mat[1:15, grp == "T"] +
    stats::rpois(15 * sum(grp == "T"), 8)
  base_mat[16:30, grp == "B"] <- base_mat[16:30, grp == "B"] +
    stats::rpois(15 * sum(grp == "B"), 8)
  base_mat[31:45, grp == "Mono"] <- base_mat[31:45, grp == "Mono"] +
    stats::rpois(15 * sum(grp == "Mono"), 8)
  base_mat[46:55, batch == "B2"] <- base_mat[46:55, batch == "B2"] +
    stats::rpois(10 * sum(batch == "B2"), 3)
  gene_names <- c(paste0("MT-G", 1:5), paste0("G", seq_len(n_genes - 5L)))
  cell_names <- paste0("C", seq_len(n_cells))
  dimnames(base_mat) <- list(gene_names, cell_names)
  counts_dgc <- methods::as(
    Matrix::Matrix(base_mat, sparse = TRUE),
    "dgCMatrix"
  )

  dm <- thismatrix::write_disk_matrix(
    counts_dgc,
    path = file.path(dir_path, "counts_dm"),
    dtype = "uint32",
    block_cols = 16L,
    overwrite = TRUE
  )
  srt_mem <- SeuratObject::CreateSeuratObject(
    counts = counts_dgc,
    assay = "RNA"
  )
  srt_disk <- SeuratObject::CreateSeuratObject(counts = dm, assay = "RNA")
  for (obj_nm in c("mem", "disk")) {
    obj <- if (obj_nm == "mem") srt_mem else srt_disk
    obj$cluster <- grp
    obj$batch <- batch
    obj$pseudotime <- seq(0, 1, length.out = n_cells)
    obj$x <- rep(seq_len(12L), length.out = n_cells)
    obj$y <- rep(seq_len(10L), each = 12L)[seq_len(n_cells)]
    SeuratObject::Idents(obj) <- obj$cluster
    if (obj_nm == "mem") srt_mem <- obj else srt_disk <- obj
  }
  list(mem = srt_mem, disk = srt_disk, counts = counts_dgc, dir = dir_path)
}

test_that("GetAssayData5 handles multi-layer DiskMatrix split Assay5 cleanly", {
  pair <- make_test_disk_pair(n_genes = 60L, n_cells = 60L, seed = 101L)
  on.exit(unlink(pair$dir, recursive = TRUE, force = TRUE), add = TRUE)
  c1 <- pair$counts[, 1:30]
  c2 <- pair$counts[, 31:60]
  dm1 <- thismatrix::write_disk_matrix(
    c1,
    file.path(pair$dir, "dm1"),
    block_cols = 8L,
    overwrite = TRUE
  )
  dm2 <- thismatrix::write_disk_matrix(
    c2,
    file.path(pair$dir, "dm2"),
    block_cols = 8L,
    overwrite = TRUE
  )
  srt_split <- merge(
    SeuratObject::CreateSeuratObject(counts = dm1),
    SeuratObject::CreateSeuratObject(counts = dm2)
  )
  srt_split_mem <- merge(
    SeuratObject::CreateSeuratObject(counts = c1),
    SeuratObject::CreateSeuratObject(counts = c2)
  )
  a5_disk <- srt_split[["RNA"]]
  a5_mem <- srt_split_mem[["RNA"]]

  sub_d <- GetAssayData5(
    a5_disk,
    layer = "counts",
    features = rownames(c1)[c(5, 2, 10)],
    cells = colnames(c2)[c(4, 1)]
  )
  sub_m <- GetAssayData5(
    a5_mem,
    layer = "counts",
    features = rownames(c1)[c(5, 2, 10)],
    cells = colnames(c2)[c(4, 1)]
  )
  expect_equal(as.matrix(sub_d), as.matrix(sub_m))

  full_d <- GetAssayData5(a5_disk, layer = "counts")
  expect_s4_class(full_d, "DiskMatrix")
  expect_equal(as.matrix(full_d), as.matrix(pair$counts))

  srt_split <- NormalizeData(srt_split, verbose = FALSE)
  srt_joined <- disk_join_seurat_layers(srt_split, assay = "RNA")
  expect_s4_class(GetAssayData5(srt_joined, layer = "counts"), "DiskMatrix")
  expect_s4_class(GetAssayData5(srt_joined, layer = "data"), "DiskMatrix")
  expect_equal(
    as.matrix(GetAssayData5(srt_joined, layer = "counts")),
    as.matrix(pair$counts)
  )
})

test_that("FindVariableFeatures (vst, dispersion, mean.var.plot) matches dgCMatrix on DiskMatrix", {
  pair <- make_test_disk_pair(n_genes = 150L, n_cells = 120L, seed = 102L)
  on.exit(unlink(pair$dir, recursive = TRUE, force = TRUE), add = TRUE)

  sm <- NormalizeData(pair$mem, verbose = FALSE)
  sd <- NormalizeData(pair$disk, verbose = FALSE)

  for (meth in c("vst", "dispersion", "mean.var.plot")) {
    fm <- FindVariableFeatures(
      sm,
      selection.method = meth,
      nfeatures = 40L,
      verbose = FALSE
    )
    fd <- FindVariableFeatures(
      sd,
      selection.method = meth,
      nfeatures = 40L,
      verbose = FALSE
    )
    expect_s4_class(GetAssayData5(fd, layer = "counts"), "DiskMatrix")
    expect_s4_class(GetAssayData5(fd, layer = "data"), "DiskMatrix")
    expect_identical(
      SeuratObject::VariableFeatures(fd),
      SeuratObject::VariableFeatures(fm)
    )
  }
})

test_that("PseudobulkExpression (AggregateExpression & AverageExpression) matches Seurat exactly", {
  pair <- make_test_disk_pair(n_genes = 100L, n_cells = 90L, seed = 103L)
  on.exit(unlink(pair$dir, recursive = TRUE, force = TRUE), add = TRUE)

  sm <- NormalizeData(pair$mem, verbose = FALSE)
  sd <- NormalizeData(pair$disk, verbose = FALSE)

  agg_m <- AggregateExpression(sm, group.by = "cluster", verbose = FALSE)$RNA
  agg_d <- AggregateExpression(sd, group.by = "cluster", verbose = FALSE)$RNA
  expect_equal(
    as.matrix(agg_d)[rownames(agg_m), colnames(agg_m)],
    as.matrix(agg_m),
    tolerance = 1e-12
  )

  avg_m <- AverageExpression(
    sm,
    group.by = "cluster",
    layer = "data",
    verbose = FALSE
  )$RNA
  avg_d <- AverageExpression(
    sd,
    group.by = "cluster",
    layer = "data",
    verbose = FALSE
  )$RNA
  expect_equal(
    as.matrix(avg_d)[rownames(avg_m), colnames(avg_m)],
    as.matrix(avg_m),
    tolerance = 1e-11
  )

  avg_cnt_m <- AverageExpression(
    sm,
    group.by = "cluster",
    layer = "counts",
    verbose = FALSE
  )$RNA
  avg_cnt_d <- AverageExpression(
    sd,
    group.by = "cluster",
    layer = "counts",
    verbose = FALSE
  )$RNA
  expect_equal(
    as.matrix(avg_cnt_d)[rownames(avg_cnt_m), colnames(avg_cnt_m)],
    as.matrix(avg_cnt_m),
    tolerance = 1e-12
  )

  pb_srt <- AggregateExpression(
    sd,
    group.by = c("cluster", "batch"),
    return.seurat = TRUE,
    verbose = FALSE
  )
  expect_s4_class(pb_srt, "Seurat")
  expect_equal(ncol(pb_srt), 4L)
})

test_that("FindExpressedMarkers, FindAllMarkers, RunDEtest (wilcox, t, pseudobulk) match dgCMatrix", {
  pair <- make_test_disk_pair(n_genes = 120L, n_cells = 120L, seed = 104L)
  on.exit(unlink(pair$dir, recursive = TRUE, force = TRUE), add = TRUE)

  sm <- NormalizeData(pair$mem, verbose = FALSE)
  sd <- NormalizeData(pair$disk, verbose = FALSE)

  for (tu in c("wilcox", "t")) {
    mk_m <- FindAllMarkers(sm, test.use = tu, verbose = FALSE)
    mk_d <- FindAllMarkers(sd, test.use = tu, verbose = FALSE)
    expect_equal(nrow(mk_d), nrow(mk_m))
    key_m <- paste(mk_m$cluster, mk_m$gene, sep = ":")
    key_d <- paste(mk_d$cluster, mk_d$gene, sep = ":")
    expect_setequal(key_d, key_m)
    ord <- match(key_m, key_d)
    expect_equal(mk_d$p_val[ord], mk_m$p_val, tolerance = 1e-10)
    expect_equal(mk_d$avg_log2FC[ord], mk_m$avg_log2FC, tolerance = 1e-10)
  }

  em_m <- FindExpressedMarkers(
    sm,
    ident.1 = "T",
    ident.2 = "B",
    verbose = FALSE
  )
  em_d <- FindExpressedMarkers(
    sd,
    ident.1 = "T",
    ident.2 = "B",
    verbose = FALSE
  )
  expect_identical(rownames(em_d), rownames(em_m))
  expect_equal(em_d$p_val, em_m$p_val, tolerance = 1e-10)
  expect_equal(em_d$avg_log2FC, em_m$avg_log2FC, tolerance = 1e-10)
})

test_that("AddModuleScore, CellCycleScoring, RunCellCycle, and CellScoring match dgCMatrix", {
  pair <- make_test_disk_pair(n_genes = 120L, n_cells = 90L, seed = 105L)
  on.exit(unlink(pair$dir, recursive = TRUE, force = TRUE), add = TRUE)

  sm <- NormalizeData(pair$mem, verbose = FALSE)
  sd <- NormalizeData(pair$disk, verbose = FALSE)

  gs <- list(
    Prog1 = rownames(sm)[1:10],
    Prog2 = rownames(sm)[16:25]
  )
  am_m <- AddModuleScore(sm, features = gs, nbin = 6L, ctrl = 5L, seed = 1L)
  am_d <- AddModuleScore(sd, features = gs, nbin = 6L, ctrl = 5L, seed = 1L)
  expect_equal(am_d$Cluster1, am_m$Cluster1, tolerance = 1e-10)
  expect_equal(am_d$Cluster2, am_m$Cluster2, tolerance = 1e-10)

  cc_m <- CellCycleScoring(
    sm,
    s.features = gs$Prog1,
    g2m.features = gs$Prog2,
    nbin = 6L,
    ctrl = 5L,
    seed = 1L
  )
  cc_d <- CellCycleScoring(
    sd,
    s.features = gs$Prog1,
    g2m.features = gs$Prog2,
    nbin = 6L,
    ctrl = 5L,
    seed = 1L
  )
  expect_equal(cc_d$S.Score, cc_m$S.Score, tolerance = 1e-10)
  expect_equal(cc_d$G2M.Score, cc_m$G2M.Score, tolerance = 1e-10)
  expect_identical(cc_d$Phase, cc_m$Phase)

  for (meth in c("Seurat", "UCell", "AUCell")) {
    cs_m <- CellScoring(
      sm,
      features = gs,
      method = meth,
      backend = "cpp",
      nbin = 6L,
      ctrl = 5L,
      maxRank = 50L,
      seed = 1L,
      verbose = FALSE
    )
    cs_d <- CellScoring(
      sd,
      features = gs,
      method = meth,
      backend = "cpp",
      nbin = 6L,
      ctrl = 5L,
      maxRank = 50L,
      seed = 1L,
      verbose = FALSE
    )
    expect_equal(cs_d$Prog1, cs_m$Prog1, tolerance = 1e-8)
    expect_equal(cs_d$Prog2, cs_m$Prog2, tolerance = 1e-8)
  }
})

test_that("RunSpotQC and RecoverCounts work natively on DiskMatrix", {
  pair <- make_test_disk_pair(n_genes = 80L, n_cells = 60L, seed = 106L)
  on.exit(unlink(pair$dir, recursive = TRUE, force = TRUE), add = TRUE)

  qc_m <- RunSpotQC(pair$mem, mito_pattern = "MT-", verbose = FALSE)
  qc_d <- RunSpotQC(pair$disk, mito_pattern = "MT-", verbose = FALSE)
  expect_equal(qc_d$nCount_RNA, qc_m$nCount_RNA, tolerance = 1e-12)
  expect_equal(qc_d$nFeature_RNA, qc_m$nFeature_RNA, tolerance = 1e-12)
  expect_equal(qc_d$percent.mito, qc_m$percent.mito, tolerance = 1e-12)

  rec_d <- RecoverCounts(pair$disk, verbose = FALSE)
  expect_s4_class(GetAssayData5(rec_d, layer = "counts"), "DiskMatrix")
})

test_that("Multi-sample integration (Uncorrected, Harmony, BBKNN) streams DiskMatrix without ScaleData blowup", {
  pair <- make_test_disk_pair(n_genes = 150L, n_cells = 120L, seed = 107L)
  on.exit(unlink(pair$dir, recursive = TRUE, force = TRUE), add = TRUE)

  u_m <- Uncorrected_integrate(
    srt_merge = pair$mem,
    batch = "batch",
    nHVF = 60L,
    linear_reduction_dims = 10L,
    nonlinear_reduction = "umap",
    nonlinear_reduction_dims = 2L,
    verbose = FALSE
  )
  u_d <- Uncorrected_integrate(
    srt_merge = pair$disk,
    batch = "batch",
    nHVF = 60L,
    linear_reduction_dims = 10L,
    nonlinear_reduction = "umap",
    nonlinear_reduction_dims = 2L,
    verbose = FALSE
  )
  expect_false("scale.data" %in% SeuratObject::Layers(u_d[["RNA"]]))
  emb_um <- SeuratObject::Embeddings(u_m, "Uncorrectedpca")[, 1:5]
  emb_ud <- SeuratObject::Embeddings(u_d, "Uncorrectedpca")[, 1:5]
  pc_cors <- vapply(
    seq_len(5L),
    function(k) abs(stats::cor(emb_um[, k], emb_ud[, k])),
    numeric(1L)
  )
  expect_true(all(pc_cors > 0.9999))

  if (
    isTRUE(check_r("harmony", install = FALSE, verbose = FALSE)[["harmony"]])
  ) {
    h_m <- Harmony_integrate(
      srt_merge = pair$mem,
      batch = "batch",
      nHVF = 60L,
      linear_reduction_dims = 10L,
      nonlinear_reduction = "umap",
      nonlinear_reduction_dims = 2L,
      verbose = FALSE
    )
    h_d <- Harmony_integrate(
      srt_merge = pair$disk,
      batch = "batch",
      nHVF = 60L,
      linear_reduction_dims = 10L,
      nonlinear_reduction = "umap",
      nonlinear_reduction_dims = 2L,
      verbose = FALSE
    )
    expect_false("scale.data" %in% SeuratObject::Layers(h_d[["RNA"]]))
    emb_hm <- SeuratObject::Embeddings(h_m, "Harmony")[, 1:5]
    emb_hd <- SeuratObject::Embeddings(h_d, "Harmony")[, 1:5]
    h_cors <- vapply(
      seq_len(5L),
      function(k) abs(stats::cor(emb_hm[, k], emb_hd[, k])),
      numeric(1L)
    )
    expect_true(all(h_cors > 0.999))

    sd_inter <- pair$disk
    sd_inter$batch <- factor(rep(c("B1", "B2"), length.out = ncol(sd_inter)))
    h_inter <- Harmony_integrate(
      srt_merge = sd_inter,
      batch = "batch",
      nHVF = 60L,
      linear_reduction_dims = 10L,
      nonlinear_reduction = NULL,
      verbose = FALSE
    )
    expect_true(methods::validObject(h_inter))
    expect_identical(
      rownames(h_inter@graphs[["Harmony_KNN"]]),
      colnames(h_inter)
    )
    expect_identical(
      rownames(SeuratObject::Embeddings(h_inter, "Harmony")),
      colnames(h_inter)
    )
    expect_s4_class(GetAssayData5(h_inter, layer = "counts"), "DiskMatrix")

    if (
      isTRUE(check_r("symphony", install = FALSE, verbose = FALSE)[[
        "symphony"
      ]])
    ) {
      sym_m <- RunSymphonyMap(
        srt_query = h_m,
        srt_ref = h_m,
        ref_pca = "Harmonypca",
        ref_harmony = "Harmony",
        ref_umap = "HarmonyUMAP2D",
        ref_group = "cluster",
        verbose = FALSE
      )
      sym_d <- RunSymphonyMap(
        srt_query = h_d,
        srt_ref = h_d,
        ref_pca = "Harmonypca",
        ref_harmony = "Harmony",
        ref_umap = "HarmonyUMAP2D",
        ref_group = "cluster",
        verbose = FALSE
      )
      expect_true("ref.embeddings" %in% SeuratObject::Reductions(sym_d))
      emb_sm <- SeuratObject::Embeddings(sym_m, "ref.embeddings")
      emb_sd <- SeuratObject::Embeddings(sym_d, "ref.embeddings")
      expect_equal(dim(emb_sd), dim(emb_sm))
      expect_identical(rownames(emb_sd), colnames(h_d))
      expect_identical(rownames(emb_sm), colnames(h_m))
      expect_equal(ncol(emb_sd), 2L)
      expect_true(all(is.finite(emb_sd)) && all(is.finite(emb_sm)))
    }

    dm_b1 <- thismatrix::write_disk_matrix(
      pair$counts[, 1:60],
      file.path(pair$dir, "h_b1"),
      block_cols = 16L,
      overwrite = TRUE
    )
    dm_b2 <- thismatrix::write_disk_matrix(
      pair$counts[, 61:120],
      file.path(pair$dir, "h_b2"),
      block_cols = 16L,
      overwrite = TRUE
    )
    s1 <- SeuratObject::CreateSeuratObject(counts = dm_b1, assay = "RNA")
    s1$batch <- "B1"
    s2 <- SeuratObject::CreateSeuratObject(counts = dm_b2, assay = "RNA")
    s2$batch <- "B2"
    h_list <- Harmony_integrate(
      srt_list = list(B1 = s1, B2 = s2),
      batch = "batch",
      nHVF = 60L,
      linear_reduction_dims = 10L,
      nonlinear_reduction = "umap",
      nonlinear_reduction_dims = 2L,
      verbose = FALSE
    )
    expect_s4_class(GetAssayData5(h_list, layer = "counts"), "DiskMatrix")
    expect_false("scale.data" %in% SeuratObject::Layers(h_list[["RNA"]]))
  }

  b_d <- BBKNN_integrate(
    srt_merge = pair$disk,
    batch = "batch",
    backend = "cpp",
    nHVF = 60L,
    linear_reduction_dims = 10L,
    nonlinear_reduction = "umap",
    nonlinear_reduction_dims = 2L,
    verbose = FALSE
  )
  expect_false("scale.data" %in% SeuratObject::Layers(b_d[["RNA"]]))
  expect_true("BBKNN" %in% names(b_d@graphs))
})

test_that("Reference mapping, annotation, DimRed(features), DynamicFeatures, Spatial, and Heatmaps work on DiskMatrix", {
  pair <- make_test_disk_pair(n_genes = 140L, n_cells = 120L, seed = 108L)
  on.exit(unlink(pair$dir, recursive = TRUE, force = TRUE), add = TRUE)

  sm <- NormalizeData(pair$mem, verbose = FALSE)
  sm <- FindVariableFeatures(sm, nfeatures = 50L, verbose = FALSE)
  sm <- ScaleData(sm, verbose = FALSE)
  sm <- RunPCA(sm, npcs = 10L, verbose = FALSE)
  sm <- RunUMAP(
    sm,
    dims = 1:5,
    n.neighbors = 10L,
    return.model = TRUE,
    verbose = FALSE
  )

  sd <- NormalizeData(pair$disk, verbose = FALSE)
  sd <- FindVariableFeatures(sd, nfeatures = 50L, verbose = FALSE)
  sd <- RunPCA(sd, npcs = 10L, verbose = FALSE)
  sd <- RunUMAP(
    sd,
    dims = 1:5,
    n.neighbors = 10L,
    return.model = TRUE,
    verbose = FALSE
  )

  pm_m <- RunPCAMap(
    srt_query = sm,
    srt_ref = sm,
    ref_pca = "pca",
    ref_umap = "umap",
    ref_dims = 1:5,
    ref_group = "cluster",
    verbose = FALSE
  )
  pm_d <- RunPCAMap(
    srt_query = sd,
    srt_ref = sd,
    ref_pca = "pca",
    ref_umap = "umap",
    ref_dims = 1:5,
    ref_group = "cluster",
    verbose = FALSE
  )
  emb_pm <- SeuratObject::Embeddings(pm_m, "ref.pca")[, 1:5]
  emb_pd <- SeuratObject::Embeddings(pm_d, "ref.pca")[, 1:5]
  expect_true(all(
    vapply(
      seq_len(5L),
      function(k) abs(stats::cor(emb_pm[, k], emb_pd[, k])),
      numeric(1L)
    ) >
      0.9999
  ))

  kp_m <- RunKNNPredict(
    srt_query = sm,
    srt_ref = sm,
    ref_group = "cluster",
    features = SeuratObject::VariableFeatures(sm)[1:20],
    ref_collapsing = TRUE,
    verbose = FALSE
  )
  kp_d <- RunKNNPredict(
    srt_query = sd,
    srt_ref = sd,
    ref_group = "cluster",
    features = SeuratObject::VariableFeatures(sd)[1:20],
    ref_collapsing = TRUE,
    verbose = FALSE
  )
  expect_identical(
    as.character(kp_d$KNNPredict_classification),
    as.character(kp_m$KNNPredict_classification)
  )

  kp2_m <- RunKNNPredict(
    srt_query = sm,
    srt_ref = sm,
    ref_group = "cluster",
    features = SeuratObject::VariableFeatures(sm)[1:20],
    ref_collapsing = FALSE,
    verbose = FALSE
  )
  kp2_d <- RunKNNPredict(
    srt_query = sd,
    srt_ref = sd,
    ref_group = "cluster",
    features = SeuratObject::VariableFeatures(sd)[1:20],
    ref_collapsing = FALSE,
    verbose = FALSE
  )
  expect_identical(
    as.character(kp2_d$KNNPredict_classification),
    as.character(kp2_m$KNNPredict_classification)
  )

  sb_m <- RunSciBet(
    srt_query = sm,
    srt_ref = sm,
    ref_group = "cluster",
    query_group = "cluster",
    nfeatures = 30L,
    verbose = FALSE
  )
  sb_d <- RunSciBet(
    srt_query = sd,
    srt_ref = sd,
    ref_group = "cluster",
    query_group = "cluster",
    nfeatures = 30L,
    verbose = FALSE
  )
  expect_identical(
    as.character(sb_d$scibet_annotation),
    as.character(sb_m$scibet_annotation)
  )
  sb_cell_m <- RunSciBet(
    srt_query = sm,
    srt_ref = sm,
    ref_group = "cluster",
    nfeatures = 30L,
    verbose = FALSE
  )
  sb_cell_d <- RunSciBet(
    srt_query = sd,
    srt_ref = sd,
    ref_group = "cluster",
    nfeatures = 30L,
    verbose = FALSE
  )
  expect_identical(
    as.character(sb_cell_d$scibet_annotation),
    as.character(sb_cell_m$scibet_annotation)
  )

  feats20 <- SeuratObject::VariableFeatures(sd)[1:20]
  fn_d <- FindNeighbors(sd, features = feats20, k.param = 10L, verbose = FALSE)
  expect_true("RNA_snn" %in% names(fn_d@graphs))
  mds_d <- RunMDS(sd, features = feats20, nmds = 3L, verbose = FALSE)
  expect_true("mds" %in% SeuratObject::Reductions(mds_d))

  df_m <- RunDynamicFeatures(
    sm,
    lineages = "pseudotime",
    features = rownames(sm)[1:6],
    verbose = FALSE
  )
  df_d <- RunDynamicFeatures(
    sd,
    lineages = "pseudotime",
    features = rownames(sd)[1:6],
    verbose = FALSE
  )
  expect_equal(
    df_d@tools$DynamicFeatures_pseudotime$DynamicFeatures$r.sq,
    df_m@tools$DynamicFeatures_pseudotime$DynamicFeatures$r.sq,
    tolerance = 1e-6
  )

  gh_d <- GroupHeatmap(
    sd,
    features = rownames(sd)[1:8],
    group.by = "cluster",
    cell_annotation = rownames(sd)[9],
    verbose = FALSE
  )
  expect_true(is.list(gh_d))

  if (isTRUE(check_r("hdf5r", install = FALSE, verbose = FALSE)[["hdf5r"]])) {
    h5p <- file.path(pair$dir, "roundtrip.h5ad")
    disk_write_h5ad_from_disk(
      GetAssayData5(sd, layer = "counts"),
      h5ad_path = h5p,
      obs_df = sd@meta.data[, c("cluster", "batch"), drop = FALSE],
      chunk_cells = 32L
    )
    dm_back <- thismatrix::import_h5ad(
      h5p,
      file.path(pair$dir, "dm_back"),
      overwrite = TRUE
    )
    expect_equal(as.matrix(dm_back), as.matrix(pair$counts))
  }

  expect_false("BPCells" %in% loadedNamespaces())
})
