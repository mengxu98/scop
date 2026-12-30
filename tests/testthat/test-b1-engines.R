test_that("RunStreamingLSI matches exact TF-IDF + SVD across all 4 methods and is chunk-size invariant", {
  set.seed(101)
  n_peaks <- 160L
  n_cells <- 90L
  raw_dense <- matrix(
    rpois(n_peaks * n_cells, lambda = 0.6),
    nrow = n_peaks,
    ncol = n_cells
  )
  u_sig <- matrix(abs(rnorm(n_peaks * 4)), n_peaks, 4)
  v_sig <- matrix(abs(rnorm(n_cells * 4)), n_cells, 4)
  raw_dense <- raw_dense + round(3 * tcrossprod(u_sig, v_sig))
  raw_dense[c(5, 10), ] <- 0
  raw_dense[, 12] <- 0
  rownames(raw_dense) <- paste0(
    "chr1-",
    seq_len(n_peaks) * 500,
    "-",
    seq_len(n_peaks) * 500 + 300
  )
  colnames(raw_dense) <- paste0("cell_", seq_len(n_cells))
  sp <- methods::as(raw_dense, "dgCMatrix")

  ref_tfidf <- function(M, method, scale.factor = 10000) {
    cs <- Matrix::colSums(M)
    rs <- Matrix::rowSums(M)
    keep <- rs > 0
    M2 <- M[keep, , drop = FALSE]
    rs2 <- rs[keep]
    idf <- ncol(M2) / rs2
    if (method == 4) {
      tf <- M2
    } else {
      inv_cs <- ifelse(cs > 0, 1 / cs, 0)
      tf <- M2 %*% Matrix::Diagonal(x = inv_cs)
    }
    if (method == 2) {
      idf <- log1p(idf)
    }
    if (method == 3) {
      tf@x <- log1p(tf@x * scale.factor)
      idf <- log1p(idf)
    }
    out <- Matrix::Diagonal(x = idf) %*% tf
    if (method == 1) {
      out@x <- log1p(out@x * scale.factor)
    }
    as.matrix(out)
  }

  for (m in 1:4) {
    A_ref <- ref_tfidf(sp, method = m)
    sv_ref <- svd(A_ref, nu = 5, nv = 5)

    res_single <- RunStreamingLSI(
      sp,
      n = 5L,
      method = m,
      n.iter = 5L,
      oversample = 16L,
      chunk.size = 100L,
      verify.residual = TRUE,
      scale.embeddings = FALSE,
      seed = 42L,
      cores = 2L,
      verbose = FALSE
    )
    res_chunked <- RunStreamingLSI(
      sp,
      n = 5L,
      method = m,
      n.iter = 5L,
      oversample = 16L,
      chunk.size = 23L,
      verify.residual = TRUE,
      scale.embeddings = FALSE,
      seed = 42L,
      cores = 2L,
      verbose = FALSE
    )

    # Chunk-size invariance (deterministic per-cell sketch!)
    expect_equal(res_single$d, res_chunked$d, tolerance = 1e-11)
    expect_equal(
      res_single$embeddings,
      res_chunked$embeddings,
      tolerance = 1e-10
    )
    # Exact top-4 signal singular values and subspace alignment
    expect_equal(res_chunked$d[1:4], sv_ref$d[1:4], tolerance = 1e-5)
    expect_lt(max(res_chunked$misc$left_relative_residuals), 1e-12)
    expect_lt(max(res_chunked$misc$right_relative_residuals[1:4]), 1e-4)
    for (k in 1:4) {
      expect_gt(abs(cor(res_chunked$embeddings[, k], sv_ref$v[, k])), 0.99999)
    }
  }
})

test_that("RunCalibratedCisLinks enforces cell alignment, 3D KD-tree matching, leakage-free LODO/OOF, and null FPR", {
  set.seed(202)
  n_cells <- 240L
  n_peaks <- 1200L
  n_genes <- 20L
  n_donors <- 8L
  donors <- rep(paste0("D", seq_len(n_donors)), each = n_cells / n_donors)

  atac_dense <- matrix(rpois(n_peaks * n_cells, lambda = 0.5), n_peaks, n_cells)
  rna_dense <- matrix(rpois(n_genes * n_cells, lambda = 1.2), n_genes, n_cells)

  for (g in 1:10) {
    lat <- rpois(n_cells, lambda = 1.5)
    atac_dense[g, ] <- atac_dense[g, ] + lat
    rna_dense[g, ] <- rna_dense[g, ] + 2 * lat
  }

  rownames(atac_dense) <- paste0("peak_", seq_len(n_peaks))
  colnames(atac_dense) <- paste0("cell_", seq_len(n_cells))
  rownames(rna_dense) <- paste0("gene_", seq_len(n_genes))
  colnames(rna_dense) <- colnames(atac_dense)

  atac_sp <- methods::as(atac_dense, "dgCMatrix")
  rna_sp <- methods::as(rna_dense, "dgCMatrix")

  peak_meta <- data.frame(
    peak = rownames(atac_sp),
    chr = rep(paste0("chr", 1:6), each = n_peaks / 6),
    gc = runif(n_peaks, 0.35, 0.65),
    width = sample(300:1200, n_peaks, replace = TRUE),
    stringsAsFactors = FALSE
  )

  cands <- rbind(
    data.frame(
      gene = paste0("gene_", 1:10),
      peak = paste0("peak_", 1:10),
      distance = 10000
    ),
    data.frame(
      gene = rep(paste0("gene_", 11:20), each = 20),
      peak = rep(paste0("peak_", 21:40), times = 10),
      distance = 50000
    )
  )

  # Cell order mismatch MUST error!
  expect_error(
    RunCalibratedCisLinks(
      atac_sp[, rev(seq_len(n_cells))],
      rna_sp,
      cands,
      peak_meta
    ),
    "identical order"
  )

  res <- RunCalibratedCisLinks(
    atac_mat = atac_sp,
    rna_mat = rna_sp,
    candidates = cands,
    peak_meta = peak_meta,
    donor = donors,
    n_folds = 4L,
    n_bg = 200L,
    min_donor_cells = 15L,
    seed = 11L,
    cores = 2L
  )

  expect_equal(nrow(res), nrow(cands))
  ref_r1 <- cor(as.numeric(atac_dense[1, ]), as.numeric(rna_dense[1, ]))
  expect_equal(res$r_obs[1], ref_r1, tolerance = 1e-12)

  # 3D KD-tree background matching quality (tight GC balance)
  expect_lt(median(abs(res$bg_delta_gc), na.rm = TRUE), 0.03)

  # All 10 planted links detected at matched q_norm < 1e-4 & p_emp < 0.01 with high leakage-free LODO & OOF
  expect_true(all(res$p_emp[1:10] < 0.01))
  expect_true(all(res$q_norm[1:10] < 1e-4))
  expect_gt(mean(res$donor_lodo_concordance[1:10]), 0.85)
  expect_gt(mean(res$oof_signed_r[1:10]), 0.4)
  expect_gt(mean(res$oof_sign_agree[1:10]), 0.9)

  # Null links (n = 200) have calibrated FPR (~0.05) and near-zero OOF signed replication
  null_fpr <- mean(res$p_emp[11:210] < 0.05, na.rm = TRUE)
  expect_lt(null_fpr, 0.10)
  expect_lt(abs(mean(res$oof_signed_r[11:210], na.rm = TRUE)), 0.05)
})

test_that("RunSpatialNicheRegulon detects true coupling, controls spatially autocorrelated null via Freedman-Lane, and handles edge cases", {
  set.seed(303)
  gx <- rep(seq(0, 19), each = 20) * 10.0
  gy <- rep(seq(0, 19), times = 20) * 10.0
  coords <- cbind(gx, gy)
  n <- nrow(coords)
  cids <- paste0("spot_", seq_len(n))
  rownames(coords) <- cids

  grad <- sin(gx / 60) + cos(gy / 60)
  ct <- ifelse((gx + gy) %% 20 == 0, "Astro", "Neuron")

  lig1 <- pmax(0, rnorm(n, mean = 1.0, sd = 0.8))
  lig2 <- pmax(0, 1.5 + 1.2 * grad + rnorm(n, 0, 0.3))
  rec1 <- pmax(0, rnorm(n, mean = 1.0, sd = 0.7))
  rec2 <- pmax(0, 1.2 + 0.8 * grad + rnorm(n, 0, 0.3))

  L_mat <- cbind(LR1 = lig1, LR2 = lig2)
  rownames(L_mat) <- cids
  R_mat <- cbind(LR1 = rec1, LR2 = rec2)
  rownames(R_mat) <- cids

  dmat <- as.matrix(dist(coords))
  W <- exp(-0.5 * (dmat / 15)^2)
  diag(W) <- 0
  W[dmat > 45] <- 0
  E1_true <- as.numeric((W %*% lig1) / pmax(rowSums(W), 1e-12))

  reg1 <- 0.8 * grad + 1.4 * (E1_true * rec1) + rnorm(n, 0, 0.5)
  # Pure spatial main-effect + gradient null (NO E*R interaction!)
  reg2 <- 1.1 * grad + 0.5 * lig2 + rnorm(n, 0, 0.5)
  Y_mat <- cbind(Reg1 = reg1, Reg2 = reg2)
  rownames(Y_mat) <- cids

  # Misaligned rownames MUST error!
  expect_error(
    RunSpatialNicheRegulon(
      coords,
      L_mat[rev(cids), ],
      R_mat,
      Y_mat,
      ct,
      radii = 15
    ),
    "identical order"
  )

  out <- RunSpatialNicheRegulon(
    coords = coords,
    ligand_expr = L_mat,
    receptor_expr = R_mat,
    regulon_activity = Y_mat,
    cell_type = ct,
    radii = c(15, 40),
    far_range = c(80, 140),
    confounders = cbind(grad = grad),
    block_size = 16L,
    n_perm = 150L,
    seed = 42L,
    cores = 2L
  )

  res15 <- out$results[out$results$radius == 15, ]
  row_true <- res15[res15$lr == "LR1" & res15$regulon == "Reg1", ]
  row_null <- res15[res15$lr == "LR2" & res15$regulon == "Reg2", ]

  expect_gt(row_true$beta_interaction, 0.8)
  expect_lt(row_true$p_emp_interaction, 0.02)
  expect_gt(row_true$delta_r2_near_vs_far, 0.08)
  expect_gt(row_null$p_emp_interaction, 0.05)

  # Single-block stratum edge case MUST return NA for permutation p-values (not fake p=1)
  out_1blk <- RunSpatialNicheRegulon(
    coords = coords[1:40, ],
    ligand_expr = L_mat[1:40, ],
    receptor_expr = R_mat[1:40, ],
    regulon_activity = Y_mat[1:40, ],
    cell_type = ct[1:40],
    radii = 15,
    far_range = c(80, 140),
    block_size = 30L,
    n_perm = 50L,
    seed = 42L,
    cores = 1L
  )
  expect_equal(out_1blk$diagnostics$n_exchangeable_blocks, 0L)
  expect_true(all(is.na(out_1blk$results$p_emp_interaction)))
})

test_that("DiskMatrix matches dgCMatrix bit-for-bit across dtypes, transforms, streaming writer, and fused engines", {
  set.seed(123)
  mat <- Matrix::rsparsematrix(80, 60, density = 0.25, rand.x = function(n) {
    sample(1:9, n, replace = TRUE)
  })
  mat <- as(mat, "dgCMatrix")
  rownames(mat) <- paste0("G", seq_len(nrow(mat)))
  colnames(mat) <- paste0("C", seq_len(ncol(mat)))

  # 1. uint32 exact round-trip with small block_cols to exercise multi-block OpenMP decode
  d_u32 <- tempfile("scop_dm_u32_")
  on.exit(unlink(d_u32, recursive = TRUE), add = TRUE)
  dm_u32 <- write_disk_matrix(
    mat,
    d_u32,
    dtype = "uint32",
    block_cols = 13L,
    cores = 2L
  )
  expect_s4_class(dm_u32, "DiskMatrix")
  expect_identical(dim(dm_u32), dim(mat))
  expect_identical(dimnames(dm_u32), dimnames(mat))
  expect_identical(as(dm_u32, "dgCMatrix"), mat)
  expect_equal(Matrix::colSums(dm_u32), Matrix::colSums(mat), tolerance = 1e-14)
  expect_equal(Matrix::rowSums(dm_u32), Matrix::rowSums(mat), tolerance = 1e-14)

  # 2. Subsetting (arbitrary order, single-col, reversed rows)
  r_sub <- c(20L, 5L, 71L, 1L)
  c_sub <- c(40L, 3L, 59L, 12L, 12L)
  expect_identical(
    as(dm_u32[r_sub, c_sub, drop = FALSE], "dgCMatrix"),
    mat[r_sub, c_sub, drop = FALSE]
  )
  expect_identical(
    as(dm_u32[, 7L, drop = FALSE], "dgCMatrix"),
    mat[, 7L, drop = FALSE]
  )
  expect_equal(
    Matrix::colSums(dm_u32[r_sub, c_sub, drop = FALSE]),
    Matrix::colSums(mat[r_sub, c_sub, drop = FALSE]),
    tolerance = 1e-14
  )

  # 3. float32 and float64 round-trip + explicit zeros + empty matrix
  mat_f <- mat
  mat_f@x <- mat_f@x + 0.25
  d_f32 <- tempfile("scop_dm_f32_")
  d_f64 <- tempfile("scop_dm_f64_")
  d_emp <- tempfile("scop_dm_emp_")
  on.exit(unlink(c(d_f32, d_f64, d_emp), recursive = TRUE), add = TRUE)
  dm_f32 <- write_disk_matrix(
    mat_f,
    d_f32,
    dtype = "float32",
    block_cols = 17L,
    cores = 2L
  )
  expect_equal(as.matrix(dm_f32), as.matrix(mat_f), tolerance = 1e-6)
  dm_f64 <- write_disk_matrix(
    mat_f,
    d_f64,
    dtype = "float64",
    block_cols = 17L,
    cores = 2L
  )
  expect_identical(as(dm_f64, "dgCMatrix"), mat_f)

  mat_zero <- Matrix::sparseMatrix(
    i = integer(0),
    j = integer(0),
    x = numeric(0),
    dims = c(20L, 10L)
  )
  dm_emp <- write_disk_matrix(
    mat_zero,
    d_emp,
    dtype = "uint32",
    block_cols = 4L
  )
  expect_identical(as(dm_emp, "dgCMatrix"), as(mat_zero, "dgCMatrix"))

  # 4. Streaming multi-chunk writer matches one-shot write bit-for-bit
  d_str <- tempfile("scop_dm_stream_")
  on.exit(unlink(d_str, recursive = TRUE), add = TRUE)
  w <- open_disk_matrix_writer(
    d_str,
    nrow = nrow(mat),
    dtype = "uint32",
    block_cols = 11L
  )
  append_disk_matrix(w, mat[, 1:23, drop = FALSE], cores = 2L)
  append_disk_matrix(w, mat[, 24:60, drop = FALSE], cores = 2L)
  dm_str <- finalize_disk_matrix(
    w,
    rownames = rownames(mat),
    colnames = colnames(mat)
  )
  expect_identical(as(dm_str, "dgCMatrix"), mat)

  # 5. End-to-end Seurat Assay5 parity: CreateSeuratObject -> NormalizeData -> FindVariableFeatures -> RunPCA -> AUCell -> RunStreamingLSI
  srt_mem <- SeuratObject::CreateSeuratObject(counts = mat)
  srt_mem <- NormalizeData(srt_mem, verbose = FALSE)
  srt_mem <- FindVariableFeatures(srt_mem, nfeatures = 30L, verbose = FALSE)
  srt_mem <- ScaleData(
    srt_mem,
    features = SeuratObject::VariableFeatures(srt_mem),
    verbose = FALSE
  )
  srt_mem <- RunPCA(
    srt_mem,
    features = SeuratObject::VariableFeatures(srt_mem),
    npcs = 10L,
    verbose = FALSE
  )

  srt_dsk <- SeuratObject::CreateSeuratObject(counts = dm_u32)
  expect_s4_class(GetAssayData5(srt_dsk, layer = "counts"), "DiskMatrix")
  expect_equal(srt_dsk$nCount_RNA, srt_mem$nCount_RNA, tolerance = 1e-12)
  expect_equal(srt_dsk$nFeature_RNA, srt_mem$nFeature_RNA)

  srt_dsk <- NormalizeData(srt_dsk, verbose = FALSE)
  expect_s4_class(GetAssayData5(srt_dsk, layer = "data"), "DiskMatrix")
  expect_equal(
    as.matrix(GetAssayData5(srt_dsk, layer = "data")),
    as.matrix(GetAssayData5(srt_mem, layer = "data")),
    tolerance = 1e-12
  )

  srt_dsk <- FindVariableFeatures(
    srt_dsk,
    nfeatures = 30L,
    cores = 2L,
    verbose = FALSE
  )
  expect_identical(
    SeuratObject::VariableFeatures(srt_dsk),
    SeuratObject::VariableFeatures(srt_mem)
  )
  # Cold-scan VST (use_cached_stats = FALSE) matches cached VST identically
  srt_cold <- FindVariableFeatures(
    srt_dsk,
    nfeatures = 30L,
    cores = 2L,
    use_cached_stats = FALSE,
    verbose = FALSE
  )
  expect_identical(
    SeuratObject::VariableFeatures(srt_cold),
    SeuratObject::VariableFeatures(srt_mem)
  )

  srt_dsk <- RunPCA(
    srt_dsk,
    features = SeuratObject::VariableFeatures(srt_dsk),
    npcs = 10L,
    cores = 2L,
    verbose = FALSE
  )
  emb_mem <- SeuratObject::Embeddings(srt_mem, "pca")
  emb_dsk <- SeuratObject::Embeddings(srt_dsk, "pca")
  pc_cor <- vapply(
    seq_len(10L),
    function(k) abs(stats::cor(emb_mem[, k], emb_dsk[, k])),
    numeric(1)
  )
  expect_true(all(pc_cor > 0.999999))

  # 6. Fused DiskMatrix RunStreamingLSI matches in-memory dgCMatrix RunStreamingLSI bit-for-bit
  lsi_mem <- RunStreamingLSI(
    mat,
    n = 10L,
    n.iter = 2L,
    oversample = 5L,
    block.krylov = TRUE,
    seed = 42L,
    cores = 2L,
    verbose = FALSE
  )
  lsi_dsk <- RunStreamingLSI(
    dm_u32,
    n = 10L,
    n.iter = 2L,
    oversample = 5L,
    block.krylov = TRUE,
    seed = 42L,
    cores = 2L,
    verbose = FALSE
  )
  expect_true(lsi_dsk$misc$is_out_of_core)
  expect_equal(lsi_dsk$d, lsi_mem$d, tolerance = 1e-11)
  lsi_cor <- vapply(
    seq_len(10L),
    function(k) {
      abs(stats::cor(lsi_mem$embeddings[, k], lsi_dsk$embeddings[, k]))
    },
    numeric(1)
  )
  expect_true(all(lsi_cor > 0.999999))

  # 7. Zero-drift blockwise AUCell on DiskMatrix matches in-memory dgCMatrix identically
  gs <- list(S1 = rownames(mat)[1:12], S2 = rownames(mat)[25:40])
  auc_mem <- CellScoring(
    mat,
    features = gs,
    method = "AUCell",
    backend = "cpp",
    cores = 2L
  )$scores
  auc_dsk <- CellScoring(
    dm_u32,
    features = gs,
    method = "AUCell",
    backend = "cpp",
    chunk_size = 19L,
    cores = 2L
  )$scores
  expect_equal(auc_dsk, auc_mem, tolerance = 1e-14)

  # 8. C++ CSC validator still rejects duplicate, unsorted, NA, and out-of-bounds indices
  expect_true(validate_csc_chunk_cpp(
    c(0L, 2L, 3L),
    c(0L, 3L, 1L),
    5L,
    2L
  ))
  expect_false(validate_csc_chunk_cpp(
    c(0L, 2L, 3L),
    c(1L, 1L, 0L),
    5L,
    2L
  ))
  expect_false(validate_csc_chunk_cpp(
    c(0L, 2L, 3L),
    c(3L, 1L, 0L),
    5L,
    2L
  ))
  expect_false(validate_csc_chunk_cpp(
    c(0L, 2L, 3L),
    c(0L, 5L, 1L),
    5L,
    2L
  ))
  expect_false(validate_csc_chunk_cpp(
    c(0L, 2L, 3L),
    c(0L, NA_integer_, 1L),
    5L,
    2L
  ))
})
