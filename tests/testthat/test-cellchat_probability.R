test_that("CellChat C++ computeCommunProb engine matches upstream CellChat prob, pval, and RNG state", {
  skip_if_not_installed("CellChat")
  set.seed(7L)
  n_genes <- 16L
  n_cells <- 90L
  genes <- c(
    "TGFB1",
    "TGFBR1",
    "TGFBR2",
    "BMP4",
    "BMPR1A",
    "BMPR2",
    "WNT5A",
    "FZD1",
    "LRP6",
    "NOG",
    "DKK1",
    "CLDN1",
    "GJA1",
    "CDH1",
    "NOTCH1",
    "DLL1"
  )
  mat <- matrix(
    log1p(stats::rpois(n_genes * n_cells, lambda = 1.2)),
    nrow = n_genes
  )
  mat[mat < 0.7] <- 0
  rownames(mat) <- genes
  colnames(mat) <- paste0("cell", seq_len(n_cells))
  grp <- factor(rep(c("G1", "G2", "G3"), each = 30L))
  meta <- data.frame(
    label = grp,
    samples = factor("S1"),
    row.names = colnames(mat)
  )

  cc <- CellChat::createCellChat(object = mat, meta = meta, group.by = "label")
  cc@DB <- CellChat::CellChatDB.human
  cc <- CellChat::subsetData(cc)
  cc@LR$LRsig <- cc@DB$interaction[
    cc@DB$interaction$ligand %in%
      rownames(cc@data.signaling) &
      cc@DB$interaction$receptor %in% rownames(cc@data.signaling),
    ,
    drop = FALSE
  ]
  skip_if(
    nrow(cc@LR$LRsig) == 0L,
    "No synthetic L-R pairs matched CellChatDB.human"
  )

  old_plan <- future::plan("sequential")
  on.exit(future::plan(old_plan), add = TRUE)

  set.seed(1L)
  ref <- CellChat::computeCommunProb(cc, nboot = 20L, seed.use = 1L)
  rng_ref <- .Random.seed

  set.seed(1L)
  fast <- cellchat_compute_commun_prob_fast(
    cc,
    compute_prob = CellChat::computeCommunProb,
    nboot = 20L,
    seed.use = 1L
  )
  rng_fast <- .Random.seed

  expect_lt(max(abs(fast@net$prob - ref@net$prob)), 1e-14)
  expect_identical(fast@net$pval, ref@net$pval)
  expect_identical(rng_fast, rng_ref)

  # Sparse dgCMatrix path must avoid dense conversion and match bit-for-bit
  cc_sparse <- cc
  cc_sparse@data.signaling <- methods::as(cc@data.signaling, "dgCMatrix")
  set.seed(1L)
  fast_sparse <- cellchat_compute_commun_prob_fast(
    cc_sparse,
    compute_prob = CellChat::computeCommunProb,
    nboot = 20L,
    seed.use = 1L
  )
  expect_identical(fast_sparse@net$prob, fast@net$prob)
  expect_identical(fast_sparse@net$pval, fast@net$pval)
  expect_identical(.Random.seed, rng_fast)
})
