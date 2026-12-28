test_that("SCEVAN reads only the requested sample and aligns its gene metadata", {
  root <- withr::local_tempdir()
  out <- file.path(root, "output")
  dir.create(out)
  cells <- c("C-1", "C-2")
  CNA_mtx_relat <- matrix(0, 2, 2, dimnames = list(c("B", "A"), cells))
  save(CNA_mtx_relat, file = file.path(out, "S-1_CNAmtx.RData"))
  expect_null(cnv_read_scevan_output(root, "S.1", cells)$matrix)

  CNA_mtx_relat[1, 1] <- 0.5
  save(CNA_mtx_relat, file = file.path(out, "S.1_CNAmtx.RData"))
  count_mtx_annot <- data.frame(
    seqnames = c("1", "2"),
    start = c(100, 300),
    end = c(199, 399),
    gene_name = c("A", "B"),
    row.names = c("ENSG1", "ENSG2")
  )
  save(count_mtx_annot, file = file.path(out, "S.1_count_mtx_annot.RData"))
  x <- cnv_read_scevan_output(root, "S.1", cells)
  expect_identical(x$matrix, CNA_mtx_relat)
  expect_identical(x$bin_info$gene, c("B", "A"))
  expect_identical(x$bin_info$chr, c("2", "1"))
  expect_equal(x$bin_info$start, c(300, 100))
  expect_equal(x$bin_info$end, c(399, 199))

  rownames(CNA_mtx_relat) <- c("ENSG2", "ENSG1")
  bins <- cnv_scevan_bin_info(count_mtx_annot, CNA_mtx_relat)
  expect_identical(bins$gene, c("B", "A"))
  expect_identical(bins$bin_id, rownames(CNA_mtx_relat))
  rownames(CNA_mtx_relat) <- c("wrong1", "wrong2")
  expect_error(cnv_scevan_bin_info(count_mtx_annot, CNA_mtx_relat))
})

test_that("CopyKAT uses chromosome positions and keeps annotation out of cell scores", {
  human <- data.frame(
    chrom = c(1, 2),
    chrompos = c(1042457, 0),
    abspos = c(1042457, 248956422),
    C1 = c(0.1, -0.2)
  )
  x <- cnv_extract_copykat(list(CNAmat = human))
  expect_equal(x$bin_info$start, human$chrompos)
  expect_identical(x$bin_info$chr, c("1", "2"))
  expect_identical(colnames(x$cnv_matrix), "C1")

  mouse <- data.frame(
    abspos = c(1001, 2002),
    chromosome_name = c("1", "2"),
    start_position = c(51, 61),
    end_position = c(71, 81),
    ensembl_gene_id = c("ENSMUSG1", "ENSMUSG2"),
    mgi_symbol = c("GeneA", "GeneB"),
    band = c("q", "p"),
    C1 = c(0.2, -0.1),
    C2 = c(0, 0.1)
  )
  x <- cnv_extract_copykat(list(CNAmat = mouse))
  expect_identical(x$bin_info$chr, mouse$chromosome_name)
  expect_identical(x$bin_info$gene, mouse$mgi_symbol)
  expect_equal(x$bin_info$start, mouse$start_position)
  expect_equal(x$bin_info$end, mouse$end_position)
  expect_identical(colnames(x$cnv_matrix), c("C1", "C2"))
  expect_equal(unname(as.matrix(x$cnv_matrix)), unname(as.matrix(mouse[, c("C1", "C2")])))
})

test_that("inferCNV gene order uses factor values and drops invalid coordinates", {
  genes <- data.frame(
    gene = c("A", NA, "C", "", "E", "F", "G", "H"),
    chr = c("chr1", "chr2", NA, "chr3", "", "chr4", "chr5", "chr6"),
    start = factor(c("110", "5", "7", "9", "20", "90", "Inf", "1000")),
    end = factor(c("230", "9", "8", "13", "24", "30", "8", "1400"))
  )
  x <- cnv_normalize_gene_order(genes)
  expect_identical(x$gene, c("A", "H"))
  expect_identical(x$chr, c("chr1", "chr6"))
  expect_equal(x$start, c(110, 1000))
  expect_equal(x$end, c(230, 1400))
  expect_error(cnv_normalize_gene_order(genes[2:7, ]))
})

test_that("CNV cell alignment uses positions only for unnamed columns", {
  cells <- c("C1", "C2")
  x <- matrix(c(1, 2, 3, 4), 2, dimnames = list(c("A", "B"), NULL))
  for (align in c(TRUE, FALSE)) {
    mapped <- cnv_orient_matrix(x, cells, align = align)
    expect_identical(colnames(mapped), cells)
    expect_identical(unname(mapped), unname(x))
    wrong <- x
    colnames(wrong) <- c("D1", "D2")
    expect_error(cnv_orient_matrix(wrong, cells, align = align))
  }
})

test_that("SCEVAN distinguishes gene symbols and cell metadata from cell columns", {
  file <- withr::local_tempfile(fileext = ".RData")
  CNA_mtx_relat <- matrix(1:4, 2, dimnames = list(c("C2", "C3"), c("x", "y")))
  save(CNA_mtx_relat, file = file)
  cells <- c("C2", "C3")
  expect_null(cnv_load_rdata_matrix(file, cells))
  expect_identical(cnv_load_rdata_matrix(file, c("x", "y")), CNA_mtx_relat)
  info <- data.frame(class = c("tumor", "normal"), subclone = 1:2, row.names = cells)
  expect_null(cnv_find_matrix_candidates(info, cells)$matrix)
})
