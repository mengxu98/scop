test_that("paired modality embeddings use identifiers and reject partial pairs", {
  cells <- c("01", "02", "NA")
  ids <- c("RNA_2", "RNA_3", "ATAC_1", "RNA_1", "ATAC_2", "ATAC_3")
  values <- cbind(1:6, 2:7)
  fold <- function(v, k = ids) paired_integration_embedding(v, k, cells, "GLUE")
  result <- fold(values)
  expect_identical(rownames(result), cells)
  expect_identical(colnames(result), c("GLUE_1", "GLUE_2"))
  expect_equal(unname(result[, 1]), c(3.5, 3, 4))
  expect_equal(fold(values[6:1, ], rev(ids)), result)
  expect_error(fold(values[-1, ], ids[-1]), "one finite RNA")
  expect_error(fold(values, rep(ids[1:3], 2)), "one finite RNA")
  expect_error(fold(values, sub("ATAC_2", "ATAC_4", ids)), "one finite RNA")
  values[2, 2] <- Inf
  expect_error(fold(values), "one finite RNA")
})

test_that("GLUE converts inclusive genomic ranges to zero-based BED intervals", {
  genes <- data.frame(
    seqnames = c("chr1", "chr1", "chr2", "chr3", "chr4"),
    start = c(1L, 3L, 7L, 4L, 12L),
    end = c(1L, 20L, 8L, 8L, 12L),
    gene_name = c("a", "a", "b", "b", "c"),
    strand = c("+", "+", "+", "+", "-")
  )
  coords <- glue_gene_coord_table(genes, "gene_name")
  expect_identical(rownames(coords), c("a", "c"))
  expect_identical(coords$chromStart, c(0L, 11L))
  expect_identical(coords$chromEnd, c(20L, 12L))
  peaks <- GenomicRanges::GRanges(c("chr1:1-1", "chr4:12-19"))
  names <- c("chr4-12-19", "chr1:1-1")
  coords <- glue_peak_coords(peaks, names)
  expect_identical(rownames(coords), names)
  expect_identical(coords$chromStart, c(11L, 0L))
  expect_identical(coords$chromEnd, c(19L, 1L))
  expect_error(glue_peak_coords(peaks, rev(rep(names[1], 2))), "unique peaks")
  expect_error(glue_peak_coords(peaks, c("chr1-2-2", names[1])), "matching")
})

test_that("paired export preserves cell ordering, counts, and the requested batch field only", {
  counts <- Matrix::Matrix(
    matrix(
      c(2, 1, 2, 0, 1, 2, 4, 1, 3),
      3,
      dimnames = list(letters[1:3], c("01", "02", "03"))
    ),
    sparse = TRUE
  )
  s <- SeuratObject::CreateSeuratObject(counts)
  s$group <- c("A", "B", "A")
  s$truth <- c("secret", "secret", "secret")
  s[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = matrix(
      as.numeric(1:6),
      nrow = 3,
      dimnames = list(colnames(s), c("PC_1", "PC_2"))
    ),
    key = "PC_",
    assay = "RNA"
  )
  args <- function(...) paired_integration_input(s, "RNA", "pca", "RNA", ...)
  expect_error(args(batch = "missing"), "batch labels")
  expect_error(args(features = c("a", "a")), "duplicated")
  expect_error(args(features = "absent"), "Missing")
  x <- args(features = c("c", "a"), batch = "group")
  expect_identical(names(x$obs), c("measurement", "batch"))
  expect_identical(x$obs$batch, s[[]]$group)
  expect_identical(rownames(x$obs), colnames(s))
  expect_equal(as.matrix(x$counts), as.matrix(counts[c(3, 1), ]))
  expect_identical(rownames(x$representation), colnames(s))
  expect_identical(names(args()$obs), "measurement")
  s$group <- c("A", NA, "B")
  expect_error(args(batch = "group"), "Missing batch")
})

test_that("GLUE uses the model seed for preprocessing and rejects contradictory overrides", {
  settings <- list(init_kws = list(random_seed = 42))
  expect_identical(glue_random_seed(settings, 11L), 42L)
  expect_identical(glue_random_seed(list(), 11), 11L)
  expect_identical(glue_random_seed(settings, 42L, TRUE), 42L)
  expect_null(glue_random_seed(NULL))
  expect_error(glue_random_seed(settings, 1L, TRUE), "Conflicting")
  expect_error(glue_random_seed(list(init_kws = 1L)), "lists")
  expect_error(
    glue_random_seed(list(init_kws = list(random_seed = 2.5))),
    "integer"
  )
})

test_that("GLUE resolves feature coordinates from a paired object independently of the model", {
  skip_if_not_installed("Signac")
  data(pbmcmultiome_sub)
  coords <- glue_feature_coords(pbmcmultiome_sub, "RNA", "peaks")
  expect_identical(rownames(coords$rna), rownames(pbmcmultiome_sub[["RNA"]]))
  expect_identical(rownames(coords$atac), rownames(pbmcmultiome_sub[["peaks"]]))
  expect_gte(
    sum(complete.cases(coords$rna[, c(
      "chrom",
      "chromStart",
      "chromEnd",
      "strand"
    )])),
    100L
  )
  expect_true(all(coords$atac$chromStart >= 0))
})
