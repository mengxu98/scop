test_that("genome tiles use verified lengths and retain sparse recount semantics", {
  skip_if_not_installed("Rsamtools")
  directory <- tempfile("tiles_")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  object <- make_atac_fragment_test_object(directory)
  original <- serialize(object, NULL)
  result <- RunGenomeTiles(
    object,
    bin.size = 100,
    process_n = 1,
    verbose = FALSE
  )
  expect_s4_class(result$counts, "dgCMatrix")
  expect_equal(GenomicRanges::start(result$ranges), c(1, 101, 201))
  expect_equal(GenomicRanges::end(result$ranges), c(100, 200, 250))
  expect_equal(
    unname(as.matrix(result$counts)),
    matrix(c(1, 1, 0, 2, 1, 0, 1, 1, 0), nrow = 3)
  )
  expect_equal(result$receipt$tiles$n_tiles, 3)
  expect_identical(serialize(object, NULL), original)
  expect_error(RunGenomeTiles(object, seqlengths = c(chr1 = 249)), "conflict")
  expect_error(
    RunGenomeTiles(object, bin.size = 100, max.tiles = 1),
    "max.tiles"
  )
  expect_error(
    RunGenomeTiles(object, seqlengths = c(chr1 = NA_real_)),
    "known positive"
  )
  expect_error(RunGenomeTiles(object, chromosomes = "chr2"), "known contigs")
  written <- RunGenomeTiles(
    object,
    bin.size = 100,
    new.assay = "tiles",
    verbose = FALSE
  )
  expect_identical(
    SeuratObject::DefaultAssay(written),
    SeuratObject::DefaultAssay(object)
  )
  expect_equal(
    SeuratObject::Misc(written[["tiles"]], "scop_atac_recount")$tiles$n_tiles,
    3
  )
})
