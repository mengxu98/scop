test_that("CellRank shares restricted annotations without changing unmapped calls", {
  ids <- c("geneA", "geneB", "unmapped")
  counts <- Matrix::Matrix(
    1,
    nrow = 3,
    ncol = 4,
    sparse = TRUE,
    dimnames = list(ids, paste0("cell", 1:4))
  )
  obj <- SeuratObject::CreateSeuratObject(counts)
  obj@tools$CellRank$trends$trajectory$cluster_table <- data.frame(
    gene = ids,
    cluster = c("mapped", "mapped", "unmapped")
  )
  annotation <- data.frame(
    term = c("t2", "t1", "t3", "t2"),
    gene = c("geneB", "outside", "geneA", "geneB")
  )
  calls <- list()
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(...) {
      function(gene, universe, TERM2GENE, ...) {
        calls[[
          if ("unmapped" %in% gene) "unmapped" else "mapped"
        ]] <<- TERM2GENE
        NULL
      }
    },
    PrepareDB = function(species, db, ...) {
      stats::setNames(
        list(stats::setNames(list(list(TERM2GENE = annotation)), db)),
        species
      )
    },
    .package = "scop"
  )
  invoke <- function() {
    RunCellRankEnrichment(
      obj,
      lineage = "trajectory",
      db = "GO_BP",
      universe = ids,
      minGSSize = 1L,
      verbose = FALSE
    )
  }
  withr::local_options(enrichment_force_universe = FALSE)
  out <- invoke()
  expect_identical(calls$mapped, annotation[c(1L, 3L), ])
  expect_identical(calls$unmapped, annotation[1:3, ])
  expect_identical(out@tools$CellRank$enrichment$trajectory$universe, ids)

  withr::local_options(enrichment_force_universe = TRUE)
  stopifnot(inherits(invoke(), "Seurat"))
  expect_identical(calls$mapped, calls$unmapped)
  expect_identical(calls$mapped, annotation[1:3, ])
})
