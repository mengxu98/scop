test_that("metabolism GMT sources do not depend on an installed scMetabolism package", {
  sources <- scmetabolism_gmt_sources()
  expect_named(sources, c("KEGG", "Reactome"))
  expect_true(all(startsWith(
    sources,
    "https://raw.githubusercontent.com/mengxu98/datasets/"
  )))
})

test_that("RunMetabolism uses the current gene conversion on each call", {
  counts <- Matrix::Matrix(
    matrix(
      c(5, 3, 1, 2, 2, 1, 4, 3),
      nrow = 4,
      dimnames = list(
        c("Gapdh", "MouseA", "MouseB", "Other"),
        c("cell1", "cell2")
      )
    ),
    sparse = TRUE
  )
  object <- SeuratObject::CreateSeuratObject(counts)
  calls <- list()
  local_mocked_bindings(
    load_scmetabolism_gmt = function(...) {
      list(
        gene_sets = list(KEGG.TEST = c("GAPDH", "HUMAN_ONLY")),
        term_info = data.frame(Name = "Test pathway", row.names = "KEGG.TEST")
      )
    },
    GeneConvert = function(...) {
      calls[[length(calls) + 1L]] <<- list(...)
      list(
        geneID_expand = data.frame(
          from_geneID = "HUMAN_ONLY",
          symbol = c("MouseA", "MouseB")[[length(calls)]]
        )
      )
    },
    run_aucell_scores = function(expr_counts, gene_sets, ...) {
      matrix(
        0,
        nrow = ncol(expr_counts),
        ncol = length(gene_sets),
        dimnames = list(colnames(expr_counts), names(gene_sets))
      )
    },
    .package = "scop"
  )
  run <- function() {
    RunMetabolism(
      object,
      assay = "RNA",
      db = "KEGG",
      species = "Mus_musculus",
      use_preparedb = FALSE,
      minGSSize = 1,
      new_assay = FALSE,
      Ensembl_version = 116,
      biomart = "ensembl",
      mirror = "useast",
      max_tries = 2,
      verbose = FALSE
    )
  }
  first <- run()
  second <- run()

  expect_length(calls, 2L)
  expect_identical(
    calls[[1L]],
    list(
      geneID = c("GAPDH", "HUMAN_ONLY"),
      geneID_from_IDtype = "symbol",
      geneID_to_IDtype = "symbol",
      species_from = "Homo_sapiens",
      species_to = "Mus_musculus",
      Ensembl_version = 116,
      biomart = "ensembl",
      mirror = "useast",
      max_tries = 2,
      verbose = FALSE
    )
  )
  expect_setequal(
    first@tools$Metabolism_AUCell$gene_sets[[1L]],
    c("Gapdh", "MouseA")
  )
  expect_setequal(
    second@tools$Metabolism_AUCell$gene_sets[[1L]],
    c("Gapdh", "MouseB")
  )
})

test_that("prepared KEGG keeps pathway matching, gene order and names", {
  canonical <- sprintf(
    "%s%05d",
    rep(c("hsa", "mmu", "ko"), each = 6L),
    rep(10:15, 3L)
  )
  candidates <- list(
    list(ids = canonical, refs = c("00010", "00013", "00999")),
    list(
      ids = c(canonical, "legacy:00010", "hsa00010\n", NA_character_),
      refs = c("0001[01]", "00013")
    )
  )
  for (case in candidates) {
    ids <- case$ids
    tab <- data.frame(
      Term = rep(ids, 4L),
      symbol = rep(c("B", "A", "B", "absent"), each = length(ids))
    )
    tn <- data.frame(Term = ids, Name = paste("Name", seq_along(ids)))
    testthat::local_mocked_bindings(
      PrepareDB = function(...) {
        list(
          Homo_sapiens = list(
            KEGG = list(
              TERM2GENE = tab,
              TERM2NAME = tn
            )
          )
        )
      },
      .package = "scop"
    )
    actual <- build_metabolism_gene_sets_from_preparedb(
      "Homo_sapiens",
      "KEGG",
      "symbol",
      list(kegg_refs = case$refs),
      c("A", "B"),
      FALSE,
      "latest",
      TRUE,
      NULL,
      NULL,
      1L,
      500L,
      FALSE
    )
    keep <- vapply(
      tab$Term,
      function(id) {
        any(vapply(
          case$refs,
          function(ref) grepl(paste0(ref, "$"), id),
          logical(1)
        ))
      },
      logical(1)
    ) &
      tab$symbol %in% c("A", "B")
    expected <- lapply(split(tab$symbol[keep], tab$Term[keep]), unique)
    expect_identical(actual$gene_sets, expected)
    expect_identical(
      actual$term_names,
      stats::setNames(tn$Name, tn$Term)[names(expected)]
    )
  }
})
