test_that("native SCENIC retries never pair new targets with old AUCell scores", {
  gene <- paste0("G", seq_len(60L))
  counts <- outer(60:1, rep(1:2, 4), `*`)
  dimnames(counts) <- list(gene, paste0("c", 1:8))
  object <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
    counts,
    sparse = TRUE
  ))
  work_dir <- withr::local_tempdir()
  refs <- file.path(work_dir, c("ranking.feather", "motifs.tsv"))
  file.create(refs)
  original <- scop:::scenic_compute_aucell_score
  chosen <- list("G1(+)" = gene[3:5])
  fail <- FALSE
  fits <- 0L
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    scenic_feather_column_names = function(...) gene,
    RunGRN = function(..., output_file) {
      fits <<- fits + 1L
      adj <- data.frame(TF = "G1", target = "G2", importance = 1)
      utils::write.table(adj, output_file, row.names = FALSE, sep = "\t")
      adj
    },
    cistarget2 = function(...) chosen,
    scenic_compute_aucell_score = function(...) {
      if (fail) {
        stop("injected AUCell failure")
      }
      original(...)
    },
    .package = "scop"
  )
  run <- function(force = FALSE, dir = work_dir) {
    RunSCENIC(
      object,
      backend = "cpp",
      ranking_dbs = refs[1L],
      motif_annotations = refs[2L],
      regulators = "G1",
      targets = "G2",
      min_regulon_size = 2,
      cores = 1,
      work_dir = dir,
      force = force,
      return_seurat = FALSE,
      verbose = FALSE
    )
  }
  base <- run()
  original_regulons <- chosen
  fixed_regulons <- list("G1(+)" = gene[2:4])
  recipe <- readRDS(base$files$regulon_params)
  recipe$motif_ranking_join <- NULL
  saveRDS(recipe, base$files$regulon_params)
  graph <- tools::md5sum(base$files$adj)
  chosen <- fixed_regulons
  fail <- TRUE
  expect_error(run(), "injected AUCell failure")
  fail <- FALSE
  retry <- run()
  expect_identical(retry$regulon_list, fixed_regulons)
  expected <- original(
    counts = SeuratObject::LayerData(object, layer = "counts"),
    regulon_list = fixed_regulons,
    min_regulon_size = 2,
    cores = 1,
    backend = "cpp",
    cpp_algorithm = "ctxcore",
    seed = 1234L,
    verbose = FALSE
  )
  expect_false(identical(expected, base$scores_cells_by_regulon))
  expect_identical(retry$scores_cells_by_regulon, expected)
  expect_identical(fits, 1L)
  expect_identical(tools::md5sum(retry$files$adj), graph)
  expect_identical(run()$scores, retry$scores)

  chosen <- original_regulons
  fail <- TRUE
  expect_error(run(force = TRUE), "injected AUCell failure")
  fail <- FALSE
  forced_retry <- run()
  expect_identical(forced_retry$regulon_list, original_regulons)
  expect_identical(forced_retry$scores, base$scores)
  expect_identical(fits, 2L)
})
