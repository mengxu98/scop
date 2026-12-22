test_that("RunCisTarget exposes the native cisTarget backend", {
  work_dir <- tempfile("cistarget_cpp_")
  dir.create(work_dir)
  ranking <- file.path(work_dir, "ranking.feather")
  motif <- file.path(work_dir, "motifs.tsv")
  file.create(ranking, motif)
  adj <- data.frame(
    TF = rep(c("TF1", "TF2"), each = 3),
    target = paste0("Gene", 1:6),
    stringsAsFactors = FALSE
  )

  calls <- 0L
  testthat::local_mocked_bindings(
    .package = "scop",
    scenic_reference = function(...) {
      list(ranking_dbs = ranking, motif_annotations = motif)
    },
    cistarget2 = function(adjacency,
                          expr_mtx,
                          ranking_dbs,
                          motif_annotations,
                          min_regulon_size,
                          cores,
                          parallel_backend,
                          verbose) {
      calls <<- calls + 1L
      expect_true("importance" %in% colnames(adjacency))
      expect_null(expr_mtx)
      expect_identical(ranking_dbs, ranking)
      expect_identical(motif_annotations, motif)
      expect_identical(min_regulon_size, 2L)
      expect_identical(parallel_backend, "psock")
      list("TF1(+)" = c("Gene1", "Gene2", "Gene3"))
    }
  )

  legacy <- list("TF1(+)" = c("wrong1", "wrong2"))
  gmt <- file.path(work_dir, "cisTarget_regulons.gmt")
  write_regulons_file(legacy, gmt)
  file.create(file.path(work_dir, c("cisTarget_ctx.csv", "cisTarget_regulons.txt")))
  run <- function() {
    RunCisTarget(
      adj,
      backend = "cpp",
      ranking_dbs = ranking,
      motif_annotations = motif,
      min_regulon_size = 2,
      parallel_backend = "psock",
      work_dir = work_dir,
      verbose = FALSE
    )
  }
  result <- run()
  expect_identical(names(result$regulons), "TF1(+)")
  expect_identical(run()$regulons, result$regulons)
  expect_identical(calls, 1L)
  write_regulons_file(legacy, gmt)
  expect_identical(run()$regulons, result$regulons)
  expect_identical(calls, 2L)
  expect_true(all(file.exists(unlist(result[-1]))))
  ctx <- utils::read.csv(result$ctx_file)
  expect_identical(ctx$target, c("Gene1", "Gene2", "Gene3"))
})

test_that("RunCisTarget forwards cores to the RcisTarget backend", {
  work_dir <- tempfile("cistarget_r_")
  dir.create(work_dir)
  ranking <- file.path(work_dir, "ranking.feather")
  motif <- file.path(work_dir, "motifs.tsv")
  file.create(ranking)
  writeLines("motif\tTF", motif)
  adj <- data.frame(
    TF = rep("TF1", 3),
    target = paste0("Gene", 1:3),
    importance = 1,
    stringsAsFactors = FALSE
  )

  testthat::local_mocked_bindings(
    .package = "scop",
    check_r = function(...) invisible(TRUE),
    scenic_reference = function(...) {
      list(ranking_dbs = ranking, motif_annotations = motif)
    },
    get_namespace_fun = function(package, fun) {
      expect_identical(package, "RcisTarget")
      if (identical(fun, "importRankings")) {
        return(function(path) {
          expect_identical(path, ranking)
          structure(list(), class = "mock_rankings")
        })
      }
      expect_identical(fun, "cisTarget")
      function(gene_sets, rankings, motifAnnot, nCores, ...) {
        expect_identical(nCores, 1L)
        expect_s3_class(motifAnnot, "data.table")
        data.frame(
          geneSet = "TF1",
          NES = 4,
          enrichedGenes = "Gene1;Gene2;Gene3",
          stringsAsFactors = FALSE
        )
      }
    }
  )

  result <- RunCisTarget(
    adj,
    backend = "r",
    ranking_dbs = ranking,
    motif_annotations = motif,
    min_regulon_size = 2,
    cores = 1,
    work_dir = work_dir,
    verbose = FALSE
  )
  expect_identical(names(result$regulons), "TF1(+)")
  expect_identical(result$regulons[[1L]], paste0("Gene", 1:3))
})

test_that("cisTarget AUC uses the zero-based cutoff within the recovery curve", {
  ranks <- rbind(c(0L, 2L), c(1L, 3L))
  expect_equal(
    scenic_ctx_auc_avg2sd(ranks, 4L, 1L, 0L),
    list(auc = c(0, 0), avg2sd_recovery = 1.5)
  )
  expect_equal(
    scenic_ctx_auc_avg2sd(ranks, 4L, 3L, 2L)$auc,
    c(2, 1) / 6
  )
  ranks <- cbind(ranks, c(NA_integer_, -1L), c(2L, 2L))
  for (cutoff in 0:2) {
    expect_identical(
      scenic_ctx_auc_avg2sd(ranks, 4L, 3L, cutoff, compute_recovery = FALSE)$auc,
      scenic_ctx_auc_avg2sd(ranks, 4L, 3L, cutoff)$auc
    )
  }
  expect_error(scenic_ctx_auc_avg2sd(ranks, 4L, 3L, 3L), "invalid cisTarget rank cutoff")
})
