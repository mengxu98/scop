test_that("scVI aligns batches to count columns rather than list position", {
  groups <- list(c("c3", "001"), c("NA", "c2"), "c4")
  ids <- c("001", "NA", "c2", "c3", "c4")
  result <- scvi_batch_frame(groups, c("B", "A", "A"), ids)
  expect_identical(rownames(result), ids)
  expect_identical(result$batch, c("B", "A", "A", "B", "A"))
  expect_error(
    scvi_batch_frame(groups, c("B", "A", "A"), rev(ids[-1])),
    "exactly one"
  )
  expect_error(
    scvi_batch_frame(c(groups, list("c4")), letters[1:4], ids),
    "exactly one"
  )
  expect_error(scvi_batch_frame(groups, c("b", "", "a"), ids), "exactly one")
})

test_that("scVI retains selected disk counts and split layer membership", {
  x <- matrix(1:24, 4, dimnames = list(letters[1:4], LETTERS[1:6]))
  dm <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    tempfile(),
    block_cols = 2L
  )
  obj <- SeuratObject::CreateSeuratObject(dm)
  assay <- obj[["RNA"]]
  cells <- list(A = c(1L, 4L, 6L), B = c(3L, 5L, 2L))
  for (k in names(cells)) {
    SeuratObject::LayerData(assay, layer = paste0("data.", k)) <- dm[,
      cells[[k]],
      drop = FALSE
    ]
  }
  testthat::local_mocked_bindings(
    PrepareEnv = function(...) invisible(NULL),
    check_python = function(...) invisible(TRUE),
    run_integration5 = function(method_fun, ...) {
      method_fun(
        assay,
        "RNA",
        features = c("d", "b"),
        layers = c("data.B", "data.A"),
        new.reduction = "scVI5",
        ndims = 2L
      )
    },
    scvi_fit = function(counts, batches, ...) {
      expect_s4_class(counts, "DiskMatrix")
      expect_equal(as.matrix(counts), x[c("d", "b"), ])
      expect_identical(
        batches$batch,
        c("data.A", "data.B", "data.B", "data.A", "data.B", "data.A")
      )
      list(
        latent = matrix(
          as.numeric(1:12),
          6,
          dimnames = list(colnames(counts), NULL)
        )
      )
    },
    .package = "scop"
  )
  z <- scVI5_integrate(srt_merge = obj, batch = "batch", verbose = FALSE)
  expect_identical(rownames(SeuratObject::Embeddings(z[[1]])), colnames(x))
})

test_that("scVI refuses missing batches and reordered labels before running Python", {
  x <- matrix(1:4, 2, dimnames = list(c("g1", "g2"), c("001", "NA")))
  fit <- function(b) scvi_fit(x, b, "SCVI", list(), list(), 1L)
  expect_error(fit(data.frame(row.names = colnames(x))), "batch labels")
  expect_error(
    fit(data.frame(batch = 1:2, row.names = rev(colnames(x)))),
    "batch labels"
  )
  expect_error(scvi_request("SCVI", list(), list(), -1, 1), "seed")
  expect_error(
    scvi_request("PEAKVI", list(adata = TRUE), list(), 1, 1),
    "adata"
  )
})

test_that("subprocess dependencies use the same environment as the model", {
  withr::local_options(list(scop_envname = "scprep_env"))
  seen <- character()
  testthat::local_mocked_bindings(
    PrepareEnv = function(envname, configure_runtime, ...) {
      expect_false(configure_runtime)
      seen <<- c(seen, envname)
    },
    check_python = function(envname, ...) {
      seen <<- c(seen, envname)
    },
    .package = "scop"
  )
  for (module in c("scvi", "glue", "multimap")) {
    expect_identical(runner_prepare_env(module, "scanpy"), "scop_env")
  }
  expect_identical(runner_prepare_env("scvi", "scanpy", "custom"), "custom")
  expect_identical(seen, rep(c(rep("scop_env", 3L), "custom"), each = 2L))
})
