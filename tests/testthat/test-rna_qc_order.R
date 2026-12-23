test_that("RNA QC fits decontX without doublets and preserves the raw assay", {
  set.seed(11)
  counts <- Matrix::rsparsematrix(120, 48, density = 0.34)
  counts@x <- abs(round(counts@x * 10)) + 1
  dimnames(counts) <- list(
    paste0("g", seq_len(nrow(counts))),
    paste0("c", seq_len(ncol(counts)))
  )
  object <- SeuratObject::CreateSeuratObject(counts)
  object$sample <- rep(c("A", "B"), length.out = ncol(object))
  excluded <- colnames(object)[c(1, 2, 13, 14)]
  original_ids <- colnames(object)
  called <- list()
  fitted <- list()
  testthat::local_mocked_bindings(
    RunscDblFinder = function(object, assay, ...) {
      called[[length(called) + 1L]] <<- list(
        assay = assay,
        cells = colnames(object)
      )
      object$db.scDblFinder_class <- ifelse(
        colnames(object) %in% excluded,
        "doublet",
        "singlet"
      )
      object
    },
    RunDecontX = function(
      object,
      assay,
      assay_name,
      store_assay,
      group.by = NULL,
      ...
    ) {
      fitted[[length(fitted) + 1L]] <<- list(
        cells = colnames(object),
        groups = group.by
      )
      if (store_assay) {
        x <- SeuratObject::LayerData(object, assay = assay, layer = "counts")
        object[[assay_name]] <- SeuratObject::CreateAssayObject(
          counts = x * 0.6
        )
      }
      object$decontX_contamination <- rep(0.4, ncol(object))
      object$decontX_clusters <- rep("cluster", ncol(object))
      object
    },
    .package = "scop"
  )

  fit <- function(...) {
    RunCellQC(
      object,
      qc_metrics = c("doublets", "decontX", "umi"),
      split.by = "sample",
      group.by = seq_along(original_ids),
      verbose = FALSE,
      ...
    )
  }
  seen <- character()
  kept <- withCallingHandlers(suppressMessages(fit()), warning = function(w) {
    if (
      grepl(
        "cells called as doublets before decontX",
        conditionMessage(w),
        fixed = TRUE
      )
    ) {
      seen <<- c(seen, conditionMessage(w))
    }
    invokeRestart("muffleWarning")
  })
  expect_length(seen, 1L)
  expect_match(seen, "removed 4 of 48")
  expect_identical(colnames(kept), setdiff(original_ids, excluded))
  expect_true(any(kept$umi_qc == "Fail"))
  expect_identical(lapply(called, "[[", "assay"), list("RNA", "RNA"))
  expect_setequal(unlist(lapply(called, "[[", "cells")), original_ids)
  expect_setequal(
    unlist(lapply(fitted, "[[", "cells")),
    setdiff(original_ids, excluded)
  )
  expect_true(all(vapply(
    fitted,
    function(batch) {
      identical(batch$groups, match(batch$cells, original_ids))
    },
    logical(1)
  )))
  expect_equal(
    SeuratObject::LayerData(kept, assay = "RNA", layer = "counts"),
    counts[, colnames(kept)]
  )
  expect_equal(
    SeuratObject::LayerData(kept, assay = "decontXcounts", layer = "counts"),
    counts[, colnames(kept)] * 0.6
  )
  expect_setequal(unlist(kept@tools$cell_qc$removed_doublets), excluded)

  all <- suppressWarnings(suppressMessages(fit(return_filtered = FALSE)))
  expect_identical(colnames(all), original_ids)
  expect_identical(
    colnames(all[["decontXcounts"]]),
    setdiff(original_ids, excluded)
  )
  expect_true(all(is.na(all[[]][excluded, "decontX_contamination"])))
  expect_false(anyNA(all[[]][
    setdiff(original_ids, excluded),
    "decontX_contamination"
  ]))
  expect_error(fit(decontX_assay_name = "RNA"), "must differ")

  before <- length(fitted)
  run <- function(...) {
    RunStandardWorkflow(
      object,
      nHVF = 30L,
      linear_reduction_dims = 8L,
      linear_reduction_dims_use = 1:5,
      neighbor_k = 10L,
      verbose = FALSE,
      ...
    )
  }
  out <- suppressWarnings(suppressMessages(run(
    qc_params = list(split.by = "sample")
  )))
  expect_identical(colnames(out), setdiff(original_ids, excluded))
  expect_identical(SeuratObject::DefaultAssay(out), "decontXcounts")
  expect_identical(
    SeuratObject::DefaultAssay(out[["Standardpca"]]),
    "decontXcounts"
  )
  expect_length(fitted, before + 2L)

  repeated <- suppressWarnings(suppressMessages(RunStandardWorkflow(
    out,
    qc_params = list(split.by = "sample"),
    nHVF = 30L,
    linear_reduction_dims = 8L,
    linear_reduction_dims_use = 1:5,
    neighbor_k = 10L,
    verbose = FALSE
  )))
  expect_identical(colnames(repeated), colnames(out))
  expect_length(fitted, before + 2L)

  unfiltered <- suppressWarnings(suppressMessages(run(
    qc_params = list(qc_metrics = "doublets")
  )))
  expect_identical(colnames(unfiltered), setdiff(original_ids, excluded))
  expect_identical(SeuratObject::DefaultAssay(unfiltered), "RNA")
  expect_length(fitted, before + 2L)

  excluded <- character()
  fitted <- list()
  seen <- character()
  unaffected <- withCallingHandlers(
    suppressMessages(fit()),
    warning = function(w) {
      if (
        grepl(
          "cells called as doublets before decontX",
          conditionMessage(w),
          fixed = TRUE
        )
      ) {
        seen <<- c(seen, conditionMessage(w))
      }
      invokeRestart("muffleWarning")
    }
  )
  expect_length(seen, 0L)
  expect_identical(colnames(unaffected), original_ids)
  expect_setequal(unlist(lapply(fitted, "[[", "cells")), original_ids)

  excluded <- original_ids[object$sample == "B"]
  fitted <- list()
  one_sample <- suppressWarnings(suppressMessages(fit()))
  expect_identical(colnames(one_sample), setdiff(original_ids, excluded))
  expect_length(fitted, 1L)
  expect_identical(fitted[[1L]]$cells, colnames(one_sample))
  expect_equal(
    SeuratObject::LayerData(
      one_sample,
      assay = "decontXcounts",
      layer = "counts"
    ),
    counts[, colnames(one_sample)] * 0.6
  )

  excluded <- original_ids
  fitted <- list()
  expect_error(suppressMessages(fit()), "No cells remain")
  expect_length(fitted, 0L)
  manual <- suppressMessages(fit(return_filtered = FALSE))
  expect_identical(colnames(manual), original_ids)
  expect_true(all(is.na(manual$decontX_contamination)))
  expect_false("decontXcounts" %in% SeuratObject::Assays(manual))
})
