doublet_detection_example <- function(disk = FALSE) {
  x <- matrix(
    seq_len(96L) %% 13L + 1,
    12L,
    dimnames = list(
      paste0("g", 1:12),
      c("001", "NA", "s3", "s4", "s5", "s6", "s7", "s8")
    )
  )
  counts <- methods::as(x, "dgCMatrix")
  if (disk) {
    counts <- thismatrix::write_disk_matrix(
      counts,
      withr::local_tempdir(.local_envir = parent.frame()),
      overwrite = TRUE,
      block_cols = 3L
    )
  }
  out <- SeuratObject::CreateSeuratObject(counts = counts)
  out$sample <- rep(c("B", "A"), 4L)
  out
}

test_that("DoubletDetection keeps abstentions and aligns scores by cell", {
  x <- doublet_detection_example()
  raw <- data.frame(
    label = c(0, 1, NA_real_, NaN, 0, 1, 0, 0),
    score = c(0, 4, NA_real_, 0.3, 0.2, 10, 0.16, 0.07),
    row.names = colnames(x)
  )
  observed <- NULL
  local_mocked_bindings(
    doublet_detection_fit = function(counts, args) {
      observed <<- args
      raw[rev(seq_len(nrow(raw))), , drop = FALSE]
    }
  )
  z <- RunDoubletCalling(
    x,
    db_method = "DoubletDetection",
    cores = 2L,
    random_state = 71L,
    verbose = FALSE
  )
  expect_identical(observed$n_jobs, 2L)
  expect_identical(observed$random_state, 71L)
  expect_identical(observed$n_iters, 5L)
  expect_true(observed$standard_scaling)
  expect_identical(z[[]]$db.DoubletDetection_score, raw$score)
  expect_identical(
    as.character(z$db.DoubletDetection_class),
    c(
      "singlet",
      "doublet",
      "unclassified",
      "unclassified",
      "singlet",
      "doublet",
      "singlet",
      "singlet"
    )
  )
  expect_identical(colnames(z), rownames(raw))
  expect_false("db.DoubletDetection_class" %in% names(x[[]]))
  raw$label <- rep(c(1, 0), 4)
  z <- RunDoubletDetection(z, verbose = FALSE)
  expect_identical(levels(z$db.DoubletDetection_class), c("singlet", "doublet"))
  raw$label[1] <- 0.4
  expect_error(RunDoubletDetection(x, verbose = FALSE), "labels")
  raw$label <- NA
  raw$score <- NA
  z <- RunDoubletDetection(x, verbose = FALSE)
  expect_true(all(is.na(z$db.DoubletDetection_score)))
  expect_true(all(z$db.DoubletDetection_class == "unclassified"))
  rownames(raw)[1L] <- "unknown"
  expect_error(RunDoubletDetection(x, verbose = FALSE), "cell identifiers")
  raw <- raw[-1L, , drop = FALSE]
  expect_error(RunDoubletDetection(x, verbose = FALSE), "cell identifiers")
})

test_that("DoubletDetection filters only explicit calls for memory and disk counts", {
  ids <- colnames(doublet_detection_example())
  calls <- data.frame(
    label = c(0, 1, NA_real_, 0, 0, 1, 0, NA_real_),
    score = c(0.1, 5, NA, 0.3, 0.5, 11, 0.4, NA),
    row.names = ids
  )
  excluded <- ids[c(2L, 6L)]
  retained <- setdiff(ids, excluded)
  fitted <- character()
  disk_input <- NULL
  local_mocked_bindings(
    doublet_detection_fit = function(counts, args) {
      disk_input <<- c(disk_input, is_disk_matrix(counts))
      calls[rev(colnames(counts)), , drop = FALSE]
    },
    RunDecontX = function(object, ...) {
      fitted <<- c(fitted, colnames(object))
      object$decontX_contamination <- rep(0, ncol(object))
      object$decontX_clusters <- rep("one", ncol(object))
      object
    },
    RunscDblFinder = function(object, ...) {
      object$db.scDblFinder_class <- ifelse(
        colnames(object) == "s8",
        "doublet",
        "singlet"
      )
      object
    }
  )
  for (disk in c(FALSE, TRUE)) {
    x <- doublet_detection_example(disk)
    original <- GetAssayData5(x, layer = "counts")
    fit <- function(method = "DoubletDetection", metrics = "doublets", ...) {
      RunCellQC(
        x,
        qc_metrics = metrics,
        db_method = method,
        decontX_store_assay = FALSE,
        verbose = FALSE,
        ...
      )
    }
    disk_input <- NULL
    annotated <- fit(return_filtered = FALSE)
    expect_identical(colnames(annotated), ids)
    expect_identical(
      as.character(annotated$db_qc),
      ifelse(ids %in% excluded, "Fail", "Pass")
    )
    expect_identical(
      as.character(annotated$CellQC),
      as.character(annotated$db_qc)
    )
    expect_identical(annotated[[]]$db.DoubletDetection_score, calls$score)
    expect_identical(
      which(annotated$db.DoubletDetection_class == "unclassified"),
      c(3L, 8L)
    )
    expect_warning(kept <- fit(return_filtered = TRUE), "removed 2 of 8")
    expect_identical(colnames(kept), retained)
    expect_identical(kept@tools$cell_qc$removed_doublets$all, excluded)
    observed <- GetAssayData5(kept, layer = "counts")
    expect_equal(
      as.matrix(observed),
      as.matrix(original[, retained]),
      tolerance = 0
    )
    if (disk) {
      expect_s4_class(observed, "DiskMatrix")
      expect_identical(observed@path, original@path)
    }
    expect_true(methods::validObject(kept))
    expect_warning(
      grouped <- fit(split.by = "sample", return_filtered = TRUE),
      "removed 2 of 8"
    )
    expect_identical(colnames(grouped), retained)
    expect_identical(
      grouped[[]]$db.DoubletDetection_score,
      calls[retained, "score"]
    )
    expect_identical(
      as.character(grouped$db.DoubletDetection_class),
      as.character(kept$db.DoubletDetection_class)
    )
    fitted <- character()
    expect_warning(
      corrected <- fit(metrics = c("doublets", "decontX"), split.by = "sample"),
      "removed 2 of 8"
    )
    expect_setequal(fitted, retained)
    expect_identical(colnames(corrected), retained)
    expect_setequal(
      unlist(
        corrected@tools$cell_qc$decontX_excluded_doublets,
        use.names = FALSE
      ),
      excluded
    )
    expect_true(all(
      corrected$db.DoubletDetection_class[match(c("s3", "s8"), retained)] ==
        "unclassified"
    ))
    expect_warning(
      combined <- fit(
        c("DoubletDetection", "scDblFinder"),
        return_filtered = TRUE
      ),
      "removed 3 of 8"
    )
    expect_identical(colnames(combined), setdiff(retained, "s8"))
    expect_identical(disk_input, rep(disk, 7L))
    expect_identical(colnames(x), ids)
  }
})

test_that("DoubletDetection checks for a prepared environment before execution", {
  local_mocked_bindings(
    resolve_conda = function(...) NULL,
    resolve_python_executable = function(...) NULL,
    PrepareEnv = function(...) stop("unexpected setup"),
    runner_run_process = function(...) stop("unexpected execution")
  )
  expect_error(
    RunDoubletDetection(doublet_detection_example(), verbose = FALSE),
    "Run PrepareEnv"
  )
})
