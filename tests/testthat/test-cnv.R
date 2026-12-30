make_cnv_seurat <- function() {
  counts <- matrix(
    c(
      5,
      4,
      0,
      0,
      2,
      6,
      3,
      1,
      0,
      0,
      1,
      4
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:4), paste0("Cell", 1:3))
  )
  srt <- Seurat::CreateSeuratObject(
    counts = methods::as(Matrix::Matrix(counts, sparse = TRUE), "dgCMatrix")
  )
  srt$celltype <- c("Tumor", "Normal", "Tumor")
  srt$sample <- c("S1", "S1", "S2")
  emb <- matrix(
    c(0, 0, 1, 0, 0, 1),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(colnames(srt), c("UMAP_1", "UMAP_2"))
  )
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = emb,
    assay = "RNA",
    key = "UMAP_"
  )
  srt
}

mock_cnv_backend <- function(...) {
  list(
    cnv_matrix = matrix(
      c(
        -0.3,
        0.2,
        0.4,
        -0.1,
        0.0,
        0.8
      ),
      nrow = 3,
      dimnames = list(paste0("bin", 1:3), c("Cell2", "Cell1"))
    ),
    bin_info = data.frame(
      bin_id = paste0("bin", 1:3),
      chr = c("chr1", "chr1", "chr2"),
      start = c(1, 101, 1),
      end = c(100, 200, 100),
      gene = paste0("Gene", 1:3)
    ),
    cell_info = data.frame(
      cell = c("Cell2", "Cell1"),
      prediction = c("diploid", "aneuploid"),
      cluster = c("C0", "C1")
    )
  )
}

test_that("CNV count preparation preserves clean counts and removes invalid entries", {
  srt <- make_cnv_seurat()
  counts <- GetAssayData5(srt, assay = "RNA", layer = "counts")
  expect_identical(cnv_get_counts(srt, "RNA", "counts"), counts)

  counts@x[1:5] <- c(NA_real_, NaN, Inf, -1, 0)
  before <- counts@x
  testthat::local_mocked_bindings(GetAssayData5 = function(...) counts)
  cleaned <- cnv_get_counts(srt, "RNA", "counts")
  expect_identical(counts@x, before)
  counts@x[1:5] <- 0
  expect_identical(cleaned, Matrix::drop0(counts))
})

test_that("CNV extraction preserves window names and separates coordinates from cells", {
  cells <- c("a-1", "a-2")
  x <- matrix(
    c(0, 1, 2, -3),
    nrow = 2,
    dimnames = list(c("seg1", "seg2"), cells)
  )
  sparse <- Matrix::Matrix(x, sparse = TRUE)
  result <- cnv_extract_generic_result(sparse, "infercnv", cells)
  expect_identical(as.matrix(result$cnv_matrix), x)
  expect_identical(result$bin_info$bin_id, rownames(x))
  expect_identical(result$bin_info$gene, rownames(x))

  annotated <- data.frame(
    chr = c("X", "Y"),
    start = 1:2,
    x,
    check.names = FALSE
  )
  result <- cnv_extract_generic_result(annotated, "infercnv", cells)
  expect_identical(as.matrix(result$cnv_matrix), x)
  expect_identical(result$bin_info$chr, c("X", "Y"))
  expect_identical(result$bin_info$start, c(1, 2))

  rownames(x) <- c("seg", "seg")
  result <- cnv_extract_generic_result(x, "infercnv", cells)
  expect_identical(rownames(result$cnv_matrix), c("seg", "seg.1"))
  expect_identical(result$bin_info$bin_id, rownames(result$cnv_matrix))
})

test_that("RunCNV stores a unified result bundle and aligned metadata", {
  srt <- make_cnv_seurat()
  testthat::local_mocked_bindings(
    cnv_run_model = function(method, counts, ...) {
      expect_identical(method, "copykat")
      expect_s4_class(counts, "dgCMatrix")
      mock_cnv_backend()
    }
  )

  out <- RunCNV(srt, method = "copykat", verbose = FALSE)

  expect_true("CNV" %in% names(out@tools))
  expect_identical(out@tools$CNV$active_method, "copykat")
  bundle <- out@tools$CNV$methods$copykat
  expect_equal(dim(bundle$cnv_matrix), c(3, 3))
  expect_identical(colnames(bundle$cnv_matrix), colnames(out))
  expect_equal(bundle$bin_info$chr, c("chr1", "chr1", "chr2"))
  expect_equal(unname(out$CNV_prediction), c("aneuploid", "diploid", NA))
  expect_equal(unname(out$CNV_copykat_cluster), c("C1", "C0", NA))
  expect_true(is.na(out$CNV_score[3]))
})

test_that("RunCNV orients cell-by-bin backend matrices", {
  srt <- make_cnv_seurat()
  testthat::local_mocked_bindings(
    cnv_run_model = function(...) {
      list(
        cnv_matrix = matrix(
          c(1, 2, 3, 4, 5, 6),
          nrow = 3,
          dimnames = list(colnames(srt), c("binA", "binB"))
        )
      )
    }
  )
  out <- RunCNV(srt, method = "scevan", verbose = FALSE)
  mat <- out@tools$CNV$methods$scevan$cnv_matrix
  expect_equal(dim(mat), c(2, 3))
  expect_identical(rownames(mat), c("binA", "binB"))
  expect_identical(colnames(mat), colnames(srt))
})

test_that("SCEVAN closes only its own devices before restoring the directory", {
  srt <- make_cnv_seurat()
  wd <- getwd()
  output_dir <- withr::local_tempdir()
  original <- grDevices::dev.list()
  on.exit(
    {
      for (id in rev(setdiff(grDevices::dev.list(), original))) {
        grDevices::dev.off(id)
      }
    },
    add = TRUE
  )
  grDevices::pdf(NULL)
  current <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  grDevices::dev.set(current)
  devices <- grDevices::dev.list()
  fail <- FALSE
  local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(package, name) {
      function(count_mtx) {
        grDevices::pdf("heatmap.pdf")
        graphics::plot.new()
        grDevices::pdf(NULL)
        if (fail) {
          stop("Backend plotting error")
        }
        mock_cnv_backend()
      }
    }
  )
  run <- function() {
    RunCNV(srt, method = "scevan", output_dir = output_dir, verbose = FALSE)
  }
  for (fail in c(FALSE, TRUE)) {
    if (fail) {
      expect_error(run(), "Backend plotting error")
    } else {
      expect_s4_class(run(), "Seurat")
    }
    expect_identical(getwd(), wd)
    expect_identical(grDevices::dev.list(), devices)
    expect_identical(grDevices::dev.cur(), current)
    expect_gt(file.size(file.path(output_dir, "heatmap.pdf")), 0)
  }
})

test_that("isolated SCEVAN preserves caller plots, randomness and backend warnings", {
  skip_if_not_installed("callr")
  withr::local_seed(1753L)
  grDevices::pdf(NULL)
  active <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(active), add = TRUE)
  devices <- grDevices::dev.list()
  backend <- function(fail) {
    grDevices::pdf(NULL)
    grDevices::dev.off()
    if (fail) {
      stop("Subprocess failed")
    }
    warning("Subprocess warning")
    list(pid = Sys.getpid(), draw = stats::runif(2L))
  }
  environment(backend) <- baseenv()
  call <- function(fail) {
    cnv_scevan_isolated(backend, list(fail = fail, extra = 1), FALSE)
  }
  expected <- stats::runif(2L)
  set.seed(1753L)
  expect_warning(result <- call(FALSE), "Subprocess warning")
  expect_false(identical(result$pid, Sys.getpid()))
  expect_identical(result$draw, expected)
  expect_error(call(TRUE), "Subprocess failed")
  expect_identical(grDevices::dev.list(), devices)
  expect_identical(grDevices::dev.cur(), active)
})

test_that("SCEVAN receives selected references without changing automatic selection", {
  srt <- make_cnv_seurat()
  received <- list()
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(package, name) {
      expect_identical(package, "SCEVAN")
      expect_identical(name, "pipelineCNA")
      function(count_mtx, norm_cell = NULL) {
        received[[length(received) + 1L]] <<- list(
          missing(norm_cell),
          norm_cell
        )
        mock_cnv_backend()
      }
    }
  )

  wd <- getwd()
  output_dir <- withr::local_tempdir()
  for (args in list(
    list(),
    list(reference.by = "celltype", reference = "Normal"),
    list(reference.by = "celltype", reference = "Tumor"),
    list(reference.by = "celltype", reference = "Normal", norm_cell = "Cell3"),
    list(reference.by = "celltype", reference = "Normal", norm_cell = NULL)
  )) {
    do.call(
      RunCNV,
      c(
        list(srt, method = "scevan", output_dir = output_dir, verbose = FALSE),
        args
      )
    )
    expect_identical(getwd(), wd)
  }
  expect_identical(
    received,
    list(
      list(TRUE, NULL),
      list(FALSE, "Cell2"),
      list(FALSE, c("Cell1", "Cell3")),
      list(FALSE, "Cell3"),
      list(TRUE, NULL)
    )
  )
})

test_that("SCEVAN scopes nested Windows workers to the requested budget", {
  testthat::local_mocked_bindings(
    is_windows = function() TRUE,
    check_r = function(...) TRUE,
    get_namespace_fun = function(...) {
      function(count_mtx, par_cores) {
        expect_s4_class(count_mtx, "dgCMatrix")
        expect_identical(getOption("cl.cores"), 2L)
        stop("backend failure")
      }
    }
  )
  old <- options(cl.cores = NULL)
  on.exit(options(old), add = TRUE)
  x <- cnv_get_counts(make_cnv_seurat(), "RNA", "counts")
  expect_error(cnv_run_scevan(x, par_cores = 2L), "backend failure")
  expect_null(getOption("cl.cores"))
  options(cl.cores = 2L)
  expect_error(cnv_run_scevan(x, par_cores = 3L), "backend failure")
  expect_identical(getOption("cl.cores"), 2L)
})

test_that("RunCNV validates reference and gene-order requirements before backend work", {
  srt <- make_cnv_seurat()
  gene_order <- data.frame(
    gene = rownames(srt),
    chr = "chr1",
    start = seq_len(nrow(srt)) * 100,
    end = seq_len(nrow(srt)) * 100 + 99
  )
  testthat::local_mocked_bindings(
    cnv_run_model = function(...) stop("backend should not run")
  )
  expect_error(
    RunCNV(srt, method = "missing_method", verbose = FALSE),
    "method"
  )
  expect_error(
    RunCNV(srt, method = "numbat", verbose = FALSE),
    "allele_counts"
  )
  expect_error(
    RunCNV(
      srt,
      method = "numbat",
      allele_counts = data.frame(cell = colnames(srt)),
      verbose = FALSE
    ),
    "reference_counts"
  )
  expect_error(
    RunCNV(srt, method = "fastCNV", verbose = FALSE),
    "reference.by"
  )
  expect_error(
    RunCNV(
      srt,
      method = "infercnv",
      reference.by = "celltype",
      reference = "Normal",
      verbose = FALSE
    ),
    "gene_order"
  )
  expect_error(
    RunCNV(
      srt,
      method = "fastCNV",
      reference.by = "celltype",
      reference = "Absent",
      verbose = FALSE
    ),
    "No reference cells"
  )
})

test_that("RunCNV accepts common method aliases", {
  srt <- make_cnv_seurat()
  gene_order <- data.frame(
    gene = rownames(srt),
    chr = "chr1",
    start = seq_len(nrow(srt)) * 100,
    end = seq_len(nrow(srt)) * 100 + 99
  )
  seen <- character()
  testthat::local_mocked_bindings(
    cnv_run_model = function(method, ...) {
      seen <<- c(seen, method)
      mock_cnv_backend()
    }
  )

  RunCNV(
    srt,
    method = "fastcnv",
    reference.by = "celltype",
    reference = "Normal",
    verbose = FALSE
  )
  RunCNV(srt, method = "SCEVAN", verbose = FALSE)
  RunCNV(
    srt,
    method = "Numbat",
    allele_counts = data.frame(cell = colnames(srt)),
    reference_counts = matrix(
      1,
      nrow = nrow(srt),
      ncol = 1,
      dimnames = list(rownames(srt), "ref")
    ),
    verbose = FALSE
  )

  expect_equal(seen, c("fastCNV", "scevan", "numbat"))
})

test_that("RunCNV keeps method-specific metadata across multiple methods", {
  srt <- make_cnv_seurat()
  testthat::local_mocked_bindings(
    cnv_run_model = function(method, ...) {
      out <- mock_cnv_backend()
      if (identical(method, "scevan")) {
        out$cell_info$prediction <- c("normal", "malignant")
        out$cell_info$cluster <- c("S0", "S1")
      }
      out
    }
  )

  out <- RunCNV(srt, method = "copykat", verbose = FALSE)
  out <- RunCNV(out, method = "scevan", verbose = FALSE)

  expect_identical(out@tools$CNV$active_method, "scevan")
  expect_true(all(c("copykat", "scevan") %in% names(out@tools$CNV$methods)))
  expect_equal(
    unname(out$CNV_copykat_prediction),
    c("aneuploid", "diploid", NA)
  )
  expect_equal(unname(out$CNV_scevan_prediction), c("malignant", "normal", NA))
  expect_equal(unname(out$CNV_prediction), c("malignant", "normal", NA))
})

test_that("RunCNV supports gene-order files and store_matrix = FALSE", {
  srt <- make_cnv_seurat()
  gene_order <- data.frame(
    gene = rownames(srt),
    chr = "chr1",
    start = seq_len(nrow(srt)) * 100,
    end = seq_len(nrow(srt)) * 100 + 99
  )
  gene_file <- tempfile(fileext = ".tsv")
  utils::write.table(
    gene_order,
    gene_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  testthat::local_mocked_bindings(
    cnv_run_model = function(method, gene_order, ...) {
      expect_identical(method, "infercnv")
      expect_equal(colnames(gene_order), c("gene", "chr", "start", "end"))
      mock_cnv_backend()
    }
  )
  out <- RunCNV(
    srt,
    method = "infercnv",
    reference.by = "celltype",
    reference = "Normal",
    gene_order = gene_file,
    store_matrix = FALSE,
    verbose = FALSE
  )

  bundle <- out@tools$CNV$methods$infercnv
  expect_null(bundle$cnv_matrix)
  expect_equal(bundle$matrix_dim, c(3, 3))
  expect_equal(
    unname(out$CNV_infercnv_prediction),
    c("aneuploid", "diploid", NA)
  )
  expect_error(CNVPlot(out, plot_type = "heatmap"), "store_matrix")
})

test_that("CNV standardization derives fallback predictions for every backend", {
  cells <- paste0("Cell", 1:3)
  mat <- matrix(
    c(
      0.3,
      0.2,
      0.0,
      0.4,
      0.1,
      0.0
    ),
    nrow = 2,
    dimnames = list(c("seg1", "seg2"), cells)
  )

  for (method in c("copykat", "fastCNV", "scevan", "infercnv", "numbat")) {
    bundle <- cnv_standardize_result(
      result = list(
        cnv_matrix = mat,
        cell_info = data.frame(
          cell = cells,
          prediction = NA_character_,
          stringsAsFactors = FALSE
        )
      ),
      method = method,
      cells = cells,
      features = rownames(mat),
      reference_cells = "Cell2"
    )

    expect_equal(
      unname(bundle$cell_info$prediction),
      c("aneuploid", "diploid", "diploid"),
      info = method
    )
  }
})

test_that("fastCNV extracts genomic scores even with DecontX UMAP present", {
  srt <- make_cnv_seurat()
  mat <- matrix(
    c(-0.2, 0.1, 0.3, 0.5, -0.4, 0.2),
    nrow = 2,
    dimnames = list(c("seg1", "seg2"), colnames(srt))
  )
  fast_obj <- srt
  suppressWarnings({
    fast_obj[["genomicScores"]] <- SeuratObject::CreateAssayObject(data = mat)
  })
  fast_obj@tools$decontX <- list(
    umap = matrix(
      c(8, 2, 3, 1, 4, 6),
      ncol = 2,
      dimnames = list(colnames(srt), c("DecontX_UMAP_1", "DecontX_UMAP_2"))
    )
  )
  fast_obj$CNV_fastCNV_score <- c(0.2, 0.1, 0.6)
  fast_obj$CNV_fastCNV_prediction <- NA_character_
  fast_obj$cnv_clusters <- c("A", "A", "B")

  extracted <- cnv_extract_fastcnv(
    fast_obj,
    cells = colnames(srt),
    reference.by = "celltype",
    reference = "Normal"
  )

  expect_equal(as.matrix(extracted$cnv_matrix), mat)
  expect_equal(extracted$cell_info$score, c(0.2, 0.1, 0.6))
  expect_equal(
    extracted$cell_info$prediction,
    c("aneuploid", "diploid", "aneuploid")
  )
  expect_equal(extracted$cell_info$cluster, c("A", "A", "B"))
})

test_that("RunCNV keeps each sample's genomic scores when fastCNV returns a list", {
  srt <- make_cnv_seurat()
  by_sample <- Seurat::SplitObject(srt, split.by = "sample")
  by_sample$S1[["genomicScores"]] <- SeuratObject::CreateAssayObject(
    counts = Matrix::Matrix(
      c(0, -0.4, 0.2, 0.7),
      nrow = 2,
      sparse = TRUE,
      dimnames = list(c("seg1", "seg2"), c("Cell1", "Cell2"))
    )
  )
  by_sample$S2[["genomicScores"]] <- SeuratObject::CreateAssayObject(
    counts = Matrix::Matrix(
      c(0.8, -0.3),
      nrow = 2,
      sparse = TRUE,
      dimnames = list(c("seg2", "seg3"), "Cell3")
    )
  )
  by_sample$S1$cnv_fraction <- c(0.2, 0.4)
  by_sample$S2$cnv_fraction <- 0.6
  testthat::local_mocked_bindings(
    cnv_run_model = function(srt, store_matrix, ...) {
      extracted <- cnv_extract_fastcnv(
        rev(by_sample),
        cells = colnames(srt),
        store_matrix = store_matrix
      )
      expect_identical(is.null(extracted$cnv_matrix), !store_matrix)
      extracted
    }
  )
  run <- function(store_matrix) {
    out <- RunCNV(
      srt,
      method = "fastCNV",
      sample.by = "sample",
      reference.by = "celltype",
      reference = "Normal",
      store_matrix = store_matrix,
      verbose = FALSE
    )
    out@tools$CNV$methods$fastCNV
  }
  bundle <- run(TRUE)
  expect_identical(
    bundle$cnv_matrix,
    matrix(
      c(-0.4, NA, 0, 0.7, NA, 0.2, 0.8, -0.3, NA),
      nrow = 3,
      dimnames = list(c("seg2", "seg3", "seg1"), colnames(srt))
    )
  )
  expect_identical(bundle$bin_info$bin_id, rownames(bundle$cnv_matrix))
  expect_identical(bundle$cell_info$score, c(0.2, 0.4, 0.6))
  compact <- run(FALSE)
  expect_null(compact$cnv_matrix)
  expect_identical(compact$matrix_dim, dim(bundle$cnv_matrix))
  expect_identical(compact$bin_info, bundle$bin_info)
  expect_identical(compact$cell_info, bundle$cell_info)
})

test_that("fastCNV reports a missing genomicScores assay instead of using a tool matrix", {
  srt <- make_cnv_seurat()
  srt@tools$decontX <- list(umap = SeuratObject::Embeddings(srt[["umap"]]))

  expect_error(cnv_extract_fastcnv(srt, cells = colnames(srt)), "genomicScores")
})

test_that("fastCNV runner skips expensive upstream preparation by default", {
  srt <- make_cnv_seurat()
  mat <- matrix(
    c(-0.2, 0.1, 0.3, 0.5, -0.4, 0.2),
    nrow = 2,
    dimnames = list(c("seg1", "seg2"), colnames(srt))
  )
  fast_obj <- srt
  suppressWarnings({
    fast_obj[["genomicScores"]] <- SeuratObject::CreateAssayObject(data = mat)
  })
  fast_obj$cnv_fraction <- c(0.2, 0.1, 0.6)
  out_dir <- tempfile("fastcnv_")

  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    cnv_attach_package_data = function(package) {
      expect_identical(package, "fastCNV")
      FALSE
    },
    get_namespace_fun = function(package, name) {
      expect_identical(package, "fastCNV")
      expect_identical(name, "fastCNV")
      function(
        seuratObj,
        sampleName,
        referenceVar,
        referenceLabel,
        assay,
        prepareCounts,
        doPlot,
        savePath
      ) {
        expect_s4_class(seuratObj, "Seurat")
        expect_identical(sampleName, "scop_cnv")
        expect_identical(referenceVar, "celltype")
        expect_identical(referenceLabel, "Normal")
        expect_identical(assay, "RNA")
        expect_false(prepareCounts)
        expect_false(doPlot)
        expect_identical(savePath, out_dir)
        fast_obj
      }
    }
  )

  extracted <- cnv_run_fastcnv(
    srt = srt,
    assay = "RNA",
    layer = "counts",
    reference.by = "celltype",
    reference = "Normal",
    genome = "hg38",
    output_dir = out_dir,
    verbose = FALSE
  )

  expect_equal(
    extracted$cell_info$prediction,
    c("aneuploid", "diploid", "aneuploid")
  )
})

test_that("RunCNV saves infercnv coordinates in matrix row order", {
  srt <- make_cnv_seurat()
  gene_order <- data.frame(
    gene = c("Gene4", "Gene2", "Gene3", "Gene1"),
    chr = c("chr2", "chr1", "chr2", "chr1"),
    start = c(400, 200, 300, 100),
    end = c(499, 299, 399, 199)
  )
  mat <- matrix(
    c(0.99, 1.2, 0.81, 0.96, 1.1, 0.85, 1.01, 1.3, 0.86),
    nrow = 3,
    dimnames = list(c("Gene3", "Gene1", "unmatched"), colnames(srt))
  )
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(package, name) {
      if (identical(name, "CreateInfercnvObject")) {
        return(function(...) list())
      }
      function(...) mat
    }
  )

  expect_warning(
    out <- RunCNV(
      srt,
      method = "infercnv",
      reference.by = "celltype",
      reference = "Normal",
      gene_order = gene_order,
      verbose = FALSE
    ),
    "infercnv upstream README"
  )
  bundle <- out@tools$CNV$methods$infercnv

  expect_identical(bundle$cnv_matrix, mat)
  expect_identical(bundle$bin_info$gene, rownames(mat))
  expect_identical(bundle$bin_info$chr, c("chr2", "chr1", NA_character_))
  expect_identical(bundle$bin_info$start, c(300, 100, NA_real_))
  expect_identical(bundle$bin_info$end, c(399, 199, NA_real_))
})

test_that("infercnv runner avoids subclusters by default and filters passthrough arguments", {
  srt <- make_cnv_seurat()
  counts <- cnv_get_counts(srt, assay = "RNA", layer = "counts")
  gene_order <- data.frame(
    gene = rownames(srt),
    chr = "chr1",
    start = seq_len(nrow(srt)) * 100,
    end = seq_len(nrow(srt)) * 100 + 99
  )
  out_dir <- tempfile("infercnv_")

  testthat::local_mocked_bindings(
    check_r = function(package, ...) {
      expect_identical(package, "broadinstitute/infercnv")
      TRUE
    },
    get_namespace_fun = function(package, name) {
      expect_identical(package, "infercnv")
      if (identical(name, "CreateInfercnvObject")) {
        return(function(
          raw_counts_matrix,
          annotations_file,
          delim,
          gene_order_file,
          ref_group_names
        ) {
          expect_s4_class(raw_counts_matrix, "dgCMatrix")
          expect_equal(delim, "\t")
          expect_equal(ref_group_names, "reference")
          annotations <- utils::read.delim(annotations_file, header = FALSE)
          expect_equal(
            annotations[[2]],
            c("observation", "reference", "observation")
          )
          genes <- utils::read.delim(gene_order_file, header = FALSE)
          expect_equal(nrow(genes), nrow(gene_order))
          list(cells = colnames(raw_counts_matrix))
        })
      }
      if (identical(name, "run")) {
        return(function(
          infercnv_obj,
          cutoff,
          out_dir,
          cluster_by_groups,
          cluster_references,
          denoise,
          HMM,
          analysis_mode,
          tumor_subcluster_partition_method,
          plot_steps,
          resume_mode,
          no_plot,
          no_prelim_plot,
          save_rds,
          save_final_rds,
          plot_probabilities,
          write_expr_matrix,
          write_phylo,
          inspect_subclusters,
          num_threads
        ) {
          expect_equal(cutoff, 0.1)
          expect_true(dir.exists(out_dir))
          expect_false(cluster_by_groups)
          expect_false(cluster_references)
          expect_false(denoise)
          expect_false(HMM)
          expect_identical(analysis_mode, "samples")
          expect_identical(tumor_subcluster_partition_method, "qnorm")
          expect_false(plot_steps)
          expect_false(resume_mode)
          expect_true(no_plot)
          expect_true(no_prelim_plot)
          expect_false(save_rds)
          expect_false(save_final_rds)
          expect_false(plot_probabilities)
          expect_false(write_expr_matrix)
          expect_false(write_phylo)
          expect_false(inspect_subclusters)
          expect_true(is.numeric(num_threads))
          expect_true(num_threads >= 1)
          matrix(
            c(0.2, 0.1, 0, 0, 0.4, 0.3),
            nrow = 2,
            dimnames = list(c("seg1", "seg2"), infercnv_obj$cells)
          )
        })
      }
      stop(name)
    }
  )

  expect_warning(
    extracted <- cnv_run_infercnv(
      counts = counts,
      reference.by = "celltype",
      reference = "Normal",
      reference_cells = "Cell2",
      gene_order = gene_order,
      output_dir = out_dir,
      verbose = FALSE,
      layer = "data",
      assay = "RNA"
    ),
    "infercnv upstream README"
  )

  expect_equal(dim(extracted$cnv_matrix), c(2, 3))
  expect_identical(colnames(extracted$cnv_matrix), colnames(srt))
})

test_that("backend argument filtering drops unsupported named arguments", {
  out <- cnv_call_fun(
    function(a, b, ...) {
      list(a = a, b = b, passthrough = list(...))
    },
    list(a = 1, b = 2, layer = "counts", assay = "RNA")
  )

  expect_equal(out$a, 1)
  expect_equal(out$b, 2)
  expect_equal(out$passthrough, list())
})

test_that("SCEVAN extraction reads CNA RData output and cell assignments", {
  srt <- make_cnv_seurat()
  out_dir <- tempfile("scevan_")
  dir.create(file.path(out_dir, "output"), recursive = TRUE)
  CNA_mtx_relat <- matrix(
    c(-0.3, 0.2, 0.4, 0.1, -0.2, 0.5),
    nrow = 2,
    dimnames = list(c("seg1", "seg2"), colnames(srt))
  )
  save(
    CNA_mtx_relat,
    file = file.path(out_dir, "output", "scop_cnv_CNAmtx.RData")
  )
  count_mtx_annot <- data.frame(
    seqnames = c("chr1", "chr2"),
    start = c(1, 101),
    end = c(100, 200),
    gene = c("Gene1", "Gene2"),
    row.names = rownames(CNA_mtx_relat)
  )
  save(
    count_mtx_annot,
    file = file.path(out_dir, "output", "scop_cnv_count_mtx_annot.RData")
  )
  backend_result <- data.frame(
    cell.assignment = c("malignant", "normal", "malignant"),
    subclone = c("S1", NA, "S2"),
    row.names = colnames(srt)
  )

  extracted <- cnv_extract_scevan(
    result = backend_result,
    cells = colnames(srt),
    sample = "scop_cnv",
    output_dir = out_dir
  )

  expect_equal(dim(extracted$cnv_matrix), c(2, 3))
  expect_equal(extracted$bin_info$chr, c("chr1", "chr2"))
  expect_equal(
    extracted$cell_info$prediction,
    c("malignant", "normal", "malignant")
  )
  expect_equal(extracted$cell_info$cluster, c("S1", NA, "S2"))
})

test_that("Numbat extraction keeps posterior and clone tables in the same completed iteration", {
  cells <- paste0("Cell", 1:3)
  out_dir <- tempfile("numbat_")
  dir.create(out_dir)
  joint_post <- data.frame(
    cell = rep(cells, each = 2),
    seg = rep(c("seg1", "seg2"), times = 3),
    cnv_state_post = c("amp", "neu", "del", "neu", "amp", "del"),
    p_cnv = c(0.8, 0, 0.6, 0, 0.4, 0.9),
    CHROM = rep(c("1", "2"), times = 3),
    seg_start = rep(c(1, 101), times = 3),
    seg_end = rep(c(100, 200), times = 3)
  )
  clone_post <- data.frame(
    cell = cells,
    compartment_opt = c("tumor", "normal", "tumor"),
    clone_opt = c("clone1", "normal", "clone2"),
    p_cnv = c(0.8, 0.1, 0.9)
  )
  tables <- list(joint_post = joint_post, clone_post = clone_post)
  write_iteration <- function(tables, i, time) {
    for (kind in names(tables)) {
      path <- file.path(out_dir, paste0(kind, "_", i, ".tsv"))
      utils::write.table(
        tables[[kind]],
        path,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
      )
      Sys.setFileTime(path, time)
    }
  }
  timestamp <- as.POSIXct("2025-01-01", tz = "UTC")
  earlier <- list(
    joint_post = transform(joint_post, p_cnv = 0.1),
    clone_post = transform(clone_post, compartment_opt = "normal"),
    segs_consensus = data.frame(seg = "older")
  )
  write_iteration(earlier, 2L, timestamp)
  write_iteration(
    c(tables, list(segs_consensus = data.frame(seg = "seg1"))),
    10L,
    timestamp
  )
  write_iteration(
    list(
      joint_post = transform(joint_post, p_cnv = 0.99),
      segs_consensus = data.frame(seg = "incomplete")
    ),
    11L,
    timestamp + 60
  )
  loaded <- cnv_read_numbat_output(out_dir)
  expect_identical(
    basename(loaded$files),
    c("joint_post_10.tsv", "clone_post_10.tsv", "segs_consensus_10.tsv")
  )
  extracted <- cnv_extract_numbat(
    result = 0,
    cells = cells,
    output_dir = out_dir
  )

  expect_equal(dim(extracted$cnv_matrix), c(2, 3))
  expect_equal(extracted$cnv_matrix["seg1", "Cell1"], 0.8)
  expect_equal(extracted$cnv_matrix["seg1", "Cell2"], -0.6)
  expect_equal(extracted$bin_info$chr, c("1", "2"))
  expect_equal(extracted$cell_info$prediction, c("tumor", "normal", "tumor"))
  expect_equal(extracted$cell_info$cluster, c("clone1", "normal", "clone2"))
})

test_that("fastCNV rejects unsupported mouse genome before backend execution", {
  srt <- make_cnv_seurat()
  testthat::local_mocked_bindings(
    check_r = function(...) stop("dependency installation should not run")
  )
  expect_error(
    cnv_run_fastcnv(
      srt = srt,
      assay = "RNA",
      layer = "counts",
      reference.by = "celltype",
      reference = "Normal",
      genome = "mm10"
    ),
    "human data only"
  )
})

test_that("CNVPlot centers infercnv colors on one and preserves the original matrix", {
  testthat::skip_if_not_installed("ComplexHeatmap")
  testthat::skip_if_not_installed("circlize")
  srt <- make_cnv_seurat()
  mat <- matrix(
    c(0.6, 0.75, 1, 1.25, 1.5, 2),
    nrow = 2,
    dimnames = list(c("Gene1", "Gene2"), colnames(srt))
  )
  srt@tools$CNV <- list(
    active_method = "infercnv",
    methods = list(infercnv = list(method = "infercnv", cnv_matrix = mat))
  )
  colors <- c("#2166AC", "#FFFFFF", "#B2182B")

  ht <- CNVPlot(srt, heatmap_palcolor = colors, cluster_columns = FALSE)
  expect_equal(ht@matrix, t(mat))
  mapped <- ht@matrix_color_mapping@col_fun(c(0.5, 0.75, 1, 1.25, 1.5))
  expect_equal(
    mapped[c(1, 2, 4, 5)],
    c("#2166ACFF", "#2166ACFF", "#B2182BFF", "#B2182BFF")
  )
  expect_true(all(grDevices::col2rgb(mapped[3]) >= 245))
  expect_equal(ht@matrix_legend_param$at, c(0.75, 1, 1.25))
  expect_identical(ht@matrix_legend_param$border, "grey55")
  expect_true(ht@matrix_param$border)
  expect_identical(ht@matrix_param$border_gp$col, "grey55")
  expect_false(CNVPlot(srt, border = FALSE)@matrix_param$border)
  custom_legend <- CNVPlot(
    srt,
    cluster_columns = FALSE,
    heatmap_legend_param = list(
      direction = "horizontal",
      legend_width = grid::unit(42, "mm"),
      border = FALSE
    )
  )
  expect_equal(
    custom_legend@matrix_legend_param$legend_width,
    grid::unit(42, "mm")
  )
  expect_false(custom_legend@matrix_legend_param$border)

  custom <- CNVPlot(
    srt,
    heatmap_limits = c(0.9, 1.4),
    heatmap_palcolor = colors,
    cluster_columns = FALSE
  )
  expect_equal(custom@matrix, t(mat))
  expect_equal(
    custom@matrix_color_mapping@col_fun(c(0.8, 1, 1.5)),
    c("#2166ACFF", mapped[3], "#B2182BFF")
  )
  expect_equal(custom@matrix_legend_param$at, c(0.9, 1, 1.4))

  two_colors <- CNVPlot(
    srt,
    heatmap_limits = c(0.9, 1.4),
    heatmap_palcolor = colors[c(1, 3)]
  )
  two_colors_symmetric <- CNVPlot(srt, heatmap_palcolor = colors[c(1, 3)])
  expect_equal(
    two_colors@matrix_color_mapping@col_fun(1),
    two_colors_symmetric@matrix_color_mapping@col_fun(1)
  )
  expect_error(CNVPlot(srt, heatmap_limits = c(0.6, 0.8)), "heatmap_limits")
  expect_error(CNVPlot(srt, heatmap_limits = c(NA, 1.4)), "heatmap_limits")
})

test_that("CNVPlot preserves chromosome and cell order in the returned matrix", {
  testthat::skip_if_not_installed("ComplexHeatmap")
  testthat::skip_if_not_installed("circlize")
  srt <- make_cnv_seurat()
  srt$group <- factor(
    c("Tumor", "Reference", "Tumor"),
    levels = c("Reference", "Tumor")
  )
  mat <- matrix(
    c(1.4, 0.7, 0.8, 1.3, 1, 0.65, 1.05, 1.2, 1.1),
    nrow = 3,
    dimnames = list(c("gene3", "gene2", "gene1"), colnames(srt))
  )
  bins <- data.frame(chr = c("chr2", "chr1", "chr1"), start = c(30, 20, 10))
  srt@tools$CNV <- list(
    active_method = "infercnv",
    methods = list(
      infercnv = list(method = "infercnv", cnv_matrix = mat, bin_info = bins)
    )
  )

  paper <- CNVPlot(srt, group.by = "group", title = "", use_raster = FALSE)
  expect_true(paper@left_annotation@anno_list$group@fun@var_env$border)
  expect_equal(paper@matrix, t(mat[c(3, 2, 1), c(2, 1, 3)]))
  srt@tools$CNV$methods$infercnv$parameters <- list(group.by = "group")
  saved <- CNVPlot(srt)
  expect_equal(saved@matrix, paper@matrix)
  expect_equal(
    saved@left_annotation@anno_list$group@legend_param$title,
    "group"
  )
  srt$sample_id <- factor(c("A", "B", "C"))
  explicit <- CNVPlot(srt, group.by = "sample_id")
  expect_equal(explicit@matrix, t(mat[c(3, 2, 1), ]))
  srt@tools$CNV$methods$infercnv$parameters$group.by <- "missing"
  expect_equal(CNVPlot(srt)@matrix, explicit@matrix)
  expect_equal(srt@tools$CNV$methods$infercnv$cnv_matrix, mat)
})

test_that("CNVPlot automatic display limits use the native midpoint and retain scores", {
  testthat::skip_if_not_installed("ComplexHeatmap")
  testthat::skip_if_not_installed("circlize")
  srt <- make_cnv_seurat()
  mat <- matrix(
    c(0.88, 0.97, 1.04, 1.12, 1.2, 2),
    nrow = 2,
    dimnames = list(c("gene1", "gene2"), colnames(srt))
  )
  srt@tools$CNV <- list(
    active_method = "infercnv",
    methods = list(infercnv = list(method = "infercnv", cnv_matrix = mat))
  )

  span <- as.double(stats::quantile(abs(mat - 1), 0.95))
  auto <- CNVPlot(srt, heatmap_limits = "auto")
  expect_equal(auto@matrix_legend_param$at, 1 + c(-span, 0, span))
  expect_equal(auto@matrix, t(mat))
  manual <- CNVPlot(srt, heatmap_limits = c(0.7, 1.8))
  expect_equal(manual@matrix_legend_param$at, c(0.7, 1, 1.8))
  expect_equal(manual@matrix, auto@matrix)

  srt@tools$CNV$methods$infercnv$cnv_matrix[,] <- 1
  constant <- CNVPlot(srt, heatmap_limits = "auto")
  expect_equal(constant@matrix_legend_param$at, c(0.75, 1, 1.25))
  expect_error(CNVPlot(srt, heatmap_limits = "unknown"), "heatmap_limits")
})

test_that("CNVPlot labels native fastCNV windows with missing coordinates", {
  testthat::skip_if_not_installed("ComplexHeatmap")
  testthat::skip_if_not_installed("circlize")
  srt <- make_cnv_seurat()
  mat <- matrix(
    seq_len(9) / 10,
    nrow = 3,
    dimnames = list(c("2.p1", "1.p1", "1.q1"), colnames(srt))
  )
  srt@tools$CNV <- list(
    active_method = "fastCNV",
    methods = list(
      fastCNV = list(
        method = "fastCNV",
        cnv_matrix = mat,
        bin_info = data.frame(
          chr = rep(NA_character_, nrow(mat)),
          start = NA_real_
        )
      )
    )
  )

  paper <- CNVPlot(srt)
  expect_equal(paper@matrix, t(mat[c(2, 3, 1), ]))
  expect_s4_class(paper@top_annotation, "HeatmapAnnotation")
  expect_true(all(is.na(srt@tools$CNV$methods$fastCNV$bin_info$chr)))
})

test_that("compact CNV scoring keeps cell order, implicit zeros and missing values", {
  cells <- c("x", "absent", "y", "z")
  x <- matrix(
    c(NA, NA, NA, -2, 0, 1, 2, NA, 0),
    nrow = 3,
    dimnames = list(paste0("bin", 1:3), c("y", "z", "x"))
  )
  for (input in list(
    x,
    t(x),
    Matrix::Matrix(x, sparse = TRUE),
    as.data.frame(x)
  )) {
    result <- list(cnv_matrix = input)
    full <- cnv_standardize_result(result, "scevan", cells, NULL)
    compact <- cnv_standardize_result(
      result,
      "scevan",
      cells,
      NULL,
      store_matrix = FALSE
    )
    expect_identical(compact$matrix_dim, c(3L, 4L))
    expect_identical(compact$cell_info$score, c(1, NA, NA, 1))
    expect_identical(compact$cell_info, full$cell_info)
    expect_identical(compact$bin_info, full$bin_info)
    expect_null(compact$cnv_matrix)
  }
  mat <- Matrix::sparseMatrix(
    i = c(1, 2),
    j = c(1, 1025),
    x = c(-2, NA),
    dims = c(1024, 1025)
  )
  expect_equal(cnv_mean_abs(mat), colMeans(abs(as.matrix(mat)), na.rm = TRUE))
})

test_that("fastCNV without native scores summarizes each partial matrix independently", {
  cells <- c("b", "a", "missing")
  parts <- lapply(c("a", "b"), function(id) {
    bins <- if (id == "a") c("one", "two") else "two"
    x <- matrix(seq_along(bins), dimnames = list(bins, id))
    list(
      cnv_matrix = x,
      bin_info = data.frame(bin_id = bins),
      cell_info = data.frame(cell = id)
    )
  })
  compact <- cnv_combine_extracted_results(
    parts,
    cells,
    "fastCNV",
    store_matrix = FALSE
  )
  expect_null(compact$cnv_matrix)
  out <- cnv_standardize_result(
    compact,
    "fastCNV",
    cells,
    NULL,
    store_matrix = FALSE
  )
  expect_identical(out$cell_info$score, c(1, 1.5, NA))
  expect_identical(out$matrix_dim, c(2L, 3L))
})

test_that("Numbat aggregates duplicate segment and cell pairs in both storage modes", {
  cells <- c("a", "b", "c")
  posterior <- data.frame(
    cell = c("b", "a", "a", "a"),
    seg = c("s1", "s2", "s2", "s1"),
    cnv_state_post = c("del", "amp", "amp", "neu"),
    p_cnv = c(0.5, 0.4, 0.8, 0.1)
  )
  extract <- function(store) {
    x <- cnv_extract_numbat(
      list(joint_post = posterior),
      cells,
      store_matrix = store
    )
    expect_identical(is.null(x$cnv_matrix), !store)
    cnv_standardize_result(x, "numbat", cells, NULL, store_matrix = store)
  }
  full <- extract(TRUE)
  compact <- extract(FALSE)
  expect_equal(full$cnv_matrix["s2", "a"], 0.6)
  expect_equal(compact$cell_info$score, c(0.3, 0.5, NA))
  expect_identical(compact$cell_info, full$cell_info)
  expect_identical(compact$bin_info, full$bin_info)
})

test_that("CNVPlot samples by group or averages all cells before drawing", {
  testthat::skip_if_not_installed("ComplexHeatmap")
  testthat::skip_if_not_installed("circlize")
  srt <- make_cnv_seurat()
  x <- matrix(
    c(0, NA, 2, 1, 3, NA),
    nrow = 2,
    dimnames = list(c("seg1", "seg2"), colnames(srt))
  )
  srt@tools$CNV <- list(
    active_method = "fastCNV",
    methods = list(
      fastCNV = list(
        method = "fastCNV",
        cnv_matrix = Matrix::Matrix(x, sparse = TRUE)
      )
    )
  )
  set.seed(892)
  seed <- .Random.seed
  ht <- CNVPlot(srt, sample_by = "sample", max_cells = 2)
  expect_identical(.Random.seed, seed)
  expect_true("Cell3" %in% rownames(ht@matrix))
  expect_identical(length(unique(rownames(ht@matrix))), 2L)
  expect_error(CNVPlot(srt, sample_by = "sample", max_cells = 1), "max_cells")
  means <- CNVPlot(srt, aggregate_by = "sample", max_cells = 1)
  expect_identical(
    means@matrix,
    matrix(c(1, 3, 1, NA), 2, dimnames = list(c("S1", "S2"), rownames(x)))
  )
  expect_error(
    CNVPlot(srt, aggregate_by = "sample", sample_by = "sample"),
    "aggregate_by"
  )
  tree <- CNVPlot(
    srt,
    plot_type = "tree",
    cluster_tree_by = "cell",
    max_cells = 2
  )
  expect_length(tree$labels, 2L)
})

test_that("CNV cluster trees use the same per-window means as aggregate", {
  x <- matrix(
    seq_len(24),
    nrow = 4,
    dimnames = list(paste0("g", 1:4), letters[1:6])
  )
  x[2, 1:2] <- NA
  labels <- c("b", "b", "a", "c", "a", "c")
  bundle <- list(
    cnv_matrix = x,
    cell_info = data.frame(cell = colnames(x), cluster = labels)
  )
  expected <- stats::aggregate(t(x), list(cluster = labels), mean, na.rm = TRUE)
  mat <- as.matrix(expected[, -1])
  rownames(mat) <- expected$cluster
  mat[!is.finite(mat)] <- 0
  tree <- cnv_plot_tree(bundle)
  ref <- stats::hclust(stats::dist(mat), method = "ward.D2")
  expect_equal(tree$height, ref$height)
  expect_identical(tree$merge, ref$merge)
  expect_identical(tree$labels, ref$labels)
})

test_that("blocked CNV correlation distances follow dist order across partial tiles", {
  x <- matrix(sin(seq_len(77)), 7, dimnames = list(NULL, letters[1:11]))
  expected <- stats::as.dist(1 - stats::cor(x, use = "pairwise.complete.obs"))
  for (size in c(1L, 3L, 5L, 11L)) {
    actual <- cnv_correlation_dist(x, block_size = size)
    expect_equal(as.matrix(actual), as.matrix(expected), tolerance = 1e-12)
    expect_identical(attr(actual, "Labels"), colnames(x))
  }
})

test_that("CopyKAT drops empty genes only when detection filtering will run", {
  x <- Matrix::sparseMatrix(
    i = c(1, 2, 1, 2),
    j = c(1, 2, 3, 3),
    x = 1,
    dims = c(3, 3),
    dimnames = list(c("a", "b", "empty"), letters[4:6])
  )
  seen <- NULL
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    cnv_attach_package_data = function(...) FALSE,
    get_namespace_fun = function(...) {
      function(rawmat, LOW.DR = 0.05, min.gene.per.cell = 1) {
        seen <<- rawmat
        list(CNAmat = rawmat)
      }
    }
  )
  invisible(cnv_run_copykat(x, verbose = FALSE))
  expect_identical(seen, as.matrix(x[1:2, ]))
  invisible(cnv_run_copykat(x, LOW.DR = 1, verbose = FALSE))
  expect_identical(seen, as.matrix(x))
  invisible(cnv_run_copykat(x, LOW.DR = -1, verbose = FALSE))
  expect_identical(seen, as.matrix(x))
})

test_that("CNV fallback scores agree with dense colMeans without expanding sparse columns", {
  x <- matrix(
    c(NA, NaN, NA, 0, -3, 0, 1e308, -1e308, NA, -Inf, 0, 1),
    nrow = 3L
  )
  expected <- colMeans(abs(x), na.rm = TRUE)
  expect_identical(cnv_mean_abs(x), expected)
  sparse <- methods::as(Matrix::Matrix(x, sparse = TRUE), "dgCMatrix")
  expect_identical(cnv_mean_abs(sparse), expected)
  expect_identical(cnv_mean_abs(as.data.frame(x)), expected)
  expect_error(cnv_abs_scores_cpp(1, 3L, 1L, c(0L, 2L)), "dimensions")
  expect_error(cnv_abs_scores_cpp(c(1, 2), 1L, 2L, c(0L, 2L, 2L)), "offsets")
})

test_that("RunCNV checks the selected layer before running an inference method", {
  srt <- make_cnv_seurat()
  testthat::local_mocked_bindings(
    cnv_run_model = function(...) stop("unexpected inference"),
    GetAssayData5 = function(...) {
      matrix(1, 2, 2, dimnames = list(c("a", "b"), c("Cell1", "Cell3")))
    }
  )
  expect_error(RunCNV(srt, method = "fastCNV", layer = "data"), "counts")
  expect_error(RunCNV(srt, method = "copykat", genome = "hg19"), "hg19")
  for (bad in list(c("one", "", "two"), c("one", NA, "one"), rep(" ", 3L))) {
    srt$batch <- bad
    expect_error(cnv_fastcnv_sample_input(srt, "batch"), "sample.by")
  }
  order <- data.frame(gene = c("a", "b"), chr = "1", start = 1:2, end = 2:3)
  expect_error(
    RunCNV(
      srt,
      method = "infercnv",
      gene_order = order,
      reference.by = "celltype",
      reference = "Normal"
    ),
    "reference cells"
  )
  expect_error(
    RunCNV(
      srt,
      method = "infercnv",
      gene_order = order,
      reference.by = "celltype",
      reference = "Tumor"
    ),
    "observation cells"
  )
})

test_that("fastCNV reruns use current scores and restore session state on exit", {
  srt <- make_cnv_seurat()
  srt$CNV_fastCNV_score <- -1
  srt$CNV_prediction <- "previous"
  srt$CNV_fastCNV_cluster <- "previous"
  srt$cnv_clusters <- "stale"
  fail <- FALSE
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    cnv_attach_package_data = function(...) FALSE,
    get_namespace_fun = function(pkg, fun) {
      expect_identical(c(pkg, fun), c("fastCNV", "fastCNV"))
      function(seuratObj, getCNVClusters, pooledReference) {
        set.seed(99)
        options(future.globals.maxSize = 1024)
        if (fail) {
          stop("native error")
        }
        seuratObj$cnv_fraction <- c(0.8, 0.1, 0.2)
        mat <- Matrix::Matrix(
          1:6,
          nrow = 2,
          sparse = TRUE,
          dimnames = list(c("seg1", "seg2"), colnames(seuratObj))
        )
        seuratObj[["genomicScores"]] <- SeuratObject::CreateAssayObject(
          counts = mat
        )
        seuratObj
      }
    }
  )
  old <- options(future.globals.maxSize = NULL)
  on.exit(options(old), add = TRUE)
  run <- function() {
    RunCNV(
      srt,
      method = "fastCNV",
      reference.by = "celltype",
      reference = "Normal",
      getCNVClusters = FALSE,
      pooledReference = FALSE,
      verbose = FALSE
    )
  }
  set.seed(31)
  before <- .Random.seed
  out <- run()
  expect_identical(.Random.seed, before)
  expect_null(getOption("future.globals.maxSize"))
  expect_identical(unname(out$CNV_score), c(0.8, 0.1, 0.2))
  expect_identical(
    unname(out$CNV_prediction),
    c("aneuploid", "diploid", "aneuploid")
  )
  expect_true(all(is.na(out$CNV_cluster)))
  expect_false(out@tools$CNV$methods$fastCNV$parameters$pooledReference)
  fail <- TRUE
  options(future.globals.maxSize = 9876)
  expect_error(run(), "native error")
  expect_identical(.Random.seed, before)
  expect_identical(getOption("future.globals.maxSize"), 9876)
})
