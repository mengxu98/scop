cnv_require_native_packages <- function(packages) {
  available <- check_r(packages, install = FALSE, verbose = FALSE)
  missing <- names(available)[!vapply(available, isTRUE, logical(1))]
  if (length(missing)) {
    skip(paste(
      "Missing CNV test dependencies:",
      paste(missing, collapse = ", ")
    ))
  }
}

cnv_real_breast_inputs <- function() {
  utils::data("exp.rawdata", package = "copykat", envir = environment())
  counts <- as.matrix(exp.rawdata)
  srt <- Seurat::CreateSeuratObject(
    counts = Matrix::Matrix(counts, sparse = TRUE)
  )
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  list(srt = srt, counts = counts)
}

cnv_real_infercnv_inputs <- function() {
  utils::data(
    "infercnv_data_example",
    "infercnv_annots_example",
    "infercnv_genes_example",
    package = "infercnv",
    envir = environment()
  )
  gene_order <- data.frame(
    gene = rownames(infercnv_genes_example),
    chr = infercnv_genes_example$V2,
    start = infercnv_genes_example$V3,
    end = infercnv_genes_example$V4,
    stringsAsFactors = FALSE
  )
  counts <- as.matrix(infercnv_data_example)
  srt <- Seurat::CreateSeuratObject(
    counts = Matrix::Matrix(counts, sparse = TRUE)
  )
  # The example's annotation rows and count columns are ordered differently.
  expect_setequal(rownames(infercnv_annots_example), colnames(srt))
  srt$celltype <- infercnv_annots_example[colnames(srt), "V2"]
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  list(
    srt = srt,
    counts = counts,
    gene_order = gene_order,
    annotations = infercnv_annots_example
  )
}

test_that("RunCNV copykat matches the original copykat pipeline", {
  skip_on_cran()
  cnv_require_native_packages("navinlabcode/copykat")
  copykat <- get_namespace_fun("copykat", "copykat")
  if (cnv_attach_package_data("copykat")) {
    on.exit(detach("package:copykat", character.only = TRUE), add = TRUE)
  }

  inputs <- cnv_real_breast_inputs()
  srt <- inputs$srt
  set.seed(1)
  wrapped <- RunCNV(srt, method = "copykat", genome = "hg38", verbose = FALSE)
  wrapped_pred <- wrapped$CNV_prediction

  oldwd <- getwd()
  setwd(tempdir())
  on.exit(setwd(oldwd), add = TRUE)
  set.seed(1)
  direct <- copykat(
    rawmat = inputs$counts,
    id.type = "S",
    sam.name = "scop_consistency",
    genome = "hg20",
    n.cores = 1,
    plot.genes = FALSE,
    output.seg = FALSE
  )
  direct_pred <- stats::setNames(
    direct$prediction$copykat.pred,
    direct$prediction$cell.names
  )

  common <- intersect(names(wrapped_pred), names(direct_pred))
  expect_gt(length(common), 100)
  expect_equal(
    mean(
      as.character(wrapped_pred[common]) == as.character(direct_pred[common])
    ),
    1
  )
  expect_true(all(c("aneuploid", "diploid") %in% wrapped_pred))
  mat <- wrapped@tools$CNV$methods$copykat$cnv_matrix
  expect_identical(colnames(mat), colnames(srt))
  expect_gt(nrow(mat), 1000)
})

test_that("RunCNV scevan matches the original SCEVAN pipeline", {
  skip_on_cran()
  cnv_require_native_packages(c(
    "AntonioDeFalco/SCEVAN",
    "Yunuuuu/yaGST",
    "copykat"
  ))

  inputs <- cnv_real_breast_inputs()
  srt <- inputs$srt
  grDevices::pdf(NULL)
  active <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(active), add = TRUE)
  devices <- grDevices::dev.list()
  set.seed(1)
  wrapped <- RunCNV(srt, method = "scevan", genome = "hg38", verbose = FALSE)
  expect_identical(grDevices::dev.list(), devices)
  expect_identical(grDevices::dev.cur(), active)
  wrapped_pred <- wrapped$CNV_prediction

  direct <- callr::r(
    function(counts) {
      if (.Platform$OS.type == "windows") {
        options(cl.cores = 1L)
      }
      set.seed(1)
      SCEVAN::pipelineCNA(
        count_mtx = counts,
        sample = "scop_cnv",
        par_cores = 1,
        SUBCLONES = TRUE,
        plotTree = FALSE,
        organism = "human"
      )
    },
    args = list(counts = inputs$counts),
    wd = withr::local_tempdir(),
    libpath = .libPaths(),
    user_profile = FALSE,
    system_profile = FALSE
  )
  expect_setequal(rownames(direct), names(wrapped_pred))
  direct_class <- direct[names(wrapped_pred), "class"]

  expect_equal(
    mean(as.character(wrapped_pred) == as.character(direct_class)),
    1
  )
  expect_true(all(c("normal", "tumor") %in% wrapped_pred))
  mat <- wrapped@tools$CNV$methods$scevan$cnv_matrix
  expect_gt(nrow(mat), 1000)
  expect_identical(colnames(mat), colnames(srt))
})

test_that("RunCNV infercnv matches the original infercnv pipeline", {
  skip_on_cran()
  cnv_require_native_packages("broadinstitute/infercnv")
  create_infercnv <- get_namespace_fun("infercnv", "CreateInfercnvObject")
  run_infercnv <- get_namespace_fun("infercnv", "run")

  inputs <- cnv_real_infercnv_inputs()
  srt <- inputs$srt
  gene_order <- inputs$gene_order

  set.seed(2024)
  wrapped <- RunCNV(
    srt,
    method = "infercnv",
    reference.by = "celltype",
    reference = "normal",
    gene_order = gene_order,
    num_threads = 1L,
    verbose = FALSE
  )
  wrapped_mat <- wrapped@tools$CNV$methods$infercnv$cnv_matrix

  set.seed(2024)
  out_dir <- tempfile("infercnv_cons_")
  dir.create(out_dir)
  ann_file <- tempfile("ann_", fileext = ".txt")
  gene_file <- tempfile("gene_", fileext = ".txt")
  annotations <- data.frame(
    cell = rownames(inputs$annotations),
    group = inputs$annotations$V2,
    stringsAsFactors = FALSE
  )
  utils::write.table(
    annotations,
    ann_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  utils::write.table(
    gene_order,
    gene_file,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
  obj <- create_infercnv(
    raw_counts_matrix = inputs$counts,
    annotations_file = ann_file,
    delim = "\t",
    gene_order_file = gene_file,
    ref_group_names = "normal"
  )
  direct <- run_infercnv(
    obj,
    cutoff = 0.1,
    out_dir = out_dir,
    cluster_by_groups = FALSE,
    cluster_references = FALSE,
    denoise = FALSE,
    HMM = FALSE,
    analysis_mode = "samples",
    tumor_subcluster_partition_method = "qnorm",
    plot_steps = FALSE,
    resume_mode = FALSE,
    no_plot = TRUE,
    no_prelim_plot = TRUE,
    save_rds = FALSE,
    save_final_rds = FALSE,
    plot_probabilities = FALSE,
    write_expr_matrix = FALSE,
    write_phylo = FALSE,
    inspect_subclusters = FALSE,
    num_threads = 1
  )
  direct_expr <- direct@expr.data

  common_bins <- intersect(rownames(wrapped_mat), rownames(direct_expr))
  common_cells <- intersect(colnames(wrapped_mat), colnames(direct_expr))
  expect_gt(length(common_bins), 1000)
  expect_identical(colnames(wrapped_mat), colnames(srt))
  expect_setequal(rownames(wrapped_mat), rownames(direct_expr))
  expect_setequal(common_cells, colnames(direct_expr))
  expect_equal(
    wrapped_mat[common_bins, common_cells, drop = FALSE],
    as.matrix(direct_expr[common_bins, common_cells, drop = FALSE]),
    tolerance = 1e-8
  )
  rho <- suppressWarnings(stats::cor(
    as.numeric(wrapped_mat[common_bins, common_cells]),
    as.numeric(direct_expr[common_bins, common_cells]),
    method = "spearman",
    use = "complete.obs"
  ))
  expect_gt(rho, 0.999)
})

test_that("RunCNV numbat matches the original numbat pipeline output tables", {
  skip_on_cran()
  cnv_require_native_packages("numbat")
  utils::data(
    "count_mat_example",
    "df_allele_example",
    "ref_hca",
    package = "numbat",
    envir = environment()
  )

  srt <- Seurat::CreateSeuratObject(counts = count_mat_example)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  out_dir <- tempfile("numbat_cons_")
  wrapped <- RunCNV(
    srt,
    method = "numbat",
    allele_counts = df_allele_example,
    reference_counts = ref_hca,
    genome = "hg38",
    output_dir = out_dir,
    verbose = FALSE
  )
  wrapped_pred <- wrapped$CNV_prediction

  final_clone <- grep("^clone_post_2[.]tsv$", list.files(out_dir), value = TRUE)
  expect_length(final_clone, 1)
  clone_post <- utils::read.delim(file.path(out_dir, final_clone))
  direct_pred <- stats::setNames(
    as.character(clone_post$compartment_opt),
    clone_post$cell
  )
  common <- intersect(names(wrapped_pred), names(direct_pred))
  expect_gt(length(common), 100)
  expect_equal(
    mean(as.character(wrapped_pred[common]) == direct_pred[common]),
    1
  )
  expect_true(all(c("normal", "tumor") %in% wrapped_pred))
  expect_setequal(common, clone_post$cell)
  expect_equal(
    unname(wrapped$CNV_score[clone_post$cell]),
    clone_post$p_cnv,
    tolerance = 1e-10
  )
})

test_that("RunCNV fastCNV matches the original fastCNV pipeline", {
  skip_on_cran()
  cnv_require_native_packages(c(
    "must-bioinfo/fastCNV",
    "SeuratWrappers",
    "copykat"
  ))
  fastcnv <- get_namespace_fun("fastCNV", "fastCNV")
  if (cnv_attach_package_data("fastCNV")) {
    on.exit(detach("package:fastCNV", character.only = TRUE), add = TRUE)
  }

  srt <- cnv_real_breast_inputs()$srt
  srt$celltype <- ifelse(seq_len(ncol(srt)) %% 5 == 0, "Normal", "Tumor")
  wrapped <- RunCNV(
    srt,
    method = "fastCNV",
    reference.by = "celltype",
    reference = "Normal",
    genome = "hg38",
    verbose = FALSE
  )
  wrapped_score <- wrapped$CNV_fastCNV_score

  direct <- fastcnv(
    seuratObj = srt,
    sampleName = "scop_cnv",
    referenceVar = "celltype",
    referenceLabel = "Normal",
    assay = "RNA",
    prepareCounts = FALSE,
    doPlot = FALSE,
    getCNVClusters = FALSE,
    getCNVPerChromosomeArm = FALSE,
    savePath = NULL
  )
  direct_score <- direct$cnv_fraction

  common <- intersect(names(wrapped_score), names(direct_score))
  expect_gt(length(common), 100)
  rho <- suppressWarnings(stats::cor(
    wrapped_score[common],
    direct_score[common],
    method = "spearman",
    use = "complete.obs"
  ))
  expect_gt(rho, 0.999)
  expect_gt(nrow(wrapped@tools$CNV$methods$fastCNV$cnv_matrix), 50)
  mat <- wrapped@tools$CNV$methods$fastCNV$cnv_matrix
  native <- SeuratObject::LayerData(
    direct,
    assay = "genomicScores",
    layer = "data"
  )
  expect_identical(colnames(mat), colnames(srt))
  expect_setequal(rownames(mat), rownames(native))
  expect_setequal(colnames(mat), colnames(native))
  expect_equal(
    mat,
    as.matrix(native[rownames(mat), colnames(mat), drop = FALSE])
  )
})
