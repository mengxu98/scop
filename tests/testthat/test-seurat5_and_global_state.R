test_that("GetAssayData5 and FindNeighbors support split Assay5 and StdAssay subclasses", {
  set.seed(42)
  mat <- Matrix::rsparsematrix(60, 40, density = 0.25)
  mat@x <- abs(round(mat@x * 10)) + 1
  rownames(mat) <- paste0("g", seq_len(nrow(mat)))
  colnames(mat) <- paste0("c", seq_len(ncol(mat)))

  obj <- Seurat::CreateSeuratObject(counts = mat)
  obj$batch <- rep(c("B1", "B2"), each = 20)
  obj <- NormalizeData(obj, verbose = FALSE)
  obj <- FindVariableFeatures(obj, nfeatures = 30, verbose = FALSE)
  obj <- ScaleData(obj, features = rownames(obj), verbose = FALSE)

  split_obj <- obj
  split_obj[["RNA"]] <- split(
    split_obj[["RNA"]],
    f = split_obj$batch,
    layers = c("counts", "data", "scale.data")
  )
  expect_gt(
    length(SeuratObject::Layers(split_obj[["RNA"]], search = "counts")),
    1L
  )
  expect_gt(
    length(SeuratObject::Layers(split_obj[["RNA"]], search = "data")),
    1L
  )
  expect_gt(
    length(SeuratObject::Layers(split_obj[["RNA"]], search = "scale.data")),
    1L
  )

  # StdAssay S3 fallback
  expect_identical(GetAssayData5.StdAssay, GetAssayData5.Assay5)
  expect_true(
    "GetAssayData5.StdAssay" %in% as.character(utils::methods("GetAssayData5"))
  )
  expect_true(
    "FindNeighbors.StdAssay" %in% as.character(utils::methods("FindNeighbors"))
  )

  # FindNeighbors in feature space on split Assay5
  feats <- SeuratObject::VariableFeatures(obj)[1:15]
  nn_split <- suppressWarnings(FindNeighbors(
    split_obj[["RNA"]],
    features = feats,
    k.param = 8,
    verbose = FALSE
  ))
  nn_joined <- FindNeighbors(
    obj[["RNA"]],
    features = feats,
    k.param = 8,
    verbose = FALSE
  )
  expect_equal(nn_split$nn, nn_joined$nn)
  expect_equal(nn_split$snn, nn_joined$snn)

  # RunCCA on two split Assay5 objects with distinct cell names
  split_obj2 <- SeuratObject::RenameCells(split_obj, add.cell.id = "q")
  cca_split <- suppressWarnings(RunCCA(
    object1 = split_obj,
    object2 = split_obj2,
    features = feats,
    num.cc = 5,
    renormalize = FALSE,
    rescale = FALSE,
    verbose = FALSE
  ))
  expect_true("cca" %in% SeuratObject::Reductions(cca_split))
  expect_equal(ncol(SeuratObject::Embeddings(cca_split, "cca")), 5L)

  # RunDimsReduction PCA centering on split Assay5
  dr_split <- RunDimsReduction(
    split_obj,
    features = feats,
    linear_reduction = "pca",
    linear_reduction_dims = 5,
    verbose = FALSE
  )
  expect_true("pca" %in% SeuratObject::Reductions(dr_split))

  # RunSciBet on split Assay5 reference and query
  split_obj$celltype <- rep(c("alpha", "beta"), length.out = ncol(split_obj))
  scibet_out <- RunSciBet(
    srt_query = split_obj,
    srt_ref = split_obj,
    ref_group = "celltype",
    nfeatures = 20,
    verbose = FALSE
  )
  expect_true("scibet_annotation" %in% colnames(scibet_out@meta.data))
  expect_false(anyNA(scibet_out$scibet_annotation))
})

test_that("hardcoded internal seeds and RunGRN restore .Random.seed via rng_seed_restorer", {
  expect_false(exists(
    "local_scop_seed",
    envir = asNamespace("scop"),
    inherits = FALSE
  ))

  vals <- c(0.1, 0.2, 0.15, 5.0, 5.2, 4.9)
  for (has_seed in c(FALSE, TRUE)) {
    expect_rng_restored(
      {
        mask <- sgf_eval_annotation_threshold(vals, "kmeans_high")
        expect_identical(mask, c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE))
      },
      has_seed = has_seed,
      kind = "Mersenne-Twister"
    )
  }

  # RunGRN restores or leaves absent .Random.seed across groups
  expr <- matrix(
    c(
      1,
      2,
      3,
      4,
      5,
      6,
      7,
      8,
      2,
      4,
      5,
      8,
      10,
      11,
      14,
      15,
      8,
      7,
      6,
      5,
      4,
      3,
      2,
      1,
      1,
      3,
      2,
      5,
      4,
      7,
      6,
      9
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(paste0("g", 1:4), paste0("c", 1:8))
  )
  for (has_seed in c(FALSE, TRUE)) {
    expect_rng_restored(
      {
        edges <- RunGRN(
          expr,
          genes_in = "rows",
          methods = "gniplr",
          backend = "cpp",
          correlation_threshold = 0,
          lasso_degree = 1,
          max_lag = 1,
          max_edges_per_target = 2,
          verbose = FALSE
        )
        expect_true(is.data.frame(edges))
      },
      has_seed = has_seed,
      kind = "Mersenne-Twister"
    )
  }

  # cnv_plot_heatmap downsampling restores .Random.seed
  if (
    requireNamespace("ComplexHeatmap", quietly = TRUE) &&
      requireNamespace("circlize", quietly = TRUE)
  ) {
    set.seed(11)
    counts <- Matrix::Matrix(
      matrix(
        stats::rpois(20 * 10, lambda = 4),
        nrow = 20,
        dimnames = list(paste0("g", 1:20), paste0("c", 1:10))
      ),
      sparse = TRUE
    )
    srt <- Seurat::CreateSeuratObject(counts = counts)
    srt$grp <- rep(c("A", "B"), each = 5)
    cnv_mat <- matrix(
      seq(-0.5, 0.5, length.out = 6 * 10),
      nrow = 6,
      ncol = 10,
      dimnames = list(paste0("bin", 1:6), colnames(srt))
    )
    bundle <- list(
      method = "copykat",
      cnv_matrix = cnv_mat,
      bin_info = data.frame(chr = rep(c("1", "2"), each = 3), start = 1:6)
    )
    for (has_seed in c(FALSE, TRUE)) {
      expect_rng_restored(
        {
          ht <- cnv_plot_heatmap(
            srt = srt,
            bundle = bundle,
            method = "copykat",
            group.by = "grp",
            max_cells = 6,
            use_raster = FALSE
          )
          expect_s4_class(ht, "Heatmap")
        },
        has_seed = has_seed,
        kind = "Mersenne-Twister"
      )
    }
  }
})

test_that("augur_cpp works cleanly whether .Random.seed is absent or present in .GlobalEnv", {
  skip_if_not_installed("rsample")
  skip_if_not_installed("yardstick")
  skip_if_not_installed("randomForest")

  set.seed(19)
  expr <- Matrix::Matrix(
    matrix(
      stats::rpois(30 * 24, lambda = 3),
      nrow = 30,
      dimnames = list(paste0("g", 1:30), paste0("c", 1:24))
    ),
    sparse = TRUE
  )
  meta <- data.frame(
    cell_type = factor(rep("T", 24)),
    label = factor(rep(c("ctrl", "stim"), each = 12)),
    row.names = colnames(expr)
  )

  for (has_seed in c(FALSE, TRUE)) {
    expect_rng_restored(
      {
        out <- augur_cpp(
          expr = expr,
          meta = meta,
          n_subsamples = 2,
          subsample_size = 6,
          folds = 3,
          min_cells = 6,
          cores = 1,
          verbose = FALSE,
          rf_params = list(
            trees = 10,
            mtry = 2,
            min_n = NULL,
            importance = "accuracy"
          )
        )
        expect_true(is.data.frame(out$AUC))
        expect_equal(nrow(out$AUC), 1L)
      },
      has_seed = has_seed,
      kind = "Mersenne-Twister"
    )
  }
})

test_that("scpagwas_output_context, runner_system2, and PrepareEnv restore cwd and env vars on exit", {
  orig_wd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  tmp_target <- file.path(tempdir(), "scop_wd_test", "sub_out")
  dir.create(dirname(tmp_target), recursive = TRUE, showWarnings = FALSE)

  failing_caller <- function() {
    ctx <- scpagwas_output_context(tmp_target)
    expect_identical(ctx$backend_dir, "sub_out")
    expect_identical(
      normalizePath(getwd(), winslash = "/", mustWork = TRUE),
      normalizePath(dirname(tmp_target), winslash = "/", mustWork = TRUE)
    )
    stop("simulated failure after setwd")
  }

  expect_error(failing_caller(), "simulated failure after setwd")
  expect_identical(
    normalizePath(getwd(), winslash = "/", mustWork = TRUE),
    orig_wd
  )

  withr::local_envvar(c(
    SCOP_TEST_EXISTING = "before_val",
    SCOP_TEST_UNSET = NA_character_
  ))
  true_bin <- Sys.which("true")
  if (nzchar(true_bin)) {
    out <- runner_system2(
      command = true_bin,
      args = character(),
      env = c(SCOP_TEST_EXISTING = "during_val", SCOP_TEST_UNSET = "temp_val"),
      stdout = TRUE,
      stderr = TRUE
    )
    expect_null(attr(out, "status"))
    expect_identical(Sys.getenv("SCOP_TEST_EXISTING"), "before_val")
    expect_identical(
      Sys.getenv("SCOP_TEST_UNSET", unset = "<UNSET>"),
      "<UNSET>"
    )
  }

  withr::local_envvar(c(MAMBA_ROOT_PREFIX = NA_character_))
  orig_path <- Sys.getenv("PATH")
  expect_error(
    PrepareEnv(
      modules = "unsupported_nonexistent_module",
      configure_runtime = FALSE,
      verbose = FALSE
    )
  )
  expect_identical(Sys.getenv("PATH"), orig_path)
  expect_identical(
    Sys.getenv("MAMBA_ROOT_PREFIX", unset = "<UNSET>"),
    "<UNSET>"
  )
})
