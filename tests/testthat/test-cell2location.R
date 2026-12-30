make_cell2location_pair <- function() {
  spatial_counts <- matrix(
    c(
      5,
      2,
      0,
      0,
      4,
      3,
      2,
      1,
      6,
      1,
      0,
      2
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:4), paste0("Spot", 1:3))
  )
  reference_counts <- matrix(
    c(
      4,
      3,
      0,
      0,
      0,
      1,
      5,
      4,
      3,
      2,
      1,
      0,
      1,
      0,
      2,
      3
    ),
    nrow = 4,
    byrow = TRUE,
    dimnames = list(paste0("Gene", 1:4), paste0("Cell", 1:4))
  )
  spatial <- Seurat::CreateSeuratObject(
    methods::as(Matrix::Matrix(spatial_counts, sparse = TRUE), "dgCMatrix")
  )
  spatial$x <- c(1, 2, 3)
  spatial$y <- c(1, 2, 1)
  spatial$sample <- "slide1"
  reference <- Seurat::CreateSeuratObject(
    methods::as(Matrix::Matrix(reference_counts, sparse = TRUE), "dgCMatrix")
  )
  reference$celltype <- c("Alpha", "Alpha", "Beta", "Beta")
  reference$sample <- c("r1", "r1", "r2", "r2")
  list(spatial = spatial, reference = reference)
}

test_that("cell2location environment module pins compatible versions", {
  req <- env_requirements(modules = "cell2location")
  expect_identical(
    unname(req$packages[["cell2location"]]),
    "cell2location==0.1.5"
  )
  expect_identical(unname(req$packages[["scvi-tools"]]), "scvi-tools==1.3.3")
  expect_identical(unname(req$packages[["flax"]]), "flax==0.10.4")
  expect_identical(unname(req$packages[["optax"]]), "optax==0.2.5")
  expect_identical(
    unname(req$packages[["orbax-checkpoint"]]),
    "orbax-checkpoint==0.8.0"
  )
  expect_identical(unname(req$packages[["tensorstore"]]), "tensorstore==0.1.65")
  expect_identical(unname(req$packages[["hdf5"]]), "hdf5==2.1.0")
  expect_identical(unname(req$install_methods[["hdf5"]]), "conda")
  expect_identical(unname(req$packages[["numba"]]), "numba==0.66.0")
  expect_identical(unname(req$packages[["llvmlite"]]), "llvmlite==0.48.0")
  modules <- getFromNamespace("normalize_env_modules", "scop")("cell2location")
  expect_setequal(modules, c("cell2location", "scanpy", "scvi"))
})

test_that("cell2location runner translates trainer devices to Pyro device", {
  python_candidates <- unname(Sys.which(c("python3", "python")))
  python_candidates <- python_candidates[
    nzchar(python_candidates) &
      file.exists(python_candidates) &
      !grepl("[/\\\\]WindowsApps[/\\\\]", python_candidates, ignore.case = TRUE)
  ]
  python <- if (length(python_candidates) == 0L) {
    NA_character_
  } else {
    python_candidates[[1L]]
  }
  skip_if(is.na(python), "A runnable Python executable is not available")
  runner <- getFromNamespace("runner_script_path", "scop")(
    "cell2location.py",
    "cell2location"
  )
  script <- tempfile(fileext = ".py")
  writeLines(
    c(
      "import runpy",
      "import sys",
      "import types",
      "for name in ('anndata', 'numpy', 'pandas'):",
      "    sys.modules[name] = types.ModuleType(name)",
      "log_module = types.ModuleType('log_message')",
      "log_module.log_message = lambda *args, **kwargs: None",
      "sys.modules['log_message'] = log_module",
      "module = runpy.run_path(sys.argv[1], run_name='cell2location_test')",
      "normalise = module['_normalise_train_params']",
      "assert normalise({'device': 'cpu', 'max_epochs': 2}) == {'device': 'cpu', 'max_epochs': 2}",
      "assert normalise({'devices': 1}) == {'device': 1}",
      "assert normalise({'accelerator': 'cpu', 'device': 'cpu'}) == {'accelerator': 'cpu', 'device': 1}",
      "print('device-normalisation-ok')"
    ),
    script
  )
  output <- suppressWarnings(system2(
    python,
    c(script, runner),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_identical(attr(output, "status") %||% 0L, 0L)
  expect_true(any(output == "device-normalisation-ok"))
})

test_that("cell2location input preparation filters labels and aligns genes", {
  pair <- make_cell2location_pair()
  prepared <- getFromNamespace("cell2location_prepare_inputs", "scop")(
    srt = pair$spatial,
    reference = pair$reference,
    reference_label = "celltype",
    reference_signatures = NULL,
    assay = "RNA",
    reference_assay = "RNA",
    layer = "counts",
    reference_layer = "counts",
    features = c("Gene3", "Gene2", "Gene1"),
    spatial_batch = "sample",
    reference_batch = "sample",
    reference_covariates = NULL,
    min_cells = 2L,
    verbose = FALSE
  )
  expect_identical(prepared$features, c("Gene3", "Gene2", "Gene1"))
  expect_identical(colnames(prepared$spatial), paste0("Spot", 1:3))
  expect_identical(colnames(prepared$reference), paste0("Cell", 1:4))
  expect_equal(prepared$summary$n_reference_cells, 4L)
})

test_that("cell2location rejects normalized input and invalid signatures", {
  pair <- make_cell2location_pair()
  pair$spatial[["RNA"]] <- SeuratObject::SetAssayData(
    pair$spatial[["RNA"]],
    layer = "data",
    new.data = SeuratObject::LayerData(
      pair$spatial,
      assay = "RNA",
      layer = "counts"
    ) /
      3
  )
  counts_fun <- getFromNamespace("cell2location_counts", "scop")
  expect_error(
    counts_fun(pair$spatial, "RNA", "data", "Spatial"),
    "raw integer counts"
  )

  signatures_fun <- getFromNamespace("cell2location_read_signatures", "scop")
  bad <- matrix(-1, nrow = 2, dimnames = list(c("g1", "g2"), "A"))
  expect_error(signatures_fun(bad), "finite and non-negative")
})

test_that("cell2location rejects a WindowsApps Python execution alias", {
  pair <- make_cell2location_pair()
  signatures <- matrix(
    1,
    nrow = 4,
    ncol = 2,
    dimnames = list(paste0("Gene", 1:4), c("Alpha", "Beta"))
  )
  testthat::local_mocked_bindings(
    PrepareEnv = function(...) invisible(NULL),
    check_python = function(...) TRUE,
    conda_python = function(...) {
      "C:/Users/test/AppData/Local/Microsoft/WindowsApps/python3.exe"
    },
    resolve_conda = function(...) "mamba",
    .package = "scop"
  )
  expect_error(
    RunCell2location(
      pair$spatial,
      result_dir = tempfile("cell2location_alias_"),
      reference_signatures = signatures,
      assay = "RNA",
      verbose = FALSE
    ),
    "WindowsApps"
  )
})

test_that("RunCell2location writes abundance, proportions, and reproducible tools", {
  pair <- make_cell2location_pair()
  signatures <- matrix(
    c(4, 1, 2, 1, 1, 4, 1, 2),
    nrow = 4,
    dimnames = list(paste0("Gene", 1:4), c("Alpha", "Beta"))
  )
  withr::local_options(list(scop_env_cache = list(python = tempfile())))
  result_dir <- tempfile("cell2location result with spaces ")
  dir.create(result_dir)
  checked_python_packages <- NULL
  trained <- NULL
  testthat::local_mocked_bindings(
    .package = "scop",
    PrepareEnv = function(...) invisible(NULL),
    check_python = function(packages, ...) {
      checked_python_packages <<- packages
      TRUE
    },
    conda_python = function(...) {
      normalizePath(
        file.path(
          R.home("bin"),
          if (.Platform$OS.type == "windows") "Rscript.exe" else "R"
        ),
        winslash = "/",
        mustWork = TRUE
      )
    },
    resolve_conda = function(...) "mamba",
    runner_script_path = function(...) "cell2location.py",
    runner_write_json = function(x, ...) trained <<- x,
    runner_read_json = function(...) list(status = "complete"),
    srt_to_h5ad = function(object, path, ...) {
      srt <- object
      file.create(path)
      invisible(path)
    },
    runner_system2 = function(command, args, env, stdout, stderr) {
      expect_identical(env[["MPLBACKEND"]], "Agg")
      expect_identical(env[["PYTHONHASHSEED"]], "47")
      files <- getFromNamespace("cell2location_result_files", "scop")(
        result_dir
      )
      dir.create(
        dirname(files$abundance),
        recursive = TRUE,
        showWarnings = FALSE
      )
      dir.create(
        dirname(files$signatures),
        recursive = TRUE,
        showWarnings = FALSE
      )
      abundance <- data.frame(
        Alpha = c(8, 2, 1),
        Beta = c(2, 6, 9),
        row.names = paste0("Spot", 1:3)
      )
      proportions <- abundance / rowSums(abundance)
      utils::write.csv(abundance, files$abundance)
      utils::write.csv(proportions, files$proportions)
      utils::write.csv(signatures, files$signatures)
      file.create(files$manifest)
      file.create(stdout)
      file.create(stderr)
      0L
    }
  )

  out <- RunCell2location(
    pair$spatial,
    result_dir = result_dir,
    reference_signatures = signatures,
    assay = "RNA",
    spatial_batch = "sample",
    verbose = FALSE,
    seed = 47
  )
  expect_identical(trained$seed, 47L)
  expect_identical(out@tools$Cell2location$parameters$seed, 47L)

  expect_equal(unname(out$Cell2location_abundance_Alpha), c(8, 2, 1))
  expect_equal(unname(out$Cell2location_prop_Alpha), c(0.8, 0.25, 0.1))
  expect_equal(
    unname(out$Cell2location_dominant_type),
    c("Alpha", "Beta", "Beta")
  )
  expect_true("Cell2location" %in% names(out@tools))
  expect_equal(out@tools$Cell2location$manifest$status, "complete")
  expect_identical(
    colnames(out@tools$Cell2location$reference_signatures),
    c("Alpha", "Beta")
  )
  expect_identical(out@tools$Cell2location$cells, colnames(pair$spatial))
  expect_equal(
    unname(out@tools$Cell2location$abundance[, "Alpha"]),
    c(8, 2, 1)
  )
  expect_true(is.list(out@tools$Cell2location$parameters))
  expect_true(is.list(out@tools$Cell2location$summary))
  expect_true("scvi-tools==1.3.3" %in% checked_python_packages)
  expect_true("anndata>=0.11" %in% checked_python_packages)
  expect_false(any(grepl("^scvi-tools<1\\.2$", checked_python_packages)))

  abundance_plots <- Cell2locationPlot(
    out,
    plot_type = "abundance",
    combine = FALSE,
    overlay_image = FALSE
  )
  proportion_plots <- Cell2locationPlot(
    out,
    plot_type = "proportion",
    combine = FALSE,
    overlay_image = FALSE
  )
  expect_named(abundance_plots, c("Alpha", "Beta"))
  expect_equal(
    abundance_plots$Alpha$scales$get_scales("colour")$limits,
    c(0, 9)
  )
  expect_equal(
    proportion_plots$Alpha$scales$get_scales("colour")$limits,
    c(0, 1)
  )
})

test_that("RunCell2location does not mutate Seurat when Python fails", {
  pair <- make_cell2location_pair()
  signatures <- matrix(
    1,
    nrow = 4,
    ncol = 2,
    dimnames = list(paste0("Gene", 1:4), c("Alpha", "Beta"))
  )
  result_dir <- tempfile("cell2location_failed_")
  testthat::local_mocked_bindings(
    .package = "scop",
    PrepareEnv = function(...) invisible(NULL),
    check_python = function(...) TRUE,
    conda_python = function(...) {
      normalizePath(
        file.path(
          R.home("bin"),
          if (.Platform$OS.type == "windows") "Rscript.exe" else "R"
        ),
        winslash = "/",
        mustWork = TRUE
      )
    },
    resolve_conda = function(...) "mamba",
    runner_script_path = function(...) "cell2location.py",
    runner_write_json = function(...) invisible(NULL),
    srt_to_h5ad = function(object, path, ...) {
      srt <- object
      file.create(path)
      invisible(path)
    },
    runner_system2 = function(command, args, env, stdout, stderr) {
      writeLines("synthetic backend failure", stderr)
      file.create(stdout)
      2L
    }
  )
  expect_error(
    RunCell2location(
      pair$spatial,
      result_dir = result_dir,
      reference_signatures = signatures,
      assay = "RNA",
      verbose = FALSE
    ),
    "synthetic\\s+backend\\s+failure"
  )
  expect_false(any(startsWith(
    colnames(pair$spatial@meta.data),
    "Cell2location_"
  )))
  expect_false("Cell2location" %in% names(pair$spatial@tools))
})

test_that("standard spatial workflow dispatches cell2location signatures", {
  pair <- make_cell2location_pair()
  signatures <- matrix(
    1,
    nrow = 4,
    ncol = 2,
    dimnames = list(paste0("Gene", 1:4), c("Alpha", "Beta"))
  )
  original <- getFromNamespace("run_standard_spatial_workflow", "scop")
  called <- FALSE
  testthat::local_mocked_bindings(
    .package = "scop",
    RunStandardWorkflow = function(object, ...) object,
    RunCell2location = function(
      object,
      result_dir,
      reference_signatures,
      prefix,
      tool_name,
      store_results,
      ...
    ) {
      srt <- object
      called <<- TRUE
      expect_identical(result_dir, "c2l")
      expect_identical(reference_signatures, signatures)
      expect_identical(prefix, "Cell2location")
      expect_identical(tool_name, "Cell2location")
      expect_true(store_results)
      srt$Cell2location_abundance_Alpha <- 1
      srt$Cell2location_prop_Alpha <- 1
      srt$Cell2location_dominant_type <- "Alpha"
      srt$Cell2location_max_prop <- 1
      srt@tools[[tool_name]] <- list(
        proportions = matrix(
          1,
          nrow = ncol(srt),
          ncol = 1,
          dimnames = list(colnames(srt), "Alpha")
        )
      )
      srt
    }
  )

  out <- original(
    pair$spatial,
    assay = "RNA",
    reference = NULL,
    reference_label = NULL,
    do_spot_qc = FALSE,
    do_spatial_variable_features = FALSE,
    do_deconvolution = TRUE,
    deconvolution_method = "Cell2location",
    deconvolution_params = list(
      result_dir = "c2l",
      reference_signatures = signatures
    ),
    verbose = FALSE
  )
  expect_true(called)
  expect_equal(unique(out$Cell2location_dominant_type), "Alpha")
  expect_identical(
    out@tools$run_standard_spatial_workflow$parameters$deconvolution_method,
    "Cell2location"
  )
})

test_that("runner errors retain the final exception ahead of long Python warnings", {
  stderr <- tempfile()
  writeLines(
    c(
      rep(strrep("warning ", 90L), 12L),
      "ValueError: input or parameters changed"
    ),
    stderr
  )
  handler <- getFromNamespace("runner_error", "scop")
  msg <- tryCatch(
    handler(1L, tempfile(), stderr, "cell2location"),
    error = conditionMessage
  )
  expect_match(substr(msg, 1L, 300L), "input or parameters changed")
})
