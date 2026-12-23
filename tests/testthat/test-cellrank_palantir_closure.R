make_cellrank_closure_srt <- function() {
  counts <- Matrix::sparseMatrix(
    i = 1:4,
    j = 1:4,
    x = rep(1, 4),
    dims = c(4, 4)
  )
  rownames(counts) <- paste0("g", 1:4)
  colnames(counts) <- paste0("c", 1:4)
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt@meta.data$palantir_pseudotime <- seq(0, 1, length.out = 4)
  srt@tools$CellRank <- list(
    fate_probabilities = matrix(
      c(.9, .1, .8, .2, .2, .8, .1, .9),
      ncol = 2,
      dimnames = list(colnames(srt), c("A", "B"))
    ),
    lineage_drivers = data.frame(
      A_corr = c(.9, .4, -.2, .1),
      row.names = rownames(srt)
    )
  )
  srt
}

test_that("native CellRank stores its fitted transition matrix in cell order", {
  srt <- make_cellrank_closure_srt()
  srt@tools$CellRank <- NULL
  cells <- colnames(srt)
  coords <- cbind(pca_1 = c(0, 1, 3, 6), pca_2 = c(0, 1, 0, 2))
  rownames(coords) <- cells
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = coords,
    key = "pca_",
    assay = "RNA"
  )
  for (estimator in c("GPCCA", "CFLARE")) {
    out <- suppressWarnings(RunCellRank(
      object = srt,
      backend = "cpp",
      estimator_type = estimator,
      linear_reduction = "pca",
      nonlinear_reduction = "pca",
      kernel_type = "pseudotime",
      time_key = "palantir_pseudotime",
      n_neighbors = 4L,
      n_macrostates = 2L,
      n_cells_terminal = 1L,
      compute_lineage_drivers = FALSE,
      show_plot = FALSE,
      verbose = FALSE
    ))
    transition <- out@tools$CellRank$transition_matrix
    expect_identical(dimnames(transition), list(cells, cells))
    expect_true(all(Matrix::diag(transition) > 0))
    expect_equal(unname(Matrix::rowSums(transition)), rep(1, length(cells)))
  }
})

test_that("trajectory dependency profiles follow the requested Python version", {
  legacy <- env_requirements(
    version = "3.10-1",
    modules = c("scanpy", "palantir", "cellrank")
  )
  middle <- env_requirements(
    version = "3.11-1",
    modules = c("scanpy", "palantir", "cellrank")
  )
  modern <- env_requirements(
    version = "3.12-1",
    modules = c("scanpy", "palantir", "cellrank")
  )
  expect_identical(legacy$packages[["scanpy"]], "scanpy==1.11.3")
  expect_identical(legacy$packages[["cellrank"]], "cellrank==2.0.7")
  expect_identical(legacy$packages[["numpy"]], "numpy==1.26.4")
  expect_identical(middle$packages[["scanpy"]], "scanpy==1.11.3")
  expect_identical(middle$packages[["cellrank"]], "cellrank==2.0.7")
  expect_identical(modern$packages[["scanpy"]], "scanpy==1.12.2")
  expect_identical(modern$packages[["cellrank"]], "cellrank==2.3.3")
  expect_identical(modern$packages[["numpy"]], "numpy==2.3.5")
  scanpy <- env_requirements(version = "3.12-1", modules = "scanpy")
  expect_identical(scanpy$packages[["numpy"]], "numpy==2.4.6")
})

test_that("package checks use the selected environment interpreter profile", {
  testthat::local_mocked_bindings(
    .package = "scop",
    conda_python = function(...) "C:/fake/python.exe",
    python_minor_version = function(...) "3.12",
    resolve_conda = function(x) "C:/fake/conda.exe",
    is_windows = function() TRUE
  )
  req <- unique_python_requirements(
    "cellrank",
    envname = "scop_env",
    conda = "C:/fake/conda.exe"
  )
  expect_true("cellrank==2.3.3" %in% req)
})

test_that("RunCellRankTrends stores normalized trend payload", {
  srt <- make_cellrank_closure_srt()
  converted_fate <- NULL
  forwarded <- adata_args <- NULL
  cells <- colnames(srt)[c(3L, 1L, 4L)]
  testthat::local_mocked_bindings(
    .package = "reticulate",
    r_to_py = function(x, convert = FALSE) {
      converted_fate <<- x
      x
    }
  )
  testthat::local_mocked_bindings(
    .package = "scop",
    PrepareEnv = function(...) NULL,
    check_python = function(...) TRUE,
    srt_to_adata = function(...) {
      adata_args <<- list(...)
      list(
        obs_names = list(tolist = function() cells),
        X = list(tocsc = function() "csc")
      )
    },
    import_bundled_python = function(...) {
      list(CellRankTrends = function(...) {
        forwarded <<- list(...)
        list(
          trend_matrix = matrix(1:6, nrow = 2),
          genes = c("g1", "g2"),
          time = c(0, 1, 2),
          clusters = c("0", "1"),
          parameters = list(n_points = 3L)
        )
      })
    }
  )
  out <- RunCellRankTrends(
    srt,
    lineage = "A",
    top_n = 2,
    n_points = 3,
    min_expressed_cells = 1L,
    verbose = FALSE
  )
  expect_true("A" %in% names(out@tools$CellRank$trends))
  expect_identical(
    converted_fate,
    srt@tools$CellRank$fate_probabilities[cells, , drop = FALSE]
  )
  expect_identical(adata_args$features, c("g1", "g2"))
  expect_null(adata_args$assay_y)
  expect_identical(adata_args$reductions, character())
  expect_identical(adata_args$graphs, character())
  expect_identical(adata_args$neighbors, character())
  expect_identical(forwarded$adata$X, "csc")
  expect_identical(forwarded$n_points, 3L)
  expect_identical(forwarded$fallback_distribution, "normal")
  expect_identical(forwarded$genes, c("g1", "g2"))
  expect_identical(forwarded$fate_columns, c("A", "B"))
  expect_identical(forwarded$show_plot, FALSE)
  expect_true("save" %in% names(forwarded))
  expect_null(forwarded$save)
  expect_equal(out@tools$CellRank$trends$A$cluster_table$cluster, c("0", "1"))
  expect_equal(out@tools$CellRank$trends$A$heatmap_genes, c("g1", "g2"))
})

test_that("RunCellRankTrends rejects fate matrices without cell names", {
  srt <- make_cellrank_closure_srt()
  rownames(srt@tools$CellRank$fate_probabilities) <- NULL
  expect_error(
    RunCellRankTrends(srt, lineage = "A", verbose = FALSE),
    "unique cell row names"
  )
})

test_that("RunCellRankEnrichment records empty and non-empty module results", {
  srt <- make_cellrank_closure_srt()
  srt@tools$CellRank$trends <- list(
    A = list(
      cluster_table = data.frame(gene = c("g1", "g2"), cluster = c("0", "1"))
    )
  )
  testthat::local_mocked_bindings(
    .package = "scop",
    check_r = function(...) TRUE,
    get_namespace_fun = function(pkg, fun) {
      function(...) {
        args <- list(...)
        expect_identical(names(args$TERM2GENE), c("term", "gene"))
        expect_true(all(args$TERM2GENE$gene %in% c("g1", "g2")))
        data.frame(
          ID = "t1",
          Description = "term",
          p.adjust = 0.01,
          Count = 2,
          GeneRatio = "2/2",
          BgRatio = "2/4"
        )
      }
    },
    PrepareDB = function(...) {
      list(
        Mus_musculus = list(
          TEST = list(
            TERM2GENE = data.frame(
              term = "t1",
              entrez_id = c("1", "2"),
              symbol = c("g1", "g2")
            ),
            TERM2NAME = data.frame(term = "t1", name = "term")
          )
        )
      )
    }
  )
  output_dir <- withr::local_tempdir()
  out <- RunCellRankEnrichment(
    srt,
    lineage = "A",
    db = "TEST",
    verbose = FALSE,
    output_dir = output_dir
  )
  expect_true(file.exists(file.path(output_dir, "A_TEST_enrichment.pdf")))
  expect_true("A" %in% names(out@tools$CellRank$enrichment))
  expect_true("TEST" %in% names(out@tools$CellRank$enrichment$A$databases))
  expect_true(nrow(out@tools$CellRank$enrichment$A$databases$TEST) >= 1)
  enrichment <- out@tools$CellRank$enrichment$A$databases$TEST
  expect_identical(enrichment$Groups, c("0", "1"))
  expect_identical(enrichment$Database, c("TEST", "TEST"))
  expect_s3_class(
    EnrichmentPlot(
      res = list(enrichment = enrichment),
      db = "TEST",
      plot_type = "comparison"
    ),
    "ggplot"
  )
})

test_that("CellRankPlot projection consumes the stored transition matrix", {
  srt <- make_cellrank_closure_srt()
  coords <- matrix(
    c(0, 0, 1, 0, 1, 1, 0, 1),
    ncol = 2,
    byrow = TRUE,
    dimnames = list(colnames(srt), c("UMAP_1", "UMAP_2"))
  )
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = coords,
    key = "UMAP_",
    assay = "RNA"
  )
  transition <- Matrix::Diagonal(4, x = 1)
  rownames(transition) <- colnames(srt)
  colnames(transition) <- colnames(srt)
  srt@tools$CellRank$transition_matrix <- transition
  p <- CellRankPlot(srt, plot_type = "projection", reduction = "umap")
  expect_s3_class(p, "ggplot")
  walks <- CellRankPlot(
    srt,
    plot_type = "random_walks",
    reduction = "umap",
    n_sims = 2L,
    max_iter = 3L
  )
  expect_s3_class(walks, "ggplot")
})

test_that("RunCellRankEnrichment distinguishes backend failures", {
  srt <- make_cellrank_closure_srt()
  srt@tools$CellRank$trends <- list(
    A = list(
      cluster_table = data.frame(gene = c("g1", "g2"), cluster = c("0", "1"))
    )
  )
  testthat::local_mocked_bindings(
    .package = "scop",
    check_r = function(...) TRUE,
    get_namespace_fun = function(pkg, fun) {
      function(...) stop("malformed TERM2GENE")
    },
    PrepareDB = function(...) {
      list(
        Mus_musculus = list(
          TEST = list(
            TERM2GENE = data.frame(term = "t1", gene = "g1"),
            TERM2NAME = data.frame(term = "t1", name = "term")
          )
        )
      )
    }
  )
  expect_error(
    RunCellRankEnrichment(srt, lineage = "A", db = "TEST", verbose = FALSE),
    "malformed TERM2GENE"
  )
})

test_that("RunCellRank stores named fate and driver payloads", {
  srt <- make_cellrank_closure_srt()
  srt[["pca"]] <- SeuratObject::CreateDimReducObject(
    embeddings = matrix(
      runif(8),
      nrow = 4,
      dimnames = list(colnames(srt), c("PC_1", "PC_2"))
    ),
    assay = "RNA",
    key = "PC_"
  )
  srt$cluster <- factor(c("a", "a", "b", "b"))
  adata_out <- srt
  adata_out$macrostates_fwd <- factor(c("A", "A", "B", "B"))
  adata_out$term_states_fwd <- factor(c("A", "transient", "transient", "B"))
  adata_out$term_states_fwd_probs <- c(.9, .4, .3, .8)
  payload <- list(
    fate_probabilities = list(
      values = srt@tools$CellRank$fate_probabilities,
      index = colnames(srt),
      columns = c("A", "B")
    ),
    lineage_drivers = list(
      values = matrix(
        c(.8, .1, .2, .05),
        nrow = 2,
        dimnames = list(c("g1", "g2"), c("A_corr", "A_qval"))
      ),
      index = c("g1", "g2"),
      columns = c("A_corr", "A_qval")
    ),
    transition_key = "cellrank_transition",
    versions = list(cellrank = "2.3.2")
  )
  captured <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    .package = "scop",
    PrepareEnv = function(...) NULL,
    check_python = function(...) TRUE,
    py_to_r2 = function(x) x,
    srt_to_adata = function(...) {
      list(obs = data.frame(cluster = factor(c("a", "a", "b", "b"))))
    },
    palette_colors = function(...) c(a = "#111111", b = "#222222"),
    import_bundled_python = function(...) {
      list(CellRank = function(...) {
        captured$recompute_neighbors <- list(...)$recompute_neighbors
        captured$schur_method <- list(...)$schur_method
        list("adata", "estimator", "kernel", payload)
      })
    },
    adata_to_srt = function(...) adata_out
  )
  out <- RunCellRank(
    object = srt,
    group.by = "cluster",
    linear_reduction = "pca",
    nonlinear_reduction = "pca",
    backend = "python",
    return_seurat = TRUE,
    recompute_neighbors = FALSE,
    verbose = FALSE
  )
  expect_equal(colnames(out@tools$CellRank$fate_probabilities), c("A", "B"))
  expect_true(all(
    c("cellrank_fate_A", "cellrank_fate_B") %in% colnames(out@meta.data)
  ))
  expect_equal(out@tools$CellRank$versions$cellrank, "2.3.2")
  expect_false(captured$recompute_neighbors)
  expect_identical(captured$schur_method, "brandts")
})

test_that("RunCellRank default Schur method does not require PETSc", {
  python_source <- readLines(
    system.file("python", "functions.py", package = "scop"),
    warn = FALSE
  )
  expect_true(any(grepl('schur_method="brandts"', python_source, fixed = TRUE)))
  expect_false(any(grepl('schur_method="krylov"', python_source, fixed = TRUE)))
  expect_equal(
    sum(grepl(
      'compute_fate_probabilities(solver="direct", use_petsc=False)',
      python_source,
      fixed = TRUE
    )),
    2L
  )
})

test_that("CellRank consumes a fitted dynamical layer without changing its transition matrix", {
  path <- reticulate::py_discover_config()$python
  skip_if(
    is.null(path) || !nzchar(path),
    "An installed Python environment is required"
  )
  status <- suppressWarnings(system2(
    path,
    c("-c", shQuote("import cellrank, scvelo")),
    stdout = FALSE,
    stderr = FALSE
  ))
  skip_if(status != 0L, "CellRank and scVelo are not installed")
  runner <- system.file("python", package = "scop")
  logger <- system.file("scripts", package = "thisutils")
  script <- withr::local_tempfile(
    fileext = ".py",
    lines = c(
      "import sys",
      "sys.path[:0] = sys.argv[1:]",
      "import anndata as ad, cellrank as cr, numpy as np",
      "from scipy.sparse import csr_matrix",
      "from functions import CellRank",
      "x = np.random.default_rng(7).uniform(0, 2, (8, 5))",
      "a = ad.AnnData(x, layers={'Ms': x, 'dynamical': x[::-1].copy()})",
      "a.obs['cluster'] = ['a', 'b'] * 4",
      "a.obsm['pca'] = x[:, :2]",
      "a.obsp['connectivities'] = csr_matrix(np.ones((8, 8)) - np.eye(8))",
      "a.obsp['distances'] = a.obsp['connectivities'].copy()",
      "a.uns['neighbors'] = {'connectivities_key': 'connectivities', 'distances_key': 'distances'}",
      "vk = cr.kernels.VelocityKernel(a, vkey='dynamical')",
      "vk.compute_transition_matrix(softmax_scale=4, show_progress_bar=False)",
      "class Checked(Exception): pass",
      "def check(kernel):",
      "    assert isinstance(kernel, cr.kernels.VelocityKernel)",
      "    assert (kernel.transition_matrix != vk.transition_matrix).nnz == 0",
      "    raise Checked",
      "cr.estimators.GPCCA = check",
      "try:",
      "    CellRank(a, group_by='cluster', linear_reduction='pca', mode=['dynamical'],",
      "             use_connectivity_kernel=False, show_plot=False, verbose=False)",
      "except Checked:",
      "    sys.exit(0)",
      "raise AssertionError('The requested kernel was not used')"
    )
  )
  output <- suppressWarnings(system2(
    path,
    shQuote(c(script, runner, logger)),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_null(attr(output, "status"), info = paste(output, collapse = "\n"))
})

test_that("CellRank trend fitting preserves the completed model and prediction times", {
  config <- reticulate::py_discover_config()
  skip_if(is.null(config), "No existing Python interpreter available")
  available <- suppressWarnings(system2(
    config$python,
    c("-c", shQuote("import anndata, cellrank, sklearn")),
    stdout = TRUE,
    stderr = TRUE
  ))
  skip_if(!is.null(attr(available, "status")), "CellRank is not installed")
  script <- withr::local_tempfile(fileext = ".py")
  writeLines(
    c(
      "import os, sys, numpy as np",
      "os.environ['MPLBACKEND'] = 'Agg'",
      "import anndata as ad, cellrank as cr",
      "from matplotlib import pyplot as plt",
      "from packaging.version import Version",
      "from unittest.mock import patch",
      "sys.path[:0] = sys.argv[1:]",
      "from functions import CellRankTrends",
      "t = np.linspace(0., 1., 160)",
      "a = ad.AnnData(np.column_stack((1+t, 2+(t-.3)**2)))",
      "a.obs['ptime'] = t",
      "p = .12 + .72 * np.exp(-((t-.53)/.15)**2)",
      "weights = np.column_stack((p, 1-p))",
      "names = ['A', 'B']",
      "genes = list(a.var_names)",
      "r = CellRankTrends(a, weights, names, genes, 'A',",
      "    time_key='ptime', n_points=40, norm=False,",
      "    distribution='not-a-distribution', fallback_distribution='normal')",
      "m = cr.models.GAM(a, distribution='normal', link='identity')",
      "m.prepare(gene=genes[0], lineage='A', time_key='ptime', n_test_points=40)",
      "assert 0 < m.x_test[-1, 0] < 1",
      "np.testing.assert_array_equal(r['time'], m.x_test.ravel())",
      "if Version(cr.__version__) < Version('2.3.3'):",
      "    sys.exit(0)",
      "a = ad.AnnData(np.column_stack([2 + np.sin((i+1)*t) + p*t for i in range(22)]))",
      "a.obs['ptime'] = t",
      "genes = list(a.var_names)",
      "key = 'lineage_A_trend'",
      "def run(**kw):",
      "    return CellRankTrends(a, weights, names, genes, 'A', time_key='ptime', n_points=40, **kw)",
      "figure = plt.figure",
      "keep = figure().number",
      "baseline = run()",
      "assert baseline['parameters']['distribution_used'] == 'gamma'",
      "assert plt.get_fignums() == [keep]",
      "prior = a.uns[key]",
      "def fail_plot(*args, **kwargs):",
      "    assert a.uns[key] is not prior and a.uns[key].shape == (22, 40)",
      "    figure(*args, **kwargs)",
      "    raise RuntimeError('drawing failed')",
      "with patch.object(plt, 'figure', fail_plot):",
      "    actual = run()",
      "assert plt.get_fignums() == [keep]",
      "for field in ('trend_matrix', 'genes', 'time', 'clusters', 'parameters'):",
      "    np.testing.assert_array_equal(actual[field], baseline[field])",
      "prior = a.uns[key]",
      "with patch.object(cr.pl, 'cluster_trends', side_effect=RuntimeError('fit failed')):",
      "    failed_fit = run()",
      "assert failed_fit['parameters']['distribution_used'] == 'normal+kmeans'",
      "assert failed_fit['parameters']['fallback_error'] == 'fit failed'",
      "prior = a.uns[key]",
      "try:",
      "    with patch.object(plt, 'figure', fail_plot):",
      "        run(show_plot=True)",
      "except RuntimeError as error:",
      "    assert str(error) == 'drawing failed'",
      "else:",
      "    raise AssertionError('explicit plotting error was swallowed')"
    ),
    script
  )
  output <- suppressWarnings(system2(
    config$python,
    shQuote(c(
      script,
      system.file("python", package = "scop"),
      system.file("scripts", package = "thisutils")
    )),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_null(attr(output, "status"), info = paste(output, collapse = "\n"))
})
