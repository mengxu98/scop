make_moscot_test_srt <- function() {
  counts <- methods::as(Matrix::Diagonal(4, x = rep(1, 4)), "generalMatrix")
  rownames(counts) <- paste0("g", 1:4)
  colnames(counts) <- paste0("c", 1:4)
  srt <- Seurat::CreateSeuratObject(counts = counts)
  srt <- Seurat::NormalizeData(srt, verbose = FALSE)
  srt$cluster <- factor(c("a", "a", "b", "b"))
  srt
}

test_that("CellRank random walks preserve the caller RNG on success and error", {
  withr::local_preserve_seed()
  srt <- make_moscot_test_srt()
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = matrix(
      seq_len(8),
      ncol = 2,
      dimnames = list(colnames(srt), c("UMAP_1", "UMAP_2"))
    ),
    key = "UMAP_",
    assay = "RNA"
  )
  srt@tools$CellRank <- list(
    transition_matrix = matrix(
      c(0.5, 0.5, 0, 0, 0, 0.5, 0.5, 0, 0, 0, 0.5, 0.5, 0.5, 0, 0, 0.5),
      nrow = 4,
      byrow = TRUE,
      dimnames = list(colnames(srt), colnames(srt))
    )
  )
  for (empty in c(FALSE, TRUE)) {
    set.seed(731)
    if (empty) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
    before <- if (empty) NULL else .Random.seed
    draw <- function(...) {
      CellRankPlot(
        srt,
        plot_type = "random_walks",
        reduction = "umap",
        group.by = "cluster",
        n_sims = 3L,
        max_iter = 4L,
        seed = 19L,
        ...
      )
    }
    first <- draw()
    expect_identical(
      exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE),
      !empty
    )
    if (!empty) {
      expect_true(identical(.Random.seed, before))
    }
    second <- draw()
    expect_identical(
      tail(first$layers, 1)[[1]]$data,
      tail(second$layers, 1)[[1]]$data
    )
    expect_error(draw(start_cells = "missing"), "does not match")
    expect_identical(
      exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE),
      !empty
    )
    if (!empty) expect_true(identical(.Random.seed, before))
  }
})

test_that("moscot is an optional trajectory environment with a Python-version profile", {
  legacy <- env_requirements(version = "3.10-1", modules = "moscot")
  modern <- env_requirements(version = "3.12-1", modules = "moscot")

  expect_identical(legacy$packages[["moscot"]], "moscot==0.4.3")
  expect_identical(modern$packages[["moscot"]], "moscot==0.5.2")
  expect_true(all(
    c("scanpy", "cellrank", "moscot") %in% names(modern$packages)
  ))
  expect_identical(modern$packages[["anndata"]], "anndata==0.12.19")
  expect_identical(modern$packages[["jax"]], "jax==0.11.1")
  expect_identical(modern$packages[["jaxlib"]], "jaxlib==0.11.1")
  expect_identical(modern$packages[["flax"]], "flax==0.12.9")
})

test_that("RunCellRank forwards the moscot and real-time configuration", {
  srt <- make_moscot_test_srt()
  captured <- new.env(parent = emptyenv())
  adata_out <- srt
  adata_out$macrostates_fwd <- factor(c("A", "A", "B", "B"))
  adata_out$term_states_fwd <- factor(c("transient", "transient", "B", "B"))
  adata_out$cellrank_moscot_time <- factor(c(0, 0, 1, 1), levels = c(0, 1))

  testthat::local_mocked_bindings(
    .package = "scop",
    PrepareEnv = function(modules, ...) {
      captured$modules <- modules
      NULL
    },
    check_python = function(package, ...) {
      captured$checked <- c(captured$checked, package)
      TRUE
    },
    py_to_r2 = function(x) x,
    srt_to_adata = function(object, layer_x, ...) {
      captured$layer_x <- layer_x
      list(obs = data.frame(cluster = factor(c("a", "a", "b", "b"))))
    },
    palette_colors = function(...) c(a = "#111111", b = "#222222"),
    import_bundled_python = function(...) {
      list(CellRank = function(...) {
        captured$args <- list(...)
        list(
          adata_out,
          "estimator",
          "kernel",
          list(
            temporal = list(
              time_key = "cellrank_moscot_time",
              time_values = c(0, 1)
            ),
            versions = list(cellrank = "2.3.2", moscot = "0.5.2")
          )
        )
      })
    },
    adata_to_srt = function(...) adata_out
  )

  expect_error(RunCellRank(srt = srt), "unused argument")
  expect_no_warning(
    out <- RunCellRank(
      object = srt,
      group.by = "cluster",
      kernel_type = "moscot",
      backend = "python",
      time_field = "day",
      time_values = c(D0 = 0, D1 = 1),
      moscot_args = list(solve = list(epsilon = 0.05, tau_a = 0.95)),
      realtime_args = list(
        transition = list(self_transitions = "all", conn_weight = 0.2)
      ),
      show_plot = FALSE,
      verbose = FALSE
    )
  )

  expect_identical(captured$layer_x, "data")
  expect_true("moscot" %in% captured$modules)
  expect_true("moscot" %in% captured$checked)
  expect_equal(unlist(captured$args$time_values, use.names = FALSE), c(0, 1))
  expect_equal(captured$args$moscot_args$solve$epsilon, 0.05)
  expect_identical(
    captured$args$realtime_args$transition$self_transitions,
    "all"
  )
  expect_false(any(names(captured$args) %in% c("object", "srt")))
  expect_identical(
    out$cellrank_macrostate,
    c(1L, 1L, 2L, 2L) |> stats::setNames(colnames(srt))
  )
  expect_identical(
    out$cellrank_terminal_states,
    c(0L, 0L, 1L, 1L) |> stats::setNames(colnames(srt))
  )
  expect_identical(out@tools$CellRank$temporal$time_key, "cellrank_moscot_time")
  expect_identical(out@tools$CellRank$versions$moscot, "0.5.2")
})

test_that("CellRankPlot supports stored experimental-time flow and earliest starts", {
  srt <- make_moscot_test_srt()
  srt$cluster <- factor(c("A", "A", "B", "B"))
  srt$cellrank_moscot_time <- factor(c(0, 0, 1, 1), levels = c(0, 1))
  transition <- Matrix::sparseMatrix(
    i = c(1L, 2L, 3L, 4L),
    j = c(3L, 4L, 3L, 4L),
    x = c(0.8, 0.7, 1, 1),
    dims = c(4, 4),
    dimnames = list(colnames(srt), colnames(srt))
  )
  srt@tools$CellRank$transition_matrix <- transition
  srt@tools$CellRank$temporal <- list(
    time_key = "cellrank_moscot_time",
    time_values = c(0, 1)
  )
  srt[["umap"]] <- SeuratObject::CreateDimReducObject(
    embeddings = matrix(
      seq_len(8),
      ncol = 2,
      dimnames = list(colnames(srt), c("UMAP_1", "UMAP_2"))
    ),
    key = "UMAP_",
    assay = "RNA"
  )

  expect_s3_class(
    CellRankPlot(srt, plot_type = "flow", group.by = "cluster"),
    "ggplot"
  )
  expect_s3_class(
    CellRankPlot(
      srt,
      plot_type = "random_walks",
      reduction = "umap",
      start_cells = c("c1", "c2"),
      n_sims = 2L,
      max_iter = 2L
    ),
    "ggplot"
  )

  for (origin in colnames(srt)) {
    srt$cellrank_moscot_time <- as.integer(colnames(srt) != origin)
    expected_x <- unname(SeuratObject::Embeddings(srt[["umap"]])[origin, 1L])
    for (starts in list(origin, NULL)) {
      plot <- CellRankPlot(
        srt,
        plot_type = "random_walks",
        reduction = "umap",
        start_cells = starts,
        n_sims = 4L,
        max_iter = 2L
      )
      path <- tail(plot$layers, 1L)[[1L]]$data
      expect_identical(path$x[path$step == 1L], rep(expected_x, 4L))
    }
  }

  plot <- CellRankPlot(
    srt,
    plot_type = "random_walks",
    reduction = "umap",
    start_cells = "c4",
    n_sims = 4L,
    max_iter = 1L
  )
  path <- tail(plot$layers, 1L)[[1L]]$data
  expect_identical(path$step, rep(1L, 4L))
  origin_x <- unname(SeuratObject::Embeddings(srt[["umap"]])["c4", 1L])
  expect_identical(path$x, rep(origin_x, 4L))
})

test_that("moscot transports explicit birth and death priors without Python", {
  srt <- make_moscot_test_srt()
  srt$day <- c(2, 2, 5, 5)
  srt$birth <- c(.2, .4, .55, -.2)
  srt$death <- c(.1, .25, .3, .35)
  srt[["joint"]] <- SeuratObject::CreateDimReducObject(
    embeddings = matrix(
      c(1, 2, 4, 7, 3, 8, 5, 1),
      ncol = 2L,
      dimnames = list(colnames(srt), c("JOINT_1", "JOINT_2"))
    ),
    key = "JOINT_",
    assay = "RNA"
  )
  score <- list(
    proliferation_key = "birth",
    apoptosis_key = "death",
    scaling = .75
  )
  delta <- 3
  mass <- exp((srt$birth - srt$death)[1:2] * delta / score$scaling)
  srt$weight <- c(mass / sum(mass), .5, .5)
  fit <- function(...) {
    cellrank_moscot_transition(
      srt,
      "RNA",
      "data",
      "day",
      NULL,
      list(prepare = c(list(joint_attr = "joint"), list(...))),
      list(transition = list(self_transitions = "diagonal", threshold = NULL)),
      "pca",
      2L,
      1,
      FALSE
    )$transition
  }
  expect_equal(
    fit(a = TRUE, b = TRUE, marginal_kwargs = score),
    fit(a = "weight"),
    tolerance = 1e-14
  )
  expect_identical(fit(b = TRUE, marginal_kwargs = score), fit())
  expect_identical(fit(a = FALSE, b = FALSE, marginal_kwargs = score), fit())
  expect_true(max(abs(fit(a = TRUE, marginal_kwargs = score) - fit())) > 1e-6)
  expect_error(fit(a = TRUE), "require a proliferation or apoptosis score")
  expect_error(
    fit(a = TRUE, marginal_kwargs = list(proliferation_key = "missing")),
    "metadata column"
  )
})

test_that("CellRank real-time flow keeps mass of undisplayed cells in propagation", {
  counts <- Matrix::sparseMatrix(
    i = rep(1L, 4L),
    j = seq_len(4L),
    x = 1,
    dimnames = list("gene", paste0("cell", seq_len(4L)))
  )
  srt <- SeuratObject::CreateSeuratObject(counts)
  srt$stage <- c(0, 1, 1, 2)
  srt$cluster <- c("A", "B", NA, "C")
  cells <- colnames(srt)
  srt@tools$CellRank <- list(
    temporal = list(time_key = "stage", time_values = c(0, 1, 2, 3)),
    transition_matrix = Matrix::sparseMatrix(
      i = c(1L, 1L, 2L, 3L, 4L),
      j = c(2L, 3L, 4L, 4L, 4L),
      x = c(0.25, 0.75, 1, 1, 1),
      dims = c(4L, 4L),
      dimnames = list(cells, cells)
    )
  )
  groups <- c("C", "A", "B", "unused")
  flow <- CellRankPlot(
    srt,
    "flow",
    group.by = "cluster",
    cluster = "A",
    clusters = groups
  )$data
  expect_identical(levels(flow$cluster), groups)
  expect_identical(flow$probability[flow$time == 1 & flow$cluster == "B"], 0.25)
  expect_identical(flow$probability[flow$time == 2 & flow$cluster == "C"], 1)
  expect_true(all(
    flow$probability[flow$time == 3 | flow$cluster == "unused"] == 0
  ))
})

test_that("built-in moscot markers reproduce explicit human and mouse scores", {
  withr::local_seed(731)
  markers <- .moscot_growth_genes
  expect_identical(
    lengths(markers),
    c(
      human_apoptosis = 161L,
      human_proliferation = 97L,
      mouse_apoptosis = 193L,
      mouse_proliferation = 97L
    )
  )
  for (species in c("human", "mouse")) {
    birth <- markers[[paste0(species, "_proliferation")]]
    death <- markers[[paste0(species, "_apoptosis")]]
    features <- unique(c(birth, death, paste0("background", 1:600)))
    counts <- matrix(
      stats::rpois(length(features) * 12L, 4),
      length(features),
      dimnames = list(features, paste0("c", 1:12))
    )
    srt <- SeuratObject::CreateSeuratObject(Matrix::Matrix(
      counts,
      sparse = TRUE
    ))
    srt <- Seurat::NormalizeData(srt, verbose = FALSE)
    srt$day <- rep(c(0, 1), each = 6)
    srt[["joint"]] <- SeuratObject::CreateDimReducObject(
      embeddings = matrix(
        stats::rnorm(24),
        12,
        dimnames = list(colnames(srt), c("JOINT_1", "JOINT_2"))
      ),
      key = "JOINT_",
      assay = "RNA"
    )
    fit <- function(p, a) {
      cellrank_moscot_transition(
        srt,
        "RNA",
        "data",
        "day",
        NULL,
        list(
          prepare = list(joint_attr = "joint"),
          growth = list(gene_set_proliferation = p, gene_set_apoptosis = a)
        ),
        list(
          transition = list(self_transitions = "diagonal", threshold = NULL)
        ),
        "pca",
        2L,
        1,
        FALSE
      )
    }
    builtin <- fit(species, species)
    explicit <- fit(as.list(birth), as.list(death))
    expect_length(builtin$scores, 2L)
    expect_identical(builtin$scores, explicit$scores)
    expect_identical(builtin$transition, explicit$transition)
  }
})
