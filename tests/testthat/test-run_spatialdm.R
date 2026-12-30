make_spatialdm_test_object <- function() {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")
  counts <- Matrix::Matrix(
    matrix(
      c(
        4,
        0,
        1,
        2,
        0,
        3,
        2,
        0,
        2,
        1,
        0,
        4
      ),
      nrow = 3,
      byrow = TRUE
    ),
    sparse = TRUE
  )
  rownames(counts) <- c("L1", "R1", "G1")
  colnames(counts) <- paste0("spot", 1:4)
  object <- Seurat::CreateSeuratObject(counts = counts)
  object <- Seurat::NormalizeData(object, verbose = FALSE)
  object[["col"]] <- c(0, 1, 0, 1)
  object[["row"]] <- c(0, 0, 1, 1)
  object
}

mock_spatialdm_execution <- function(
  input,
  species,
  lr.database,
  parameters,
  result.name,
  envname,
  verbose
) {
  cells <- input$cells
  global <- data.frame(
    interaction = "L1_R1",
    Ligand0 = "L1",
    Receptor0 = "R1",
    moran_r = 0.8,
    z_score = 4,
    pvalue = 0.001,
    fdr = 0.01,
    selected = TRUE,
    n_spots = 2,
    score_type = "spatial_association",
    stringsAsFactors = FALSE
  )
  rownames(global) <- global$interaction
  local_matrix <- matrix(
    c(0.5, 0.1, 0.2, 0.7),
    nrow = 1,
    dimnames = list("L1_R1", cells)
  )
  weights <- Matrix::Diagonal(length(cells))
  dimnames(weights) <- list(cells, cells)
  list(
    global = global,
    local = list(
      local_i = local_matrix,
      local_i_r = local_matrix,
      local_z = local_matrix,
      local_p = local_matrix,
      selected_spots = local_matrix > 0.4
    ),
    coordinates = data.frame(
      cell_id = cells,
      x = c(0, 1, 0, 1),
      y = c(0, 0, 1, 1)
    ),
    weights = list(secreted = weights, contact = weights),
    manifest = list(versions = list(SpatialDM = "0.3.1"))
  )
}

test_that("SpatialDM stores spatial association semantics without fake edges", {
  srt <- make_spatialdm_test_object()
  testthat::local_mocked_bindings(
    spatialdm_execute = mock_spatialdm_execution,
    .package = "scop"
  )
  out <- scop::RunSpatialDM(
    srt,
    lr.database = data.frame(
      ligand = "L1",
      receptor = "R1",
      annotation = "Secreted Signaling"
    ),
    image = NULL,
    coord.cols = c("col", "row"),
    l = 1.2,
    verbose = FALSE
  )
  expect_identical(out@tools$SpatialDM$method, "SpatialDM")
  expect_identical(
    out@tools$SpatialDM$result_type,
    "spatial_ligand_receptor_association"
  )
  expect_identical(out@tools$SpatialDM$global$score_type, "spatial_association")
  expect_identical(out@tools$SpatialDM$parameters$coordinate_space, "raw")
  expect_identical(out@tools$SpatialDM$cells, colnames(srt))
  expect_identical(out@tools$SpatialDM$features, rownames(srt))
  expect_identical(out@tools$SpatialDM$source$spatial$coordinate_space, "raw")
  expect_identical(out@tools$SpatialDM$provenance$commit, NA_character_)
  expect_true(is.null(out@tools$CCC))
  expect_equal(scop::GetSpatialDMResult(out, type = "global")$moran_r, 0.8)
  expect_s3_class(scop::SpatialDMPlot(out, plot_type = "global"), "ggplot")
  saved <- out@tools$SpatialDM$results$default$global
  saved <- saved[rep(1L, 30L), , drop = FALSE]
  saved$moran_r <- seq(.1, .9, length.out = nrow(saved))
  saved$pvalue <- c(seq(.02, .3, length.out = 29L), 1e-17)
  saved$fdr <- NA_real_
  out@tools$SpatialDM$results$default$global <- saved
  global <- scop::SpatialDMPlot(out, plot_type = "global")
  expect_identical(global$labels$y, "-log10(p-value)")
  expect_equal(sort(global$data$minus_log10_p), sort(-log10(saved$pvalue)))
  expect_length(global$layers, 1L)
  saved$fdr[1L] <- .1
  out@tools$SpatialDM$results$default$global <- saved
  global <- scop::SpatialDMPlot(out, plot_type = "global")
  expect_identical(global$labels$y, "-log10(FDR)")
  expect_equal(global$data$minus_log10_p, 1)
  expect_true(inherits(
    scop::SpatialDMPlot(out, plot_type = "weights", spot = "spot1"),
    c("ggplot", "patchwork")
  ))
  expect_true(inherits(
    scop::SpatialDMPlot(out, plot_type = "local", pair = "L1_R1"),
    c("patchwork", "ggplot")
  ))
})

test_that("SpatialDM method does not require group.by in RunCCC", {
  srt <- make_spatialdm_test_object()
  mock_runner <- function(object, verbose = TRUE, ...) {
    srt <- object
    srt@tools$SpatialDM <- list(
      method = "SpatialDM",
      results = list(default = list()),
      active_result = "default",
      result = list(),
      global = data.frame(),
      local = list(),
      parameters = list(),
      provenance = list()
    )
    srt
  }
  testthat::local_mocked_bindings(
    RunSpatialDM = mock_runner,
    .package = "scop"
  )
  out <- scop::RunCCC(
    srt,
    methods = "SpatialDM",
    method_params = list(SpatialDM = list(coord.cols = c("col", "row"))),
    verbose = FALSE
  )
  expect_identical(out@tools$RunCCC$completed_methods, "SpatialDM")
  expect_identical(out@tools$CCC$long_table, data.frame())
  expect_identical(out@tools$CCC$association_methods, "SpatialDM")
})

test_that("SpatialDM never silently selects one of several images", {
  srt <- make_spatialdm_test_object()
  assay <- SeuratObject::DefaultAssay(srt)
  srt[["slice1"]] <- SeuratObject::CreateFOV(
    data.frame(x = c(0, 1), y = c(0, 1), row.names = c("spot1", "spot2")),
    type = "centroids",
    assay = assay,
    key = "sdm1_"
  )
  srt[["slice2"]] <- SeuratObject::CreateFOV(
    data.frame(x = c(2, 3), y = c(1, 2), row.names = c("spot3", "spot4")),
    type = "centroids",
    assay = assay,
    key = "sdm2_"
  )
  expect_error(
    scop::RunSpatialDM(srt, l = 1.2, verbose = FALSE),
    "Multiple spatial images"
  )
})

test_that("SpatialDM backend failure leaves the object unchanged", {
  srt <- make_spatialdm_test_object()
  before <- srt@tools
  testthat::local_mocked_bindings(
    spatialdm_execute = function(...) stop("SpatialDM backend failed"),
    .package = "scop"
  )
  expect_error(
    scop::RunSpatialDM(srt, l = 1.2, verbose = FALSE),
    "backend failed"
  )
  expect_identical(srt@tools, before)
})

test_that("SpatialDM requires coordinates but no groups and cannot yield interaction edges", {
  args <- ccc_run_method_args("SpatialDM", "input", NULL, "auto", FALSE, 0.05)
  expect_false("group.by" %in% names(args))
  expect_false(ListMethods("ccc")$benchmark[
    ListMethods("ccc")$method == "SpatialDM"
  ])
  srt <- suppressWarnings(SeuratObject::CreateSeuratObject(matrix(
    1:6,
    2L,
    dimnames = list(c("a", "b"), letters[1:3])
  )))
  expect_error(ccc_preflight_method("SpatialDM", srt, list()), "spatial image")
  srt$col <- 1:3
  srt$row <- 1:3
  expect_true(ccc_preflight_method("SpatialDM", srt, list()))
  expect_identical(
    getFromNamespace("ccc_bundle_long_table", "scop")(
      structure(list(), class = "Seurat"),
      "SpatialDM",
      bundle = list()
    ),
    data.frame()
  )
})

test_that("SpatialDM uses a standalone pinned Python environment", {
  req <- getFromNamespace("env_requirements", "scop")(
    modules = "spatialdm",
    verbose = FALSE
  )
  expect_identical(req$python, "3.10-1")
  expect_identical(unname(req$packages[["SpatialDM"]]), "SpatialDM==0.3.1")
  expect_match(unname(req$packages[["scipy"]]), "scipy==1.11.4")
  expect_match(unname(req$packages[["anndata"]]), "anndata==0.10.8")
  expect_error(
    getFromNamespace("normalize_env_modules", "scop")(c("spatialdm", "scanpy")),
    "standalone"
  )
})

test_that("SpatialDM returned spot and interaction identifiers stay exact", {
  coords <- withr::local_tempfile()
  writeLines(
    c("cell_id\tx\ty", "001\t1.5\t0", "NA\t2\t3", "a#b\t4\t5", "O'Neil\t6\t7"),
    coords
  )
  out <- spatialdm_read_table(coords, c("cell_id", "x", "y"), "coordinates")
  expect_identical(out$cell_id, c("001", "NA", "a#b", "O'Neil"))
  expect_identical(out$x, c(1.5, 2, 4, 6))
  expect_identical(out$y, c(0L, 3L, 5L, 7L))
  writeLines(c("cell_id\tx\ty", "001\t1.5\t0", "002\t2\t3"), coords)
  numeric_ids <- spatialdm_read_table(coords, "cell_id", "coordinates")
  expect_identical(numeric_ids$cell_id, c("001", "002"))

  local <- withr::local_tempfile()
  writeLines(c("\t001\t  padded  ", "007\t1.5\tNaN", "NA\t2\t0"), local)
  scores <- spatialdm_read_matrix(local, c("001", "  padded  "))
  expect_identical(rownames(scores), c("007", "NA"))
  expect_identical(colnames(scores), c("001", "  padded  "))
  expect_identical(unname(scores), matrix(c(1.5, 2, NA_real_, 0), nrow = 2))
  expect_error(
    spatialdm_read_matrix(local, c("  padded  ", "001")),
    "spot IDs are misaligned"
  )

  global <- withr::local_tempfile()
  writeLines(
    c(
      "interaction,annotation,z_score,selected",
      "007,NA,NaN,TRUE",
      "NA,020,2,FALSE"
    ),
    global
  )
  result <- spatialdm_read_table(global, "interaction", "global", sep = ",")
  expect_identical(result$interaction, c("007", "NA"))
  expect_identical(result$annotation, c("NA", "020"))
  expect_identical(as.numeric(result$z_score), c(NA_real_, 2))
  expect_identical(result$selected, c(TRUE, FALSE))
})

test_that("SpatialDM global-only sends the flag and retains no local results", {
  srt <- make_spatialdm_test_object()
  calls <- logical()
  ids <- c("L1_R1", "L2_R2", "L3_R3")
  testthat::local_mocked_bindings(
    spatialdm_runtime = function(...) "python",
    runner_system2 = function(command, args, env, stdout, stderr) {
      cfg <- runner_read_json(file.path(dirname(stdout), "config.json"))
      calls <<- c(calls, cfg$run_local)
      cells <- colnames(srt)
      run_local <- if (is.null(cfg$run_local)) TRUE else cfg$run_local
      retained <- ids[run_local & selected]
      global <- data.frame(
        interaction = ids,
        moran_r = c(0.8, 0.3, -0.1),
        z_score = c(4, 2, -1),
        pvalue = c(0.001, 0.04, 0.9),
        selected = selected,
        n_spots = ifelse(ids %in% retained, length(cells), 0L)
      )
      utils::write.csv(
        global,
        file.path(cfg$output_dir, "global.csv"),
        row.names = FALSE
      )
      coordinates <- data.frame(
        cell_id = cells,
        x = c(0, 1, 0, 1),
        y = c(0, 0, 1, 1)
      )
      utils::write.table(
        coordinates,
        file.path(cfg$output_dir, "coordinates.tsv"),
        row.names = FALSE,
        sep = "\t"
      )
      local <- matrix(
        1,
        nrow = length(retained),
        ncol = length(cells),
        dimnames = list(retained, cells)
      )
      for (name in c(
        "local_i",
        "local_i_r",
        "local_z",
        "local_p",
        "selected_spots"
      )) {
        utils::write.table(
          local,
          file.path(cfg$output_dir, paste0(name, ".tsv")),
          col.names = NA,
          sep = "\t"
        )
      }
      for (name in c("weight.mtx", "nearest_neighbors.mtx")) {
        Matrix::writeMM(
          Matrix::Diagonal(length(cells)),
          file.path(cfg$output_dir, name)
        )
      }
      runner_write_json(
        list(
          schema_version = 1L,
          backend = "SpatialDM",
          n_obs = length(cells),
          n_vars = nrow(srt),
          cell_ids = cells,
          feature_ids = rownames(srt),
          coordinate_space = "raw",
          n_candidate_pairs = length(ids),
          n_selected_pairs = sum(selected)
        ),
        file.path(cfg$output_dir, "manifest.json")
      )
      0L
    },
    .package = "scop"
  )
  for (selected in list(rep(FALSE, 3L), c(TRUE, FALSE, TRUE), rep(TRUE, 3L))) {
    full <- RunSpatialDM(
      srt,
      l = 1.2,
      run.local = TRUE,
      verbose = FALSE
    )@tools$SpatialDM
    global <- RunSpatialDM(
      srt,
      l = 1.2,
      run.local = FALSE,
      verbose = FALSE
    )@tools$SpatialDM
    scores <- setdiff(names(full$global), "n_spots")
    expect_identical(global$global[scores], full$global[scores])
    expect_identical(global$global$selected, selected)
    expect_true(all(global$global$n_spots == 0))
    expect_identical(
      rownames(full$local$selected_spots) %||% character(),
      ids[selected]
    )
    expect_true(all(vapply(
      global$local,
      function(x) {
        nrow(x) == 0L && identical(colnames(x), colnames(srt))
      },
      logical(1)
    )))
    expect_identical(global$summary$n_selected_spots, 0L)
  }
  expect_identical(calls, rep(c(TRUE, FALSE), 3L))
})

test_that("SpatialDM weight cutoff retains the original spot axes", {
  python <- Sys.which("python3")
  skip_if(!nzchar(python))
  skip_if(
    system2(
      python,
      c("-c", shQuote("import spatialdm")),
      stdout = FALSE,
      stderr = FALSE
    ) !=
      0
  )
  testthat::local_mocked_bindings(
    spatialdm_runtime = function(...) python,
    .package = "scop"
  )
  srt <- make_spatialdm_test_object()
  out <- RunSpatialDM(
    srt,
    coord.cols = c("col", "row"),
    l = .85,
    cutoff = .4,
    n_neighbors = 4L,
    n_neighbor_layers = 4L,
    single_cell = TRUE,
    min_cell = 1L,
    lr.database = data.frame(
      ligand = "L1",
      receptor = "R1",
      annotation = "Secreted Signaling"
    ),
    run.local = FALSE,
    verbose = FALSE
  )
  w <- GetSpatialDMResult(out, type = "weights")
  xy <- as.matrix(srt[[]][, c("col", "row")])
  expected <- exp(-as.matrix(stats::dist(xy))^2 / (2 * .85^2))
  diag(expected) <- 0
  secreted <- expected
  secreted[secreted < .4] <- 0
  expect_equal(
    as.matrix(w$contact),
    expected * 4 / sum(expected),
    tolerance = 1e-15
  )
  expect_equal(
    as.matrix(w$secreted),
    secreted * 4 / sum(secreted),
    tolerance = 1e-15
  )
})

test_that("unused raw features do not change local SpatialDM statistics", {
  python <- Sys.which("python3")
  skip_if(!nzchar(python))
  skip_if(
    system2(
      python,
      c("-c", shQuote("import spatialdm")),
      stdout = FALSE,
      stderr = FALSE
    ) !=
      0
  )
  testthat::local_mocked_bindings(
    spatialdm_runtime = function(...) python,
    .package = "scop"
  )
  srt <- make_spatialdm_test_object()
  local_stats <- function(object) {
    out <- RunSpatialDM(
      object,
      coord.cols = c("col", "row"),
      l = 1,
      n_neighbors = 4L,
      n_neighbor_layers = 4L,
      min_cell = 1L,
      global.fdr = FALSE,
      global.threshold = 0.999,
      lr.database = data.frame(
        ligand = "L1",
        receptor = "R1",
        annotation = "Secreted Signaling"
      ),
      verbose = FALSE
    )
    GetSpatialDMResult(out, type = "local")
  }
  full <- local_stats(srt)
  expect_gt(nrow(full$local_z), 0L)
  expect_identical(full, local_stats(subset(srt, features = c("L1", "R1"))))
})

test_that("SpatialDM permutation retains the contact and secreted tail counts", {
  python <- Sys.which("python3")
  skip_if(!nzchar(python))
  skip_if(
    system2(
      python,
      c("-c", shQuote("import spatialdm")),
      stdout = FALSE,
      stderr = FALSE
    ) !=
      0
  )
  testthat::local_mocked_bindings(
    spatialdm_runtime = function(...) python,
    .package = "scop"
  )
  srt <- make_spatialdm_test_object()
  srt[["col"]] <- c(0, .7, 1.8, 2.3)
  srt[["row"]] <- c(0, .2, 1.1, .8)
  out <- RunSpatialDM(
    srt,
    coord.cols = c("col", "row"),
    l = .9,
    n_neighbors = 4L,
    n_neighbor_layers = 2L,
    min_cell = 1L,
    method = "permutation",
    n_perm = 19L,
    global.fdr = FALSE,
    global.threshold = .999,
    local.threshold = .6,
    seed = 7L,
    lr.database = data.frame(
      ligand = c("L1", "G1"),
      receptor = c("R1", "L1"),
      annotation = c("Cell-Cell Contact", "Secreted Signaling")
    ),
    verbose = FALSE
  )
  local <- GetSpatialDMResult(out, type = "local")
  expected <- matrix(
    c(12, 11, 11, 10, 9, 19, 19, 9) / 19,
    nrow = 2L,
    byrow = TRUE,
    dimnames = list(c("L1_R1", "G1_L1"), colnames(srt))
  )
  expect_equal(local$local_p, expected, tolerance = 1e-15)
  expect_identical(local$selected_spots, expected < .6)
  expect_true(all(is.na(local$local_z)))
  weights <- GetSpatialDMResult(out, type = "weights")
  for (matrix in weights) {
    expect_false(is.unsorted(matrix@i * ncol(matrix) + matrix@j))
  }
})
