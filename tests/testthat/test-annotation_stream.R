test_that("scOMM uses the same tf_keras runtime with either parent setting", {
  for (value in c("0", "1")) {
    withr::local_envvar(TF_USE_LEGACY_KERAS = value)
    env <- scomm_subprocess_env("python")
    expect_identical(env[["TF_USE_LEGACY_KERAS"]], "1")
    expect_identical(env[["CUDA_VISIBLE_DEVICES"]], "-1")
    expect_identical(Sys.getenv("TF_USE_LEGACY_KERAS"), value)
  }
})

test_that("scOMM preserves the reserved output and rejects it as a training label", {
  x <- Matrix::Matrix(matrix(1:40, 10, 4), sparse = TRUE)
  data <- list(train_x = x, labels = factor(c("A", "B", "A", "unclassified")))
  expect_error(
    run_scomm_subprocess(data, x, "python", 8L, 1L, 2L, 0.5, 1L),
    "reserved"
  )
  data$labels <- factor(c("A", "B", "A", "B"))
  expect_error(
    run_scomm_subprocess(data, x, "python", integer(), 1L, 2L, 0.5, 1L),
    "positive"
  )
})

test_that("sparse reference row joins handle empty columns, reordering and truncation", {
  skip_if_not_installed("thismatrix")
  path <- withr::local_tempdir()
  set.seed(914)
  x <- Matrix::rsparsematrix(600, 2100, .008, rand.x = runif)
  x[, c(1, 2048, 2049, 2100)] <- 0
  x[1:3, ] <- 0
  dimnames(x) <- list(
    paste0("g", seq_len(nrow(x))),
    paste0("c", seq_len(ncol(x)))
  )
  d <- thismatrix::write_disk_matrix(x, file.path(path, "x"), dtype = "float64")
  folder <- file.path(path, "rows")
  tiles <- disk_row_tiles(d, folder, budget = 0)
  expect_gt(length(list.files(folder)), 1L)
  for (i in list(
    1:3,
    c(1L, 3L, 3L),
    1:600,
    sample(600L, 400L, replace = TRUE)
  )) {
    expect_identical(tiles$read(i), x[i, , drop = FALSE])
  }
  expect_error(tiles$read(0L), "Invalid reference row")
  writeBin(1L, file.path(folder, "1"))
  expect_error(tiles$read(1L), "offsets")
})

test_that("DoRothEA blocks respect the randomization axis and global centering", {
  expect_true(dorothea_blockwise("wmean", list(times = 10, seed = 42)))
  expect_false(dorothea_blockwise(
    "wmean",
    list(randomize_type = "cols_independently")
  ))
  expect_false(dorothea_blockwise("wmean", list(seed = NULL)))
  expect_false(dorothea_blockwise("ulm", list(center = TRUE)))
  expect_true(dorothea_blockwise("ulm", list(sparse = FALSE, center = FALSE)))
  expect_false(dorothea_blockwise("viper", list()))
})

test_that("SingleR Wilcoxon keeps zero ties above the signed integer limit", {
  g <- factor(rep(c("a", "b"), each = 2048L))
  x <- Matrix::sparseMatrix(
    i = c(1, 2, 3, 3, 3, 4),
    j = c(4096, 1, 2, 4094, 4096, 10),
    x = c(1, 1, -1, -1, 1, -2),
    dims = c(5L, length(g))
  )
  pairs <- cbind(c(1L, 2L), c(2L, 1L))
  raw <- wilcox_rank_sum_by_pair_sparse(
    Matrix::t(x),
    as.integer(g),
    2L,
    pairs,
    rep(list(1:5), 2L),
    5L
  )
  obs <- singler_wilcox_statistics(x, g, pairs)
  for (b in 1:2) {
    ref <- vapply(
      1:4,
      function(r) {
        v <- as.numeric(x[r, ])
        first <- as.integer(g) == b
        n <- sum(first)
        other <- sum(!first)
        size <- length(v)
        ties <- as.double(table(v))
        u <- sum(rank(v)[first]) - n * (n + 1) / 2
        var <- n *
          other /
          12 *
          (size + 1 - sum(ties^3 - ties) / (size * (size - 1)))
        stats::pnorm(
          (u - n * other / 2 - 0.5) / sqrt(var),
          lower.tail = FALSE,
          log.p = TRUE
        )
      },
      numeric(1L)
    )
    expect_identical(raw[[b]][1:4], ref)
    expect_identical(raw[[b]][5L], 0)
    combined <- metapod::combineParallelPValues(
      list(c(ref, 0)),
      method = "stouffer",
      weights = 2048^2,
      log.p = TRUE
    )$p.value
    expect_identical(obs[[b]], combined)
  }
})

test_that("SingleR directed ranks agree with scran for signed sparse values", {
  skip_if_not_installed("scran")
  set.seed(10)
  x <- Matrix::rsparsematrix(79L, 45L, 0.37, rand.x = function(n) {
    sample(-4:4, n, TRUE)
  })
  g <- factor(rep(c("C", "B", "A"), 15))
  z <- scran::pairwiseWilcox(
    x,
    groups = as.character(g),
    direction = "up",
    log.p = TRUE
  )
  pairs <- rbind(
    match(z$pairs$first, levels(g)),
    match(z$pairs$second, levels(g))
  )
  obs <- singler_wilcox_statistics(x, g, pairs)
  for (k in seq_along(obs)) {
    expect_identical(obs[[k]], z$statistics[[k]]$log.p.value)
  }
})

test_that("DoRothEA row permutations recover the complete WMEAN table across blocks", {
  skip_if_not_installed("decoupleR")
  skip_if_not_installed("thismatrix")
  set.seed(190)
  x <- Matrix::Matrix(
    matrix(
      sample(0:6, 20L * 259L, replace = TRUE),
      20L,
      dimnames = list(paste0("g", 1:20), paste0("c", 259:1))
    ),
    sparse = TRUE
  )
  net <- data.frame(
    tf = rep(c("A", "B"), each = 10),
    target = rownames(x),
    mor = rep(c(1, -1), 10)
  )
  d <- thismatrix::write_disk_matrix(
    x,
    file.path(withr::local_tempdir(), "matrix")
  )
  testthat::local_mocked_bindings(
    disk_chunk_width = function(x) 128L,
    .package = "scop"
  )
  run <- function(m) {
    z <- SeuratObject::CreateSeuratObject(m)
    RunDorothea(
      z,
      layer = "counts",
      method = "wmean",
      regulons = net,
      options = list(times = 4L, seed = 12L),
      new_assay = FALSE,
      add_meta = FALSE,
      verbose = FALSE
    )@tools$Dorothea
  }
  expect_identical(run(d), run(x))
})
