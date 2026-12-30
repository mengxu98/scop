test_that("sparse activity ranks include negative ties, explicit zeros and unselected extremes", {
  x <- matrix(c(-3, 0, -3, 6, 0, 2, rep(0, 6), 1, 1, 1, 3, 4, 4), nrow = 6L)
  d <- thisutils::as_dgc_matrix(x)
  d@x[4L] <- 0
  x <- as.matrix(d)
  kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
  rows <- c(5L, 2L, 1L)
  out <- kernel$sparse_activity_ranks(d, rows)
  ranks <- apply(x, 2L, rank) / (nrow(x) + 1)
  expect_identical(out$ranks, ranks[rows, ])
  expect_identical(out$extent, apply(2 * abs(ranks - .5), 2L, max))
  expect_error(kernel$sparse_activity_ranks(d, c(2L, 2L)), "target")
  expect_error(kernel$sparse_activity_ranks(d, 0L), "target")
})

test_that("permutations reproduce sample.int and the next block's RNG state", {
  kernel <- Rcpp::Module("scop_native", PACKAGE = "scop")
  x <- matrix(as.double(1:65), nrow = 13L)
  index <- c(11L, 1L, 7L)
  withr::local_seed(913)
  ref <- vapply(
    seq_len(ncol(x)),
    function(j) {
      x[sample.int(nrow(x))[index], j]
    },
    numeric(length(index))
  )
  expected <- .Random.seed
  set.seed(913)
  expect_identical(kernel$activity_permutation(x, index, 0L), ref)
  expect_identical(.Random.seed, expected)
  set.seed(913)
  invisible(kernel$activity_permutation(matrix(0, 13L, 0L), index, ncol(x)))
  expect_identical(.Random.seed, expected)
})

test_that("large VIPER networks reuse rank corrections and keep condition order", {
  skip_if_not_installed("decoupleR")
  skip_if_not_installed("viper")
  withr::local_seed(349)
  x <- matrix(
    sample(-2:3, 1400L * 17L, TRUE),
    1400L,
    dimnames = list(paste0("g", 1:1400), paste0("c", 17:1))
  )
  x[1:850, 1] <- 3
  x[1:650, 2] <- 0
  net <- data.frame(
    tf = rep(c("B", "A", "C"), each = 600L),
    target = rownames(x)[c(1:600, 301:900, 601:1200)],
    mor = rep(c(.25, 1, 1, -.5), 450L)
  )
  mat <- thisutils::as_dgc_matrix(x)
  d <- thismatrix::write_disk_matrix(
    mat,
    file.path(withr::local_tempdir(), "v"),
    dtype = "float64"
  )
  testthat::local_mocked_bindings(
    disk_chunk_width = function(x) 4L,
    .package = "scop"
  )
  run <- function(y, correct) {
    s <- SeuratObject::CreateSeuratObject(y)
    RunDorothea(
      s,
      layer = "counts",
      regulons = net,
      method = "viper",
      options = list(pleiotropy = correct),
      new_assay = FALSE,
      add_meta = FALSE,
      verbose = FALSE
    )@tools$Dorothea$result
  }
  for (flag in c(FALSE, TRUE)) {
    expect_identical(run(d, flag), run(mat, flag))
  }
})

test_that("spatial blocks preserve global Moran ranks and adjusted p-values", {
  withr::local_seed(81)
  x <- matrix(
    as.double(sample(0:8, 21L * 12L, TRUE)),
    21L,
    dimnames = list(paste0("g", 1:21), paste0("s", 1:12))
  )
  d <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    file.path(withr::local_tempdir(), "x")
  )
  testthat::local_mocked_bindings(
    disk_feature_blocks = function(x) {
      if (is_disk_matrix(x)) {
        disk_analysis_blocks(nrow(x), ncol(x), cap = 5L)
      } else {
        list(seq_len(nrow(x)))
      }
    },
    .package = "scop"
  )
  w <- 1 * (abs(outer(1:12, 1:12, "-")) == 1)
  dimnames(w) <- list(colnames(x), colnames(x))
  run <- function(y) {
    meringue_run_autocorrelation(
      y,
      w,
      rowSums(x > 0),
      nperm = 23L,
      seed = 1L,
      backend = "cpp"
    )
  }
  expect_identical(run(d), run(x))
  calls <- integer()
  f <- function(input) {
    calls <<- c(calls, nrow(input))
    input * 2
  }
  expect_identical(smoothclust_expression(f, list(input = d)), x * 2)
  expect_identical(calls, c(rep(5L, 4L), 1L))
})

test_that("fractional and signed corrections preserve disk views and expire with their caller", {
  x <- matrix(
    c(1.25, 2.5, 3.5, 0, 0, 8.25),
    2L,
    dimnames = list(c("a", "b"), letters[3:5])
  )
  tmp <- withr::local_tempdir()
  mat <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    file.path(tmp, "x"),
    dtype = "float64"
  )
  testthat::local_mocked_bindings(
    GetAssayData5 = function(...) mat,
    .package = "scop"
  )
  check <- function() {
    out <- rctd_get_count_matrix(
      NULL,
      "RNA",
      "counts",
      c("b", "a"),
      verbose = FALSE
    )
    expect_s4_class(out, "DiskMatrix")
    expect_identical(as.matrix(out), round(x[2:1, ]))
    out@path
  }
  path <- check()
  expect_false(dir.exists(path))
  expect_error(
    rctd_get_count_matrix(NULL, "RNA", "counts", round_counts = FALSE),
    "non-integer"
  )
  expect_identical(as.matrix(mat), x)
  x[1, 3] <- -7
  mat <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    file.path(tmp, "y"),
    dtype = "float64"
  )
  z <- spotlight_get_matrix(NULL, "RNA", "counts", c("a", "b"))
  expect_s4_class(z, "DiskMatrix")
  expect_identical(as.matrix(z), pmax(x, 0))
  expect_identical(as.matrix(mat), x)
})

test_that("mapped projection features select first matches and preserve incoming order", {
  x <- matrix(0, 5L, 3L, dimnames = list(letters[1:5], LETTERS[1:3]))
  ref <- matrix(1:6, ncol = 2L, dimnames = list(c("Y", "Z", "X"), NULL))
  args <- list(gname = c("Z", "X", "Z", "Y", "Q"), ref.m = ref)
  out <- cellcycle_projection_rows(x, args)
  expect_identical(out$rows, c(1L, 2L, 4L))
  expect_identical(out$args$gname, c("Z", "X", "Y"))
  expect_identical(out$args$ref.m, ref)
})

test_that("homolog collapse keeps its private path and sums reordered blocks", {
  x <- matrix(
    c(2^32 - 1, 9, 2, 1, 3, 8),
    nrow = 3L,
    dimnames = list(letters[1:3], LETTERS[1:2])
  )
  d <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    file.path(withr::local_tempdir(), "x")
  )
  out <- ConvertHomologs_collapse_matrix(
    d[, 2:1, drop = FALSE],
    c("z", "y", "z")
  )
  on.exit(unlink(out@path, recursive = TRUE), add = TRUE)
  expect_true(startsWith(basename(out@path), "homologs-"))
  expect_identical(
    as.matrix(out),
    rbind(z = c(B = 9, A = 2^32 + 1), y = c(B = 3, A = 9))
  )
})

test_that("GENIE3 target blocks preserve predictor order, self exclusion and RNG", {
  skip_if_not_installed("GENIE3")
  withr::local_seed(16)
  x <- matrix(
    runif(274 * 16),
    274L,
    dimnames = list(paste0("g", 1:274), paste0("c", 1:16))
  )
  d <- thismatrix::write_disk_matrix(
    thisutils::as_dgc_matrix(x),
    file.path(withr::local_tempdir(), "g"),
    dtype = "float64"
  )
  regs <- rownames(x)[c(6, 1, 3, 2)]
  genes <- rownames(x)[269:5]
  run <- function(y) {
    set.seed(499)
    z <- RunGENIE3(
      y,
      regulators = regs,
      targets = genes,
      nTrees = 3L,
      verbose = FALSE
    )
    list(z, .Random.seed)
  }
  expect_identical(run(d), run(x))
  set.seed(499)
  w <- GENIE3::GENIE3(
    x,
    regulators = regs,
    targets = genes,
    nTrees = 3L,
    nCores = 1L
  )
  reference <- GENIE3::getLinkList(w)
  names(reference)[1:3] <- c("TF", "target", "importance")
  expected <- cap_grn_edges_per_target(reference)
  expect_identical(run(d)[[1L]], expected)
  testthat::local_mocked_bindings(
    matrix_value_issue = function(...) stop("unexpected second read"),
    .package = "scop"
  )
  expect_no_warning(
    actual <- RunGRN(
      d,
      regulators = regs,
      targets = genes,
      methods = "genie3",
      nTrees = 3L,
      seed = 499L,
      verbose = FALSE
    )
  )
  expect_identical(actual, expected)
})
