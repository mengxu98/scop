test_that("grouped reference passes retain exact signed medians and ordered moments", {
  skip_if_not_installed("SingleR")
  skip_if_not_installed("thismatrix")
  set.seed(713)
  x <- Matrix::rsparsematrix(101L, 519L, .5, rand.x = function(n) {
    sample(-3:7, n, TRUE)
  })
  x[1L, ] <- 0
  x[2L, ] <- rep(c(-3, 0, 0, 8), length.out = ncol(x))
  dimnames(x) <- list(
    paste0("g", seq_len(nrow(x))),
    paste0("c", seq_len(ncol(x)))
  )
  d <- thismatrix::write_disk_matrix(
    x,
    file.path(withr::local_tempdir(), "d"),
    dtype = "float64"
  )
  g <- factor(rep(c("C", "A", "B", "A"), length.out = ncol(d)))
  moments <- ordered_group_rows(d, g, variance = TRUE)
  med <- singler_classic_screen(d, g, moments$stored, moments$sizes)$medians
  for (j in seq_along(levels(g))) {
    values <- x[, as.integer(g) == j, drop = FALSE]
    expect_identical(med[, j], apply(as.matrix(values), 1, stats::median))
    if (singler_needs_variance(d, g, list(ntop = 5L))) {
      expect_identical(
        moments$variance[, j],
        unname(MatrixGenerics::rowVars(values))
      )
    }
  }
  expect_identical(
    ordered_group_rows(d)$means[, 1L],
    unname(rowMeans(as.matrix(x)))
  )
  expect_error(ordered_group_rows(d, g[-1L]), "Invalid column groups")
  expect_error(
    ordered_group_rows(d, factor(rep(NA_character_, ncol(d)))),
    "group"
  )
})

test_that("SingleR clusters on the full reference even when query genes are absent", {
  skip_if_not_installed("SingleR")
  skip_if_not_installed("thismatrix")
  set.seed(92)
  x <- Matrix::rsparsematrix(270L, 120L, 0.68, rand.x = runif)
  dimnames(x) <- list(
    paste0("g", seq_len(nrow(x))),
    paste0("x", seq_len(ncol(x)))
  )
  g <- factor(rep(c("B", "C", "A"), length.out = ncol(x)))
  x[151:170, ] <- 40 * x[151:170, ]
  d <- thismatrix::write_disk_matrix(
    x,
    file.path(withr::local_tempdir(), "ref"),
    dtype = "float64"
  )
  markers <- rownames(x)[1:35]
  for (k in c(1L, 3L, 50L)) {
    args <- list(ncenters = k, ntop = 41L, rank = 5L)
    moments <- if (singler_needs_variance(d, g, args)) {
      ordered_group_rows(d, g, TRUE)
    }
    set.seed(815)
    expected <- do.call(
      SingleR::aggregateReference,
      c(list(ref = x, labels = as.character(g)), args)
    )
    set.seed(815)
    result <- do.call(
      singler_aggregate,
      c(list(ref = d, labels = g, markers = markers, moments = moments), args)
    )
    expect_identical(
      unname(as.matrix(result$ref)),
      unname(as.matrix(SummarizedExperiment::assay(expected)[
        markers,
        ,
        drop = FALSE
      ]))
    )
    expect_identical(result$labels, expected$label)
  }
  run <- function(mat, labels = NULL) {
    s <- SeuratObject::CreateSeuratObject(mat)
    SeuratObject::LayerData(s, layer = "data") <- mat
    if (!is.null(labels)) {
      s$lab <- labels
    }
    s
  }
  q <- x[1:115, 1:22]
  reference <- run(d, g)
  query <- run(q)
  set.seed(45)
  expected <- SingleR::SingleR(
    test = q,
    ref = x,
    labels = g,
    de.method = "classic",
    aggr.ref = TRUE,
    aggr.args = list(ntop = 41L, rank = 5L),
    num.threads = 1L
  )
  original <- disk_ensure_dgc
  testthat::local_mocked_bindings(
    disk_ensure_dgc = function(x, features = NULL, cells = NULL) {
      if (is_disk_matrix(x) && is.null(features) && is.null(cells)) {
        stop("Whole reference read")
      }
      original(x, features, cells)
    },
    .package = "scop"
  )
  set.seed(45)
  z <- suppressWarnings(RunSingleR(
    query,
    reference,
    ref_group = "lab",
    de.method = "classic",
    aggr.ref = TRUE,
    aggr.args = list(ntop = 41L, rank = 5L),
    verbose = FALSE
  ))
  labels <- expected$pruned.labels
  scores <- expected$scores[cbind(
    seq_along(labels),
    match(labels, colnames(expected$scores))
  )]
  expect_identical(unname(z$singler_annotation), unname(labels))
  expect_identical(unname(z$singler_score), unname(scores))
})

test_that("DoRothEA global centering, VIPER rank limits and independent draws survive block tails", {
  skip_if_not_installed("thismatrix")
  skip_if_not_installed("decoupleR")
  set.seed(664)
  x <- matrix(
    sample(1:5, 24L * 17L, TRUE),
    24L,
    dimnames = list(paste0("g", 1:24), paste0("c", 17:1))
  )
  x[1, 16] <- 42
  net <- data.frame(
    tf = rep(c("Z", "A", "B"), each = 8),
    target = rownames(x),
    mor = rep(c(-1, .75, -.25, .5), 6)
  )
  x <- thisutils::as_dgc_matrix(x)
  d <- thismatrix::write_disk_matrix(x, file.path(withr::local_tempdir(), "d"))
  testthat::local_mocked_bindings(
    disk_chunk_width = function(x) 5L,
    .package = "scop"
  )
  run <- function(mat, method, options) {
    z <- SeuratObject::CreateSeuratObject(mat)
    RunDorothea(
      z,
      layer = "counts",
      regulons = net,
      method = method,
      options = options,
      new_assay = FALSE,
      add_meta = FALSE,
      verbose = FALSE
    )@tools$Dorothea
  }
  methods <- list(
    ulm = list(center = TRUE),
    wmean = list(times = 7L, seed = 51L, randomize_type = "cols_independently")
  )
  if (isTRUE(check_r("viper", install = FALSE, verbose = FALSE)[["viper"]])) {
    methods$viper <- list(pleiotropy = FALSE)
  }
  for (method in names(methods)) {
    params <- methods[[method]]
    expect_false(identical(dorothea_disk_route(method, params), "memory"))
    expect_identical(run(d, method, params), run(x, method, params))
  }
})
