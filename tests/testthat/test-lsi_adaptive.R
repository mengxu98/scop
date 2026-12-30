test_that("adaptive LSI verifies both singular equations and preserves the RNG", {
  set.seed(117)
  x <- matrix(rpois(200 * 120, 0.32), 200)
  x[, 8] <- 0
  x[2, ] <- 0
  dimnames(x) <- list(
    paste0("g", seq_len(nrow(x))),
    paste0("c", seq_len(ncol(x)))
  )
  counts <- methods::as(x, "dgCMatrix")
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  disk <- thismatrix::write_disk_matrix(counts, path, block_cols = 9L)
  y <- x[-2, ]
  idf <- ncol(y) / rowSums(y)
  tf <- sweep(y, 2, pmax(1, colSums(y)), "/")
  for (method in 1:4) {
    a <- switch(
      method,
      log1p(1e4 * tf * idf),
      tf * log1p(idf),
      log1p(1e4 * tf) * log1p(idf),
      y * idf
    )
    d <- svd(a, nu = 0, nv = 0)$d[1:7]
    for (input in list(counts, disk)) {
      before <- .Random.seed
      z <- RunStreamingLSI(
        input,
        n = 7L,
        method = method,
        tol = 1e-8,
        oversample = 9L,
        chunk.size = 21L,
        verbose = FALSE,
        cores = 2L
      )
      expect_identical(.Random.seed, before)
      expect_true(z$misc$converged)
      expect_lt(z$misc$n_iter, z$misc$max_iter)
      expect_equal(z$d, d, tolerance = 1e-8)
      r <- a %*% z$raw_embeddings - sweep(z$loadings, 2, z$d, "*")
      l <- crossprod(a, z$loadings) - sweep(z$raw_embeddings, 2, z$d, "*")
      expect_lt(max(sqrt(colSums(r^2)) / z$d, sqrt(colSums(l^2)) / z$d), 1e-8)
      expect_equal(
        z$misc$streaming_passes,
        z$misc$input_passes + z$misc$scratch_passes
      )
    }
  }
})

test_that("adaptive LSI reports a missed tolerance and refuses unverified results", {
  set.seed(431)
  x <- Matrix::rsparsematrix(160, 100, density = 0.2, rand.x = function(n) {
    sample(1:5, n, TRUE)
  })
  expect_warning(
    z <- RunStreamingLSI(
      x,
      n = 5,
      tol = 1e-10,
      max.iter = 1L,
      verbose = FALSE,
      cores = 2L
    ),
    "did not converge"
  )
  expect_false(z$misc$converged)
  expect_gt(z$misc$max_relative_residual, 1e-10)
  expect_equal(z$misc$n_iter, 1L)
  expect_error(RunStreamingLSI(x, tol = 0), "positive")
  expect_error(RunStreamingLSI(x, tol = 1e-4, max.iter = 1.5), "positive")
  expect_error(
    RunStreamingLSI(x, tol = 1e-4, verify.residual = FALSE),
    "verify.residual"
  )
  expect_error(
    RunStreamingLSI(x, tol = 1e-4, block.krylov = FALSE),
    "block.krylov"
  )
})

test_that("adaptive LSI stops early on separated signals and cleans temporary blocks", {
  set.seed(38)
  x <- matrix(rpois(140 * 190, 2), 140)
  dimnames(x) <- list(paste0("p", 1:140), paste0("c", 1:190))
  path <- tempfile()
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  d <- thismatrix::write_disk_matrix(x, path, block_cols = 24L)
  before <- list.files(tempdir(), pattern = "^lsi-")
  rows <- seq(1, 139, 2)
  z <- RunStreamingLSI(
    d,
    n = 1,
    features = rownames(x)[rows],
    tol = 1e-4,
    oversample = 5,
    verbose = FALSE,
    cores = 2L
  )
  expect_true(z$misc$converged)
  expect_lt(z$misc$krylov_basis_dim, ncol(x))
  expect_identical(rownames(z$loadings), rownames(x)[rows])
  expect_true(z$misc$cache_tfidf)
  expect_equal(z$misc$input_passes, 4)
  expect_true(all(is.na(z$misc$residual_history[-z$misc$n_iter, "verified"])))
  a <- log1p(
    1e4 * sweep(x[rows, ], 2, colSums(x), "/") * (ncol(x) / rowSums(x[rows, ]))
  )
  expect_equal(z$d, svd(a, nu = 0, nv = 0)$d[1], tolerance = 1e-7)
  expect_error(
    RunStreamingLSI(
      matrix(1, 5, 10),
      n = 3,
      tol = 1e-5,
      cache.tfidf = TRUE,
      verbose = FALSE
    ),
    "rank"
  )
  expect_identical(list.files(tempdir(), pattern = "^lsi-"), before)
})

test_that("adaptive LSI is consistent across thread counts, cache modes, block sizes, and input types", {
  set.seed(2026)
  x <- Matrix::rsparsematrix(300L, 180L, density = 0.15, rand.x = function(n) {
    as.double(sample(1:6, n, TRUE))
  })
  x[4L, ] <- 0
  x[, 11L] <- 0
  dimnames(x) <- list(
    paste0("peak", seq_len(nrow(x))),
    paste0("cell", seq_len(ncol(x)))
  )

  p16 <- tempfile("lsi_bc16_")
  p64 <- tempfile("lsi_bc64_")
  on.exit(unlink(c(p16, p64), recursive = TRUE, force = TRUE), add = TRUE)
  dm16 <- thismatrix::write_disk_matrix(x, p16, block_cols = 16L)
  dm64 <- thismatrix::write_disk_matrix(x, p64, block_cols = 64L)

  res_dgc_c <- RunStreamingLSI(
    x,
    n = 6L,
    method = 1L,
    tol = 1e-7,
    oversample = 10L,
    cache.tfidf = TRUE,
    seed = 42L,
    cores = 1L,
    verbose = FALSE
  )
  res_dm16_1 <- RunStreamingLSI(
    dm16,
    n = 6L,
    method = 1L,
    tol = 1e-7,
    oversample = 10L,
    cache.tfidf = TRUE,
    seed = 42L,
    cores = 1L,
    verbose = FALSE
  )
  res_dm16_4 <- RunStreamingLSI(
    dm16,
    n = 6L,
    method = 1L,
    tol = 1e-7,
    oversample = 10L,
    cache.tfidf = TRUE,
    seed = 42L,
    cores = 4L,
    verbose = FALSE
  )
  res_dm64_4 <- RunStreamingLSI(
    dm64,
    n = 6L,
    method = 1L,
    tol = 1e-7,
    oversample = 10L,
    cache.tfidf = TRUE,
    seed = 42L,
    cores = 4L,
    verbose = FALSE
  )
  res_nocache <- RunStreamingLSI(
    dm16,
    n = 6L,
    method = 1L,
    tol = 1e-7,
    oversample = 10L,
    cache.tfidf = FALSE,
    seed = 42L,
    cores = 4L,
    verbose = FALSE
  )

  for (r in list(res_dgc_c, res_dm16_1, res_dm16_4, res_dm64_4, res_nocache)) {
    expect_true(r$misc$converged)
    expect_lt(r$misc$max_relative_residual, 1e-7)
    expect_equal(r$d, res_dgc_c$d, tolerance = 1e-8)
    sv_r <- svd(
      crossprod(r$raw_embeddings, res_dgc_c$raw_embeddings),
      nu = 0,
      nv = 0
    )$d
    sv_l <- svd(crossprod(r$loadings, res_dgc_c$loadings), nu = 0, nv = 0)$d
    expect_gt(min(sv_r), 1 - 1e-8)
    expect_gt(min(sv_l), 1 - 1e-8)
  }
  expect_equal(res_dm16_1$d, res_dm16_4$d, tolerance = 1e-13)
  expect_equal(
    res_dm16_1$raw_embeddings,
    res_dm16_4$raw_embeddings,
    tolerance = 1e-11
  )
})
