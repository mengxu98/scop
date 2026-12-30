test_that("fused Poisson deviance and gradient preserve GLM arithmetic", {
  withr::local_seed(493L)
  for (i in c(1L, 3L, 16L, 33L)) {
    y <- matrix(as.double(sample(c(0L, 1L, 3L, 20L), 5L * i, TRUE)), 5L)
    dimnames(y) <- list(letters[1:5], as.character(seq_len(i)))
    eta <- matrix(rnorm(5L * i, sd = 8), 5L)
    mu <- stats::poisson()$linkinv(eta)
    res <- glmpca_poisson_devgrad_cpp(y, eta)
    skip_if(!length(res), "Requires exact Linux x86-64 Poisson kernel")
    expect_true(identical(
      res$dev,
      sum(stats::poisson()$dev.resids(y, mu, 1)),
      num.eq = FALSE
    ))
    expect_true(identical(res$grad, y - mu, num.eq = FALSE))
  }
  eta[1, 1] <- Inf
  expect_length(glmpca_poisson_devgrad_cpp(y, eta), 0L)
})

test_that("Poisson optimizer selection remains scoped to one fit", {
  skip_if_not_installed("glmpca")
  source_fit <- glmpca::glmpca
  original_namespace <- environment(source_fit)
  withr::local_seed(371L)
  counts <- matrix(as.double(sample(0:18, 360L, TRUE)), 18L)
  expected <- suppressWarnings(source_fit(
    counts,
    L = 3L,
    fam = "poi",
    ctl = list(maxIter = 8L, minIter = 4L)
  ))
  set.seed(371L)
  counts <- matrix(as.double(sample(0:18, 360L, TRUE)), 18L)
  run <- glmpca_poisson_scope(source_fit)
  observed <- suppressWarnings(run(
    counts,
    L = 3L,
    fam = "poi",
    ctl = list(maxIter = 8L, minIter = 4L)
  ))
  expect_identical(environment(glmpca::glmpca), original_namespace)
  expect_true(identical(
    expected,
    observed,
    num.eq = FALSE,
    ignore.environment = TRUE
  ))
})

test_that("matrix GLMPCA honors feature order before dense conversion", {
  skip_if_not_installed("thismatrix")
  skip_if_not_installed("glmpca")
  withr::local_seed(91L)
  y <- matrix(
    as.double(sample(0:20, 1200L, TRUE)),
    30L,
    dimnames = list(paste0("g", 1:30), paste0("c", 1:40))
  )
  y[2, ] <- 1
  selected <- c(18:4, 2L)
  d <- thismatrix::write_disk_matrix(methods::as(y, "dgCMatrix"), tempfile())
  fit <- function(mat, features = NULL) {
    set.seed(17L)
    RunGLMPCA(
      mat,
      assay = "RNA",
      features = features,
      L = 3L,
      ctl = list(maxIter = 8L, minIter = 4L),
      verbose = FALSE
    )
  }
  ref <- fit(y[18:4, ])
  expect_warning(
    actual <- fit(d, rownames(y)[selected]),
    "15 features x 40 cells"
  )
  expect_identical(
    SeuratObject::Embeddings(actual),
    SeuratObject::Embeddings(ref)
  )
  expect_identical(SeuratObject::Loadings(actual), SeuratObject::Loadings(ref))
})
