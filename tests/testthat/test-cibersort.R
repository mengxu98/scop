make_cibersort_mock <- function(
  n_genes = 10,
  n_cell_types = 3,
  n_samples = 5,
  seed = 1
) {
  set.seed(seed)
  signature <- matrix(
    stats::runif(n_genes * n_cell_types, 50, 500),
    nrow = n_genes,
    ncol = n_cell_types,
    dimnames = list(
      sprintf("Gene%02d", seq_len(n_genes)),
      sprintf("Cell%02d", seq_len(n_cell_types))
    )
  )
  fractions <- matrix(
    stats::runif(n_cell_types * n_samples),
    nrow = n_cell_types,
    ncol = n_samples,
    dimnames = list(
      colnames(signature),
      sprintf("Sample%02d", seq_len(n_samples))
    )
  )
  fractions <- sweep(fractions, 2, colSums(fractions), "/")
  mixture <- signature %*% fractions
  rownames(mixture) <- rownames(signature)
  colnames(mixture) <- colnames(fractions)
  list(signature = signature, mixture = mixture, fractions = t(fractions))
}

test_that("RunCIBERSORT cpp backend returns a valid bundle", {
  dat <- make_cibersort_mock()
  out <- RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    backend = "cpp",
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  )

  expect_equal(out$status, "success")
  expect_equal(out$parameters$backend, "cpp")
  expect_equal(out$details$engine, "scop::cibersort_cpp")
  expect_false(out$details$package_backend)
  prop <- out$details$proportion_matrix
  expect_equal(rownames(prop), colnames(dat$mixture))
  expect_equal(colnames(prop), colnames(dat$signature))
  expect_true(all(is.finite(prop)))
  expect_true(all(prop >= 0))
  expect_equal(unname(rowSums(prop)), rep(1, nrow(prop)), tolerance = 1e-8)
  expect_true(all(
    c("P-value", "Correlation", "RMSE") %in% colnames(out$details$statistics)
  ))
  expect_true(nrow(out$results) > 0)
})

test_that("RunCIBERSORT defaults to the native cpp backend", {
  dat <- make_cibersort_mock(seed = 11)
  out <- RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  )

  expect_equal(out$status, "success")
  expect_equal(out$parameters$backend, "cpp")
  expect_false(out$details$package_backend)
})

test_that("RunCIBERSORT cpp backend preserves numeric sample names", {
  dat <- make_cibersort_mock(seed = 111)
  colnames(dat$mixture) <- as.character(seq_len(ncol(dat$mixture)))
  out <- RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    backend = "cpp",
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  )

  expect_equal(out$status, "success")
  expect_identical(
    rownames(out$details$proportion_matrix),
    colnames(dat$mixture)
  )
})

test_that("RunDeconvolution selects cpp for CIBERSORT by default", {
  skip_if_not_installed("SummarizedExperiment")
  dat <- make_cibersort_mock(seed = 12)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = dat$mixture)
  )

  out <- RunDeconvolution(
    se,
    method = "CIBERSORT",
    sig_matrix = dat$signature,
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  )

  store <- S4Vectors::metadata(out)[["Deconvolution"]]
  expect_equal(store$input$backend, "cpp")
  expect_equal(store$status$status, "success")
})

test_that("RunCIBERSORT r backend installs Moonerss/CIBERSORT with check_r", {
  dat <- make_cibersort_mock(seed = 13)
  calls <- list()
  testthat::local_mocked_bindings(
    check_r = function(packages, verbose = TRUE, ...) {
      calls[[length(calls) + 1L]] <<- list(
        packages = packages,
        verbose = verbose
      )
      TRUE
    },
    get_namespace_fun = function(pkg, fun) {
      expect_identical(pkg, "CIBERSORT")
      expect_identical(fun, "cibersort")
      function(sig_matrix, mixture_file, ...) {
        fit <- as.data.frame(matrix(
          1 / ncol(sig_matrix),
          nrow = ncol(mixture_file),
          ncol = ncol(sig_matrix),
          dimnames = list(colnames(mixture_file), colnames(sig_matrix))
        ))
        fit[["P-value"]] <- 0
        fit[["Correlation"]] <- 1
        fit[["RMSE"]] <- 0
        fit
      }
    },
    .package = "scop"
  )

  out <- RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    backend = "r",
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  )
  expect_equal(out$status, "success")
  expect_length(calls, 1L)
  expect_identical(calls[[1]]$packages, "Moonerss/CIBERSORT")
  expect_false(calls[[1]]$verbose)
})

test_that("RunCIBERSORT restores numeric sample names from unnamed backend output", {
  dat <- make_cibersort_mock(seed = 130)
  colnames(dat$mixture) <- as.character(seq_len(ncol(dat$mixture)))
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(pkg, fun) {
      function(sig_matrix, mixture_file, ...) {
        fit <- as.data.frame(matrix(
          1 / ncol(sig_matrix),
          nrow = ncol(mixture_file),
          ncol = ncol(sig_matrix),
          dimnames = list(NULL, colnames(sig_matrix))
        ))
        fit[["P-value"]] <- 0
        fit[["Correlation"]] <- 1
        fit[["RMSE"]] <- 0
        fit
      }
    },
    .package = "scop"
  )

  out <- RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    backend = "r",
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  )

  expect_equal(out$status, "success")
  expect_identical(
    rownames(out$details$proportion_matrix),
    colnames(dat$mixture)
  )
})

test_that("RunCIBERSORT cpp backend supports permutations and quantile normalization", {
  dat <- make_cibersort_mock(seed = 2)
  out <- RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    backend = "cpp",
    perm = 10,
    QN = TRUE,
    cores = 2,
    seed = 99,
    verbose = FALSE
  )

  expect_equal(out$status, "success")
  expect_equal(out$parameters$cores, 2L)
  stats <- out$details$statistics
  expect_true(all(is.finite(stats[["P-value"]])))
  expect_true(all(stats[["P-value"]] >= 0 & stats[["P-value"]] <= 1))
  expect_true(all(is.finite(stats[["Correlation"]])))
  expect_true(all(is.finite(stats[["RMSE"]])))
})

test_that("RunCIBERSORT records backend and cores through the public API", {
  dat <- make_cibersort_mock(seed = 22)
  out <- RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    backend = "cpp",
    perm = 0,
    QN = FALSE,
    cores = 2,
    seed = 99,
    verbose = FALSE
  )

  expect_equal(out$status, "success")
  expect_equal(out$parameters$backend, "cpp")
  expect_equal(out$parameters$cores, 2L)
  expect_equal(out$parameters$seed, 99L)
})

test_that("RunCIBERSORT cpp backend stores SummarizedExperiment metadata", {
  skip_if_not_installed("SummarizedExperiment")
  dat <- make_cibersort_mock(seed = 3)
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = dat$mixture),
    colData = S4Vectors::DataFrame(
      condition = rep(c("A", "B"), length.out = ncol(dat$mixture))
    )
  )
  out <- RunCIBERSORT(
    object = se,
    sig_matrix = dat$signature,
    backend = "cpp",
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  )

  store <- S4Vectors::metadata(out)[["Deconvolution"]]
  expect_equal(store$input$backend, "cpp")
  expect_equal(store$status$status, "success")
  expect_true(nrow(store$results) > 0)
})

test_that("RunBayesPrism accepts sample.by from RunDeconvolution dispatch", {
  run_bayesprism <- get("RunBayesPrism", envir = asNamespace("scop"))
  expect_true("sample.by" %in% names(formals(run_bayesprism)))
})

test_that("RunCIBERSORT cpp backend matches the R backend on small deterministic data", {
  skip_if_not_installed("CIBERSORT")
  skip_if_not_installed("future")
  skip_if_not_installed("withr")
  dat <- make_cibersort_mock(seed = 4)
  previous_future_plan <- future::plan()
  withr::defer(future::plan(previous_future_plan))
  future::plan(future::sequential)
  withr::local_options(future.globals.maxSize = 123456)
  old <- suppressWarnings(RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    backend = "r",
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  ))
  expect_s3_class(future::plan(), "sequential")
  expect_identical(getOption("future.globals.maxSize"), 123456)
  new <- RunCIBERSORT(
    count_matrix = dat$mixture,
    sig_matrix = dat$signature,
    backend = "cpp",
    perm = 0,
    QN = FALSE,
    verbose = FALSE
  )

  skip_if_not(identical(old$status, "success"))
  old_fraction <- old$details$proportion_matrix
  new_fraction <- new$details$proportion_matrix[
    rownames(old_fraction),
    colnames(old_fraction),
    drop = FALSE
  ]
  expect_gt(stats::cor(as.vector(old_fraction), as.vector(new_fraction)), 0.995)
  expect_lt(mean(abs(old_fraction - new_fraction)), 0.01)
  expect_gt(mean(max.col(old_fraction) == max.col(new_fraction)), 0.95)
})

test_that("CIBERSORT normalizes the full mixture before subsetting signature genes", {
  testthat::skip_if_not_installed("preprocessCore")

  dat <- make_cibersort_mock()
  x <- dat$signature
  y <- dat$mixture
  y[1:3, 1L] <- 100
  extra <- matrix(
    c(60, 200, 400, 500, 350, 450, 750, 333, 100, 120),
    nrow = 2L,
    dimnames = list(c("extra1", "extra2"), colnames(y))
  )
  full <- rbind(extra, y)
  normalized <- preprocessCore::normalize.quantiles(full)
  dimnames(normalized) <- dimnames(full)
  run <- function(y, qn) {
    RunCIBERSORT(
      count_matrix = y,
      sig_matrix = x,
      QN = qn,
      perm = 0L,
      cores = 1L,
      verbose = FALSE
    )$details$proportion_matrix
  }

  expected <- run(normalized[rownames(x), , drop = FALSE], FALSE)
  expect_equal(run(full, TRUE), expected, tolerance = 1e-9)
  expect_false(isTRUE(all.equal(run(y, TRUE), expected, tolerance = 1e-4)))

  low <- y / max(y) * 10
  expect_equal(run(low, FALSE), run(2^low, FALSE), tolerance = 1e-9)
})

test_that("CIBERSORT uses the first occurrence of the closest permuted correlation", {
  skip_if_not(
    Sys.info()[["sysname"]] == "Linux",
    "Fixture uses the libstdc++ permutation stream"
  )

  genes <- paste0("Gene", 1:5)
  signature <- matrix(
    c(100, 200, 50, 100, 200, 150, 150, 150, 50, 150),
    ncol = 2L,
    dimnames = list(genes, c("Type1", "Type2"))
  )
  mixture <- matrix(
    c(100, 100, 150, 50, 200, 50, 100, 100, 100, 200),
    ncol = 2L,
    dimnames = list(genes, c("Sample1", "Sample2"))
  )
  set.seed(17)
  state <- .Random.seed
  out <- RunCIBERSORT(
    count_matrix = mixture,
    sig_matrix = signature,
    perm = 20L,
    QN = FALSE,
    cores = 1L,
    seed = 581L,
    verbose = FALSE
  )
  expect_equal(out$details$statistics["Sample1", "P-value"], 0.15)
  expect_identical(.Random.seed, state)
})

test_that("shared CIBERSORT kernel preserves independent fits and sample order", {
  for (seed in c(8L, 16L, 29L)) {
    dat <- make_cibersort_mock(
      n_genes = 32L,
      n_cell_types = 4L,
      n_samples = 5L,
      seed = seed
    )
    input <- dat$mixture[, c(4L, 1L, 5L, 2L, 3L)]
    run <- function(mix) {
      RunCIBERSORT(
        count_matrix = mix,
        sig_matrix = dat$signature,
        QN = FALSE,
        perm = 0L,
        cores = 1L,
        verbose = FALSE
      )
    }
    state <- .Random.seed
    batch <- run(input)
    individual <- lapply(colnames(input), function(sample) {
      run(input[, sample, drop = FALSE])
    })
    for (field in c("proportion_matrix", "statistics")) {
      expect_identical(
        batch$details[[field]],
        do.call(
          rbind,
          lapply(individual, function(fit) {
            fit$details[[field]]
          })
        )
      )
    }
    expect_identical(.Random.seed, state)
  }
})

test_that("R CIBERSORT scopes the permutation seed", {
  dat <- make_cibersort_mock()
  restore_seed <- rng_seed_restorer()
  on.exit(restore_seed(), add = TRUE)
  failed <- FALSE
  testthat::local_mocked_bindings(
    check_r = function(...) TRUE,
    get_namespace_fun = function(...) {
      function(sig_matrix, mixture_file, perm, ...) {
        p <- sample.int(10000L, 1L) / 10000
        if (failed) {
          stop("permutation failure")
        }
        data.frame(
          Type1 = rep(1, ncol(mixture_file)),
          `P-value` = p,
          Correlation = 1,
          RMSE = 0,
          check.names = FALSE,
          row.names = colnames(mixture_file)
        )
      }
    },
    .package = "scop"
  )
  run <- function(seed = 123L) {
    RunCIBERSORT(
      dat$mixture,
      sig_matrix = dat$signature,
      backend = "r",
      perm = 4L,
      QN = FALSE,
      seed = seed,
      cores = 1L,
      verbose = FALSE
    )
  }
  set.seed(11L)
  before <- .Random.seed
  first <- run()
  expect_identical(first$status, "success")
  expect_true(identical(.Random.seed, before))

  set.seed(99L)
  before <- .Random.seed
  expect_identical(run(), first)
  expect_true(identical(.Random.seed, before))
  expect_false(identical(run(77L)$details$statistics, first$details$statistics))
  expect_true(identical(.Random.seed, before))

  rm(".Random.seed", envir = .GlobalEnv)
  expect_identical(run(), first)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))

  set.seed(22L)
  before <- .Random.seed
  failed <- TRUE
  expect_identical(run()$reason, "permutation failure")
  expect_true(identical(.Random.seed, before))
})

test_that("native CIBERSORT matches the reference variance before model selection", {
  skip_if_not_installed("e1071")
  withr::local_seed(95L)
  signature <- matrix(
    exp(stats::rnorm(96L * 8L, 0, 1.35)),
    96L,
    8L,
    dimnames = list(sprintf("g%03d", seq_len(96L)), paste0("C", seq_len(8L)))
  )
  weights <- stats::rexp(8L)
  weights <- weights / sum(weights)
  mixture <- matrix(
    log2(
      1 +
        20 * as.numeric(signature %*% weights) +
        stats::rgamma(96L, shape = 0.6, scale = 1.3)
    ),
    ncol = 1L,
    dimnames = list(rownames(signature), "M")
  )
  x <- (signature - mean(signature)) / stats::sd(as.vector(signature))
  y <- as.numeric(2^mixture)
  y <- (y - mean(y)) / stats::sd(y)
  estimates <- lapply(c(0.25, 0.5, 0.75), function(nu) {
    model <- e1071::svm(
      x,
      y,
      type = "nu-regression",
      kernel = "linear",
      nu = nu,
      scale = FALSE
    )
    weight <- pmax(as.numeric(t(model$coefs) %*% model$SV), 0)
    weight <- weight / sum(weight)
    fitted <- rowSums(sweep(x, 2L, weight, "*"))
    list(weight = weight, rmse = sqrt(mean((fitted - y)^2)))
  })
  expected <- estimates[[which.min(vapply(
    estimates,
    `[[`,
    numeric(1),
    "rmse"
  ))]]$weight
  result <- RunCIBERSORT(
    count_matrix = mixture,
    sig_matrix = signature,
    perm = 0L,
    QN = FALSE,
    cores = 1L,
    verbose = FALSE
  )
  expect_identical(result$status, "success")
  tol <- if (nzchar(Sys.getenv("R_COVR"))) 1e-3 else 1e-10
  expect_equal(
    as.numeric(result$details$proportion_matrix),
    expected,
    tolerance = tol
  )
})

test_that("RunCIBERSORT takes its thread count as cores only", {
  expect_true("cores" %in% names(formals(RunCIBERSORT)))
  expect_false("n_threads" %in% names(formals(RunCIBERSORT)))
  expect_false("n_threads" %in% names(formals(run_aucell_official_scores)))
})
