time_methods <- list(
  leap = list(),
  scode = list(n_iter = 10L, n_runs = 2L, latent_dim = 2L),
  sincerities = list(max_time_points = 8L, SIGN = 0L)
)

for (method in names(time_methods)) {
  test_that(paste(method, "preserves native score and sign contracts"), {
    if (method != "sincerities") {
      skip_if(
        Sys.getenv("SCOP_TEST_GRN_TIME") != "true",
        "Set SCOP_TEST_GRN_TIME=true for external R time backends"
      )
    }
    source_dir <- Sys.getenv("SCOP_TEST_SCODE_DIR")
    if (method == "scode") {
      skip_if(
        !nzchar(source_dir),
        "Set SCOP_TEST_SCODE_DIR to the external method sources"
      )
    }
    for (package in switch(
      method,
      leap = "LEAP",
      scode = "MASS",
      sincerities = c("glmnet", "ppcor")
    )) {
      skip_if_not_installed(package)
    }
    set.seed(41)
    expression <- matrix(
      stats::rpois(8L * 80L, lambda = 4),
      nrow = 8L,
      dimnames = list(paste0("g", 1:8), paste0("c", 1:80))
    )
    time <- matrix(
      seq(0, 1, length.out = 80L),
      ncol = 1L,
      dimnames = list(colnames(expression), "trajectory")
    )
    input <- list(
      expression = expression,
      pseudotime = time,
      cells = colnames(expression),
      group = "all",
      regulators = rownames(expression)[1:4],
      targets = rownames(expression)[5:8]
    )
    resources <- if (method == "scode") {
      list(source_dir = source_dir)
    } else {
      list()
    }
    result <- RunGRN(
      expression,
      methods = method,
      pseudotime = time,
      regulators = input$regulators,
      targets = input$targets,
      resources = resources,
      method_args = time_methods[[method]],
      return_type = "result",
      seed = 42L,
      verbose = FALSE
    )
    shuffled_time <- time[rev(seq_len(nrow(time))), , drop = FALSE]
    shuffled <- RunGRN(
      expression,
      methods = method,
      pseudotime = shuffled_time,
      regulators = input$regulators,
      targets = input$targets,
      resources = resources,
      method_args = time_methods[[method]],
      return_type = "result",
      seed = 42L,
      verbose = FALSE
    )
    expect_identical(GetGRN(shuffled), GetGRN(result))
    default <- RunGRN(
      expression,
      methods = method,
      pseudotime = time,
      resources = resources,
      method_args = time_methods[[method]],
      return_type = "result",
      seed = 42L,
      verbose = FALSE
    )
    expect_identical(result$groups$all$layer_specs$tf_gene$source_type, "TF")
    expect_identical(default$groups$all$layer_specs$tf_gene$source_type, "gene")
    if (method == "sincerities") {
      direct <- getExportedValue("scop", "RunSINCERITIES")(
        expression,
        time,
        regulators = input$regulators,
        targets = input$targets,
        method_args = time_methods[[method]],
        return_type = "result",
        seed = 42L,
        verbose = FALSE
      )
      expect_identical(GetGRN(direct), GetGRN(result))
    }
    fit <- result$groups$all
    expect_identical(fit$cells, input$cells)
    if (method == "scode") {
      directory <- withr::local_tempdir()
      alternate <- file.path(directory, "SCODE.R")
      writeLines(
        c(readLines(file.path(source_dir, "SCODE.R"), warn = FALSE), ""),
        alternate
      )
      control <- do.call(
        infer_scode,
        c(
          list(
            expression = expression,
            pseudotime = time,
            source = alternate,
            work_dir = file.path(directory, "run"),
            seed = 42L
          ),
          time_methods[[method]]
        )
      )
      expect_identical(fit$native$runs, control$runs)
      expect_identical(
        fit$native$coefficient_matrix,
        control$coefficient_matrix
      )
    }
    expect_identical(fit$execution$status, "completed")
    expect_null(fit$execution$process)
    expect_true(all(fit$native$edges$regulator %in% input$regulators))
    expect_true(all(fit$native$edges$target %in% input$targets))
    expect_true(all(c("weight", "signed_weight") %in% names(fit$native$edges)))
    expect_identical(
      fit$layer_specs$tf_gene$sign_column,
      if (method == "sincerities") NULL else "signed_weight"
    )
    expect_true(is.data.frame(fit$native$edges))
  })
}

test_that("SINCERITIES reports a target with only one variable predictor", {
  skip_if_not_installed("glmnet")
  skip_if_not_installed("ppcor")
  set.seed(41)
  cells <- paste0("c", seq_len(80L))
  expression <- matrix(
    stats::runif(160),
    2L,
    dimnames = list(c("A", "B"), cells)
  )
  time <- stats::setNames(rep(seq_len(8L), each = 10L), cells)
  expect_error(
    RunSINCERITIES(expression, time, verbose = FALSE),
    "only one remains for A"
  )
})

sincerities_singleton_fixture <- function() {
  x <- rbind(a = c(0, 0, 2, 3, 4, 5), b = c(9, 8, 7, 6, 6, 5), c = rep(0, 6))
  colnames(x) <- paste0("cell", 1:6)
  cells <- c(5L, 1L, 4L, 2L, 6L, 3L)
  time_points <- seq(1, 2.25, by = 0.25)
  list(x = x, cells = cells, time_points = time_points)
}

test_that("SINCERITIES singleton stages match the original KS distances without fitting", {
  fixture <- sincerities_singleton_fixture()
  x <- fixture$x
  time_points <- fixture$time_points
  cells <- fixture$cells
  expected <- vapply(
    seq_len(nrow(x)),
    function(gene) {
      vapply(
        1:5,
        function(i) {
          unname(stats::ks.test(x[gene, i], x[gene, i + 1L])$statistic)
        },
        numeric(1L)
      )
    },
    numeric(5L)
  )
  observed <- sincerities_ks_distances(
    x[, cells],
    time_points[cells],
    time_points,
    function(fun) {
      stop("The singleton path should not use the grouped-stage mapper")
    }
  )
  expect_identical(unname(observed), expected / diff(time_points))
})

test_that("SINCERITIES singleton stages keep an empty adjacency when no targets can fit", {
  skip_if_not_installed("glmnet")
  fixture <- sincerities_singleton_fixture()
  fit <- sincerities_fit(
    fixture$x[, fixture$cells],
    fixture$time_points[fixture$cells],
    fixture$time_points,
    1L,
    1L,
    0L,
    1L,
    FALSE
  )
  expect_identical(fit$adj_matrix, matrix(0, 3L, 3L))
  expect_identical(fit$lambda, rep(NA_real_, 3L))
  expect_identical(fit$alpha, rep(NA_real_, 3L))
})

test_that("SINCERITIES singleton predictions preserve the glmnet lambda path", {
  skip_if_not_installed("glmnet")
  skip_if(
    !identical(as.character(utils::packageVersion("glmnet")), "5.2"),
    "glmnet 5.2 prediction path"
  )
  withr::local_seed(773L)
  x <- matrix(stats::runif(240L), 30L)
  y <- stats::runif(30L)
  model <- glmnet::glmnet(x, y, alpha = 0, lower.limits = 0)
  lambda <- c(
    model$lambda[1L] * 1.5,
    head(model$lambda, -1L) * 0.94,
    tail(model$lambda, 1L) / 2
  )
  at <- thisutils::get_namespace_fun("glmnet", "lambda.interp")(
    model$lambda,
    lambda
  )
  expected <- unname(stats::predict(model, x[7L, , drop = FALSE], s = lambda))
  got <- sincerities_predict_singleton_cpp(
    x[7L, ],
    model$beta,
    model$a0,
    at$left,
    at$right,
    at$frac
  )
  expect_equal(got, expected, tolerance = 64 * .Machine$double.eps)
  invalid <- at$left
  invalid[1L] <- 0L
  expect_error(
    sincerities_predict_singleton_cpp(
      x[7L, ],
      model$beta,
      model$a0,
      invalid,
      at$right,
      at$frac
    ),
    "Invalid SINCERITIES prediction indices"
  )
})

test_that("ordered LEAP products match the guarded reference BLAS", {
  withr::local_options(list(matprod = "blas"))
  set.seed(117L)
  for (dims in list(c(65L, 67L, 71L), c(73L, 86L, 67L), c(128L, 193L, 128L))) {
    left <- matrix(round(rnorm(dims[1L] * dims[2L]), 2), dims[1L])
    right <- matrix(round(rnorm(dims[2L] * dims[3L]), 2), dims[2L])
    actual <- leap_ordered_product(left, right)
    skip_if(is.null(actual), "Requires reference BLAS and AVX2")
    expect_identical(actual, left %*% right)
  }
})

test_that("LEAP lag correlations retain the author's dense scores and ordering", {
  skip_if(
    Sys.getenv("SCOP_TEST_GRN_TIME") != "true",
    "Set SCOP_TEST_GRN_TIME=true for external R time backends"
  )
  skip_if_not_installed("LEAP")
  set.seed(119L)
  x <- matrix(stats::rpois(69L * 127L, lambda = 3), nrow = 69L)
  x <- log1p(x)
  rownames(x) <- paste0("g", seq_len(nrow(x)))
  colnames(x) <- paste0("c", seq_len(ncol(x)))
  time <- stats::setNames(sample.int(ncol(x)), colnames(x))
  ordered <- order(time, colnames(x), method = "radix")
  reference <- LEAP::MAC_counter(
    x[, ordered],
    max_lag_prop = 1 / 3,
    MAC_cutoff = 0.04,
    lag_matrix = FALSE,
    symmetric = FALSE
  )
  observed <- infer_leap(x, matrix(time, ncol = 1L), MAC_cutoff = 0.04)
  expect_identical(observed$branches[[1L]], reference)
})
