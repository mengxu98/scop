test_that("RNA adapters reject invalid identifiers and method arguments before fitting", {
  expression <- matrix(
    seq_len(24),
    nrow = 3L,
    dimnames = list(c("01", "1", "target"), paste0("cell", seq_len(8L)))
  )
  expect_error(
    RunGRN(
      expression,
      methods = "ppcor",
      method_args = list(typo = TRUE),
      verbose = FALSE
    ),
    "Unknown argument.*ppcor.*typo"
  )
  pidc <- function(resources) {
    RunGRN(expression, methods = "pidc", resources = resources, verbose = FALSE)
  }
  expect_error(
    pidc(list(source_dir_backup = tempdir())),
    "only accepts source_dir"
  )
  expect_error(
    pidc(list(source_dir = ".", source_dir = "another")),
    "uniquely named"
  )
  expect_error(pidc(list(tempdir())), "uniquely named")
  expect_error(pidc(list(source_dir = NULL)), "Set resources")
  expect_error(pidc(list(source_dir = "   ")), "Set resources")
  expect_error(pidc(list(source_dir = tempfile())), "Missing pidc source")
  rownames(expression)[[2L]] <- "01"
  expect_error(
    RunGRN(expression, methods = "ppcor", verbose = FALSE),
    "unique.*gene and cell"
  )
  rownames(expression)[[2L]] <- "1"
  expression[1L, 1L] <- Inf
  expect_error(
    RunGRN(expression, methods = "ppcor", verbose = FALSE),
    "finite numbers"
  )
})

test_that("PPCOR retains negative associations and numeric-like gene identifiers", {
  skip_if_not_installed("ppcor")
  set.seed(401)
  expression <- matrix(
    stats::rnorm(200),
    nrow = 4L,
    dimnames = list(
      c("01", "1", "TF-A", "target"),
      paste0("cell", seq_len(50L))
    )
  )
  expression[4L, ] <- -expression[1L, ] + stats::rnorm(50L, sd = 0.1)
  input <- list(
    expression = expression,
    regulators = c("01", "1"),
    targets = "target",
    cells = colnames(expression)
  )
  config <- list(
    method = "ppcor",
    method_args = list(),
    work_dir = tempdir(),
    cores = 1L,
    seed = 1L,
    verbose = FALSE
  )
  result <- grn_run_rna(input, config)
  pearson <- RunGRN(
    expression,
    methods = "ppcor",
    method = "pearson",
    regulators = input$regulators,
    targets = input$targets,
    return_type = "result",
    verbose = FALSE
  )
  expect_identical(GetGRN(pearson, what = "parameters")$method, "pearson")
  object <- SeuratObject::CreateSeuratObject(methods::as(
    abs(expression),
    "dgCMatrix"
  ))
  stored <- RunGRN(
    object,
    methods = "ppcor",
    method = "pearson",
    verbose = FALSE
  )
  expect_identical(GetGRN(stored, what = "parameters")$method, "pearson")
  expect_error(
    RunGRN(
      expression,
      methods = "ppcor",
      method = "pearson",
      method_args = list(method = "kendall")
    ),
    "named lists"
  )
  expect_setequal(result$native$edges$regulator, c("01", "1"))
  expect_identical(result$native$edges$target, rep("target", 2L))
  expect_true(any(result$native$edges$weight < 0))
  expect_false(result$layer_specs$tf_gene$directed)
  expect_identical(result$layer_specs$tf_gene$sign_basis, "association")
  constant <- RunPPCOR(
    rbind(expression, constant = 0),
    method = "pearson",
    return_type = "result",
    verbose = FALSE
  )
  regular <- RunPPCOR(
    expression,
    method = "pearson",
    return_type = "result",
    verbose = FALSE
  )
  expect_identical(GetGRN(constant), GetGRN(regular))
  expected <- ppcor::pcor(
    t(expression[c("01", "1", "target"), ]),
    method = "spearman"
  )
  indices <- cbind(
    match(result$native$edges$regulator, rownames(expected$estimate)),
    match(result$native$edges$target, colnames(expected$estimate))
  )
  expect_identical(
    result$native$edges$weight,
    as.numeric(expected$estimate[indices])
  )
  expect_identical(
    result$native$edges$p_value,
    as.numeric(expected$p.value[indices])
  )
})

test_that("PIDC maps rectangular native regulator rows to target columns", {
  source_dir <- Sys.getenv("SCOP_TEST_PIDC_DIR")
  if (!nzchar(source_dir)) {
    skip_if_not_installed("PIDC")
    pidc <- getExportedValue("PIDC", "PIDC")
    resources <- list()
  } else {
    resources <- list(source_dir = source_dir)
    upstream <- new.env(parent = baseenv())
    upstream$is <- methods::is
    upstream$as <- methods::as
    upstream$ecdf <- stats::ecdf
    sys.source(
      grn_external_sources("pidc", resources)[["entry"]],
      envir = upstream
    )
    pidc <- upstream$PIDC
  }
  set.seed(402)
  expression <- matrix(
    stats::runif(300),
    nrow = 5L,
    dimnames = list(
      c("01", "1", "TF-A", "target-a", "target-b"),
      paste0("cell", seq_len(60L))
    )
  )
  input <- list(
    expression = expression,
    regulators = c("01", "1", "TF-A"),
    targets = c("target-a", "target-b"),
    cells = colnames(expression)
  )
  result <- RunGRN(
    expression,
    methods = "pidc",
    resources = resources,
    regulators = input$regulators,
    targets = input$targets,
    return_type = "result",
    verbose = FALSE
  )$groups$all
  expect_setequal(result$native$edges$regulator, input$regulators)
  expect_setequal(result$native$edges$target, input$targets)
  expect_equal(nrow(result$native$edges), 6L)
  expect_false(result$layer_specs$tf_gene$directed)
  expect_null(result$layer_specs$tf_gene$sign_column)
  expected <- pidc(
    expression,
    regulators = input$regulators,
    targets = input$targets,
    diag = "auto",
    verbose = FALSE
  )
  indices <- cbind(
    match(result$native$edges$regulator, rownames(expected)),
    match(result$native$edges$target, colnames(expected))
  )
  expect_identical(result$native$edges$weight, as.numeric(expected[indices]))
  expect_true(all(diag(expected) > 0))
  expect_true(all(
    result$native$edges$weight[indices[, 1L] == indices[, 2L]] > 0
  ))
  all_genes <- RunGRN(
    expression,
    methods = "pidc",
    resources = resources,
    return_type = "result",
    verbose = FALSE
  )$groups$all
  expect_false(any(
    all_genes$native$edges$regulator == all_genes$native$edges$target
  ))
  if (nzchar(source_dir)) {
    expect_identical(result$implementation, "PIDC.R")
    expect_equal(
      nchar(unname(result$package_versions[["PIDC_source_md5"]])),
      32L
    )
  }
})

test_that("native Spearman rank covariance agrees exactly with base R", {
  set.seed(205)
  extended <- isTRUE(.Machine$longdouble.digits > .Machine$double.digits)
  for (n in c(61, 3001)) {
    x <- matrix(
      sample.int(9, n * 6, replace = TRUE),
      ncol = 6,
      dimnames = list(NULL, paste0("g", 1:6))
    )
    ranks <- apply(x, 2, rank) - (n + 1) / 2
    before <- .Random.seed
    expect_identical(
      ppcor_rank_covariance(ranks, extended),
      stats::cov(x, method = "spearman")
    )
    expect_identical(.Random.seed, before)
  }
})

test_that("native PPCOR keeps all selected inference fields and singular fallback", {
  skip_if_not_installed("ppcor")
  set.seed(206)
  expression <- matrix(
    sample.int(17, 8 * 90, replace = TRUE),
    nrow = 8,
    dimnames = list(paste0("g", 1:8), paste0("cell", 1:90))
  )
  fit <- function(backend, x = expression) {
    infer_ppcor(
      x,
      list(),
      regulators = c("g1", "g3"),
      targets = paste0("g", 2:8),
      backend = backend
    )
  }
  old <- fit("r")
  new <- fit("native")
  expect_identical(old$implementation, "ppcor::pcor")
  expect_identical(new$implementation, "scop::ppcor/native")
  expect_identical(
    new[names(new) != "implementation"],
    old[names(old) != "implementation"]
  )
  public_fit <- function(backend) {
    RunPPCOR(
      expression,
      regulators = c("g1", "g3"),
      targets = paste0("g", 2:8),
      backend = backend,
      return_type = "result",
      verbose = FALSE
    )$groups$all
  }
  public_old <- public_fit("r")
  public_new <- public_fit("native")
  expect_identical(public_new$implementation, "scop::ppcor/native")
  expect_identical(public_new$native, public_old$native)
  expect_identical(public_new$layer_specs, public_old$layer_specs)

  expression["g3", ] <- expression["g1", ]
  old <- suppressWarnings(fit("r", expression))
  new <- suppressWarnings(fit("native", expression))
  expect_identical(new, old)
})

test_that("SCORPION uses verbose for progress output", {
  skip_if_not_installed("SCORPION")
  x <- matrix(
    seq_len(480L),
    nrow = 12L,
    dimnames = list(paste0("gene", seq_len(12L)), paste0("cell", seq_len(40L)))
  )
  progress <- logical()
  get_fun <- get_namespace_fun
  local_mocked_bindings(
    get_namespace_fun = function(package, fun) {
      if (identical(package, "SCORPION") && identical(fun, "scorpion")) {
        return(function(gexMatrix, showProgress, ...) {
          progress <<- c(progress, showProgress)
          ids <- rownames(gexMatrix)
          list(
            regNet = matrix(
              1,
              length(ids),
              length(ids),
              dimnames = list(ids, ids)
            )
          )
        })
      }
      get_fun(package, fun)
    },
    .package = "scop"
  )

  quiet <- RunSCORPION(x, verbose = FALSE)
  loud <- RunSCORPION(x, verbose = TRUE)

  expect_identical(progress, c(FALSE, TRUE))
  expect_identical(quiet, loud)
  expect_error(
    RunSCORPION(x, method_args = list(show_progress = TRUE), verbose = FALSE),
    "Unknown argument.*scorpion.*show_progress"
  )
})
