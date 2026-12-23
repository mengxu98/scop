test_that("SciBet lightweight prediction matches full probability path", {
  set.seed(1)
  ref <- matrix(stats::rpois(60 * 40, lambda = 1), nrow = 60)
  query <- matrix(stats::rpois(60 * 25, lambda = 1), nrow = 60)
  labels <- rep(seq_len(4), each = 10)

  full <- scibet_fit_predict(
    ref = ref,
    query = query,
    labels = labels,
    n_labels = 4L,
    n_top = 20L,
    additional_per_label = 2L,
    return_probabilities = TRUE
  )
  light <- scibet_fit_predict(
    ref = ref,
    query = query,
    labels = labels,
    n_labels = 4L,
    n_top = 20L,
    additional_per_label = 2L,
    return_probabilities = FALSE
  )

  expect_null(light$probabilities)
  expect_identical(light$predicted_index, full$predicted_index)
  expect_equal(
    light$max_probability,
    apply(full$probabilities, 1, max),
    tolerance = 1e-12
  )
})

test_that("SciBet sparse lightweight prediction matches full probability path", {
  set.seed(2)
  ref <- matrix(stats::rpois(60 * 40, lambda = 0.8), nrow = 60)
  query <- matrix(stats::rpois(60 * 25, lambda = 0.8), nrow = 60)
  labels <- rep(seq_len(4), each = 10)
  ref <- methods::as(Matrix::Matrix(ref, sparse = TRUE), "dgCMatrix")
  query <- methods::as(Matrix::Matrix(query, sparse = TRUE), "dgCMatrix")

  full <- scibet_fit_predict_sparse(
    ref = ref,
    query = query,
    labels = labels,
    n_labels = 4L,
    n_top = 20L,
    additional_per_label = 2L,
    return_probabilities = TRUE
  )
  light <- scibet_fit_predict_sparse(
    ref = ref,
    query = query,
    labels = labels,
    n_labels = 4L,
    n_top = 20L,
    additional_per_label = 2L,
    return_probabilities = FALSE
  )

  expect_null(light$probabilities)
  expect_identical(light$predicted_index, full$predicted_index)
  expect_equal(
    light$max_probability,
    apply(full$probabilities, 1, max),
    tolerance = 1e-12
  )
})

test_that("SciBet ignores invalid expression consistently without changing input", {
  ref <- matrix(c(1, 0, NA, 0, 3, Inf, -1, 0, 0, 2, 0, 4), nrow = 3L)
  query <- matrix(c(0, 2, NaN, -1, 0, -Inf, 1, 1, 1), nrow = 3L)
  labels <- c(2L, 1L, 1L, 2L)
  cleaned <- function(x) {
    x[!is.finite(x) | x < 0] <- 0
    x
  }
  for (sparse in c(FALSE, TRUE)) {
    to_input <- function(x) if (sparse) Matrix::Matrix(x, sparse = TRUE) else x
    fit <- if (sparse) scibet_fit_predict_sparse else scibet_fit_predict
    raw <- to_input(ref)
    before <- unserialize(serialize(raw, NULL))
    expect_identical(
      fit(raw, to_input(query), labels, 2L, 3L),
      fit(to_input(cleaned(ref)), to_input(cleaned(query)), labels, 2L, 3L)
    )
    expect_identical(raw, before)
  }
})

test_that("ungrouped SciBet returns the same scores without a Seurat result", {
  counts <- Matrix::Matrix(
    c(5, 0, 1, 0, 8, 1, 6, 1, 0, 1, 7, 0),
    nrow = 3L,
    dimnames = list(paste0("gene", 1:3), c("z", "a", "y", "b")),
    sparse = TRUE
  )
  reference <- SeuratObject::CreateSeuratObject(counts)
  reference[["type"]] <- c("A", "B", "A", "B")
  query <- reference[, c("b", "z", "a")]
  args <- list(
    srt_query = query,
    srt_ref = reference,
    ref_group = "type",
    nfeatures = 3L,
    store_probabilities = TRUE,
    verbose = FALSE
  )
  full <- do.call(RunSciBet, args)
  light <- do.call(RunSciBet, c(args, list(return_object = FALSE)))
  expect_identical(
    light$annotation,
    stats::setNames(full[[]]$scibet_annotation, colnames(query))
  )
  expect_identical(
    light$score,
    stats::setNames(full[[]]$scibet_score, colnames(query))
  )
  expect_identical(
    light[setdiff(names(light), c("annotation", "score"))],
    full@tools[["SciBet"]]
  )
})
