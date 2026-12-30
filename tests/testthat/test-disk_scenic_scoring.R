test_that("SCENIC+ preserves randomized ties across uneven disk blocks", {
  set.seed(82)
  x <- matrix(
    sample(0:2, 125L * 23L, TRUE),
    125L,
    dimnames = list(paste0("g", 1:125), paste0("c", 1:23))
  )
  d <- thismatrix::write_disk_matrix(thisutils::as_dgc_matrix(x), tempfile())
  sets <- list(one = rownames(x)[1:30], two = rownames(x)[31:90])
  local_mocked_bindings(disk_chunk_width = function(x) 5L, .package = "scop")
  expect_identical(
    scenicplus_auc(d, sets, cores = 2),
    scenicplus_auc(x, sets, cores = 1)
  )
  state <- numeric(7)
  chunks <- lapply(list(1:3, 4:22, 23), function(i) {
    scenicplus_rank_cpp(x[, i, drop = FALSE], cores = 2, stream = state)
  })
  expect_identical(do.call(rbind, chunks), scenicplus_rank_cpp(x))
  expect_error(scenicplus_rank_cpp(x, stream = numeric(2)), "stream length")
})

test_that("SCENIC+ disk edge scoring preserves candidates, repeated edges and missing TFs", {
  set.seed(93)
  x <- matrix(
    sample(0:5, 200, TRUE),
    10,
    dimnames = list(letters[1:10], LETTERS[1:20])
  )
  y <- x[10:1, ]
  rownames(y) <- paste0("p", 1:10)
  rna <- thismatrix::write_disk_matrix(thisutils::as_dgc_matrix(x), tempfile())
  atac <- thismatrix::write_disk_matrix(thisutils::as_dgc_matrix(y), tempfile())
  h <- expand.grid(
    region = rownames(y),
    gene = letters[1:3],
    stringsAsFactors = FALSE
  )
  h <- rbind(h, h[1, ])
  adj <- data.frame(TF = c("a", "b", "missing"), target = "c", importance = 1)
  expect_identical(
    scenicplus_add_tfg_cor(adj, rna),
    scenicplus_add_tfg_cor(adj, x)
  )
  for (method in c("pearson", "spearman")) {
    expect_identical(
      scenicplus_edge_blocks(atac, rna, h$region, h$gene, method),
      scenicplus_edge_blocks(y, x, h$region, h$gene, method)
    )
  }
  ref <- scenicplus_rg_gbm(h, x, y, n_rounds = 4L)
  local_mocked_bindings(
    scenicplus_feature_batches = function(cost, cells) as.list(seq_along(cost)),
    .package = "scop"
  )
  expect_identical(scenicplus_rg_gbm(h, rna, atac, n_rounds = 4L), ref)
})

test_that("official Poisson GSVA retains global ranks with spilled count lookups", {
  skip_if_not_installed("GSVA")
  skip_if_not_installed("matrixStats")
  skip_if(utils::packageVersion("GSVA") != "2.0.7")
  set.seed(21)
  x <- matrix(
    as.numeric(sample(0:5, 29 * 21, TRUE)),
    29,
    dimnames = list(paste0("g", 1:29), paste0("c", 1:21))
  )
  x[3, ] <- x[1, ]
  x[4, ] <- 5
  sets <- list(a = rownames(x)[1:12], b = rownames(x)[12:25])
  d <- thismatrix::write_disk_matrix(thisutils::as_dgc_matrix(x), tempfile())
  p <- gsva_ecdf_param(
    exprData = x,
    geneSets = sets,
    minSize = 3,
    maxSize = 20,
    kcdf = "Poisson"
  )
  ref <- GSVA::gsva(p, verbose = FALSE)
  scores <- disk_official_poisson(d, sets, 3, 20, FALSE, budget = 56)
  expect_identical(dimnames(scores), dimnames(ref))
  expect_identical(as.numeric(scores), as.numeric(ref))
})

test_that("LINGER validates disk counts while retaining the requested cell order", {
  x <- matrix(1:24, 6, dimnames = list(letters[1:6], LETTERS[1:4]))
  view <- function(x) {
    d <- thismatrix::write_disk_matrix(thisutils::as_dgc_matrix(x), tempfile())
    obj <- SeuratObject::CreateSeuratObject(d)
    grn_linger_counts(obj, "RNA", "counts", c("D", "B"))
  }
  expect_s4_class(view(x), "DiskMatrix")
  expect_equal(as.matrix(view(x)), x[, c(4, 2)])
  expect_error(view(x / 2), "integer RNA and ATAC counts")
})

test_that("SCENIC+ custom views retain lazy rows and matched TF correlations", {
  x <- matrix(
    c(0, 2, 1, 0, 4, 3, 2, 0, 0, 3, 1, 2),
    3,
    dimnames = list(letters[1:3], LETTERS[1:4])
  )
  d <- thismatrix::write_disk_matrix(thisutils::as_dgc_matrix(x), tempfile())
  view <- scenicplus_prepare_auc_expr(d, x[3:2, ], c("D", "B", "A"))
  expect_s4_class(view, "DiskMatrix")
  expect_identical(as.matrix(view), x[2:3, c(1, 2, 4)])
  pairs <- data.frame(TF = c("c", "a"), gene = c("a", "b"))
  expected <- vapply(
    1:2,
    function(i) {
      stats::cor(
        log1p(x[pairs$TF[i], ]),
        log1p(x[pairs$gene[i], ]),
        method = "spearman"
      )
    },
    numeric(1L)
  )
  expect_identical(unname(scenicplus_tf_gene_rho(pairs, d[3:1, ])), expected)
})

test_that("peak correlations preserve cell order and ties across parallel tiles", {
  set.seed(132)
  a <- matrix(rnorm(23L * 131L), nrow = 23L)
  b <- matrix(rnorm(9L * 131L), nrow = 9L)
  a[1L, ] <- 0
  b[1L, ] <- 1
  a[2L, 1:3] <- c(Inf, NA, -Inf)
  b[2L, 4:5] <- c(NaN, Inf)
  i <- rep(1:23, length.out = 515)
  j <- rep(1:9, length.out = 515)
  i[c(127L, 128L, 129L, 256L, 513L)] <- c(0L, 24L, NA_integer_, 2L, 3L)
  j[c(256L, 513L)] <- c(2L, 10L)
  expected <- vapply(
    seq_along(i),
    function(k) {
      if (is.na(i[k]) || i[k] < 1L || i[k] > nrow(a) || j[k] > nrow(b)) {
        return(NA_real_)
      }
      x <- a[i[k], ]
      y <- b[j[k], ]
      x[!is.finite(x)] <- 0
      y[!is.finite(y)] <- 0
      suppressWarnings(stats::cor(x, y))
    },
    numeric(1L)
  )
  one <- scenicplus_region_gene_cor(a, b, i, j, cores = 1L)
  expect_identical(one, scenicplus_region_gene_cor(a, b, i, j, cores = 8L))
  expect_equal(one, expected, tolerance = 1e-14)
  expect_identical(
    scenicplus_region_gene_cor(a, b, integer(), integer()),
    numeric()
  )
  expect_error(scenicplus_region_gene_cor(a, b, i, j[-1]), "same length")
})

test_that("peak link limits preserve legacy ordering for positive and negative head sizes", {
  x <- data.frame(gene = rep(c("g2", "g10", "g3"), c(3, 4, 1)), row = 1:8)
  for (n in c(-4L, -1L, 0L, 1L, 3L, 20L)) {
    ref <- do.call(rbind, lapply(split(x, x$gene), utils::head, n))
    out <- scenicplus_prior_head(x, x$gene, n)
    rownames(ref) <- rownames(out) <- NULL
    expect_identical(out, ref)
  }
})

test_that("GBM uses the same tree pool across streamed feature blocks", {
  set.seed(91)
  a <- matrix(sample(c(-1.5, 0, 0, 1, 3, NA_real_), 31 * 45, TRUE), 31)
  b <- matrix(rnorm(31), 31)
  ids <- list(seq_len(ncol(a)))
  load <- function(first) a[, first:min(first + 6L, ncol(a)), drop = FALSE]
  fit <- function(x) {
    scenicplus_region_gbm_cpp(x, b, ids, n_rounds = 12L, cores = 2L)
  }
  expect_identical(fit(load), fit(a))
  expect_error(fit(function(i) a[1, , drop = FALSE]), "feature block")
  expect_error(
    scenicplus_region_gbm_cpp(load, b, list(rev(ids[[1]]))),
    "ordered feature indices"
  )
})
