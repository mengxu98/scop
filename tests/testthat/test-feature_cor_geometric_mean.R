legacy_feature_cor_geometric_mean <- function(x, log_normalized = FALSE) {
  if (isTRUE(log_normalized)) {
    return(apply(expm1(x), 2, function(values) log1p(exp(mean(log(values))))))
  }
  apply(x, 2, function(values) exp(mean(log(values))))
}

test_that("FeatureCorPlot sparse geometric mean matches legacy preprocessing", {
  counts <- Matrix::Matrix(
    matrix(
      c(1, 2, 0, 4, 5, 6, 7, 0, 9, 10, 11, 12),
      nrow = 3,
      dimnames = list(paste0("gene", 1:3), paste0("cell", 1:4))
    ),
    sparse = TRUE
  )

  expect_equal(
    feature_cor_geometric_mean(counts),
    legacy_feature_cor_geometric_mean(counts)
  )
  log_counts <- log1p(counts)
  expect_equal(
    feature_cor_geometric_mean(log_counts, log_normalized = TRUE),
    legacy_feature_cor_geometric_mean(log_counts, log_normalized = TRUE)
  )
})

test_that("FeatureCorPlot geometric mean retains legacy fallback for invalid values", {
  values <- matrix(c(1, -1, NA_real_, 3, 2, 4), nrow = 2)
  expect_equal(
    suppressWarnings(feature_cor_geometric_mean(values)),
    suppressWarnings(legacy_feature_cor_geometric_mean(values))
  )
})

test_that("FeatureCorPlot calculates co-expression on a public plot call", {
  counts <- Matrix::Matrix(
    matrix(
      c(1, 2, 3, 4, 4, 3, 2, 1, 1, 3, 2, 4),
      nrow = 3,
      byrow = TRUE,
      dimnames = list(paste0("gene", 1:3), paste0("cell", 1:4))
    ),
    sparse = TRUE
  )
  srt <- Seurat::CreateSeuratObject(counts)
  srt <- NormalizeData(srt, verbose = FALSE)
  srt$group <- factor(c("a", "a", "b", "b"))

  geometric_mean <- getFromNamespace("feature_cor_geometric_mean", "scop")
  coexp_input <- NULL
  coexp_values <- NULL
  testthat::local_mocked_bindings(
    feature_cor_geometric_mean = function(x, log_normalized = FALSE) {
      coexp_input <<- x
      coexp_values <<- geometric_mean(x, log_normalized)
      coexp_values
    },
    .package = "scop"
  )

  p <- FeatureCorPlot(
    srt,
    features = rownames(srt)[1:2],
    group.by = "group",
    calculate_coexp = TRUE,
    add_smooth = FALSE,
    add_r2 = FALSE,
    add_pvalue = FALSE,
    verbose = FALSE
  )

  expect_s3_class(p, "ggplot")
  expect_identical(rownames(coexp_input), rownames(srt)[1:2])
  expect_equal(
    unname(as_matrix(coexp_input)),
    unname(as_matrix(
      Seurat::GetAssayData(srt, assay = "RNA", layer = "data")[
        rownames(srt)[1:2],
      ]
    ))
  )
  expect_equal(
    coexp_values,
    legacy_feature_cor_geometric_mean(
      as_matrix(coexp_input),
      log_normalized = TRUE
    )
  )
})

test_that("FeatureCorPlot ranks each populated split for Spearman", {
  skip_if_not_installed("proxyC")
  x <- rep(seq_len(16L), 2L)
  counts <- rbind(driver = x, other = rep(seq_len(8L), 4L))
  colnames(counts) <- paste0("cell", seq_along(x))
  srt <- SeuratObject::CreateSeuratObject(
    counts = Matrix::Matrix(counts, sparse = TRUE)
  )
  srt$score <- c(x[1:16]^3, exp(x[17:32] / 4))
  srt$part <- factor(
    rep(c("first", "second"), each = 16L),
    levels = c("first", "second", "unused")
  )
  plots <- FeatureCorPlot(
    srt,
    c("driver", "score"),
    split.by = "part",
    cor_method = "spearman",
    layer = "counts",
    raster = FALSE,
    add_r2 = FALSE,
    add_pvalue = FALSE,
    add_smooth = FALSE,
    theme_use = "theme_blank",
    combine = FALSE,
    verbose = FALSE
  )
  expect_identical(names(plots), c("first", "second"))
  labels <- function(grob) {
    if (!is.list(grob)) {
      return(character())
    }
    text <- grob$label
    data <- grob$data
    c(
      if (is.character(text)) text,
      if (is.data.frame(data) && "label" %in% names(data)) {
        as.character(data$label)
      },
      unlist(
        lapply(c(grob$grobs, grob$children, list(grob$grob)), labels),
        use.names = FALSE
      )
    )
  }
  for (p in plots) {
    value <- grep("Cor:", labels(patchwork::patchworkGrob(p)), value = TRUE)
    expect_length(value, 1L)
    expect_match(value, "Cor: 1$")
  }
})
