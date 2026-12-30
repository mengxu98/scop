test_that("CSS projects heterogeneous profiles without reading the full query", {
  skip_if_not_installed("thismatrix")
  skip_if_not_installed("simspec")
  set.seed(97)
  x <- Matrix::rsparsematrix(100L, 17L, .45, rand.x = function(n) {
    sample.int(8L, n, TRUE)
  })
  dimnames(x) <- list(paste0("g", 1:100), paste0("c", 1:17))
  d <- thismatrix::write_disk_matrix(x, tempfile(), block_cols = 3L)
  p <- as.matrix(x[1:80, 1:3])
  q <- as.matrix(x[100:31, 4:8])
  read <- disk_ensure_dgc
  local_mocked_bindings(
    disk_chunk_width = function(x) 4L,
    disk_ensure_dgc = function(x, cells) {
      expect_lte(length(cells), 5L)
      read(x, cells = cells)
    },
    .package = "scop"
  )
  for (profiles in list(list(p), list(p, q), list(p, p[, 3:1]))) {
    for (method in c("pearson", "spearman")) {
      model <- list(
        model = list(
          profiles = profiles,
          args = c(corr_method = method, lambda = 50)
        )
      )
      for (type in c("corr_raw", "corr_ztransform")) {
        model$model$spectrum_type <- type
        expected <- simspec::css_project(x, model)
        expect_equal(css_project_matrix(d, model), expected, tolerance = 1e-12)
        if (type == "corr_raw") raw <- expected
      }
      model$model$spectrum_type <- "corr_kernel"
      groups <- rep(seq_along(profiles), vapply(profiles, ncol, integer(1L)))
      expected <- do.call(
        cbind,
        lapply(unique(groups), function(g) {
          z <- exp(raw[, groups == g, drop = FALSE] * 50) * exp(-50)
          z / rowSums(z)
        })
      )
      expect_equal(css_project_matrix(d, model), expected, tolerance = 1e-12)
      expect_equal(css_project_matrix(x, model), expected, tolerance = 1e-12)
      model$model$args["lambda"] <- "10000"
      out <- css_project_matrix(d, model)
      expect_true(all(is.finite(out)))
      for (g in unique(groups)) {
        expect_equal(
          unname(rowSums(out[, groups == g, drop = FALSE])),
          rep(1, ncol(x)),
          tolerance = 1e-14
        )
      }
    }
  }
})
