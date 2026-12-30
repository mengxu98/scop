test_that("GRN correlation preserves input identities across target blocks", {
  set.seed(512)
  x <- matrix(
    sample(0:6, 531 * 31, TRUE),
    531,
    dimnames = list(paste0("gene", seq_len(531)), paste0("c", 1:31))
  )
  x[8, ] <- 2
  dm <- thismatrix::write_disk_matrix(x, tempfile(), dtype = "float64")
  regs <- rownames(x)[c(7, 3, 6, 8)]
  targets <- rev(rownames(x))
  candidates <- paste(
    rep(regs, length.out = length(targets)),
    targets,
    sep = "\t"
  )
  reference <- suppressWarnings(stats::cor(t(x[regs, ]), t(x[targets, ])))
  for (counts in list(Matrix::Matrix(x, sparse = TRUE), dm)) {
    object <- SeuratObject::CreateSeuratObject(counts)
    for (keys in list(NULL, candidates)) {
      edges <- benchmark_correlation(
        object,
        regs,
        targets,
        candidate_keys = keys
      )$edges
      expected <- which(!is.na(reference), arr.ind = TRUE)
      ids <- paste(regs[expected[, 1]], targets[expected[, 2]], sep = "\t")
      if (!is.null(keys)) {
        ids <- intersect(ids, keys)
      }
      expect_setequal(
        paste(edges$regulator, edges$target, sep = "\t"),
        setdiff(ids, paste(regs, regs, sep = "\t"))
      )
      expect_equal(
        edges$weight,
        unname(reference[cbind(edges$regulator, edges$target)]),
        tolerance = 1e-14
      )
    }
  }
})
