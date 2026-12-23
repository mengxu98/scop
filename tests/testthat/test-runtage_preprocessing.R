test_that("tAge preprocessing names are normalized", {
  expect_identical(
    normalize_tage_model_preprocessing("scaled_diff"),
    "scaled_diff"
  )
  expect_identical(
    normalize_tage_model_preprocessing(c("scaled_diff", "scaled_diff")),
    "scaled_diff"
  )
  expect_error(
    normalize_tage_model_preprocessing("scaled"),
    "model_preprocessing"
  )
})

test_that("tAge model filenames infer preprocessing names", {
  expect_identical(
    infer_tage_model_name("EN_Chronoage_scaleddiff.pkl"),
    "scaled_diff"
  )
  expect_identical(
    infer_tage_model_name("EN_Chronoage_yugenediff.pkl"),
    "yugene_diff"
  )
  expect_identical(infer_tage_model_name("EN_Chronoage_yugene.pkl"), "yugene")
})

test_that("fast tAge gene mapping matches upstream mapping", {
  testthat::skip_if_not_installed("tAge")
  testthat::skip_if_not_installed("Biobase")

  metadata_dir <- getFromNamespace("get_metadata_dir", "tAge")()
  gene_table <- utils::read.csv(
    file.path(metadata_dir, "Gene_table_human.csv"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  genes <- head(
    gene_table[["Gene.Symbol"]][!is.na(gene_table[["Entrez"]])],
    120
  )
  genes <- genes[!duplicated(genes)]
  expr <- matrix(
    seq_len(length(genes) * 4L),
    nrow = length(genes),
    dimnames = list(genes, paste0("sample", seq_len(4L)))
  )
  eset <- Biobase::ExpressionSet(
    assayData = expr,
    phenoData = Biobase::AnnotatedDataFrame(data.frame(
      sample_id = colnames(expr),
      row.names = colnames(expr)
    ))
  )

  expected <- getFromNamespace("map_genes", "tAge")(
    eset,
    species = "human",
    gene_mapping_type = "Gene.Symbol",
    verbose = FALSE
  )
  observed <- tage_map_genes_fast(
    eset,
    species = "human",
    gene_mapping_type = "Gene.Symbol",
    verbose = FALSE
  )

  expect_identical(rownames(observed), rownames(expected))
  expect_equal(
    Biobase::exprs(observed),
    Biobase::exprs(expected),
    tolerance = 0
  )
  expect_equal(Biobase::fData(observed), Biobase::fData(expected))
})

test_that("tAge prediction reports each clock on its original scale", {
  testthat::skip_if_not_installed("tAge", "1.5.0")
  testthat::skip_if_not_installed("Biobase")

  expr <- matrix(
    c(1, NA_real_, 3),
    nrow = 1L,
    dimnames = list("g1", c("s3", "s2", "s1"))
  )
  eset <- Biobase::ExpressionSet(expr)
  model <- list(
    model_type = "ElasticNet",
    feature_names = "g1",
    selected = TRUE,
    imputer_statistics = 2,
    center = 0,
    coef = 0.25,
    intercept = -0.5,
    species_adjustment = c(mouse = 48, rat = 50.4, human = 122.5, monkey = 39)
  )
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)

  clock_units <- c(
    Chronoage = "months",
    NormalizedAge = "fraction of maximum lifespan",
    Mortality = "log10 hazard ratio"
  )
  lifespan <- c(mouse = 48, rat = 45.6, human = 122, monkey = 39)
  raw <- c(-0.25, 0, 0.25)
  for (clock in names(clock_units)) {
    model$source <- list(file = paste0("EN_", clock, "_fixture.pkl"))
    saveRDS(model, path)
    for (species in names(lifespan)) {
      pred <- predict_tage_models(
        list(scaled_diff = eset),
        list(scaled_diff = path),
        species,
        "EN",
        "cpp"
      )
      column <- "scaled_diff_EN_tAge"
      is_chronological <- clock == "Chronoage"
      factor <- if (is_chronological) lifespan[[species]] else 1
      unit <- if (is_chronological && species %in% c("human", "monkey")) {
        "years"
      } else {
        clock_units[[clock]]
      }
      expect_equal(pred[[column]], raw * factor, tolerance = 1e-14)
      expect_identical(rownames(pred), colnames(expr))
      expect_identical(attr(pred, "tage_units"), stats::setNames(unit, column))
    }
  }
})
