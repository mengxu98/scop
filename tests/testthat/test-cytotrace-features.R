test_that("CytoTRACE2 model loading tolerates duplicated CSV row indexes", {
  data_dir <- tempfile()
  dir.create(data_dir)
  saveRDS(list(), file.path(data_dir, "model_parameters.rds"))
  writeLines(
    c(
      ",0",
      "0,A1bg",
      "0,A1cf",
      "1,A4galt"
    ),
    file.path(data_dir, "features_model_training_17.csv")
  )

  expect_identical(
    load_cytotrace2_data(data_dir, verbose = FALSE)$features,
    c("A1bg", "A1cf", "A4galt")
  )
})

test_that("CytoTRACE2 model loading rejects duplicated feature names", {
  data_dir <- tempfile()
  dir.create(data_dir)
  saveRDS(list(), file.path(data_dir, "model_parameters.rds"))
  writeLines(
    c(
      ",0",
      "0,A1bg",
      "1,A1bg"
    ),
    file.path(data_dir, "features_model_training_17.csv")
  )

  expect_error(
    load_cytotrace2_data(data_dir, verbose = FALSE),
    "duplicated feature names"
  )
})

test_that("CytoTRACE2 reloads replaced and removed model assets at the same path", {
  data_dir <- tempfile()
  dir.create(data_dir)
  on.exit(unlink(data_dir, recursive = TRUE), add = TRUE)
  saveRDS(list(version = 1L), file.path(data_dir, "model_parameters.rds"))
  features <- file.path(data_dir, "features_model_training_17.csv")
  writeLines(c(",0", "0,A1bg"), features)
  first <- load_cytotrace2_data(data_dir, verbose = FALSE)
  expect_identical(load_cytotrace2_data(data_dir, verbose = FALSE), first)
  stamp <- file.info(features)$mtime
  writeLines(c(",0", "0,A1cf"), features)
  Sys.setFileTime(features, stamp)
  expect_identical(load_cytotrace2_data(data_dir, verbose = FALSE)$features, "A1cf")
  mapping <- file.path(data_dir, "mt_human_alias.csv")
  writeLines(c("alias,gene", "old,A1cf"), mapping)
  expect_false(is.null(load_cytotrace2_data(data_dir, verbose = FALSE)$alias_dict))
  unlink(mapping)
  expect_null(load_cytotrace2_data(data_dir, verbose = FALSE)$alias_dict)
  saveRDS(list(version = 2L), file.path(data_dir, "model_parameters.rds"))
  expect_identical(load_cytotrace2_data(data_dir, verbose = FALSE)$parameter_dict$version, 2L)
  unlink(features)
  expect_error(load_cytotrace2_data(data_dir, verbose = FALSE), "Feature file not found")
})

test_that("CytoTRACE2 model loads do not share mutable state across runs", {
  data_dir <- tempfile()
  dir.create(data_dir)
  on.exit(unlink(data_dir, recursive = TRUE), add = TRUE)
  state <- new.env(parent = emptyenv())
  state$value <- 1L
  saveRDS(list(state = state), file.path(data_dir, "model_parameters.rds"))
  writeLines(c(",0", "0,A1bg"), file.path(data_dir, "features_model_training_17.csv"))

  first <- load_cytotrace2_data(data_dir, verbose = FALSE)
  first$parameter_dict$state$value <- 2L
  second <- load_cytotrace2_data(data_dir, verbose = FALSE)

  expect_identical(second$parameter_dict$state$value, 1L)
  expect_false(identical(first$parameter_dict$state, second$parameter_dict$state))
})
