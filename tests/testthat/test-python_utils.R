test_that("Python logger imports and runners support both thisutils layouts", {
  root <- tempfile("thisutils-layout-")
  dir.create(root)
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  for (layout in c("scripts", "python")) {
    dir.create(file.path(root, layout))
  }
  system_file <- base::system.file
  scope <- new.env(parent = asNamespace("scop"))
  scope$system.file <- function(..., package, mustWork = FALSE) {
    if (identical(package, "thisutils")) {
      return(file.path(root, ...))
    }
    system_file(..., package = package, mustWork = mustWork)
  }
  scope$system2 <- function(...) Sys.getenv("PYTHONPATH")
  import <- import_bundled_python
  run <- runner_system2
  environment(import) <- environment(run) <- scope
  imported <- NULL
  testthat::local_mocked_bindings(
    py_available = function(initialize = FALSE) TRUE,
    py_eval = function(code, convert = TRUE) FALSE,
    import_from_path = function(module, path, convert = TRUE) {
      if (identical(module, "log_message")) {
        imported <<- path
      }
      invisible(NULL)
    },
    .package = "reticulate"
  )
  for (layout in c("python", "scripts")) {
    file.create(file.path(root, layout, "log_message.py"))
    import("functions")
    expect_identical(imported, file.path(root, layout))
    for (previous in c(NA_character_, "existing-path")) {
      withr::with_envvar(c(PYTHONPATH = previous), {
        observed <- run("unused", character(), character(), TRUE, TRUE)
        expected <- paste(
          c(file.path(root, layout), previous[!is.na(previous)]),
          collapse = .Platform$path.sep
        )
        expect_identical(observed, expected)
        isolated <- run("unused", character(), c(PYTHONPATH = ""), TRUE, TRUE)
        expect_identical(isolated, file.path(root, layout))
        expect_identical(
          Sys.getenv("PYTHONPATH", unset = NA_character_),
          previous
        )
      })
    }
  }
  unlink(file.path(root, c("scripts", "python"), "log_message.py"))
  expect_error(import("functions"), "log_message.py")
})

test_that("runner_system2 supports an empty environment override", {
  output <- tempfile()
  error_output <- tempfile()
  status <- getFromNamespace("runner_system2", "scop")(
    command = file.path(R.home("bin"), "Rscript"),
    args = c("-e", shQuote("cat('runner-ok')")),
    env = character(),
    stdout = output,
    stderr = error_output
  )

  expect_identical(status, 0L)
  expect_identical(readLines(output, warn = FALSE), "runner-ok")
})

test_that("runner locks are exclusive and only their owner releases them", {
  lock_path <- tempfile("runner_lock_")
  acquire <- getFromNamespace("runner_acquire_lock", "scop")
  release <- getFromNamespace("runner_release_lock", "scop")
  lock <- acquire(lock_path, backend = "test backend")

  expect_error(
    acquire(lock_path, backend = "test backend"),
    "Another.*run"
  )
  expect_false(release(list(path = lock_path, token = "not-the-owner")))
  expect_true(file.exists(lock_path))
  expect_true(release(lock))
  expect_false(file.exists(lock_path))
})

test_that("runner JSON writes leave only a complete target", {
  path <- tempfile("runner_json_", fileext = ".json")
  write_json <- getFromNamespace("runner_write_json", "scop")
  read_json <- getFromNamespace("runner_read_json", "scop")

  write_json(list(value = "first"), path)
  write_json(list(value = "second"), path)

  expect_identical(read_json(path)$value, "second")
  leftovers <- list.files(
    dirname(path),
    pattern = paste0("^\\.", basename(path), "\\."),
    full.names = TRUE
  )
  expect_length(leftovers, 0L)
})

test_that("runner JSON writes report failed atomic replacements", {
  target <- tempfile("runner-json-directory-")
  dir.create(target)

  expect_error(
    getFromNamespace("runner_write_json", "scop")(
      list(value = "new"),
      target
    ),
    "Unable to atomically write"
  )
  expect_true(dir.exists(target))
})

test_that("runner log tails stay bounded and retain the final lines", {
  output <- tempfile()
  writeLines(
    c(paste("line", seq_len(5000L)), "", "final sentinel"),
    output
  )

  tail_lines <- getFromNamespace("runner_tail_lines", "scop")(
    output,
    max_lines = 20L,
    chunk_size = 37L
  )

  expect_length(tail_lines, 20L)
  expect_identical(tail_lines[[20L]], "final sentinel")
  expect_false(any(!nzchar(tail_lines)))
})

test_that("Python argument conversion uses values rather than decimal formatting", {
  convert <- getFromNamespace("runner_python_arguments", "scop")
  args <- list(
    small = 1e-5,
    decimal = 0.125,
    whole = 8,
    integer = 8L,
    big = 1e10,
    negative_limit = -.Machine$integer.max - 1,
    mixed = c(v1 = 0.125, v2 = 1e-5, v3 = 3),
    missing = NA_real_,
    classed_double = structure(2, class = "custom"),
    near_integer = 1 + 2 * .Machine$double.eps
  )
  expected <- args
  expected$whole <- 8L

  expect_identical(
    withr::with_options(list(scipen = 0), convert(args, environment())),
    expected
  )
  expect_identical(
    withr::with_options(list(scipen = 999), convert(args, environment())),
    expected
  )
})

test_that("Python distribution matching follows canonical package names", {
  canonical <- getFromNamespace("canonical_python_distribution_name", "scop")
  expect_identical(
    canonical(c("scCODA", "tf_keras", "scvi.tools", "python-igraph")),
    c("sccoda", "tf-keras", "scvi-tools", "python-igraph")
  )
})

test_that("Python requirements preserve names while removing duplicates", {
  unique_requirements <- getFromNamespace("unique_python_requirements", "scop")
  packages <- c(
    jax = "jax[cpu]==0.4.38",
    scanpy = "scanpy==1.11.3",
    jax_duplicate = "jax[cpu]==0.4.38"
  )

  expect_identical(
    unique_requirements(packages),
    c(jax = "jax[cpu]==0.4.38", scanpy = "scanpy==1.11.3")
  )
})

test_that("Python requirement parsing treats extras as distribution metadata", {
  parse <- getFromNamespace("parse_python_requirement", "scop")

  expect_identical(
    parse("jax[cpu]==0.4.38"),
    list(name = "jax", operator = "==", version = "0.4.38")
  )
  expect_identical(
    parse("requests[socks]"),
    list(name = "requests", operator = NA_character_, version = NA_character_)
  )
})

test_that("Python package discovery accepts enveloped conda package lists", {
  packages <- data.frame(
    name = c("python", "runtime-lib"),
    version = c("3.10.1", "2.0")
  )
  expected <- data.frame(package = packages$name, version = packages$version)
  expect_identical(normalize_installed_package_table(packages), expected)
  expect_identical(
    normalize_installed_package_table(list(
      log_history = list(),
      packages = packages
    )),
    expected
  )
})

test_that("Python discovery merges conda and pip, or falls back to pip once", {
  conda <- data.frame(
    name = c("runtime-lib", "numpy"),
    version = c("2.0", "1.26.3")
  )
  pip <- data.frame(package = "numpy", version = "1.26.4")
  calls <- 0L
  testthat::local_mocked_bindings(
    resolve_conda = identity,
    ensure_conda = function(...) TRUE,
    env_exist = function(...) TRUE,
    conda_env_path = function(...) NULL,
    run_conda_json = function(...) conda,
    resolve_python_executable = function(...) {
      stop("Conda discovery must not run pip")
    },
    installed_python_pkgs_pip = function(...) {
      calls <<- calls + 1L
      pip
    },
    .package = "scop"
  )
  packages <- installed_python_pkgs("test", "test", verbose = FALSE)
  expect_setequal(packages$package, c("runtime-lib", "numpy"))
  expect_identical(packages$version[packages$package == "numpy"], "1.26.4")
  expect_identical(calls, 1L)
  conda <- NULL
  expect_identical(installed_python_pkgs("test", "test", verbose = FALSE), pip)
  expect_identical(calls, 2L)
})

test_that("Python installation resolves all requested pip requirements together", {
  calls <- 0L
  installed <- NULL
  testthat::local_mocked_bindings(
    resolve_conda = identity,
    conda_python = function(...) NULL,
    env_exist = function(...) TRUE,
    exist_python_pkgs = function(packages, ...) {
      calls <<- calls + 1L
      stats::setNames(
        if (calls == 1L) c(TRUE, FALSE) else c(TRUE, TRUE),
        packages
      )
    },
    conda_install = function(packages, ...) installed <<- packages,
    .package = "scop"
  )
  expect_true(check_python(
    c("numpy==1.26.4", "new-module==1.0"),
    conda = "test"
  ))
  expect_identical(installed, c("numpy==1.26.4", "new-module==1.0"))
})

test_that("Python requirement checks retain repeated constraints", {
  testthat::local_mocked_bindings(
    resolve_conda = identity,
    ensure_conda = function(...) TRUE,
    env_exist = function(...) TRUE,
    installed_python_pkgs = function(...) {
      data.frame(package = "backend", version = "2.0")
    },
    .package = "scop"
  )
  expect_warning(
    actual <- exist_python_pkgs(
      c("backend==2.0", "backend==2.0", "backend<2.0"),
      conda = "test"
    ),
    "version mismatch"
  )
  expect_identical(unname(actual), c(TRUE, TRUE, FALSE))
})

test_that("Python requirements deduplicate by distribution name", {
  testthat::local_mocked_bindings(
    resolve_conda = function(conda) NULL,
    conda_python = function(...) NULL,
    python_minor_version = function(...) "3.10",
    .package = "scop"
  )
  unique_requirements <- getFromNamespace("unique_python_requirements", "scop")
  resolved <- unique_requirements(c(
    a = "pandas",
    b = "pandas==2.2.0",
    c = "scanpy"
  ))
  expect_identical(
    grep("^pandas", unname(resolved), value = TRUE),
    "pandas==2.2.0"
  )
  expect_true("scanpy==1.11.3" %in% unname(resolved))
})

test_that("conflicting pins warn and keep one requirement", {
  testthat::local_mocked_bindings(
    resolve_conda = function(conda) NULL,
    conda_python = function(...) NULL,
    python_minor_version = function(...) "3.10",
    .package = "scop"
  )
  unique_requirements <- getFromNamespace("unique_python_requirements", "scop")
  expect_warning(
    result <- unique_requirements(c(a = "pandas==2.0.3", b = "pandas==2.2.0")),
    "Conflicting Python requirements for 'pandas'"
  )
  expect_length(result, 1L)
})

test_that("Python dependencies can mix named pins and unnamed packages", {
  local_mocked_bindings(
    resolve_conda = identity,
    ensure_conda = function(...) TRUE,
    env_exist = function(...) TRUE,
    installed_python_pkgs = function(...) {
      data.frame(
        package = c("cell2location", "scvi-tools", "anndata", "torch"),
        version = c("0.1.5", "1.3.3", "0.11.4", "2.7.1")
      )
    },
    .package = "scop"
  )
  pkgs <- c(
    "cell2location==0.1.5",
    scvi_runtime_requirements(),
    "torch",
    "missing"
  )
  expect_warning(
    actual <- exist_python_pkgs(pkgs, conda = "test", verbose = FALSE),
    "missing.*not found"
  )
  expect_identical(unname(actual), c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_identical(parse_python_requirement("numpy==1.26.4", "")$name, "numpy")
})

test_that("Python resolution stays within the requested environment", {
  testthat::local_mocked_bindings(
    conda_python = function(envname, ...) {
      if (envname == "broken") {
        stop("installation missing")
      }
      NULL
    },
    .package = "scop"
  )
  missing <- tempfile()
  expect_null(resolve_python_executable(
    envname = "missing",
    error_if_missing = FALSE
  ))
  expect_null(resolve_python_executable(
    python = missing,
    error_if_missing = FALSE
  ))
  expect_null(resolve_python_executable(
    python = tempdir(),
    error_if_missing = FALSE
  ))
  expect_null(resolve_python_executable(
    envname = "broken",
    error_if_missing = FALSE
  ))
  expect_error(
    resolve_python_executable(envname = "broken"),
    "installation missing"
  )
  expect_error(resolve_python_executable(envname = "absent"), "absent")
  expect_error(
    resolve_python_executable(python = missing),
    "Python executable not found"
  )
})

test_that("subprocess methods do not bind reticulate to an auxiliary environment", {
  checked <- character()
  testthat::local_mocked_bindings(
    PrepareEnv = function(modules, configure_runtime, ...) {
      expect_false(configure_runtime)
      checked <<- c(checked, modules)
      stop("preflight checked")
    },
    .package = "scop"
  )
  expect_error(commot_runtime("commot_env", FALSE), "preflight checked")
  expect_error(spatialdm_runtime("spatialdm_env", FALSE), "preflight checked")
  expect_error(scVI_integrate(verbose = FALSE), "preflight checked")
  expect_error(scVI5_integrate(verbose = FALSE), "preflight checked")
  expect_identical(checked, c("commot", "spatialdm", "scvi", "scvi"))
})

test_that("runner tables preserve numeric precision and literal cell IDs", {
  path <- withr::local_tempfile(fileext = ".csv")
  writeLines(
    c(
      "cell,score,partial,label",
      "001,3.1415926535897931,3.1415926535897931,singlet",
      "NA,0.33333333333333331,NA,unclassified"
    ),
    path
  )
  result <- runner_read_csv(path, "calls", "DoubletDetection")
  expect_identical(rownames(result), c("001", "NA"))
  expect_identical(result$score, c(pi, 1 / 3))
  expect_identical(result$partial, c(pi, NA_real_))
  expect_identical(result$label, c("singlet", "unclassified"))
})

test_that("bundled Python functions load only the requested method", {
  python <- Sys.getenv("RETICULATE_PYTHON", unset = Sys.which("python3"))
  skip_if(!nzchar(python) || !file.exists(python), "Python is not available")
  root <- system.file("python", package = "scop", mustWork = TRUE)
  script <- withr::local_tempfile(
    fileext = ".py",
    lines = c(
      "import sys, types",
      "sys.path.insert(0, sys.argv[1])",
      "sys.modules['log_message'] = types.SimpleNamespace(log_message=print)",
      "import functions",
      "def loaded():",
      "    return {k.split('.')[1] for k in sys.modules if k.startswith('functions.')}",
      "assert 'CellRank' in dir(functions) and not loaded()",
      "seen = set()",
      "for name in functions.__all__:",
      "    fn = getattr(functions, name)",
      "    seen.add(name)",
      "    assert loaded() == seen, (name, loaded() - seen)",
      "    assert fn.__name__ == name and fn.__module__ == 'functions.' + name",
      "    assert getattr(functions, name) is fn",
      "assert functions.SCENICGrnClusterConfig(2)['n_workers'] == 2"
    )
  )
  out <- suppressWarnings(system2(
    python,
    c("-B", shQuote(script), shQuote(root)),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_null(attr(out, "status"), info = paste(out, collapse = "\n"))
})
