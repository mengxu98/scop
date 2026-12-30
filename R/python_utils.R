import_bundled_python <- function(module, convert = TRUE) {
  python_files <- c(
    system.file("scripts", "log_message.py", package = "thisutils"),
    system.file("python", "log_message.py", package = "thisutils")
  )
  python_files <- python_files[nzchar(python_files) & file.exists(python_files)]
  if (!length(python_files)) {
    log_message(
      "thisutils does not provide {.file log_message.py} under {.file scripts} or {.file python}. Reinstall thisutils.",
      message_type = "error"
    )
  }
  python_dir <- dirname(python_files[[1L]])
  if (isFALSE(reticulate::py_available(initialize = FALSE))) {
    configured_python <- normalize_python_runtime_path(
      Sys.getenv("RETICULATE_PYTHON", unset = "")
    )
    if (is.null(configured_python) || !file.exists(configured_python)) {
      log_message(
        "Python is not configured. Run {.code PrepareEnv()} before importing scop Python helpers",
        message_type = "error"
      )
    }
    initialization_error <- ""
    initialized <- tryCatch(
      {
        reticulate::use_python(configured_python, required = TRUE)
        isTRUE(reticulate::py_available(initialize = TRUE))
      },
      error = function(e) {
        initialization_error <<- conditionMessage(e)
        FALSE
      }
    )
    if (!initialized) {
      detail <- if (nzchar(initialization_error)) {
        paste0(": ", initialization_error)
      } else {
        ""
      }
      log_message(
        "Unable to initialize configured Python runtime {.file {configured_python}}{detail}",
        message_type = "error"
      )
    }
    assert_python_runtime_switchable(configured_python)
  }
  if (
    isFALSE(reticulate::py_eval(
      "'log_message' in __import__('sys').modules",
      convert = TRUE
    ))
  ) {
    reticulate::import_from_path(
      "log_message",
      path = python_dir,
      convert = FALSE
    )
  }
  reticulate::import_from_path(
    module,
    path = system.file("python", package = "scop", mustWork = TRUE),
    convert = convert
  )
}

runner_script_path <- function(script, backend) {
  candidates <- c(
    system.file("python", script, package = "scop", mustWork = FALSE),
    file.path("inst", "python", script)
  )
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  if (!length(candidates)) {
    log_message(
      "Bundled {.pkg {backend}} Python runner was not found",
      message_type = "error"
    )
  }
  normalizePath(candidates[[1L]], winslash = "/", mustWork = TRUE)
}

runner_write_json <- function(x, path) {
  check_r("jsonlite", verbose = FALSE)
  to_json <- get_namespace_fun("jsonlite", "toJSON")
  content <- as.character(to_json(
    x,
    auto_unbox = TRUE,
    null = "null",
    digits = NA,
    pretty = TRUE
  ))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(
    pattern = paste0(".", basename(path), "."),
    tmpdir = dirname(path)
  )
  on.exit(unlink(temporary, force = TRUE), add = TRUE)
  writeLines(content, con = temporary, useBytes = TRUE)
  renamed <- suppressWarnings(file.rename(temporary, path))
  if (!isTRUE(renamed)) {
    log_message(
      "Unable to atomically write JSON file {.file {path}}",
      message_type = "error"
    )
  }
  invisible(path)
}

runner_read_json <- function(path) {
  check_r("jsonlite", verbose = FALSE)
  get_namespace_fun("jsonlite", "fromJSON")(path, simplifyVector = FALSE)
}

runner_system2 <- function(command, args, env, stdout, stderr) {
  if (length(env) && (is.null(names(env)) || any(!nzchar(names(env))))) {
    log_message(
      "Subprocess environment variables must be named",
      message_type = "error"
    )
  }
  log_message_files <- c(
    system.file("scripts", "log_message.py", package = "thisutils"),
    system.file("python", "log_message.py", package = "thisutils")
  )
  log_message_files <- log_message_files[
    nzchar(log_message_files) & file.exists(log_message_files)
  ]
  if (length(log_message_files)) {
    python_path <- unique(c(
      dirname(log_message_files[[1L]]),
      strsplit(
        if ("PYTHONPATH" %in% names(env)) {
          env[["PYTHONPATH"]]
        } else {
          Sys.getenv("PYTHONPATH", unset = "")
        },
        .Platform$path.sep,
        fixed = TRUE
      )[[1]]
    ))
    python_path <- python_path[nzchar(python_path)]
    env <- c(
      env[names(env) != "PYTHONPATH"],
      PYTHONPATH = paste(python_path, collapse = .Platform$path.sep)
    )
  }
  if (!length(env)) {
    return(system2(
      command = command,
      args = args,
      stdout = stdout,
      stderr = stderr
    ))
  }
  old_env <- Sys.getenv(names(env), unset = NA_character_)
  names(old_env) <- names(env)
  on.exit(
    {
      restore <- !is.na(old_env)
      if (any(restore)) {
        do.call(Sys.setenv, as.list(old_env[restore]))
      }
      if (any(!restore)) {
        Sys.unsetenv(names(old_env)[!restore])
      }
    },
    add = TRUE,
    after = FALSE
  )
  if (length(env)) {
    do.call(Sys.setenv, as.list(env))
  }
  system2(
    command = command,
    args = args,
    stdout = stdout,
    stderr = stderr
  )
}

runner_run_process <- function(
  command,
  args,
  work_dir,
  timeout = Inf,
  env = character()
) {
  if (
    !is.character(command) ||
      length(command) != 1L ||
      is.na(command) ||
      !nzchar(command)
  ) {
    stop(
      "Subprocess executable is unavailable. For Python, check the environment prepared with PrepareEnv().",
      call. = FALSE
    )
  }
  if (grepl("[/\\\\]", command)) {
    if (!file.exists(command) || dir.exists(command)) {
      stop("Subprocess executable does not exist: ", command, call. = FALSE)
    }
    executable_directory <- normalizePath(
      dirname(command),
      winslash = "/",
      mustWork = TRUE
    )
    command <- file.path(executable_directory, basename(command))
  } else {
    executable_directory <- dirname(Sys.which(command))
  }
  if (nzchar(executable_directory) && dir.exists(executable_directory)) {
    path <- if ("PATH" %in% names(env)) env[["PATH"]] else Sys.getenv("PATH")
    paths <- unique(c(
      executable_directory,
      strsplit(path, .Platform$path.sep, fixed = TRUE)[[1L]]
    ))
    env <- c(
      env[names(env) != "PATH"],
      PATH = paste(paths[nzchar(paths)], collapse = .Platform$path.sep)
    )
  }
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  directory <- normalizePath(work_dir, winslash = "/", mustWork = TRUE)
  token <- basename(tempfile("process-"))
  stdout <- file.path(directory, paste0(token, ".stdout.log"))
  stderr <- file.path(directory, paste0(token, ".stderr.log"))
  receipt <- file.path(directory, paste0(token, ".rds"))
  started <- Sys.time()
  if (
    !is.numeric(timeout) ||
      length(timeout) != 1L ||
      is.na(timeout) ||
      timeout <= 0
  ) {
    stop("Subprocess timeout must be positive seconds.", call. = FALSE)
  }
  result <- list(
    command = command,
    args = args,
    stdout = stdout,
    stderr = stderr,
    started_at = started,
    status = "failed",
    exit_status = NA_integer_
  )
  process <- processx::process$new(
    command,
    args,
    stdout = stdout,
    stderr = stderr,
    env = if (length(env)) c("current", env) else NULL,
    wd = directory,
    cleanup = TRUE,
    cleanup_tree = FALSE,
    windows_hide_window = TRUE
  )
  on.exit(
    {
      process$kill_tree()
      result$finished_at <- Sys.time()
      saveRDS(result, receipt)
    },
    add = TRUE
  )
  withCallingHandlers(
    while (process$is_alive()) {
      if (as.numeric(difftime(Sys.time(), started, units = "secs")) > timeout) {
        result$status <- "timed_out"
        stop(
          "Subprocess timed out. Logs: ",
          stdout,
          "; ",
          stderr,
          call. = FALSE
        )
      }
      process$wait(timeout = 100)
    },
    interrupt = function(e) result$status <<- "cancelled"
  )
  result$exit_status <- process$get_exit_status()
  if (!identical(result$exit_status, 0L)) {
    detail <- paste(runner_tail_lines(stderr, max_lines = 10L), collapse = "\n")
    stop(
      "Subprocess failed with exit status ",
      result$exit_status,
      ". Logs: ",
      stdout,
      "; ",
      stderr,
      if (nzchar(detail)) paste0("\n", detail),
      call. = FALSE
    )
  }
  result$status <- "completed"
  result$finished_at <- Sys.time()
  result$receipt <- receipt
  result
}

runner_request_id <- function() {
  paste0(
    Sys.getpid(),
    "-",
    basename(tempfile("request_"))
  )
}

runner_acquire_lock <- function(path, backend) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  token <- runner_request_id()
  connection <- suppressWarnings(tryCatch(
    file(path, open = "wx", encoding = "UTF-8"),
    error = function(...) NULL
  ))
  if (is.null(connection)) {
    log_message(
      "Another {.pkg {backend}} run is using {.arg result_dir}. If no run is active, remove the stale lock file {.file {path}}.",
      message_type = "error"
    )
  }
  wrote <- tryCatch(
    {
      writeLines(token, connection, useBytes = TRUE)
      TRUE
    },
    error = function(...) FALSE
  )
  close(connection)
  if (!wrote) {
    unlink(path, force = TRUE)
    log_message(
      "Unable to create the {.pkg {backend}} result lock",
      message_type = "error"
    )
  }
  list(path = path, token = token)
}

runner_release_lock <- function(lock) {
  if (!file.exists(lock$path)) {
    return(invisible(FALSE))
  }
  observed <- tryCatch(
    readLines(lock$path, n = 1L, warn = FALSE),
    error = function(...) character()
  )
  if (!identical(observed, lock$token)) {
    return(invisible(FALSE))
  }
  invisible(unlink(lock$path, force = TRUE) == 0L)
}

runner_read_csv <- function(path, label, backend) {
  read_output <- function(...) {
    tryCatch(
      utils::read.csv(...),
      error = function(e) {
        log_message(
          "Unable to read {.pkg {backend}} {.val {label}} output: {conditionMessage(e)}",
          message_type = "error"
        )
      }
    )
  }
  header <- read_output(
    path,
    nrows = 0L,
    row.names = NULL,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (ncol(header) < 2L) {
    log_message(
      "{.pkg {backend}} returned invalid {.val {label}} output",
      message_type = "error"
    )
  }
  column_classes <- rep(NA_character_, ncol(header))
  column_classes[[1L]] <- "character"
  value <- read_output(
    path,
    row.names = NULL,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    colClasses = column_classes,
    na.strings = character()
  )
  row_names <- value[[1L]]
  value <- value[-1L]
  value[] <- lapply(value, function(column) {
    if (is.character(column)) {
      utils::type.convert(column, na.strings = "NA", as.is = TRUE)
    } else {
      column
    }
  })
  if (
    anyNA(row_names) ||
      any(!nzchar(row_names)) ||
      anyDuplicated(row_names)
  ) {
    log_message(
      "{.pkg {backend}} {.val {label}} must have unique non-empty row names",
      message_type = "error"
    )
  }
  rownames(value) <- row_names
  value
}

runner_read_numeric_csv <- function(path, label, backend) {
  value <- as.matrix(runner_read_csv(path, label, backend))
  suppressWarnings(storage.mode(value) <- "double")
  if (
    nrow(value) == 0L ||
      ncol(value) == 0L ||
      is.null(rownames(value)) ||
      is.null(colnames(value)) ||
      anyDuplicated(rownames(value)) ||
      anyDuplicated(colnames(value)) ||
      any(!is.finite(value))
  ) {
    log_message(
      "{.pkg {backend}} returned invalid {.val {label}} output",
      message_type = "error"
    )
  }
  value
}

runner_error <- function(
  status,
  stdout_path,
  stderr_path,
  backend,
  max_lines = 20L
) {
  stderr <- runner_tail_lines(stderr_path, max_lines = max_lines)
  stdout <- runner_tail_lines(stdout_path, max_lines = max_lines)
  details <- c(
    utils::tail(stderr, 1L),
    if (length(stderr) > 1L) {
      c("Python stderr:", utils::head(stderr, -1L))
    },
    if (length(stdout)) {
      c("Python stdout:", stdout)
    }
  )
  if (!length(details)) {
    details <- "<no Python output captured>"
  }
  stop(
    paste0(
      backend,
      " Python runner failed with status ",
      status,
      ":\n",
      paste(details, collapse = "\n")
    ),
    call. = FALSE
  )
}

runner_tail_lines <- function(path, max_lines = 20L, chunk_size = 1000L) {
  if (!file.exists(path)) {
    return(character())
  }
  connection <- file(path, open = "r", encoding = "UTF-8")
  on.exit(close(connection), add = TRUE)
  output <- character()
  repeat {
    lines <- readLines(connection, n = chunk_size, warn = FALSE)
    if (!length(lines)) {
      break
    }
    lines <- lines[nzchar(trimws(lines))]
    output <- utils::tail(c(output, lines), max_lines)
  }
  output
}

runner_python_arguments <- function(args, caller) {
  args <- lapply(args, function(value) {
    if (
      is.double(value) &&
        !is.object(value) &&
        is.numeric(value) &&
        length(value) > 0L &&
        all(
          is.finite(value) &
            abs(value) <= .Machine$integer.max &
            value == trunc(value)
        )
    ) {
      storage.mode(value) <- "integer"
    }
    value
  })
  lapply(args, function(value) {
    if (is.symbol(value) || is.call(value)) {
      eval(value, envir = caller)
    } else {
      value
    }
  })
}

runner_prepare_env <- function(
  module,
  packages,
  envname = NULL,
  verbose = TRUE
) {
  envname <- env_module_name(module, envname)
  PrepareEnv(
    envname = envname,
    modules = module,
    configure_runtime = FALSE,
    verbose = verbose
  )
  check_python(packages, envname = envname, verbose = verbose)
  envname
}

runner_python_env <- function(workdir, seed) {
  env <- c(
    PYTHONHASHSEED = as.character(seed),
    PYTHONNOUSERSITE = "1",
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1",
    NUMEXPR_NUM_THREADS = "1",
    NUMBA_NUM_THREADS = "1",
    MPLCONFIGDIR = file.path(workdir, "matplotlib"),
    NUMBA_CACHE_DIR = file.path(workdir, "numba")
  )
  if (is_osx()) {
    fallback <- strsplit(
      Sys.getenv("DYLD_FALLBACK_LIBRARY_PATH"),
      ":",
      fixed = TRUE
    )[[1L]]
    env <- c(
      env,
      DYLD_FALLBACK_LIBRARY_PATH = paste(
        unique(c(fallback[nzchar(fallback)], "/usr/lib")),
        collapse = ":"
      )
    )
  }
  env
}
