#' @title Prepare analysis dependencies
#'
#' @description
#' Prepare a Python environment, check and install R dependencies, or do both.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param envname Conda-compatible Python environment.
#' If `NULL`, use the current environment selection. [PrepareEnv()] selects
#' a separate module profile when required. Named environments are located
#' across the configured environment directories. Use a full prefix to
#' distinguish duplicate names before recreating or removing an environment.
#' @param conda The path or command name of a conda-compatible executable
#' (`conda`, `mamba`, or `micromamba`). Use `"auto"` to allow automatically
#' finding an appropriate environment manager. If `"micromamba"` is requested
#' and micromamba is not available on `PATH`, a package-managed micromamba is
#' downloaded automatically.
#' @param miniconda_repo Repository URL for miniconda.
#' Default is \url{https://repo.anaconda.com/miniconda}.
#' @param force Whether to force recreation of the environment.
#' With `TRUE`, the previous environment is kept until the replacement
#' passes validation. If installation fails, the previous environment is
#' restored and any partial installation is kept separately for inspection.
#' Deactivate the environment, leave its directory and restart R if it
#' has already loaded that interpreter before requesting a replacement.
#' @param version The Python version.
#' Default is `"3.10-1"` on macOS and Unix and `"3.11-1"` on Windows. Existing
#' compatible environments are reused; trajectory package pins are selected
#' for the actual Python 3.10/3.11/3.12 profile.
#' @param modules Optional Python dependency modules to install in addition to
#' the default scientific stack.
#' If `NULL` or omitted in [PrepareEnv()], the default environment is installed.
#' The default excludes `"phate"`, `"magic"`, `"cell2location"`, `"cell2fate"`, `"commot"`, `"sccoda"`, and
#' `"scomm"` because these workflows use long-running or incompatible dependency
#' stacks. Cell2fate and COMMOT are prepared in standalone `"cell2fate_env"`
#' and `"commot_env"` environments with Python 3.9. SCENIC+ uses standalone `"scenicplus_env"` or the smaller `"scenicplus_io_env"` for `.h5mu` imports. `"scenic"` is also excluded
#' from the default environment and is prepared
#' in `"scenic_env"` by default because SCENIC requires an older Python/numpy
#' stack. PHATE and MAGIC are prepared explicitly in `"scprep_env"` with
#' pandas 2.0.3, separately from the default scientific stack. scCODA and scOMM
#' use `"tensorflow_env"` to keep TensorFlow dependencies separate from JAX.
#' `"scmalignantfinder"` is prepared in a standalone
#' `"scmalignantfinder_env"` because its upstream package pins an older
#' scanpy/anndata stack. On Windows, the
#' default also excludes `"scvi"`, `"glue"`, and `"multimap"` because those
#' upstream stacks are more reliable when requested explicitly for
#' method-specific workflows.
#' CellOracle uses an explicit standalone `"celloracle_env"` profile with Python
#' 3.10 and official CellOracle 0.20.0; Windows is unsupported.
#' GRN Python modules (`"grnboost2"`, `"gniplr"`, `"scsgl"`,
#' `"regdiffusion"`, `"linger"`, and `"scenicplus"`) use separate environments.
#' Use `components = "r"` for optional R backends.
#' @param pip_options Additional command line arguments to be passed to `uv`/`pip` when installing pip packages.
#' @param components Components to prepare. Supported values are `"python"`,
#' `"r"`, and `"all"`; `"all"` expands to both Python and R. The default,
#' `"python"`, preserves the existing Python-only behavior. The R component
#' collects packages declared through `check_r()` and checks/installs them,
#' including optional workflow dependencies not listed in `DESCRIPTION`.
#' @param cores Number of workers for R-package installation. Use `NULL` (the
#' default) to let pak select its worker count automatically.
#' @param configure_runtime Whether to select the prepared interpreter for embedded Python and configure the R process. Set to `FALSE` for subprocess-only use.
#' @param ... Arguments passed to other functions.
#' @export
PrepareEnv <- function(
  envname = NULL,
  conda = "auto",
  miniconda_repo = "https://repo.anaconda.com/miniconda",
  version = if (is_windows()) "3.11-1" else "3.10-1",
  force = FALSE,
  modules = NULL,
  pip_options = character(),
  components = "python",
  cores = NULL,
  verbose = TRUE,
  configure_runtime = TRUE,
  ...
) {
  version_missing <- missing(version)
  components_missing <- missing(components)
  if (!isTRUE(configure_runtime)) {
    old_path <- Sys.getenv("PATH", unset = NA_character_)
    old_mamba_root <- Sys.getenv("MAMBA_ROOT_PREFIX", unset = NA_character_)
    on.exit(
      {
        if (is.na(old_path)) {
          Sys.unsetenv("PATH")
        } else {
          Sys.setenv(PATH = old_path)
        }
        if (is.na(old_mamba_root)) {
          Sys.unsetenv("MAMBA_ROOT_PREFIX")
        } else {
          Sys.setenv(MAMBA_ROOT_PREFIX = old_mamba_root)
        }
      },
      add = TRUE,
      after = FALSE
    )
  }
  components <- norm_env_components(components)
  modules <- normalize_env_modules(modules = modules)
  r_only <- setdiff(names(grn_r_dependencies), "scsgl")
  if (length(modules) && all(modules %in% r_only) && components_missing) {
    components <- "r"
  }
  if (any(modules %in% r_only) && "python" %in% components) {
    log_message(
      "These GRN modules use R. Prepare them with components = 'r'; prepare Python modules separately.",
      message_type = "error"
    )
  }
  if ("grnboost2" %in% modules && version_missing) {
    version <- "3.9-1"
  }
  if ("python" %in% components && all(c("scvi", "moscot") %in% modules)) {
    log_message(
      "The moscot JAX profile is incompatible with scvi-tools 1.3.3 pinned to JAX 0.4.38. Prepare these modules in separate environments.",
      message_type = "error"
    )
  }
  r_status <- NULL
  if ("r" %in% components) {
    r_status <- check_r(
      env_r_packages(modules),
      dependencies = NA,
      cores = cores,
      verbose = verbose
    )
  }
  if (!"python" %in% components) {
    return(invisible(r_status))
  }
  if ("celloracle" %in% modules) {
    if (is_windows()) {
      log_message(
        "Official CellOracle requires Linux/macOS; native Windows is unsupported",
        message_type = "error"
      )
    }
    version <- "3.10-1"
  }
  if ("scenic" %in% modules) {
    scenic_allowed <- "scenic"
    if (length(setdiff(modules, scenic_allowed)) > 0) {
      log_message(
        "SCENIC and RegDiffusion require separate dependency profiles. Prepare {.val scenic} and {.val regdiffusion} in separate environments.",
        message_type = "error"
      )
    }
    if (is.null(envname)) {
      envname <- "scenic_env"
    }
    log_message(
      "{.pkg SCENIC} pins {.pkg numpy} to {.val 1.23.5}. Prepare it in an isolated environment such as {.val {envname}}; installing it into an environment shared with {.pkg scanpy}, {.pkg scvi}, or {.pkg scvelo} may downgrade dependencies and break those workflows.",
      message_type = "warning"
    )
    if (!identical(version, "3.10-1")) {
      log_message(
        "{.pkg SCENIC} requires Python 3.10 in {.pkg scop}; using {.val 3.10-1} for {.arg modules = 'scenic'}.",
        message_type = "warning"
      )
      version <- "3.10-1"
    }
  }
  if ("cell2fate" %in% modules) {
    if (length(setdiff(modules, "cell2fate")) > 0) {
      log_message(
        "{.arg modules = 'cell2fate'} must be prepared as a standalone environment.",
        message_type = "error"
      )
    }
    if (is.null(envname)) {
      envname <- "cell2fate_env"
    }
    if (!identical(version, "3.9-1")) {
      log_message(
        "{.pkg cell2fate} requires its upstream Python 3.9 dependency stack; using {.val 3.9-1} in {.val {envname}}.",
        message_type = "warning"
      )
      version <- "3.9-1"
    }
  }
  if (
    any(c("scenicplus", "scenicplus_io") %in% modules) && length(modules) > 1L
  ) {
    stop(
      "SCENIC+ must be prepared as a standalone environment module.",
      call. = FALSE
    )
  }
  if ("scenicplus" %in% modules && is_windows()) {
    stop(
      "The full official SCENIC+ environment requires Linux. On native Windows, use modules = 'scenicplus_io' to import official results, or run the C++ backend.",
      call. = FALSE
    )
  }
  if ("commot" %in% modules) {
    if (length(setdiff(modules, "commot")) > 0) {
      log_message(
        "{.arg modules = 'commot'} must be prepared as a standalone environment.",
        message_type = "error"
      )
    }
    if (is.null(envname)) {
      envname <- "commot_env"
    }
    if (!identical(version, "3.9-1")) {
      log_message(
        "{.pkg commot} uses its official Python 3.9 dependency stack; using {.val 3.9-1} in {.val {envname}}.",
        message_type = "warning"
      )
      version <- "3.9-1"
    }
  }
  if ("scmalignantfinder" %in% modules) {
    scmalignantfinder_allowed <- c(
      "scmalignantfinder",
      "scanpy"
    )
    if (length(setdiff(modules, scmalignantfinder_allowed)) > 0) {
      log_message(
        "{.arg modules = 'scmalignantfinder'} must be prepared as a standalone Python environment.",
        message_type = "error"
      )
    }
    if (is.null(envname)) {
      envname <- "scmalignantfinder_env"
    }
    if (!identical(version, "3.10-1")) {
      log_message(
        "{.pkg scMalignantFinder} requires its upstream Python 3.10 dependency stack; using {.val 3.10-1} in {.val {envname}}.",
        message_type = "warning"
      )
      version <- "3.10-1"
    }
  }
  envname <- env_module_name(modules, envname)
  pip_options <- normalize_cli_args(pip_options)
  if ("celloracle" %in% modules && !"--no-build-isolation" %in% pip_options) {
    pip_options <- c(pip_options, "--no-build-isolation")
  }
  conda_auto <- identical(conda, "auto")
  if (!is.null(conda)) {
    conda <- resolve_conda(conda)
  }
  reuse_scenicplus <- FALSE
  if (
    identical(modules, "scenicplus_io") && !isTRUE(force) && !is.null(conda)
  ) {
    existing_python <- tryCatch(
      conda_python(envname = envname, conda = conda),
      error = function(...) NULL
    )
    if (
      !is.null(existing_python) &&
        file.exists(existing_python) &&
        isTRUE(exist_python_pkgs(
          "scenicplus",
          envname = envname,
          conda = conda,
          verbose = FALSE
        ))
    ) {
      modules <- "scenicplus"
      reuse_scenicplus <- TRUE
    }
  }
  if (isTRUE(version_missing) && !is.null(conda)) {
    existing_python <- tryCatch(
      conda_python(envname = envname, conda = conda),
      error = function(...) NULL
    )
    existing_minor <- python_minor_version(existing_python)
    if (isTRUE(existing_minor %in% c("3.10", "3.11", "3.12"))) {
      version <- paste0(existing_minor, "-1")
    }
  }
  requirements <- env_requirements(
    version = version,
    modules = modules
  )
  if (reuse_scenicplus) {
    requirements$python <- version
    requirements$packages <- c("scenicplus" = "scenicplus")
    requirements$install_methods <- c("scenicplus" = "pip")
  }
  python_version <- requirements[["python"]]
  if (isTRUE(getOption("scop.benchmark"))) {
    python <- tryCatch(
      conda_python(envname = envname, conda = conda),
      error = function(e) NULL
    )
    if (is.null(python) || !file.exists(python)) {
      stop(
        "Missing Python environment ",
        envname,
        ". Run PrepareEnv() before benchmarking.",
        call. = FALSE
      )
    }
    if (isTRUE(configure_runtime)) {
      benchmark_check_python_runtime(python)
    }
    return(invisible(NULL))
  }

  cache_spec <- build_env_cache_spec(
    envname = envname,
    python_version = python_version,
    conda = conda,
    modules = modules,
    pip_options = pip_options,
    requirements = requirements
  )
  if (is_cached_env_valid(cache_spec) && isFALSE(force)) {
    python_cached <- getOption("scop_env_cache", default = NULL)[[
      "python"
    ]] %||%
      tryCatch(
        conda_python(envname = envname, conda = conda),
        error = function(...) NULL
      )
    if (
      !is.null(python_cached) &&
        nzchar(python_cached) &&
        file.exists(python_cached)
    ) {
      if (any(c("scipy", "scenicplus") %in% names(requirements$packages))) {
        ensure_scipy_runtime(python_cached, pip_options = pip_options)
      }
      if (isTRUE(configure_runtime)) {
        assert_python_runtime_switchable(
          python_cached,
          restart_hint = python_runtime_restart_hint(
            envname = envname,
            modules = modules
          )
        )
        configure_python_runtime(python_cached)
      }
    }
    if (isTRUE(configure_runtime)) {
      remember_python_environment(envname = envname, conda = conda)
    }
    if ("scomm" %in% modules) {
      ensure_scomm_runtime_support(
        envname = envname,
        conda = conda,
        pip_options = pip_options,
        keep_jax = "scvi" %in% modules
      )
    }
    log_message(
      "{cli::col_green('Python environment completed')}\n",
      "{cli::col_grey('Until next loading, the environment will be cached')}",
      message_type = "success"
    )
    return(invisible(NULL))
  }

  log_message(
    "Preparing python environment...",
    text_color = "blue",
    message_type = "running"
  )

  log_message(
    "Environment name: {.file {envname}} and python version: {.pkg {python_version}}"
  )

  if (isTRUE(conda_auto)) {
    log_message("Auto-detecting conda-compatible environment manager...")
  }
  if (!is.null(conda)) {
    log_message(
      "Using {.pkg {conda_manager_type(conda)}} executable: {.file {conda}}"
    )
  }

  if (is.null(conda)) {
    env_path <- NULL
    env <- FALSE
    log_message(
      "Conda-compatible environment manager not found, will install miniconda",
      message_type = "warning"
    )
  } else {
    env_path <- conda_env_path(envname = envname, conda = conda)
    if (!is.null(env_path) && isTRUE(configure_runtime)) {
      assert_python_runtime_switchable(
        conda_env_python_path(env_path),
        restart_hint = python_runtime_restart_hint(
          envname = envname,
          modules = modules
        )
      )
    }
    env <- !is.null(env_path) && env_exist(conda = conda, envname = env_path)

    if (isTRUE(force) && isTRUE(env)) {
      env_path <- conda_change_prefix(envname, conda)
      log_message("Force recreating environment: {.file {env_path}}")
      backup <- tempfile(".scop-previous-", tmpdir = dirname(env_path))
      moved <- FALSE
      ready <- FALSE
      on.exit(
        {
          if (moved && ready) {
            unlink(backup, recursive = TRUE, expand = FALSE)
          } else if (moved) {
            suspendInterrupts(restore_conda_prefix(env_path, backup))
          }
        },
        add = TRUE
      )
      suspendInterrupts(moved <- file.rename(env_path, backup))
      if (!moved) {
        stop("Cannot preserve the previous Python environment.", call. = FALSE)
      }
      env <- FALSE
    }

    if (isTRUE(env)) {
      existing_python <- conda_env_python_path(env_path)
      if (!python_version_matches(existing_python, python_version)) {
        actual_version <- python_minor_version(existing_python) %||% "unknown"
        log_message(
          "Environment {.file {envname}} uses Python {.val {actual_version}}, but this run requires {.val {python_version}}. Use {.arg force = TRUE} explicitly or select an environment with a compatible interpreter.",
          message_type = "error"
        )
      }
      log_message(
        "Using existing environment: {.file {env_path}}"
      )
    }
  }

  if (isFALSE(env)) {
    force <- TRUE

    if (is.null(conda)) {
      log_message("Installing miniconda...")
      conda <- install_miniconda2(miniconda_repo)
      log_message(
        "Using {.pkg {conda_manager_type(conda)}} executable: {.file {conda}}"
      )
      cache_spec <- build_env_cache_spec(
        envname = envname,
        python_version = python_version,
        conda = conda,
        modules = modules,
        pip_options = pip_options,
        requirements = requirements
      )
    }

    log_message(
      "Creating Python environment with python {.val {python_version}} using {.pkg {conda_manager_type(conda)}}..."
    )

    accept_conda_tos(conda = conda)

    base_packages <- c("pip", "setuptools<81", "wheel")

    env_path <- env_path %||% conda_env_path(envname = envname, conda = conda)
    python_path <- create_conda_env(
      conda = conda,
      envname = env_path %||% envname,
      python_version = python_version,
      packages = base_packages
    )
    env <- !is.null(env_path) && file.exists(python_path)

    if (isFALSE(env)) {
      log_message(
        "Environment creation failed",
        message_type = "warning"
      )
      log_message(
        "Conda info: {.val {conda_info_json(conda = conda)}}",
        verbose = verbose
      )
      log_message(
        "Conda environments: {.val {reticulate::conda_list(conda = conda)}}",
        verbose = verbose
      )
      log_message(
        "Unable to find environment under the expected path: {.file {env_path}}\n",
        "manager: {.pkg {conda_manager_type(conda)}}\n",
        "executable: {.file {conda}}\n",
        "python: {.file {python_path}}",
        message_type = "error"
      )
    } else {
      log_message(
        "Environment created successfully: {.file {env_path}}",
        message_type = "success"
      )
    }
  }

  install_methods <- requirements[["install_methods"]]
  packages <- requirements[["packages"]]

  python <- conda_python(envname = envname, conda = conda)
  uv <- find_uv(
    python = python,
    envname = envname,
    conda = conda,
    auto_install = TRUE,
    pip_options = pip_options
  )

  conda_packages <- packages[install_methods == "conda"]
  pip_packages <- packages[install_methods == "pip"]

  log_message(
    "{.val {length(packages)}} requirement{?s} to check, {.val {length(conda_packages)}} conda requirements and {.val {length(pip_packages)}} pip requirements"
  )

  if (length(conda_packages) > 0) {
    log_message(
      "Checking {.val {length(conda_packages)}} {.pkg conda} requirements"
    )
    check_python(
      packages = conda_packages,
      envname = envname,
      conda = conda,
      force = force,
      pip = FALSE,
      verbose = FALSE,
      ...
    )
  }

  pip_installed <- installed_python_pkgs_pip(envname = envname, conda = conda)
  pip_names <- canonical_python_distribution_name(pip_installed$package)
  conda_python_packages <- vapply(
    seq_along(conda_packages),
    function(i) {
      req <- parse_python_requirement(
        conda_packages[[i]],
        fallback_name = names(conda_packages)[[i]]
      )
      name <- requirements$package_aliases[[req$name]] %||% req$name
      if (!canonical_python_distribution_name(name) %in% pip_names) {
        return("")
      }
      paste0(name, if (!is.na(req$version)) paste0(req$operator, req$version))
    },
    ""
  )
  pip_packages <- unique(c(
    pip_packages,
    conda_python_packages[nzchar(conda_python_packages)]
  ))

  if ("celloracle" %in% modules) {
    # Velocyto's legacy source build imports NumPy and Cython during setup.
    check_python(
      packages = requirements$packages[c(
        "numpy",
        "cython",
        "wheel",
        "setuptools"
      )],
      envname = envname,
      conda = conda,
      pip = TRUE,
      pip_options = pip_options,
      verbose = FALSE
    )
  }

  if (length(pip_packages) > 0) {
    if (!is.null(uv)) {
      log_message(
        "Checking {.val {length(pip_packages)}} requirements using {.pkg uv}"
      )
    } else {
      log_message(
        "Checking {.val {length(pip_packages)}} {.pkg pip} requirements"
      )
    }
    if ("scenicplus" %in% modules && !reuse_scenicplus) {
      install_python_packages(
        packages = unname(pip_packages),
        python = python,
        envname = envname,
        conda = conda,
        pip_options = pip_options
      )
    } else {
      check_python(
        packages = pip_packages,
        envname = envname,
        conda = conda,
        force = if ("cell2fate" %in% modules) FALSE else force,
        pip = TRUE,
        pip_options = pip_options,
        verbose = FALSE,
        ...
      )
    }
  }

  if ("scvi" %in% modules) {
    ensure_windows_scvi_support(
      envname = envname,
      conda = conda,
      force = force,
      pip_options = pip_options
    )
  }

  if ("scomm" %in% modules) {
    ensure_scomm_runtime_support(
      envname = envname,
      conda = conda,
      pip_options = pip_options,
      keep_jax = "scvi" %in% modules
    )
  }

  valid <- exist_python_pkgs(
    packages,
    envname = envname,
    conda = conda,
    verbose = FALSE
  )
  if (!length(valid) || !all(valid)) {
    log_message(
      "Python environment requirements are not satisfied: {.val {names(valid)[!valid]}}",
      message_type = "error"
    )
  }
  if (any(c("scipy", "scenicplus") %in% names(packages))) {
    ensure_scipy_runtime(python, pip_options = pip_options)
  }
  check_python_dependencies(python, pip_packages, envname, verbose = verbose)

  if (isTRUE(configure_runtime)) {
    assert_python_runtime_switchable(
      python,
      restart_hint = python_runtime_restart_hint(
        envname = envname,
        modules = modules
      )
    )
    configure_python_runtime(python)
    remember_python_environment(envname = envname, conda = conda)
  }

  log_message(
    "{cli::col_green('Python environment ready')}\n",
    "{cli::col_grey('Until next loading, the environment will be cached')}",
    message_type = "success"
  )

  env_info(
    conda = conda,
    envname = envname,
    verbose = thisutils::get_verbose()
  )

  if (!is.null(python) && nzchar(python) && file.exists(python)) {
    cache_spec[["python"]] <- normalizePath(python, mustWork = FALSE)
  }
  options(scop_env_cache = cache_spec)
  ready <- TRUE
  invisible(cache_spec)
}

normalize_cli_args <- function(args) {
  if (length(args) == 0) {
    return(character())
  }

  args <- unlist(args, use.names = FALSE)
  if (length(args) == 1 && grepl("\\s", args)) {
    args <- strsplit(args, "\\s+")[[1]]
  }

  args <- trimws(as.character(args))
  args[nzchar(args)]
}

python_minor_version <- function(python_path) {
  if (
    is.null(python_path) ||
      !length(python_path) ||
      !nzchar(as.character(python_path)[[1L]]) ||
      !file.exists(as.character(python_path)[[1L]])
  ) {
    return(NULL)
  }
  out <- tryCatch(
    suppressWarnings(system2(
      as.character(python_path)[[1L]],
      "--version",
      stdout = TRUE,
      stderr = TRUE
    )),
    error = function(...) character()
  )
  hit <- regmatches(
    paste(out, collapse = " "),
    regexpr("[0-9]+\\.[0-9]+", paste(out, collapse = " "))
  )
  if (!length(hit) || !nzchar(hit)) NULL else hit
}

python_version_matches <- function(python_path, requested_version) {
  actual <- python_minor_version(python_path)
  requested <- sub("-1$", "", as.character(requested_version))
  if (grepl("^[0-9]+[.][0-9]+[.][0-9]+$", requested) && !is.null(actual)) {
    actual <- sub(
      "^Python ([0-9.]+).*$",
      "\\1",
      system2(python_path, "--version", stdout = TRUE, stderr = TRUE)[[1L]]
    )
  }
  !is.null(actual) && identical(actual, requested)
}

supported_env_modules <- function() {
  c(
    "scanpy",
    "scvi",
    "glue",
    "scanorama",
    "bbknn",
    "celltypist",
    "cellphonedb",
    "cell2location",
    "cell2fate",
    "celloracle",
    "commot",
    "spatialdm",
    "magic",
    "scfea",
    "scrublet",
    "sccoda",
    "doubletdetection",
    "palantir",
    "scvelo",
    "cellrank",
    "wot",
    "moscot",
    "phate",
    "pacmap",
    "trimap",
    "multimap",
    "scomm",
    "scenic",
    "grnboost2",
    "gniplr",
    "scsgl",
    "linger",
    "genie3",
    "ppcor",
    "pidc",
    "scorpion",
    "leap",
    "scode",
    "sincerities",
    "pando",
    "regdiffusion",
    "scenicplus",
    "scenicplus_io",
    "seacells",
    "tage",
    "scmalignantfinder"
  )
}

default_env_modules <- function() {
  excluded <- c(
    "scfea",
    "cell2location",
    "cell2fate",
    "celloracle",
    "commot",
    "spatialdm",
    "moscot",
    "sccoda",
    "scomm",
    "scenic",
    "genie3",
    "ppcor",
    "pidc",
    "scorpion",
    "leap",
    "scode",
    "sincerities",
    "pando",
    "regdiffusion",
    "scenicplus",
    "scmalignantfinder"
  )
  if (is_windows()) {
    excluded <- c(excluded, "scvi", "glue", "multimap")
  }
  isolated <- names(Filter(
    function(spec) !is.null(spec$environment),
    env_module_requirements()
  ))
  setdiff(supported_env_modules(), c(excluded, isolated))
}

env_module_dependencies <- function() {
  list(
    celltypist = "scanpy",
    cellphonedb = "scanpy",
    cell2location = c("scanpy", "scvi"),
    sccoda = "scanpy",
    palantir = "scanpy",
    scvelo = "scanpy",
    cellrank = c("scanpy", "scvelo"),
    wot = "scanpy",
    moscot = "cellrank",
    scvi = "scanpy",
    glue = "scanpy",
    scanorama = "scanpy",
    bbknn = "scanpy",
    multimap = "scanpy",
    scmalignantfinder = "scanpy",
    spatialdm = character()
  )
}

env_python_spec <- function(
  packages,
  methods = "pip",
  aliases = list(),
  environment = NULL
) {
  nms <- names(packages)
  if (is.null(names(methods))) {
    methods <- stats::setNames(
      rep(as.character(methods), length(packages)),
      nms
    )
  }
  list(
    packages = packages,
    install_methods = methods,
    package_aliases = aliases,
    environment = environment
  )
}

env_module_name <- function(modules, envname = NULL) {
  profile <- env_module_environment(modules)
  isolated <- vapply(
    env_module_requirements(),
    function(spec) spec$environment %||% "",
    ""
  )
  if (
    is.null(envname) &&
      is.null(profile) &&
      get_envname() %in% isolated[nzchar(isolated)]
  ) {
    envname <- "scop_env"
  }
  get_envname(envname %||% profile)
}

env_module_environment <- function(modules) {
  specs <- env_module_requirements()
  environments <- vapply(specs, function(spec) spec$environment %||% "", "")
  isolated <- unique(environments[modules])
  isolated <- isolated[nzchar(isolated)]
  if (!length(isolated)) {
    return(NULL)
  }
  if (length(isolated) != 1L) {
    stop(
      "These Python modules require separate environments: ",
      paste(modules, collapse = ", "),
      call. = FALSE
    )
  }
  isolated[[1L]]
}

env_module_requirements <- function() {
  scenic_backend <- paste0("py", "scenic")
  scenic_pkg <- stats::setNames(scenic_requirement(), scenic_backend)
  scenic_method <- stats::setNames("pip", scenic_backend)
  scmalignantfinder_packages <- c(
    "scMalignantFinder" = "git+https://github.com/Jonyyqn/scMalignantFinder.git"
  )
  scmalignantfinder_methods <- c("scMalignantFinder" = "pip")
  scenicplus_build <- c(
    "c-compiler",
    "cxx-compiler",
    "rust",
    "make",
    "pkg-config",
    "zlib",
    "bzip2",
    "xz",
    "libcurl",
    "openssl",
    "git"
  )
  if (is_osx()) {
    scmalignantfinder_packages <- c(
      scmalignantfinder_packages,
      "libcxx" = "libcxx"
    )
    scmalignantfinder_methods <- c(
      scmalignantfinder_methods,
      "libcxx" = "conda"
    )
  }

  list(
    scanpy = env_python_spec(c(
      "scanpy" = "scanpy==1.11.3",
      "pynndescent" = "pynndescent==0.6.0",
      "loompy" = "loompy"
    )),
    scvi = env_python_spec(
      c(
        scvi_runtime_requirements(),
        scvi_jax_requirements()
      ),
      methods = c(
        "scvi-tools" = if (is_windows()) "pip" else "conda",
        anndata = if (is_windows()) "pip" else "conda",
        stats::setNames(
          rep("pip", length(scvi_jax_requirements())),
          names(scvi_jax_requirements())
        )
      )
    ),
    glue = env_python_spec(
      c(
        "scglue" = "scglue==0.4.0",
        "bedtools" = "bedtools",
        "zlib" = "zlib"
      ),
      methods = c(
        "scglue" = "pip",
        "bedtools" = "conda",
        "zlib" = "conda"
      )
    ),
    scanorama = env_python_spec(c("scanorama" = "scanorama==1.7.4")),
    bbknn = env_python_spec(c("bbknn" = "bbknn==1.6.0")),
    celltypist = env_python_spec(c("celltypist" = "celltypist==1.7.1")),
    cellphonedb = env_python_spec(c("cellphonedb" = "cellphonedb==5.0.1")),
    cell2location = env_python_spec(
      c(
        "cell2location" = "cell2location==0.1.5",
        "flax" = "flax==0.10.4",
        "optax" = "optax==0.2.5",
        "orbax-checkpoint" = "orbax-checkpoint==0.8.0",
        "tensorstore" = "tensorstore==0.1.65",
        "hdf5" = "hdf5==2.1.0"
      ),
      methods = c(
        "cell2location" = "pip",
        "flax" = "pip",
        "optax" = "pip",
        "orbax-checkpoint" = "pip",
        "tensorstore" = "pip",
        "hdf5" = "conda"
      )
    ),
    cell2fate = env_python_spec(
      c(
        "jax" = "jax==0.4.10",
        "jaxlib" = "jaxlib==0.4.10",
        "cell2fate" = "git+https://github.com/BayraktarLab/cell2fate.git"
      ),
      methods = c("jax" = "pip", "jaxlib" = "conda", "cell2fate" = "pip")
    ),
    commot = env_python_spec(c(
      "commot" = "git+https://github.com/zcang/COMMOT.git"
    )),
    spatialdm = env_python_spec(c(
      "SpatialDM" = "SpatialDM==0.3.1"
    )),
    magic = env_python_spec(
      c("magic-impute" = "magic-impute==3.0.0", pandas = "pandas==2.0.3"),
      environment = "scprep_env"
    ),
    scfea = env_python_spec(c(
      "torch" = "torch",
      "numpy" = "numpy",
      "pandas" = "pandas",
      "tqdm" = "tqdm"
    )),
    scrublet = env_python_spec(c("scrublet" = "scrublet==0.2.3")),
    sccoda = env_python_spec(
      c(
        "tensorflow" = "tensorflow==2.16.2",
        "tensorflow-probability" = "tensorflow-probability==0.24.0",
        "tf-keras" = "tf-keras==2.16.0",
        "sccoda" = "sccoda==0.1.9",
        "rpy2" = "rpy2==3.5.17"
      ),
      aliases = list("sccoda" = "scCODA", "tf-keras" = "tf_keras"),
      environment = "tensorflow_env"
    ),
    doubletdetection = env_python_spec(c(
      "doubletdetection" = "doubletdetection==4.3.0.post1",
      "louvain" = "louvain==0.8.2"
    )),
    palantir = env_python_spec(c("palantir" = "palantir==1.4.4")),
    scvelo = env_python_spec(c("scvelo" = "scvelo==0.3.3")),
    cellrank = env_python_spec(c("cellrank" = "cellrank==2.3.3")),
    wot = env_python_spec(c("wot" = "wot==1.0.8.post2")),
    moscot = env_python_spec(c("moscot" = "moscot==0.5.2")),
    phate = env_python_spec(
      c(phate = "phate==1.0.11", pandas = "pandas==2.0.3"),
      environment = "scprep_env"
    ),
    pacmap = env_python_spec(c("pacmap" = "pacmap==0.8.0")),
    trimap = env_python_spec(c("trimap" = "trimap==1.1.4")),
    multimap = env_python_spec(
      c("multimap" = "git+https://github.com/Teichlab/MultiMAP.git"),
      aliases = list("multimap" = "MultiMAP", "MultiMAP" = "multimap")
    ),
    scomm = env_python_spec(
      c(
        "tensorflow" = "tensorflow==2.16.2",
        "keras" = "keras==3.3.3",
        "tf_keras" = "tf_keras==2.16.0",
        "ml_dtypes" = "ml-dtypes==0.3.2"
      ),
      aliases = list(
        "tf_keras" = "tf-keras",
        "tf-keras" = "tf_keras",
        "ml_dtypes" = "ml-dtypes",
        "ml-dtypes" = "ml_dtypes"
      ),
      environment = "tensorflow_env"
    ),
    scenic = env_python_spec(
      c(
        scenic_pkg,
        "arboreto" = "arboreto==0.1.6",
        "ctxcore" = "ctxcore==0.2.0",
        "numpy" = "numpy==1.23.5",
        "dask" = "dask==2024.2.1",
        "distributed" = "distributed==2024.2.1",
        "pyarrow" = "pyarrow"
      ),
      methods = c(
        scenic_method,
        "arboreto" = "pip",
        "ctxcore" = "pip",
        "numpy" = "pip",
        "dask" = "pip",
        "distributed" = "pip",
        "pyarrow" = "pip"
      )
    ),
    celloracle = env_python_spec(
      c(
        "celloracle" = "celloracle==0.20.0",
        "cython" = "cython==0.29.37",
        "wheel" = "wheel",
        "numpy" = "numpy==1.26.4",
        "pandas" = "pandas==1.5.3",
        "matplotlib" = "matplotlib==3.6.3",
        "anndata" = "anndata==0.10.8",
        "scanpy" = "scanpy==1.9.8",
        "scipy" = "scipy==1.11.4",
        "scikit-learn" = "scikit-learn==1.2.2"
      ),
      environment = "celloracle_env"
    ),
    grnboost2 = env_python_spec(
      c(
        arboreto = "arboreto==0.1.6",
        numpy = "numpy==1.24.3",
        pandas = "pandas==1.5.3",
        dask = "dask==2023.5.0",
        distributed = "distributed==2023.5.0",
        scipy = "scipy==1.10.1",
        "scikit-learn" = "scikit-learn==1.3.2"
      ),
      environment = "grnboost2_env"
    ),
    gniplr = env_python_spec(
      c(
        numpy = "numpy==1.26.4",
        pandas = "pandas==2.2.0",
        scipy = "scipy==1.15.3",
        "scikit-learn" = "scikit-learn==1.7.0",
        statsmodels = "statsmodels==0.14.6"
      ),
      environment = "gniplr_env"
    ),
    scsgl = env_python_spec(
      c(
        numpy = "numpy==1.26.4",
        pandas = "pandas==2.2.0",
        scipy = "scipy==1.15.3",
        numba = "numba==0.66.0",
        rpy2 = "rpy2==3.5.11"
      ),
      environment = "scsgl_env"
    ),
    linger = env_python_spec(
      c(
        LingerGRN = "LingerGRN==1.110",
        numpy = "numpy==1.26.4",
        torch = "torch==2.6.0",
        psutil = "psutil",
        bedtools = "bedtools"
      ),
      methods = c(
        LingerGRN = "pip",
        numpy = "pip",
        torch = "pip",
        psutil = "pip",
        bedtools = "conda"
      ),
      environment = "linger_env"
    ),
    regdiffusion = env_python_spec(
      c(
        regdiffusion = "regdiffusion==0.2.2",
        numpy = "numpy==1.26.4",
        pandas = "pandas==2.2.0",
        torch = "torch==2.7.1",
        scanpy = "scanpy==1.11.3",
        scipy = "scipy==1.15.3"
      ),
      environment = "regdiffusion_env"
    ),
    scenicplus = env_python_spec(
      c(
        "scenicplus" = "scenicplus @ git+https://github.com/aertslab/scenicplus.git@840dab85de3044846234c157e327b6ea0290abfb",
        "pycistopic" = "pycistopic @ git+https://github.com/aertslab/pycisTopic@787ce422a37f5975b0ebb9e7b19eeaed44847501",
        "pycistarget" = "pycistarget @ git+https://github.com/aertslab/pycistarget@5aa517604e4842539a7531c16905825dc7cb80fb",
        "loomxpy" = "loomxpy @ git+https://github.com/aertslab/LoomXpy@61995ff10940968eac2cee8fe48300ab477a15d0",
        "pyscenic" = "pyscenic @ git+https://github.com/aertslab/pySCENIC@06bafba412792f6efa5a552a23bb221cc3bdea1b",
        "pybiomart" = "pybiomart",
        "gseapy" = "gseapy",
        stats::setNames(scenicplus_build, scenicplus_build)
      ),
      methods = c(
        stats::setNames(
          rep("pip", 7L),
          c(
            "scenicplus",
            "pycistopic",
            "pycistarget",
            "loomxpy",
            "pyscenic",
            "pybiomart",
            "gseapy"
          )
        ),
        stats::setNames(
          rep("conda", length(scenicplus_build)),
          scenicplus_build
        )
      ),
      environment = "scenicplus_env"
    ),
    scenicplus_io = env_python_spec(
      c(
        "numpy" = "numpy==1.26.4",
        "pandas" = "pandas==2.2.0",
        "scipy" = "scipy==1.15.3",
        "h5py" = "h5py==3.10.0",
        "anndata" = "anndata==0.10.5.post1",
        "mudata" = "mudata==0.2.3"
      ),
      environment = "scenicplus_io_env"
    ),
    seacells = env_python_spec(c("SEACells" = "SEACells")),
    tage = env_python_spec(c(
      "joblib" = "joblib",
      "pandas" = "pandas",
      "scikit-learn" = "scikit-learn"
    )),
    scmalignantfinder = env_python_spec(
      scmalignantfinder_packages,
      methods = scmalignantfinder_methods
    )
  )
}

normalize_env_modules <- function(modules = NULL, include_optional = FALSE) {
  modules <- modules %||% character(0)
  modules <- unlist(modules, use.names = FALSE)
  modules <- trimws(as.character(modules))
  modules <- modules[nzchar(modules)]

  if (length(modules) == 0) {
    modules <- default_env_modules()
  }

  if (isTRUE(include_optional) || "optional" %in% modules) {
    modules <- c(
      setdiff(modules, "optional"),
      "celltypist",
      "cellphonedb",
      "scrublet",
      "doubletdetection"
    )
  }

  if ("doublet" %in% modules) {
    modules <- c(
      setdiff(modules, "doublet"),
      "scrublet",
      "doubletdetection"
    )
  }

  if ("celloracle" %in% modules && length(modules) != 1L) {
    log_message(
      "CellOracle must be prepared as a standalone environment module",
      message_type = "error"
    )
  }
  if ("cell2fate" %in% modules && length(setdiff(modules, "cell2fate")) > 0) {
    log_message(
      "{.arg modules = 'cell2fate'} must be used as a standalone environment module.",
      message_type = "error"
    )
  }
  if ("commot" %in% modules && length(setdiff(modules, "commot")) > 0) {
    log_message(
      "{.arg modules = 'commot'} must be used as a standalone environment module.",
      message_type = "error"
    )
  }
  if ("spatialdm" %in% modules && length(setdiff(modules, "spatialdm")) > 0) {
    log_message(
      "{.arg modules = 'spatialdm'} must be used as a standalone environment module.",
      message_type = "error"
    )
  }

  module_dependencies <- env_module_dependencies()
  for (module in modules) {
    deps <- module_dependencies[[module]]
    if (!is.null(deps)) {
      modules <- c(modules, deps)
    }
  }

  modules <- unique(modules)
  invalid_modules <- setdiff(
    modules,
    c(supported_env_modules(), "optional", "doublet")
  )
  if (length(invalid_modules) > 0) {
    log_message(
      "{.arg modules} contains unsupported values: {.val {invalid_modules}}",
      message_type = "error"
    )
  }
  modules
}

norm_env_components <- function(components = "python") {
  components <- tolower(trimws(as.character(unlist(
    components,
    use.names = FALSE
  ))))
  components <- components[nzchar(components)]
  if (length(components) == 0L) {
    components <- "python"
  }
  if ("all" %in% components) {
    components <- c(setdiff(components, "all"), "python", "r")
  }
  components <- unique(components)
  invalid <- setdiff(components, c("python", "r"))
  if (length(invalid) > 0L) {
    log_message(
      "{.arg components} contains unsupported values: {.val {invalid}}. Use {.val 'python'}, {.val 'r'}, or {.val 'all'}.",
      message_type = "error"
    )
  }
  components
}

grn_r_dependencies <- list(
  genie3 = "GENIE3",
  ppcor = "ppcor",
  pidc = c("infotheo", "minet", "pbapply", "purrr", "reshape2"),
  scorpion = "SCORPION",
  leap = "mengxu98/LEAP@f18632462be4bdcb521ed9c8e0deac5f9fc50824",
  scsgl = "pcaPP",
  scode = "MASS",
  sincerities = c("glmnet", "ppcor", "thisutils"),
  pando = c(
    "quadbio/Pando@5508b7a980c30f73da4a279bdc11c5d7eefaf85e",
    "Signac",
    "BSgenome.Hsapiens.UCSC.hg38"
  )
)

env_r_packages <- function(modules = NULL) {
  if (length(modules) && all(modules %in% names(grn_r_dependencies))) {
    return(unique(unlist(grn_r_dependencies[modules], use.names = FALSE)))
  }
  description_path <- if (file.exists("DESCRIPTION")) {
    "DESCRIPTION"
  } else {
    system.file("DESCRIPTION", package = "scop")
  }
  description <- read.dcf(description_path)
  dependency_fields <- c(
    "Depends",
    "Imports",
    "Suggests",
    "LinkingTo",
    "Remotes"
  )
  dependency_fields <- intersect(dependency_fields, colnames(description))
  description_packages <- trimws(unlist(strsplit(
    description[1, dependency_fields],
    ",",
    fixed = TRUE
  )))
  description_packages <- sub("\\s*\\(.*$", "", description_packages)
  description_packages <- sub("^(github|gitlab)::", "", description_packages)
  description_packages <- description_packages[
    nzchar(description_packages) & description_packages != "R"
  ]

  unique(c(description_packages, collect_r_packages()))
}

collect_r_packages <- function() {
  collect_strings <- function(expr) {
    if (is.character(expr)) {
      return(expr)
    }
    if (is.call(expr) && identical(as.character(expr[[1]]), "c")) {
      return(unlist(
        lapply(as.list(expr)[-1], collect_strings),
        use.names = FALSE
      ))
    }
    character()
  }
  walk <- function(expr) {
    if (!is.call(expr)) {
      return(character())
    }
    name <- as.character(expr[[1]])
    packages <- if (identical(name, "check_r") && length(expr) >= 2L) {
      collect_strings(expr[[2]])
    } else {
      character()
    }
    unique(c(
      packages,
      unlist(lapply(as.list(expr)[-1], walk), use.names = FALSE)
    ))
  }

  namespace <- asNamespace("scop")
  functions <- mget(
    ls(namespace, all.names = TRUE),
    namespace,
    inherits = FALSE
  )
  functions <- Filter(is.function, functions)
  unique(unlist(
    lapply(functions, function(fun) walk(body(fun))),
    use.names = FALSE
  ))
}

build_env_cache_spec <- function(
  envname,
  python_version,
  conda,
  modules,
  pip_options,
  requirements = NULL
) {
  conda_path <- if (is.null(conda) || identical(conda, "")) {
    NULL
  } else {
    normalizePath(conda, mustWork = FALSE)
  }

  list(
    envname = get_envname(envname),
    python_version = python_version,
    conda = conda_path,
    modules = normalize_env_modules(modules = modules),
    pip_options = normalize_cli_args(pip_options),
    requirements = requirements[c("packages", "install_methods")]
  )
}


remember_python_environment <- function(envname, conda) {
  if (isTRUE(getOption("scop.benchmark"))) {
    return(invisible(NULL))
  }
  opts <- list(scop_envname = envname)
  if (!is.null(conda)) {
    opts[["scop_conda"]] <- conda
    opts[["reticulate.conda_binary"]] <- conda
  }
  do.call(options, opts)
  invisible(NULL)
}

is_cached_env_valid <- function(spec) {
  cache <- getOption("scop_env_cache", default = NULL)
  required_fields <- c(
    "envname",
    "python_version",
    "conda",
    "modules",
    "pip_options",
    "requirements"
  )

  if (!is.list(cache) || !all(required_fields %in% names(cache))) {
    return(FALSE)
  }

  if (
    !identical(unname(cache[required_fields]), unname(spec[required_fields]))
  ) {
    return(FALSE)
  }

  if (is.null(spec[["conda"]]) || !file.exists(spec[["conda"]])) {
    return(FALSE)
  }

  if (!env_exist(conda = spec[["conda"]], envname = spec[["envname"]])) {
    return(FALSE)
  }

  python <- tryCatch(
    conda_python(envname = spec[["envname"]], conda = spec[["conda"]]),
    error = function(e) NULL
  )
  if (
    !is.null(cache[["python"]]) &&
      !identical(
        normalize_conda_paths(python),
        normalize_conda_paths(cache[["python"]])
      )
  ) {
    return(FALSE)
  }

  !is.null(python) &&
    file.exists(python) &&
    python_executable_works(python) &&
    python_version_matches(python, spec[["python_version"]])
}

prepend_path_var <- function(var, values) {
  values <- values[nzchar(values)]
  values <- values[file.exists(values)]
  if (length(values) == 0) {
    return(invisible(NULL))
  }

  values <- unique(normalizePath(values, mustWork = FALSE))
  current <- Sys.getenv(var, unset = "")
  current_values <- strsplit(current, .Platform$path.sep, fixed = TRUE)[[1]]
  current_values <- current_values[nzchar(current_values)]
  do.call(
    Sys.setenv,
    stats::setNames(
      list(paste(
        unique(c(values, current_values)),
        collapse = .Platform$path.sep
      )),
      var
    )
  )
  invisible(NULL)
}

find_conda_shared_library <- function(env_path, names) {
  library_dirs <- file.path(
    env_path,
    c("lib", "lib64", file.path("Library", "lib"), file.path("Library", "bin"))
  )
  candidates <- as.vector(outer(library_dirs, names, file.path))
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates) == 0) {
    return(NULL)
  }

  normalizePath(candidates[[1]], mustWork = FALSE)
}

find_conda_cuda_libraries <- function(env_path) {
  python_site_packages <- c(
    Sys.glob(file.path(env_path, "lib", "python*", "site-packages")),
    file.path(env_path, "Lib", "site-packages")
  )
  python_site_packages <- unique(
    python_site_packages[dir.exists(python_site_packages)]
  )
  torch_dirs <- file.path(python_site_packages, "torch")
  if (!any(dir.exists(torch_dirs))) {
    return(character())
  }

  library_dirs <- c(
    file.path(
      env_path,
      c(
        "lib",
        "lib64",
        file.path("Library", "lib"),
        file.path("Library", "bin")
      )
    ),
    Sys.glob(file.path(env_path, "targets", "*", "lib")),
    unlist(
      lapply(
        python_site_packages,
        function(path) {
          Sys.glob(file.path(path, "nvidia", "*", "lib"))
        }
      ),
      use.names = FALSE
    )
  )
  library_dirs <- unique(library_dirs[dir.exists(library_dirs)])
  if (length(library_dirs) == 0L) {
    return(character())
  }

  patterns <- c(
    "libnvJitLink.so*",
    "libcudart.so*",
    "libcublasLt.so*",
    "libcublas.so*",
    "libcudnn.so*",
    "libnvrtc-builtins.so*",
    "libnvrtc.so*",
    "libcupti.so*",
    "libcufft.so*",
    "libcurand.so*",
    "libcusparseLt.so*",
    "libcusparse.so*",
    "libcusolver.so*",
    "libnccl.so*",
    "libnvshmem_host.so*",
    "libcufile.so*"
  )

  libraries <- vapply(
    patterns,
    function(pattern) {
      candidates <- unlist(
        lapply(library_dirs, function(path) Sys.glob(file.path(path, pattern))),
        use.names = FALSE
      )
      candidates <- unique(candidates[file.exists(candidates)])
      if (length(candidates) == 0L) {
        return(NA_character_)
      }
      candidates <- candidates[order(nchar(basename(candidates)), candidates)]
      normalizePath(candidates[[1]], mustWork = FALSE)
    },
    character(1)
  )
  unname(libraries[!is.na(libraries) & nzchar(libraries)])
}


load_shared_library <- function(lib) {
  dyn.load(lib, local = FALSE, now = TRUE)
}


preload_shared_libraries <- function(libraries, max_passes = 3L) {
  libraries <- unique(libraries[file.exists(libraries)])
  if (length(libraries) == 0L) {
    return(invisible(character()))
  }

  prepend_path_var("LD_PRELOAD", libraries)
  pending <- libraries
  loaded <- character()
  for (pass in seq_len(max_passes)) {
    loaded_this_pass <- vapply(
      pending,
      function(lib) {
        tryCatch(
          {
            load_shared_library(lib)
            TRUE
          },
          error = function(...) FALSE
        )
      },
      logical(1)
    )
    loaded <- c(loaded, pending[loaded_this_pass])
    pending <- pending[!loaded_this_pass]
    if (length(pending) == 0L || !any(loaded_this_pass)) {
      break
    }
  }

  invisible(unique(loaded))
}

configure_linux_cpp_runtime <- function(env_path) {
  if (isFALSE(is_linux())) {
    return(invisible(FALSE))
  }

  libgcc <- find_conda_shared_library(
    env_path,
    c("libgcc_s.so.1", "libgcc_s.so")
  )
  libstdcpp <- find_conda_shared_library(
    env_path,
    c("libstdc++.so.6", "libstdc++.so")
  )
  libcrypto <- find_conda_shared_library(
    env_path,
    c("libcrypto.so.3", "libcrypto.so")
  )
  libssl <- find_conda_shared_library(env_path, c("libssl.so.3", "libssl.so"))
  runtime_libs <- c(libcrypto, libssl, libgcc, libstdcpp)
  runtime_libs <- runtime_libs[nzchar(runtime_libs)]
  if (length(runtime_libs) == 0) {
    return(invisible(FALSE))
  }

  preload_shared_libraries(runtime_libs)

  invisible(TRUE)
}

configure_linux_cuda_runtime <- function(env_path) {
  if (isFALSE(is_linux())) {
    return(invisible(FALSE))
  }

  runtime_libs <- find_conda_cuda_libraries(env_path)
  if (length(runtime_libs) == 0L) {
    return(invisible(FALSE))
  }

  length(preload_shared_libraries(runtime_libs)) > 0L
}

normalize_python_runtime_path <- function(path) {
  path <- as.character(path %||% "")
  if (length(path) == 0 || !nzchar(path[[1]])) {
    return(NULL)
  }
  normalizePath(path[[1]], winslash = "/", mustWork = FALSE)
}

same_python_runtime <- function(x, y) {
  x <- normalize_python_runtime_path(x)
  y <- normalize_python_runtime_path(y)
  if (is.null(x) || is.null(y)) {
    return(FALSE)
  }
  if (identical(x, y)) {
    return(TRUE)
  }

  x_base <- tolower(basename(x))
  y_base <- tolower(basename(y))
  identical(dirname(x), dirname(y)) &&
    startsWith(x_base, "python") &&
    startsWith(y_base, "python")
}

active_python_runtime <- function() {
  if (isFALSE(reticulate::py_available(initialize = FALSE))) {
    return(NULL)
  }

  config <- tryCatch(
    reticulate::py_config(),
    error = function(...) NULL
  )
  normalize_python_runtime_path(config[["python"]])
}

assert_python_runtime_switchable <- function(python_path, restart_hint = NULL) {
  active_python <- active_python_runtime()
  if (
    is.null(active_python) || same_python_runtime(active_python, python_path)
  ) {
    return(invisible(TRUE))
  }

  if (is.null(restart_hint)) {
    restart_hint <- "Restart R, then run {.code PrepareEnv(...)} and the downstream analysis with the same {.arg envname} and {.arg conda}."
  }

  log_message(
    "Python is already initialized with {.file {active_python}} and cannot be switched to {.file {python_path}} in the same R session. {restart_hint}",
    message_type = "error"
  )
}

scenic_runtime_restart_hint <- function(envname = "scenic_env") {
  paste0(
    "Restart R, then run ",
    "PrepareEnv(envname = \"",
    envname,
    "\", modules = \"scenic\") ",
    "before RunSCENIC()."
  )
}

python_runtime_restart_hint <- function(envname = "scop_env", modules = NULL) {
  if ("scenic" %in% modules) {
    return(scenic_runtime_restart_hint(envname = envname))
  }
  if ("scmalignantfinder" %in% modules) {
    return(paste0(
      "Restart R, then run ",
      "PrepareEnv(envname = \"",
      envname,
      "\", modules = \"scmalignantfinder\") ",
      "before RunscMalignantFinder()."
    ))
  }
  if ("cellphonedb" %in% modules) {
    return(paste0(
      "Restart R, then run ",
      "PrepareEnv(envname = \"",
      envname,
      "\", modules = \"cellphonedb\") ",
      "before RunCellphoneDB()."
    ))
  }
  module_code <- if (!is.null(modules) && length(modules) > 0L) {
    paste0(
      ", modules = ",
      paste(deparse(modules), collapse = "")
    )
  } else {
    ""
  }
  paste0(
    "Restart R, then run ",
    "PrepareEnv(envname = \"",
    envname,
    "\"",
    module_code,
    ") ",
    "before the downstream Python-backed analysis."
  )
}

configure_python_thread_env <- function() {
  Sys.setenv(OMP_NUM_THREADS = "1")
  Sys.setenv(OPENBLAS_NUM_THREADS = "1")
  Sys.setenv(MKL_NUM_THREADS = "1")
  Sys.setenv(VECLIB_MAXIMUM_THREADS = "1")
  Sys.setenv(NUMEXPR_NUM_THREADS = "1")
  Sys.setenv(KMP_WARNINGS = "0")
  if (!nzchar(Sys.getenv("KMP_DUPLICATE_LIB_OK"))) {
    Sys.setenv(KMP_DUPLICATE_LIB_OK = "FALSE")
  }
  Sys.setenv(NUMBA_NUM_THREADS = "1")
}

benchmark_check_python_runtime <- function(python_path) {
  assert_python_runtime_switchable(python_path)
  configured <- active_python_runtime() %||%
    Sys.getenv("RETICULATE_PYTHON", unset = "")
  if (!nzchar(configured) || !same_python_runtime(configured, python_path)) {
    stop(
      "The requested Python environment is not active. Run PrepareEnv() before benchmarking or use a separately configured R process.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

configure_python_runtime <- function(python_path) {
  if (isTRUE(getOption("scop.benchmark"))) {
    return(benchmark_check_python_runtime(python_path))
  }
  python_path <- normalizePath(python_path, mustWork = FALSE)
  if (!nzchar(python_path) || !file.exists(python_path)) {
    return(invisible(FALSE))
  }

  assert_python_runtime_switchable(python_path)
  configure_python_thread_env()

  python_dir <- dirname(python_path)
  env_path <- dirname(python_dir)

  Sys.setenv(
    RETICULATE_PYTHON = python_path,
    PYTHONNOUSERSITE = "1",
    PIP_USER = "0",
    MPLBACKEND = "Agg"
  )
  Sys.unsetenv("PYTHONPATH")

  if (isFALSE(reticulate::py_available(initialize = FALSE))) {
    tryCatch(
      reticulate::use_python(python_path, required = TRUE),
      error = function(...) NULL
    )
  }

  prepend_path_var(
    "PATH",
    c(
      python_dir,
      env_path,
      file.path(env_path, "DLLs"),
      file.path(env_path, "bin"),
      file.path(env_path, "Library", "bin"),
      file.path(env_path, "Library", "usr", "bin"),
      file.path(env_path, "Scripts")
    )
  )

  if (is_linux()) {
    prepend_path_var(
      "LD_LIBRARY_PATH",
      c(
        file.path(env_path, "lib"),
        file.path(env_path, "lib64"),
        file.path(env_path, "Library", "lib")
      )
    )
    configure_linux_cpp_runtime(env_path)
    configure_linux_cuda_runtime(env_path)
  }

  if (is_osx()) {
    prepend_path_var(
      "DYLD_FALLBACK_LIBRARY_PATH",
      c(
        file.path(env_path, "lib"),
        file.path(env_path, "lib64")
      )
    )
  }

  invisible(TRUE)
}

ensure_scomm_runtime_support <- function(
  envname,
  conda,
  pip_options = character(),
  keep_jax = FALSE,
  verbose = TRUE
) {
  installed <- tryCatch(
    installed_python_pkgs(envname = envname, conda = conda),
    error = function(...) NULL
  )
  if (is.null(installed) || is.null(installed$package)) {
    return(invisible(FALSE))
  }

  removable <- if (isTRUE(keep_jax)) {
    character()
  } else {
    intersect(c("jax", "jaxlib"), installed$package)
  }
  if (length(removable) > 0) {
    log_message(
      "Removing conflicting packages for {.pkg scOMM}: {.pkg {removable}}",
      verbose = verbose
    )
    remove_python(
      packages = removable,
      envname = envname,
      conda = conda,
      pip = TRUE,
      force = TRUE,
      verbose = verbose
    )
  }

  check_python(
    packages = if (isTRUE(keep_jax)) {
      "ml-dtypes>=0.3.2"
    } else {
      "ml-dtypes==0.3.2"
    },
    envname = envname,
    conda = conda,
    force = FALSE,
    pip = TRUE,
    pip_options = pip_options,
    verbose = verbose
  )

  invisible(TRUE)
}

install_miniconda2 <- function(
  miniconda_repo,
  timeout = 600
) {
  log_message("Installing miniconda...")
  old_timeout <- options(timeout = timeout)
  on.exit(options(old_timeout), add = TRUE)

  info <- as.list(Sys.info())

  if (is_apple_silicon()) {
    base <- "https://github.com/conda-forge/miniforge/releases/latest/download"
    name <- "Miniforge3-MacOSX-arm64.sh"
    url <- file.path(base, name)
  } else {
    version <- "3"
    arch <- get_namespace_fun(
      "reticulate",
      "miniconda_installer_arch"
    )(info)

    name <- if (is_windows()) {
      sprintf("Miniconda%s-latest-Windows-%s.exe", version, arch)
    } else if (is_osx()) {
      sprintf("Miniconda%s-latest-MacOSX-%s.sh", version, arch)
    } else if (is_linux()) {
      sprintf("Miniconda%s-latest-Linux-%s.sh", version, arch)
    } else {
      log_message(
        "Unsupported platform: {.val {info$sysname}}",
        message_type = "error"
      )
    }

    url <- file.path(miniconda_repo, name)
  }

  old_url <- options(reticulate.miniconda.url = url)
  on.exit(options(old_url), add = TRUE)

  if (!is.na(Sys.getenv("USER", unset = NA))) {
    miniconda_path <- gsub(
      pattern = "\\$USER",
      replacement = Sys.getenv("USER"),
      reticulate::miniconda_path()
    )
  } else {
    miniconda_path <- reticulate::miniconda_path()
  }

  if (dir.exists(miniconda_path)) {
    log_message("Removing existing miniconda installation...")
    unlink(miniconda_path, recursive = TRUE)
  }

  log_message("Downloading and installing miniconda from: {.url {url}}")
  reticulate::install_miniconda(
    path = miniconda_path,
    force = TRUE,
    update = FALSE
  )

  conda <- get_namespace_fun(
    "reticulate",
    "miniconda_conda"
  )(miniconda_path)
  log_message("Miniconda installed at: {.file {miniconda_path}}")

  conda
}

micromamba_platform <- function(machine = Sys.info()[["machine"]]) {
  machine <- tolower(machine)
  if (is_windows()) {
    if (machine %in% c("x86_64", "x86-64", "amd64")) {
      return("win-64")
    }
  } else if (is_osx()) {
    if (machine %in% c("arm64", "aarch64")) {
      return("osx-arm64")
    }
    if (machine %in% c("x86_64", "amd64")) {
      return("osx-64")
    }
  } else if (is_linux()) {
    if (machine %in% c("aarch64", "arm64")) {
      return("linux-aarch64")
    }
    if (machine %in% c("x86_64", "amd64")) {
      return("linux-64")
    }
  }

  log_message(
    "Unsupported platform for automatic micromamba installation: {.val {Sys.info()[['sysname']]}} {.val {machine}}",
    message_type = "error"
  )
}

managed_micromamba_dir <- function() {
  file.path(
    tools::R_user_dir("scop", which = "cache"),
    "micromamba",
    micromamba_platform()
  )
}


find_managed_micromamba <- function() {
  install_dir <- managed_micromamba_dir()
  candidates <- file.path(
    install_dir,
    c(
      if (is_windows()) "Library/bin/micromamba.exe" else "bin/micromamba",
      if (is_windows()) "micromamba.exe" else "micromamba"
    )
  )
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates) == 0) {
    return(NULL)
  }
  normalizePath(candidates[[1]], winslash = "/", mustWork = TRUE)
}

configure_managed_micromamba_root <- function() {
  if (isTRUE(getOption("scop.benchmark"))) {
    return(invisible(NULL))
  }
  root <- {
    file.path(
      tools::R_user_dir("scop", which = "cache"),
      "micromamba-root"
    )
  }
  current <- Sys.getenv("MAMBA_ROOT_PREFIX", unset = "")
  current_norm <- normalize_conda_paths(current)
  managed_roots <- normalize_conda_paths(c(root, {
    file.path(
      tools::R_user_dir("scop", which = "data"),
      "micromamba-root"
    )
  }))

  if (
    !nzchar(current) ||
      length(current_norm) == 0 ||
      current_norm %in% managed_roots ||
      grepl("\\s", current_norm)
  ) {
    dir.create(root, recursive = TRUE, showWarnings = FALSE)
    Sys.setenv(MAMBA_ROOT_PREFIX = root)
  }
  invisible(Sys.getenv("MAMBA_ROOT_PREFIX"))
}

install_micromamba <- function(timeout = 600) {
  if (isTRUE(getOption("scop.benchmark"))) {
    stop(
      "Run PrepareEnv() before benchmarking to install micromamba.",
      call. = FALSE
    )
  }
  existing <- find_managed_micromamba()
  if (!is.null(existing)) {
    configure_managed_micromamba_root()
    return(existing)
  }

  platform <- micromamba_platform()
  install_dir <- managed_micromamba_dir()
  archive <- file.path(tempdir(), sprintf("micromamba-%s.tar.bz2", platform))
  url <- sprintf(
    "https://micro.mamba.pm/api/micromamba/%s/latest",
    platform
  )

  log_message(
    "Installing micromamba for platform {.val {platform}}..."
  )
  log_message(
    "Downloading micromamba from: {.url {url}}"
  )

  dir.create(install_dir, recursive = TRUE, showWarnings = FALSE)
  old_options <- options(timeout = timeout)
  on.exit(options(old_options), add = TRUE)
  status <- tryCatch(
    utils::download.file(url, archive, mode = "wb", quiet = FALSE),
    error = function(e) e
  )
  if (inherits(status, "error") || !identical(status, 0L)) {
    msg <- if (inherits(status, "error")) status$message else status
    log_message(
      "Failed to download micromamba: {.val {msg}}",
      message_type = "error"
    )
  }

  unlink(install_dir, recursive = TRUE, force = TRUE)
  dir.create(install_dir, recursive = TRUE, showWarnings = FALSE)
  utils::untar(archive, exdir = install_dir)

  micromamba <- find_managed_micromamba()
  if (is.null(micromamba)) {
    log_message(
      "Micromamba installation completed but executable was not found under {.file {install_dir}}",
      message_type = "error"
    )
  }

  Sys.chmod(micromamba, mode = "0755")
  configure_managed_micromamba_root()
  log_message(
    "Micromamba installed at: {.file {micromamba}}"
  )

  micromamba
}

#' @title Print environment information
#' @inheritParams PrepareEnv
#' @param verbose Whether to print environment information.
#' @md
env_info <- function(conda, envname, verbose = TRUE) {
  if (!isTRUE(verbose)) {
    return(invisible(NULL))
  }

  manager <- conda_manager_type(conda = conda)
  env_path <- conda_env_path(envname = envname, conda = conda)
  envs_dir <- if (!is.null(env_path)) {
    dirname(env_path)
  } else {
    get_conda_envs_dir(conda = conda)
  }

  python_path <- tryCatch(
    conda_python(envname = envname, conda = conda),
    error = function(...) NULL
  )
  env_display <- env_path %||%
    if (!is.null(envs_dir)) {
      file.path(envs_dir, get_envname(envname))
    } else {
      get_envname(envname)
    }
  python_path <- python_path %||%
    if (!is.null(env_display) && nzchar(env_display)) {
      file.path(
        env_display,
        if (is_windows()) "python.exe" else "bin/python"
      )
    } else {
      NULL
    }
  py_version <- if (
    !is.null(python_path) && nzchar(python_path) && file.exists(python_path)
  ) {
    out <- tryCatch(
      suppressWarnings(system2(
        python_path,
        "--version",
        stdout = TRUE,
        stderr = TRUE
      )),
      error = function(...) character()
    )
    out[[1]] %||% "unknown"
  } else {
    "unknown"
  }

  py_info_mesg <- c(
    cli::col_blue(
      "Environment manager config:"
    ),
    cli::col_grey(
      " Manager:       ",
      manager
    ),
    cli::col_grey(
      " Executable:    ",
      conda
    ),
    cli::col_grey(
      " Environment:   ",
      env_display
    ),
    cli::col_blue(
      "Python config:"
    ),
    cli::col_grey(
      " python:        ",
      python_path
    ),
    cli::col_grey(
      " version:       ",
      py_version
    )
  )
  invisible(lapply(py_info_mesg, packageStartupMessage))
}

#' @title Python environment requirements
#'
#' @description
#' The function returns a list of requirements including the required Python version,
#' package versions, and package name aliases for platform-specific packages.
#' All packages will be installed using uv as the primary tool.
#'
#' @md
#' @inheritParams thisutils::log_message
#' @param version The Python version of the environment.
#' Default is `"3.10-1"`. Python `"3.9-1"` is reserved for standalone modules
#' such as `"cell2fate"` and `"commot"`.
#' @param include_optional Whether to include optional Python dependencies.
#' @param modules Optional requirement modules to include. Supported values are
#' `"scanpy"`, `"scvi"`, `"scanorama"`, `"bbknn"`, `"celltypist"`,
#' `"cellphonedb"`, `"cell2location"`, `"cell2fate"`, `"commot"`, `"magic"`, `"scrublet"`, `"doubletdetection"`,
#' `"sccoda"`, `"doublet"`, `"palantir"`, `"scvelo"`, `"cellrank"`, `"wot"`,
#' `"phate"`, `"pacmap"`, `"trimap"`, `"multimap"`,
#' `"celloracle"`, `"scomm"`, `"scenic"`, `"scenicplus"`, `"scenicplus_io"`, `"seacells"`, `"tage"`,
#' and `"scmalignantfinder"`.
#' If `NULL`, the default environment is returned. The default
#' excludes `"cell2location"`, `"cell2fate"`, `"commot"`, `"sccoda"`, `"scomm"`, and
#' `"scenic"`, `"phate"`, and `"magic"` because these workflows
#' require dependency stacks that should be prepared explicitly. The
#' `"celloracle"` module uses standalone Python 3.10 with official CellOracle 0.20.0.
#' The `"scenic"` module is standalone and always uses Python `"3.10-1"`.
#'
#' @return
#' A list containing:
#' \describe{
#'   \item{python}{Python version string}
#'   \item{packages}{Named vector of package version specifications}
#'   \item{package_aliases}{Named list mapping logical package names to actual installed names}
#' }
#'
#' @export
#' @examples
#' env_requirements("3.10-1")
#' env_requirements(version = "3.9-1", modules = "cell2fate")
env_requirements <- function(
  version = "3.10-1",
  include_optional = FALSE,
  modules = NULL,
  verbose = TRUE
) {
  version <- match.arg(
    version,
    choices = c("3.9-1", "3.10-1", "3.11-1", "3.12-1")
  )
  modules <- normalize_env_modules(
    modules = modules,
    include_optional = include_optional
  )
  if ("celloracle" %in% modules) {
    version <- "3.10-1"
  }
  env_module_environment(modules)
  if (
    any(c("scenicplus", "scenicplus_io") %in% modules) && length(modules) > 1L
  ) {
    stop(
      "SCENIC+ must be used as a standalone environment module.",
      call. = FALSE
    )
  }
  if ("scenic" %in% modules) {
    scenic_allowed <- "scenic"
    if (length(setdiff(modules, scenic_allowed)) > 0) {
      log_message(
        "SCENIC and RegDiffusion require separate dependency profiles. Prepare {.val scenic} and {.val regdiffusion} in separate environments.",
        message_type = "error"
      )
    }
    version <- "3.10-1"
  }
  if ("cell2fate" %in% modules) {
    if (length(setdiff(modules, "cell2fate")) > 0) {
      log_message(
        "{.arg modules = 'cell2fate'} must be used as a standalone environment module.",
        message_type = "error"
      )
    }
    version <- "3.9-1"
  }
  if ("commot" %in% modules) {
    if (length(setdiff(modules, "commot")) > 0) {
      log_message(
        "{.arg modules = 'commot'} must be used as a standalone environment module.",
        message_type = "error"
      )
    }
    version <- "3.9-1"
  }
  if ("spatialdm" %in% modules) {
    if (length(setdiff(modules, "spatialdm")) > 0) {
      log_message(
        "{.arg modules = 'spatialdm'} must be prepared as a standalone environment module.",
        message_type = "error"
      )
    }
    version <- "3.10-1"
  }
  if ("scmalignantfinder" %in% modules) {
    scmalignantfinder_allowed <- c(
      "scmalignantfinder",
      "scanpy"
    )
    if (length(setdiff(modules, scmalignantfinder_allowed)) > 0) {
      log_message(
        "{.arg modules = 'scmalignantfinder'} must be used as a standalone Python environment module.",
        message_type = "error"
      )
    }
    version <- "3.10-1"
  }
  if (
    identical(version, "3.9-1") &&
      !any(
        c("cell2fate", "commot", "scmalignantfinder", "grnboost2") %in% modules
      )
  ) {
    log_message(
      "{.arg version = '3.9-1'} is only supported for standalone Python 3.9 modules such as {.val cell2fate} and {.val commot}.",
      message_type = "error"
    )
  }

  base_requirements <- if ("commot" %in% modules) {
    commot_core_python_requirements()
  } else if ("spatialdm" %in% modules) {
    spatialdm_core_python_requirements()
  } else if ("scmalignantfinder" %in% modules) {
    scmalignantfinder_core_python_requirements()
  } else if (
    any(
      c(
        "scenic",
        "scenicplus",
        "scenicplus_io",
        "cell2fate",
        "celloracle",
        "grnboost2",
        "gniplr",
        "scsgl",
        "linger",
        "regdiffusion"
      ) %in%
        modules
    )
  ) {
    list(
      packages = c(
        "setuptools" = "setuptools<81"
      ),
      install_methods = c(
        "setuptools" = "pip"
      ),
      package_aliases = list()
    )
  } else {
    core_python_requirements()
  }
  package_install_methods <- base_requirements$install_methods
  package_versions <- base_requirements$packages
  package_aliases <- base_requirements$package_aliases

  module_requirements <- env_module_requirements()

  for (module in modules) {
    if ("scmalignantfinder" %in% modules && identical(module, "scanpy")) {
      next
    }
    req_i <- module_requirements[[module]]
    if (is.null(req_i)) {
      next
    }
    package_install_methods <- c(package_install_methods, req_i$install_methods)
    package_versions <- c(package_versions, req_i$packages)
    package_aliases <- c(package_aliases, req_i$package_aliases)
  }

  if (
    any(c("scanpy", "palantir", "cellrank", "moscot") %in% modules) &&
      !"scmalignantfinder" %in% modules
  ) {
    if (!version %in% c("3.10-1", "3.11-1", "3.12-1")) {
      log_message(
        "The Scanpy/Palantir/CellRank compatibility profiles support Python 3.10, 3.11, or 3.12; requested {.val {version}} is unsupported.",
        message_type = "error"
      )
    }
    modern <- identical(version, "3.12-1")
    trajectory_packages <- c(
      scanpy = if (modern) "scanpy==1.12.2" else "scanpy==1.11.3",
      numpy = if (!modern) {
        "numpy==1.26.4"
      } else if ("scvelo" %in% modules) {
        "numpy==2.3.5"
      } else {
        "numpy==2.4.6"
      },
      pandas = if (modern) "pandas==2.3.3" else "pandas==2.2.0",
      "charset-normalizer" = "charset-normalizer>=3.4"
    )
    if ("palantir" %in% modules) {
      trajectory_packages[["palantir"]] <- "palantir==1.4.4"
    }
    if (!modern && "cellrank" %in% modules) {
      trajectory_packages[["cellrank"]] <- "cellrank==2.0.7"
    }
    if ("moscot" %in% modules) {
      trajectory_packages[["moscot"]] <- if (identical(version, "3.10-1")) {
        "moscot==0.4.3"
      } else {
        "moscot==0.5.2"
      }
      if (!identical(version, "3.10-1")) {
        trajectory_packages[["anndata"]] <- "anndata==0.12.19"
        trajectory_packages[["jax"]] <- if (modern) {
          "jax==0.11.1"
        } else {
          "jax==0.10.2"
        }
        trajectory_packages[["jaxlib"]] <- if (modern) {
          "jaxlib==0.11.1"
        } else {
          "jaxlib==0.10.2"
        }
        trajectory_packages[["flax"]] <- if (modern) {
          "flax==0.12.9"
        } else {
          "flax==0.12.8"
        }
      }
    }
    package_versions[names(trajectory_packages)] <- trajectory_packages
    package_install_methods[names(trajectory_packages)] <- "pip"
  }

  for (module in modules) {
    spec <- module_requirements[[module]]
    if (!is.null(spec$environment)) {
      package_versions[names(spec$packages)] <- spec$packages
    }
  }

  if ("scenic" %in% modules && "numpy" %in% names(package_versions)) {
    package_versions[["numpy"]] <- "numpy==1.23.5"
  }

  package_versions <- package_versions[!duplicated(names(package_versions))]
  package_install_methods <- package_install_methods[names(package_versions)]
  package_install_methods[is.na(package_install_methods)] <- "pip"

  requirements <- list(
    python = if ("scenicplus" %in% modules) "3.11.8" else version,
    packages = package_versions,
    install_methods = package_install_methods,
    package_aliases = package_aliases
  )

  return(requirements)
}

core_python_requirements <- function() {
  tbb_install_method <- if (is_apple_silicon()) {
    "pip"
  } else {
    "conda"
  }
  list(
    packages = c(
      "setuptools" = "setuptools<81",
      "leidenalg" = "leidenalg==0.10.2",
      "tbb" = if (is_apple_silicon()) {
        "pxr-tbb==2022.2.0.0"
      } else {
        "tbb==2022.2.0"
      },
      "python-igraph" = "python-igraph==0.11.9",
      "matplotlib" = "matplotlib==3.10.8",
      "numba" = "numba==0.66.0",
      "llvmlite" = "llvmlite==0.48.0",
      "numpy" = "numpy==1.26.4",
      "packaging" = "packaging>=24.0",
      "pandas" = "pandas==2.2.0",
      "scikit-learn" = "scikit-learn==1.7.0",
      "scipy" = "scipy==1.15.3",
      if (is_apple_silicon()) {
        c("llvm-openmp" = "llvm-openmp>=17")
      } else {
        NULL
      }
    ),
    install_methods = c(
      "setuptools" = "pip",
      "leidenalg" = "conda",
      "tbb" = tbb_install_method,
      "python-igraph" = if (is_apple_silicon()) {
        "pip"
      } else {
        "conda"
      },
      "matplotlib" = "pip",
      "numba" = "pip",
      "llvmlite" = "pip",
      "numpy" = "pip",
      "packaging" = "pip",
      "pandas" = "pip",
      "scikit-learn" = "pip",
      "scipy" = "pip",
      if (is_apple_silicon()) {
        c("llvm-openmp" = "conda")
      } else {
        NULL
      }
    ),
    package_aliases = c(
      list("python-igraph" = "igraph"),
      if (is_apple_silicon()) {
        list("tbb" = "pxr-tbb")
      } else {
        list()
      }
    )
  )
}


scmalignantfinder_core_python_requirements <- function() {
  list(
    packages = c(
      "setuptools" = "setuptools<81",
      "numpy" = "numpy==1.26.4",
      "pyarrow" = "pyarrow==14.0.2"
    ),
    install_methods = c(
      "setuptools" = "pip",
      "numpy" = "pip",
      "pyarrow" = "pip"
    ),
    package_aliases = list()
  )
}

scenic_requirement <- function(version = "0.12.1") {
  paste0("py", "scenic", "==", version)
}

commot_core_python_requirements <- function() {
  packages <- c(
    "setuptools" = "setuptools<81",
    "numpy" = "numpy==1.22.4",
    "pandas" = "pandas==1.4.4",
    "scipy" = "scipy==1.9.3",
    "scikit-learn" = "scikit-learn==1.0.2",
    "anndata" = "anndata==0.7.8",
    "scanpy" = "scanpy==1.8.2",
    "POT" = "POT==0.8.2",
    "networkx" = "networkx==2.5.1",
    "plotly" = "plotly==5.3.1",
    "pysal" = "pysal==2.6.0",
    "karateclub" = "karateclub==1.2.2",
    "leidenalg" = "leidenalg==0.9.1",
    "python-igraph" = "python-igraph==0.10.4",
    "python-louvain" = "python-louvain==0.15",
    "importlib-metadata" = "importlib-metadata<8",
    "matplotlib" = "matplotlib==3.5.3",
    "numba" = "numba==0.56.4",
    "llvmlite" = "llvmlite==0.39.1"
  )
  list(
    packages = packages,
    install_methods = stats::setNames(
      rep("pip", length(packages)),
      names(packages)
    ),
    package_aliases = list("python-igraph" = "igraph", "POT" = "ot")
  )
}

spatialdm_core_python_requirements <- function() {
  packages <- c(
    "setuptools" = "setuptools<81",
    "numpy" = "numpy==1.26.4",
    "pandas" = "pandas==2.2.3",
    "scipy" = "scipy==1.11.4",
    "scikit-learn" = "scikit-learn==1.5.2",
    "anndata" = "anndata==0.10.8",
    "scanpy" = "scanpy==1.10.4",
    "statsmodels" = "statsmodels==0.14.4",
    "h5py" = "h5py==3.12.1",
    "SparseAEH" = "SparseAEH"
  )
  list(
    packages = packages,
    install_methods = stats::setNames(
      rep("pip", length(packages)),
      names(packages)
    ),
    package_aliases = list()
  )
}


env_exist <- function(
  conda = "auto",
  envname = NULL,
  envs_dir = NULL
) {
  envname <- get_envname(envname)
  conda <- resolve_conda(conda)

  if (!is.null(conda)) {
    env_paths <- conda_env_paths(
      envname = envname,
      conda = conda,
      envs_dir = envs_dir
    )

    if (length(env_paths) > 0) {
      existing_paths <- env_paths[file.exists(env_paths)]
      valid_paths <- existing_paths[valid_conda_env_paths(existing_paths)]
      if (length(valid_paths) > 0) {
        return(TRUE)
      }
      if (length(existing_paths) > 0) {
        log_message(
          "Environment directory exists but appears invalid: {.file {existing_paths[1]}}",
          message_type = "warning"
        )
        return(FALSE)
      }
    }

    envs_dirs <- envs_dir %||% get_conda_envs_dirs(conda = conda)
    envs <- tryCatch(
      reticulate::conda_list(conda = conda),
      error = function(...) NULL
    )
    envs <- filter_conda_env_table(
      conda_envs = envs,
      envs_dirs = envs_dirs,
      root_prefix = conda_root_prefix(conda = conda)
    )
    if (
      is.data.frame(envs) &&
        nrow(envs) > 0 &&
        any(envs$name == envname & file.exists(envs$python))
    ) {
      return(TRUE)
    }

    return(FALSE)
  } else {
    return(FALSE)
  }
}

get_envname <- function(envname = NULL) {
  if (is.character(envname)) {
    envname <- envname
  } else {
    envname <- getOption("scop_envname", default = "scop_env")
  }
  return(envname)
}

normalize_conda_paths <- function(paths, must_exist = FALSE) {
  paths <- unlist(paths, use.names = FALSE)
  paths <- as.character(paths)
  paths <- paths[!is.na(paths) & nzchar(paths)]
  if (length(paths) == 0) {
    return(character())
  }
  paths <- path.expand(paths)
  if (isTRUE(must_exist)) {
    paths <- paths[dir.exists(paths)]
  }
  if (length(paths) == 0) {
    return(character())
  }
  unique(normalizePath(paths, winslash = "/", mustWork = FALSE))
}

normalize_conda_paths_vector <- function(paths) {
  paths <- as.character(paths)
  invalid <- is.na(paths) | !nzchar(paths)
  paths <- path.expand(paths)
  paths[!invalid] <- normalizePath(
    paths[!invalid],
    winslash = "/",
    mustWork = FALSE
  )
  paths[invalid] <- NA_character_
  paths
}

conda_env_python_suffix <- function() {
  if (is_windows()) "python.exe" else "bin/python"
}

conda_env_python_path <- function(env_path) {
  file.path(env_path, conda_env_python_suffix())
}

python_executable_works <- function(python) {
  python <- as.character(python)
  if (
    length(python) != 1L ||
      is.na(python) ||
      !nzchar(python) ||
      !file.exists(python)
  ) {
    return(FALSE)
  }

  output <- tryCatch(
    suppressWarnings(system2(
      python,
      c("-c", shQuote("import sys; print(sys.executable)")),
      stdout = TRUE,
      stderr = TRUE
    )),
    error = function(...) structure(character(), status = 1L)
  )
  status <- attr(output, "status", exact = TRUE)
  is.null(status) || identical(status, 0L)
}

valid_conda_env_paths <- function(env_paths) {
  env_paths <- normalize_conda_paths_vector(env_paths)
  if (length(env_paths) == 0) {
    return(logical())
  }

  python_paths <- conda_env_python_path(env_paths)
  keep <- !is.na(env_paths) &
    dir.exists(file.path(env_paths, "conda-meta")) &
    file.exists(python_paths)

  if (any(keep)) {
    keep[keep] <- vapply(
      python_paths[keep],
      python_executable_works,
      logical(1)
    )
  }

  keep
}

conda_env_path_in_dirs <- function(env_paths, envs_dirs, root_prefix = NULL) {
  env_paths <- normalize_conda_paths_vector(env_paths)
  envs_dirs <- normalize_conda_paths(envs_dirs)
  root_prefix <- normalize_conda_paths(root_prefix)

  if (length(env_paths) == 0) {
    return(logical())
  }

  keep <- rep(FALSE, length(env_paths))
  if (length(envs_dirs) > 0) {
    keep <- keep | dirname(env_paths) %in% envs_dirs
  }
  if (length(root_prefix) > 0) {
    keep <- keep | env_paths %in% root_prefix
  }

  keep
}

filter_conda_env_table <- function(
  conda_envs,
  envs_dirs = NULL,
  root_prefix = NULL
) {
  if (!is.data.frame(conda_envs) || nrow(conda_envs) == 0) {
    return(conda_envs)
  }
  if (!all(c("name", "python") %in% names(conda_envs))) {
    return(conda_envs[0, , drop = FALSE])
  }

  env_paths <- normalize_conda_paths_vector(dirname(dirname(conda_envs$python)))
  keep <- file.exists(conda_envs$python) &
    valid_conda_env_paths(env_paths) &
    vapply(conda_envs$python, python_executable_works, logical(1))

  scoped <- conda_env_path_in_dirs(
    env_paths = env_paths,
    envs_dirs = envs_dirs,
    root_prefix = root_prefix
  )
  if (any(scoped)) {
    keep <- keep & scoped
  }

  conda_envs[keep, , drop = FALSE]
}

parse_conda_json_output <- function(output) {
  if (is.null(output) || length(output) == 0) {
    return(NULL)
  }
  output <- output[nzchar(output)]
  if (length(output) == 0) {
    return(NULL)
  }
  text <- paste(output, collapse = "\n")
  json_start <- regexpr("[\\[{]", text, perl = TRUE)[1]
  if (is.na(json_start) || json_start < 1) {
    return(NULL)
  }
  text <- substring(text, json_start)

  tryCatch(
    get_namespace_fun("jsonlite", "fromJSON")(text, simplifyVector = TRUE),
    error = function(...) NULL
  )
}

run_conda_json <- function(conda, args) {
  output <- tryCatch(
    suppressWarnings(system2(conda, args, stdout = TRUE, stderr = FALSE)),
    error = function(...) NULL
  )
  status <- attr(output, "status") %||% 0L
  if (!identical(status, 0L)) {
    return(NULL)
  }
  parse_conda_json_output(output)
}

conda_info_json <- function(conda = "auto") {
  conda <- resolve_conda(conda)
  if (is.null(conda)) {
    return(NULL)
  }

  info <- run_conda_json(conda, c("info", "--json"))
  if (!is.null(info)) {
    return(info)
  }

  info <- tryCatch(
    get_namespace_fun("reticulate", "conda_info")(conda = conda),
    error = function(...) NULL
  )
  if (!is.null(info)) {
    return(info)
  }

  NULL
}

conda_manager_type <- function(conda = "auto") {
  if (identical(conda, "auto")) {
    conda <- resolve_conda(conda)
  }
  if (is.null(conda)) {
    return("conda")
  }
  exe <- tolower(basename(as.character(conda[[1]])))
  if (startsWith(exe, "micromamba")) {
    return("micromamba")
  }
  if (startsWith(exe, "mamba")) {
    return("mamba")
  }
  "conda"
}

conda_root_prefix <- function(conda = "auto", info = NULL) {
  conda <- resolve_conda(conda)
  if (is.null(conda)) {
    return(NULL)
  }

  info <- info %||% conda_info_json(conda = conda)
  root <- NULL
  if (!is.null(info)) {
    root <- info[["root_prefix"]] %||%
      info[["root prefix"]] %||%
      info[["base environment"]] %||%
      info[["base_prefix"]]
  }

  if (is.null(root) && identical(conda_manager_type(conda), "micromamba")) {
    root_env <- Sys.getenv("MAMBA_ROOT_PREFIX", unset = "")
    if (nzchar(root_env)) {
      root <- root_env
    }
  }

  if (is.null(root) && file.exists(conda)) {
    root <- dirname(dirname(conda))
  }

  root <- normalize_conda_paths(root)
  if (length(root) == 0) {
    return(NULL)
  }
  root[[1]]
}

get_conda_envs_dirs <- function(conda = "auto") {
  conda <- resolve_conda(conda)
  if (is.null(conda)) {
    return(NULL)
  }

  info <- conda_info_json(conda = conda)
  dirs <- character()
  if (!is.null(info)) {
    dirs <- c(
      dirs,
      info[["envs directories"]],
      info[["envs_dirs"]]
    )
  }

  root <- conda_root_prefix(conda = conda, info = info)
  if (!is.null(root)) {
    dirs <- c(dirs, file.path(root, "envs"))
  }

  dirs <- normalize_conda_paths(dirs)
  if (length(dirs) == 0) {
    return(NULL)
  }

  existing_dirs <- dirs[dir.exists(dirs)]
  if (length(existing_dirs) > 0) {
    return(existing_dirs)
  }
  dirs
}

get_conda_envs_dir <- function(conda = "auto") {
  envs_dirs <- get_conda_envs_dirs(conda = conda)
  envs_dirs[[1]] %||% NULL
}

conda_env_paths <- function(
  envname = NULL,
  conda = "auto",
  envs_dir = NULL
) {
  envname <- get_envname(envname)
  if (grepl("[/\\\\]", envname)) {
    return(normalize_conda_paths(envname))
  }

  envs_dirs <- envs_dir %||% get_conda_envs_dirs(conda = conda)
  if (is.null(envs_dirs) || length(envs_dirs) == 0) {
    return(character())
  }

  normalize_conda_paths(file.path(envs_dirs, envname))
}

conda_env_path <- function(
  envname = NULL,
  conda = "auto",
  envs_dir = NULL
) {
  paths <- conda_env_paths(
    envname = envname,
    conda = conda,
    envs_dir = envs_dir
  )
  if (length(paths) == 0) {
    return(NULL)
  }
  existing <- paths[file.exists(paths)]
  if (length(existing) > 0) {
    return(existing[[1]])
  }
  paths[[1]]
}

find_conda <- function() {
  for (candidate in c(
    getOption("scop_conda", default = NULL),
    getOption("reticulate.conda_binary", default = NULL),
    Sys.getenv("RETICULATE_CONDA", unset = NA)
  )) {
    resolved <- resolve_conda_executable(
      candidate,
      error_if_missing = FALSE
    )
    if (!is.null(resolved)) {
      return(resolved)
    }
  }

  conda <- tryCatch(
    reticulate::conda_binary(conda = "auto"),
    error = identity
  )
  conda_exist <- !inherits(conda, "error")
  if (isTRUE(conda_exist)) {
    return(normalizePath(conda, winslash = "/", mustWork = FALSE))
  }

  if (isFALSE(conda_exist)) {
    if (!is.na(Sys.getenv("USER", unset = NA))) {
      miniconda_path <- gsub(
        pattern = "\\$USER",
        replacement = Sys.getenv("USER"),
        reticulate::miniconda_path()
      )
    } else {
      miniconda_path <- reticulate::miniconda_path()
    }
    conda_exist <- get_namespace_fun(
      "reticulate",
      "miniconda_exists"
    )(
      miniconda_path
    ) &&
      get_namespace_fun(
        "reticulate",
        "miniconda_test"
      )(miniconda_path)
    if (isTRUE(conda_exist)) {
      conda <- get_namespace_fun(
        "reticulate",
        "miniconda_conda"
      )(miniconda_path)
    } else {
      conda <- NULL
    }
  }

  if (!is.null(conda)) {
    return(normalizePath(conda, winslash = "/", mustWork = FALSE))
  }

  for (candidate in c("micromamba", "mamba", "conda")) {
    resolved <- resolve_conda_executable(
      candidate,
      error_if_missing = FALSE
    )
    if (!is.null(resolved)) {
      return(resolved)
    }
  }

  return(conda)
}

resolve_conda_executable <- function(
  conda,
  error_if_missing = TRUE,
  install_if_missing = FALSE
) {
  if (is.null(conda) || length(conda) == 0 || is.na(conda[[1]])) {
    return(NULL)
  }

  input <- path.expand(as.character(conda[[1]]))
  if (!nzchar(input)) {
    return(NULL)
  }

  candidate <- input
  if (!grepl("[/\\\\]", candidate)) {
    found <- Sys.which(candidate)
    if (nzchar(found)) {
      candidate <- found
    } else if (
      identical(candidate, "micromamba") &&
        isTRUE(install_if_missing)
    ) {
      candidate <- install_micromamba()
    } else if (identical(candidate, "micromamba")) {
      managed <- find_managed_micromamba()
      if (!is.null(managed)) {
        candidate <- managed
        configure_managed_micromamba_root()
      }
    }
  }

  resolved <- tryCatch(
    reticulate::conda_binary(candidate),
    error = identity
  )
  if (inherits(resolved, "error")) {
    if (isTRUE(error_if_missing)) {
      log_message(
        "Unable to find conda-compatible executable {.val {input}}: {.val {resolved$message}}",
        message_type = "error"
      )
    }
    return(NULL)
  }

  resolved <- normalizePath(resolved, winslash = "/", mustWork = FALSE)
  if (identical(conda_manager_type(resolved), "micromamba")) {
    managed <- find_managed_micromamba()
    if (!is.null(managed) && identical(resolved, managed)) {
      configure_managed_micromamba_root()
    }
  }

  resolved
}

resolve_conda <- function(conda = "auto") {
  if (identical(conda, "auto")) {
    conda <- find_conda()
  } else {
    conda_name <- as.character(conda[[1]])
    conda <- resolve_conda_executable(
      conda,
      error_if_missing = TRUE,
      install_if_missing = !isTRUE(getOption("scop.benchmark")) &&
        identical(conda_name, "micromamba")
    )
  }
  return(conda)
}

ensure_conda <- function(conda, error_if_missing = TRUE) {
  if (is.null(conda)) {
    if (error_if_missing) {
      log_message(
        "Conda-compatible environment manager not found",
        message_type = "error"
      )
    }
    return(FALSE)
  }
  return(TRUE)
}

get_conda_version <- function(conda) {
  conda <- resolve_conda(conda)
  if (!ensure_conda(conda, error_if_missing = FALSE)) {
    return(NULL)
  }

  system2t <- get_namespace_fun("reticulate", "system2t")
  version_output <- tryCatch(
    {
      system2t(conda, "--version", stdout = TRUE, stderr = TRUE)
    },
    error = function(e) NULL
  )

  if (is.null(version_output) || length(version_output) == 0) {
    return(NULL)
  }

  version_line <- paste(version_output, collapse = " ")
  version_match <- regexec(
    "\\b(?:conda|mamba|micromamba)\\s+([0-9]+(?:\\.[0-9]+){1,})\\b",
    version_line,
    perl = TRUE
  )
  match_parts <- regmatches(version_line, version_match)[[1]]
  if (length(match_parts) < 2) {
    return(NULL)
  }

  tryCatch(
    {
      utils::packageVersion(match_parts[2])
    },
    error = function(e) NULL
  )
}

conda_supports_tos <- function(conda) {
  conda <- resolve_conda(conda)
  if (!ensure_conda(conda, error_if_missing = FALSE)) {
    return(FALSE)
  }
  if (!identical(conda_manager_type(conda), "conda")) {
    return(FALSE)
  }

  system2t <- get_namespace_fun("reticulate", "system2t")
  status <- tryCatch(
    {
      system2t(
        conda,
        c("tos", "--help"),
        stdout = FALSE,
        stderr = FALSE
      )
    },
    error = function(e) NULL
  )

  identical(status, 0L)
}

install_uv <- function(
  python = NULL,
  envname = NULL,
  conda = "auto",
  pip_options = character()
) {
  log_message("Attempting to install uv...")
  pip_options <- normalize_cli_args(pip_options)

  python <- resolve_python_executable(
    python = python,
    envname = envname,
    conda = conda,
    error_message = "Python not found, cannot install uv"
  )
  if (is.null(python)) {
    return(NULL)
  }

  system2t <- get_namespace_fun("reticulate", "system2t")

  log_message("Installing {.pkg uv} using {.pkg pip}...")

  install_cmd <- c("-m", "pip", "install", "--upgrade")
  if (is.null(envname) && !is.null(python)) {
    if (!grepl("conda|envs", python)) {
      install_cmd <- c(install_cmd, "--user")
    }
  }
  if (length(pip_options) > 0) {
    install_cmd <- c(install_cmd, pip_options)
  }
  install_cmd <- c(install_cmd, "uv")
  install_status <- system2t(python, shQuote(install_cmd))

  if (install_status == 0L) {
    log_message(
      "{.pkg uv} installed successfully via {.pkg pip}",
      message_type = "success"
    )

    python_dir <- dirname(python)
    uv_path <- file.path(python_dir, "uv")
    if (is_windows()) {
      uv_path <- paste0(uv_path, ".exe")
    }

    if (file.exists(uv_path)) {
      return(uv_path)
    }

    uv_system <- Sys.which("uv")
    if (uv_system != "" && file.exists(uv_system)) {
      return(uv_system)
    }

    test_cmd <- c("-m", "uv", "--version")
    test_status <- system2t(python, shQuote(test_cmd))
    if (test_status == 0L) {
      return("python -m uv")
    }

    log_message(
      "{.pkg uv} installed but not found in expected locations",
      message_type = "warning"
    )
    return(NULL)
  } else {
    log_message(
      "Failed to install {.pkg uv} [error code {.val {install_status}}]",
      message_type = "warning"
    )
    return(NULL)
  }
}

find_uv <- function(
  python = NULL,
  envname = NULL,
  conda = "auto",
  auto_install = TRUE,
  pip_options = character()
) {
  pip_options <- normalize_cli_args(pip_options)
  uv <- Sys.which("uv")
  if (uv != "" && file.exists(uv)) {
    return(uv)
  }

  if (is.null(python)) {
    python <- resolve_python_executable(
      envname = envname,
      conda = conda,
      error_if_missing = FALSE
    )
  }

  if (!is.null(python) && file.exists(python)) {
    python_dir <- dirname(python)
    uv_path <- file.path(python_dir, "uv")
    if (is_windows()) {
      uv_path <- paste0(uv_path, ".exe")
    }
    if (file.exists(uv_path)) {
      return(uv_path)
    }

    system2t <- get_namespace_fun("reticulate", "system2t")
    test_cmd <- c("-m", "uv", "--version")
    test_status <- system2t(python, shQuote(test_cmd))
    if (test_status == 0L) {
      return("python -m uv")
    }
  }

  if (isTRUE(auto_install)) {
    uv <- install_uv(
      python = python,
      envname = envname,
      conda = conda,
      pip_options = pip_options
    )
    if (!is.null(uv)) {
      return(uv)
    }
  }

  return(NULL)
}

conda_change_prefix <- function(envname, conda, create = FALSE) {
  if (
    !is.character(envname) ||
      length(envname) != 1L ||
      is.na(envname) ||
      !nzchar(trimws(envname)) ||
      basename(envname) %in% c("", ".", "..", "~")
  ) {
    stop("Supply one valid Conda environment name or prefix.", call. = FALSE)
  }
  if (grepl("[/\\\\]", envname)) {
    prefix <- path.expand(envname)
    if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", prefix)) {
      prefix <- file.path(getwd(), prefix)
    }
    paths <- file.path(dirname(prefix), basename(prefix))
  } else {
    dirs <- get_conda_envs_dirs(conda = conda)
    if (!length(dirs)) {
      stop(
        "Cannot locate the Conda environment directory. Supply a full prefix.",
        call. = FALSE
      )
    }
    paths <- file.path(dirs, envname)
  }
  linked <- Sys.readlink(paths)
  linked <- !is.na(linked) & nzchar(linked)
  present <- file.exists(paths) | linked
  if (isTRUE(create)) {
    if (any(present)) {
      stop(
        "Refusing to overwrite an existing Conda prefix: ",
        paths[which(present)[1L]],
        call. = FALSE
      )
    }
    return(paths[[1L]])
  }
  if (sum(present) != 1L || any(linked)) {
    stop(
      "Supply a unique, non-symlink Conda environment prefix.",
      call. = FALSE
    )
  }
  path <- normalizePath(paths[present], winslash = "/", mustWork = TRUE)
  protected <- normalize_conda_paths(c(
    conda_root_prefix(conda),
    "~",
    getwd(),
    Sys.getenv("CONDA_PREFIX"),
    active_python_runtime()
  ))
  if (
    path %in%
      protected ||
      any(startsWith(protected, paste0(path, "/"))) ||
      !file.exists(file.path(path, "conda-meta", "history")) ||
      !isTRUE(valid_conda_env_paths(path))
  ) {
    stop(
      "Refusing to change a protected or invalid Conda prefix: ",
      path,
      call. = FALSE
    )
  }
  path
}

restore_conda_prefix <- function(path, backup) {
  link <- Sys.readlink(path)
  failed <- NULL
  if (file.exists(path) || (!is.na(link) && nzchar(link))) {
    failed <- tempfile(".scop-failed-", tmpdir = dirname(path))
    if (!suppressWarnings(file.rename(path, failed))) {
      log_message(
        "Cannot move the incomplete environment at {.file {path}}. The previous environment is at {.file {backup}}.",
        message_type = "warning"
      )
      return(invisible(FALSE))
    }
  }
  restored <- !file.exists(path) && suppressWarnings(file.rename(backup, path))
  if (!restored) {
    log_message(
      "Could not restore {.file {path}}. The previous environment is at {.file {backup}}.",
      message_type = "warning"
    )
  }
  if (!is.null(failed)) {
    log_message("Incomplete Python environment retained at {.file {failed}}.")
  }
  invisible(restored)
}

create_conda_env <- function(
  conda,
  envname,
  python_version = NULL,
  packages = character(),
  forge = TRUE,
  channel = character()
) {
  envname <- conda_change_prefix(envname, conda, create = TRUE)
  if (!dir.create(envname, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot reserve a new Conda prefix: ", envname, call. = FALSE)
  }
  on.exit(
    {
      if (
        dir.exists(envname) &&
          !length(list.files(envname, all.files = TRUE, no.. = TRUE))
      ) {
        unlink(envname, recursive = TRUE, expand = FALSE)
      }
    },
    add = TRUE
  )
  manager <- conda_manager_type(conda)
  if (identical(manager, "conda")) {
    return(reticulate::conda_create(
      conda = conda,
      envname = envname,
      python_version = python_version,
      packages = packages,
      forge = forge,
      channel = channel
    ))
  }

  envname <- get_namespace_fun(
    "reticulate",
    "condaenv_resolve"
  )(envname)
  conda_args <- get_namespace_fun(
    "reticulate",
    "conda_args"
  )
  system2t <- get_namespace_fun(
    "reticulate",
    "system2t"
  )

  python_package <- if (is.null(python_version)) {
    "python"
  } else {
    sprintf("python=%s", python_version)
  }

  args <- conda_args("create", envname, c(python_package, packages))
  args <- c(args, "--quiet")

  channels <- if (length(channel)) {
    channel
  } else if (forge) {
    "conda-forge"
  } else {
    character()
  }
  for (ch in channels) {
    args <- c(args, "-c", ch)
  }

  result <- system2t(conda, shQuote(args))
  if (result != 0L) {
    log_message(
      "Error creating Python environment {.file {envname}} with {.pkg {manager}} [exit code {.val {result}}]",
      message_type = "error"
    )
  }

  conda_python(envname = envname, conda = conda)
}

conda_install <- function(
  envname = NULL,
  packages,
  forge = TRUE,
  channel = character(),
  pip = FALSE,
  pip_options = character(),
  pip_ignore_installed = FALSE,
  conda = "auto",
  python_version = NULL,
  ...
) {
  envname <- get_envname(envname)
  get_namespace_fun(
    "reticulate",
    "check_forbidden_install"
  )("Python packages")
  conda_args <- get_namespace_fun(
    "reticulate",
    "conda_args"
  )
  system2t <- get_namespace_fun(
    "reticulate",
    "system2t"
  )

  if (missing(packages)) {
    if (!is.null(envname)) {
      fmt <- paste(
        "argument \"packages\" is missing, with no default",
        "- did you mean 'conda_install(<envname>, %1$s)'?",
        "- use 'py_install(%1$s)' to install into the active Python environment",
        sep = "\n"
      )
      log_message(
        sprintf(fmt, deparse1(substitute(envname))),
        message_type = "error"
      )
    } else {
      log_message(
        "{.arg packages} argument is required",
        message_type = "error"
      )
    }
  }

  conda <- resolve_conda(conda)
  if (!ensure_conda(conda)) {
    return(invisible(packages))
  }
  manager <- conda_manager_type(conda)
  envname <- conda_env_path(envname, conda) %||%
    conda_change_prefix(envname, conda, create = TRUE)

  log_message(
    "Installing {.val {length(packages)}} packages into environment: {.file {envname}} using {.pkg {manager}}"
  )

  python_package <- if (is.null(python_version)) {
    NULL
  } else if (grepl("[><=]", python_version)) {
    paste0("python", python_version)
  } else {
    sprintf("python=%s", python_version)
  }

  python <- tryCatch(
    conda_python(envname = envname, conda = conda),
    error = identity
  )

  if (inherits(python, "error") || !file.exists(python)) {
    log_message(
      "Python environment does not exist, creating: {.file {envname}}"
    )
    accept_conda_tos(conda = conda)
    create_conda_env(
      conda = conda,
      envname = envname,
      python_version = python_version,
      packages = character(),
      forge = forge,
      channel = channel
    )
    python <- conda_python(envname = envname, conda = conda)
    log_message(
      "Environment created with python: {.pkg {python}}"
    )
  }

  if (!is.null(python_version)) {
    log_message(
      "Updating python version to: {.pkg {python_version}}"
    )
    args <- conda_args("install", envname, python_package)
    status <- system2t(conda, shQuote(args))
    if (status != 0L) {
      fmt <- "installation of '%s' into environment '%s' failed [error code %i]"
      msg <- sprintf(fmt, python_package, envname, status)
      log_message(msg, message_type = "error")
    } else {
      log_message(
        "Python version updated successfully",
        message_type = "success"
      )
    }
  }

  if (pip) {
    install_python_packages(
      packages = packages,
      python = python,
      envname = envname,
      conda = conda,
      pip_options = pip_options,
      pip_ignore_installed = pip_ignore_installed
    )

    return(invisible(packages))
  }

  log_message("Installing packages via {.pkg {manager}}...")
  args <- conda_args("install", envname)

  channels <- if (length(channel)) {
    channel
  } else if (forge) {
    "conda-forge"
  }

  for (ch in channels) {
    args <- c(args, "-c", ch)
    log_message("Using channel: {.val {ch}}")
  }

  conda_packages <- if (is.character(packages)) {
    gsub("==", "=", packages, fixed = TRUE)
  } else {
    packages
  }

  args <- c(args, python_package, conda_packages)

  log_message("Installing {.val {length(packages)}} packages...")

  result <- system2t(conda, shQuote(args))

  if (result != 0L) {
    log_message(
      "{.pkg {manager}} installation failed with error code: {.val {result}}",
      message_type = "warning"
    )
  } else {
    log_message(
      "{.pkg {manager}} installation completed successfully",
      message_type = "success"
    )
  }

  invisible(packages)
}

resolve_python_executable <- function(
  python = NULL,
  envname = NULL,
  conda = "auto",
  error_if_missing = TRUE,
  error_message = NULL
) {
  if (is.null(python) && !is.null(envname)) {
    python <- tryCatch(
      conda_python(envname = envname, conda = conda),
      error = function(e) {
        if (error_if_missing) {
          stop(
            "Failed to get Python path for environment ",
            envname,
            ": ",
            conditionMessage(e),
            call. = FALSE
          )
        }
        NULL
      }
    )
  } else if (is.null(python)) {
    candidates <- Sys.which(c("python3", "python"))
    python <- unname(candidates[nzchar(candidates)])
  }
  python <- as.character(python)
  valid <- !is.na(python) &
    nzchar(python) &
    file.exists(python) &
    !dir.exists(python) &
    !grepl("[/\\\\]WindowsApps[/\\\\]", python, ignore.case = TRUE)
  if (any(valid)) {
    return(normalizePath(python[valid][[1L]], mustWork = TRUE))
  }
  if (error_if_missing) {
    target <- if (!is.null(envname)) paste(" for environment", envname) else ""
    log_message(
      error_message %||% paste0("Python executable not found", target),
      message_type = "error"
    )
  }
  NULL
}

run_uv_command <- function(uv, python, args) {
  system2t <- get_namespace_fun("reticulate", "system2t")

  if (uv == "python -m uv") {
    return(system2t(python, shQuote(c("-m", "uv", args))))
  }

  system2t(uv, shQuote(args))
}


ensure_scipy_runtime <- function(python, pip_options = character()) {
  if (!is_osx()) {
    return(invisible(NULL))
  }
  workdir <- tempfile("scipy_runtime_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  run <- function(args) {
    output <- file.path(workdir, "output.log")
    status <- runner_system2(
      command = python,
      args = shQuote(args),
      env = c(
        PYTHONNOUSERSITE = "1",
        PYTHONPATH = "",
        KMP_DUPLICATE_LIB_OK = "FALSE"
      ),
      stdout = output,
      stderr = output
    )
    list(
      status = status,
      output = paste(readLines(output, warn = FALSE), collapse = "\n")
    )
  }
  probe <- c(
    "-I",
    "-c",
    "import platform, scipy; print(platform.machine(), scipy.__version__, flush=True); import scipy.sparse.linalg"
  )
  result <- run(probe)
  if (result$status == 0L) {
    return(invisible(NULL))
  }
  affected <- grepl("arm64 1.15.3", result$output, fixed = TRUE) &&
    grepl("__thread_bss", result$output, fixed = TRUE) &&
    grepl("zero-fill section type", result$output, fixed = TRUE)
  if (!affected) {
    stop("SciPy runtime import failed:\n", result$output, call. = FALSE)
  }
  log_message(
    "Replacing the incompatible macOS SciPy wheel with its macOS 12 build."
  )
  options <- normalize_cli_args(pip_options)
  source_options <- c(
    "-i",
    "--index-url",
    "--extra-index-url",
    "-f",
    "--find-links",
    "--trusted-host",
    "--cert",
    "--client-cert",
    "--proxy",
    "--timeout",
    "--retries",
    "--cache-dir"
  )
  keep <- sub("=.*$", "", options) %in%
    c(source_options, "--no-index", "--no-cache-dir") |
    seq_along(options) %in% (which(options %in% source_options) + 1L) |
    grepl("^-[if].+", options)
  result <- run(c(
    "-I",
    "-m",
    "pip",
    "download",
    "--no-deps",
    "--only-binary=:all:",
    "--platform",
    "macosx_12_0_arm64",
    "--dest",
    workdir,
    options[keep],
    "scipy==1.15.3"
  ))
  if (result$status != 0L) {
    stop("SciPy wheel download failed:\n", result$output, call. = FALSE)
  }
  wheel <- list.files(
    workdir,
    pattern = "^scipy-1[.]15[.]3-.*-macosx_12_0_arm64[.]whl$",
    full.names = TRUE
  )
  if (length(wheel) != 1L) {
    stop("Compatible SciPy wheel was not downloaded.", call. = FALSE)
  }
  result <- run(c(
    "-I",
    "-m",
    "pip",
    "install",
    "--no-deps",
    "--force-reinstall",
    wheel
  ))
  if (result$status != 0L) {
    stop("SciPy wheel installation failed:\n", result$output, call. = FALSE)
  }
  result <- run(probe)
  if (result$status != 0L) {
    stop(
      "SciPy runtime import failed after wheel replacement:\n",
      result$output,
      call. = FALSE
    )
  }
  invisible(NULL)
}

install_python_packages <- function(
  packages,
  python,
  envname,
  conda,
  pip_options = character(),
  pip_ignore_installed = FALSE
) {
  pip_options <- normalize_cli_args(pip_options)
  scenicplus <- any(grepl(
    "^scenicplus([ @=<>]|$)",
    packages,
    ignore.case = TRUE
  ))
  if (scenicplus) {
    constraints <- tempfile("scenicplus-build-", fileext = ".txt")
    overrides <- tempfile("scenicplus-git-", fileext = ".txt")
    on.exit(unlink(c(constraints, overrides)), add = TRUE)
    writeLines(
      c(
        "setuptools<81",
        "Cython==0.29.37",
        "numpy==1.26.4",
        "rapidfuzz==3.9.7"
      ),
      constraints
    )
    writeLines(packages[grepl(" @ git\\+", packages)], overrides)
    prefix <- dirname(dirname(python))
    prepend <- function(path, variable) {
      paste(
        Filter(nzchar, c(path, Sys.getenv(variable))),
        collapse = .Platform$path.sep
      )
    }
    build_env <- c(
      UV_BUILD_CONSTRAINT = constraints,
      PIP_BUILD_CONSTRAINT = constraints,
      PIP_CONSTRAINT = constraints,
      UV_CACHE_DIR = Sys.getenv(
        "UV_CACHE_DIR",
        unset = file.path(prefix, ".scop-uv-cache")
      ),
      UV_HTTP_TIMEOUT = Sys.getenv("UV_HTTP_TIMEOUT", unset = "300"),
      UV_CONCURRENT_DOWNLOADS = Sys.getenv(
        "UV_CONCURRENT_DOWNLOADS",
        unset = "4"
      ),
      CPATH = prepend(file.path(prefix, "include"), "CPATH"),
      LIBRARY_PATH = prepend(file.path(prefix, "lib"), "LIBRARY_PATH"),
      PKG_CONFIG_PATH = prepend(
        file.path(prefix, "lib", "pkgconfig"),
        "PKG_CONFIG_PATH"
      ),
      CFLAGS = paste(
        Sys.getenv("CFLAGS"),
        "-Wno-error=incompatible-pointer-types"
      )
    )
    for (compiler in c("CC", "CXX")) {
      candidates <- Sys.glob(file.path(
        prefix,
        "bin",
        if (compiler == "CC") {
          c("*-conda-*-cc", "*-apple-*-clang")
        } else {
          c("*-conda-*-c++", "*-apple-*-clang++")
        }
      ))
      if (!nzchar(Sys.getenv(compiler)) && length(candidates)) {
        build_env[[compiler]] <- candidates[[1L]]
      }
    }
    withr::local_envvar(build_env)
  }
  run <- function(command, args) {
    if (scenicplus) {
      system2t <- get_namespace_fun("reticulate", "system2t")
      system2t(
        conda,
        shQuote(c(
          "run",
          if (conda_manager_type(conda) == "conda") "--no-capture-output",
          "--prefix",
          dirname(dirname(python)),
          command,
          args
        ))
      )
    } else if (identical(command, uv)) {
      run_uv_command(uv, python, args)
    }
  }
  uv <- find_uv(
    python = python,
    envname = envname,
    conda = conda,
    auto_install = TRUE,
    pip_options = pip_options
  )
  if (scenicplus && is.null(uv)) {
    stop(
      "Preparing pinned SCENIC+ dependencies requires uv. Install uv and retry PrepareEnv().",
      call. = FALSE
    )
  }
  if (scenicplus) {
    pip_options <- c(pip_options, "--overrides", overrides)
  }

  if (!is.null(uv)) {
    log_message("Installing packages via {.pkg uv}...")

    args <- c("pip", "install")
    if (uv != "python -m uv") {
      args <- c(args, "--python", python)
    }
    if (length(pip_options) > 0) {
      args <- c(args, pip_options)
    }
    if (pip_ignore_installed) {
      args <- c(args, "--reinstall")
    }
    args <- c(args, packages)

    status <- if (scenicplus && identical(uv, "python -m uv")) {
      run(python, c("-m", "uv", args))
    } else {
      run(uv, args)
    }
    if (status == 0L) {
      log_message(
        "{.pkg uv} installation completed",
        message_type = "success"
      )
      return(invisible(TRUE))
    }
    if (scenicplus) {
      stop(
        "Pinned SCENIC+ installation via uv failed [exit code ",
        status,
        "].",
        call. = FALSE
      )
    }

    log_message(
      "{.pkg uv} installation failed [error code {.val {status}}], using {.pkg pip}",
      message_type = "warning"
    )
  } else {
    log_message(
      "{.pkg uv} not available, using {.pkg pip}...",
      message_type = "warning"
    )
  }

  get_namespace_fun("reticulate", "pip_install")(
    python = python,
    packages = packages,
    pip_options = pip_options,
    ignore_installed = pip_ignore_installed,
    conda = conda,
    envname = envname
  )

  invisible(TRUE)
}

ensure_windows_scvi_support <- function(
  envname,
  conda,
  force = FALSE,
  pip_options = character()
) {
  if (!is_windows()) {
    return(invisible(FALSE))
  }

  jax_requirement <- scvi_jax_requirements()

  if (
    all(exist_python_pkgs(
      jax_requirement,
      envname = envname,
      conda = conda
    ))
  ) {
    return(invisible(TRUE))
  }
  pip_options <- normalize_cli_args(pip_options)
  status <- isTRUE(check_python(
    packages = jax_requirement,
    envname = envname,
    conda = conda,
    force = FALSE,
    pip = TRUE,
    pip_options = pip_options,
    verbose = FALSE
  ))

  if (isTRUE(status)) {
    log_message(
      "{.pkg jax[cpu]} verified for Windows {.pkg scvi-tools} support",
      message_type = "success"
    )
  } else {
    log_message(
      "Failed to verify {.pkg jax[cpu]} for Windows {.pkg scvi-tools} support",
      message_type = "warning"
    )
  }

  invisible(status)
}

conda_python <- function(
  envname = NULL,
  conda = "auto",
  all = FALSE
) {
  envname <- get_envname(envname)
  conda <- resolve_conda(conda)
  if (!ensure_conda(conda)) {
    return(NULL)
  }
  envname <- get_namespace_fun(
    "reticulate",
    "python_environment_resolve"
  )(envname)
  if (grepl("[/\\\\]", envname)) {
    path <- conda_env_python_path(envname)
    if (file.exists(path)) {
      return(path)
    }
    log_message(
      "No conda-compatible Python environment exists at path {.file {envname}}",
      message_type = "error"
    )
  }
  envs_dirs <- get_conda_envs_dirs(conda = conda)
  for (env_path in conda_env_paths(
    envname = envname,
    conda = conda,
    envs_dir = envs_dirs
  )) {
    python_path <- conda_env_python_path(env_path)

    if (file.exists(python_path) && valid_conda_env_paths(env_path)) {
      return(normalizePath(python_path, mustWork = FALSE))
    }
  }

  conda_envs <- tryCatch(
    reticulate::conda_list(conda = conda),
    error = function(...) data.frame(name = character(), python = character())
  )
  conda_envs <- filter_conda_env_table(
    conda_envs = conda_envs,
    envs_dirs = envs_dirs,
    root_prefix = conda_root_prefix(conda = conda)
  )
  env <- conda_envs[conda_envs$name == envname, , drop = FALSE]
  if (nrow(env) == 0) {
    for (env_path in conda_env_paths(
      envname = envname,
      conda = conda,
      envs_dir = envs_dirs
    )) {
      python_path <- conda_env_python_path(env_path)

      if (file.exists(python_path)) {
        return(normalizePath(python_path, mustWork = FALSE))
      }
    }

    log_message(
      "{.val {envname}} environment not found",
      message_type = "error"
    )
  }
  python <- if (all) env$python else env$python[[1L]]
  return(normalizePath(as.character(python), mustWork = FALSE))
}

#' @title Remove a conda-compatible Python environment
#'
#' @md
#' @inheritParams PrepareEnv
#' @param force Whether to force removal without confirmation.
#' Active environments and environments containing the working directory
#' or the Python interpreter loaded by R are protected even with `TRUE`.
#'
#' @return Invisibly returns `TRUE` if successful, `FALSE` otherwise.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Remove default environment
#' RemoveEnv()
#'
#' # Remove a specific environment
#' RemoveEnv("my_old_env")
#'
#' # Removal without confirmation
#' RemoveEnv("my_old_env", force = TRUE)
#' }
RemoveEnv <- function(
  envname = NULL,
  conda = "auto",
  force = FALSE,
  verbose = TRUE
) {
  envname <- get_envname(envname)

  conda <- resolve_conda(conda)
  if (!ensure_conda(conda)) {
    return(invisible(FALSE))
  }
  manager <- conda_manager_type(conda)

  log_message(
    "Removing environment: {.file {envname}} using {.pkg {manager}}",
    verbose = verbose
  )

  env_exists <- env_exist(envname = envname, conda = conda)
  if (isFALSE(env_exists)) {
    log_message(
      "{.file {envname}} environment does not exist",
      message_type = "warning",
      verbose = verbose
    )
    return(invisible(FALSE))
  }

  env_path <- conda_change_prefix(envname, conda)

  if (!force) {
    log_message(
      "Environment path: {.file {env_path}}",
      verbose = verbose
    )
    log_message(
      "This will permanently delete the environment and all its packages",
      verbose = verbose
    )

    if (interactive()) {
      response <- readline(
        paste0(
          "Are you sure you want to remove environment: ",
          envname,
          "? (y/N): "
        )
      )
      if (!tolower(response) %in% c("y", "yes")) {
        log_message(
          "Environment removal cancelled",
          message_type = "warning",
          verbose = verbose
        )
        return(invisible(FALSE))
      }
    } else {
      log_message(
        "Use {.arg force = TRUE} to remove environment in non-interactive mode",
        message_type = "warning",
        verbose = verbose
      )
      return(invisible(FALSE))
    }
  }

  log_message("Removing {.file {envname}} environment...", verbose = verbose)

  result <- tryCatch(
    {
      reticulate::conda_remove(
        envname = env_path,
        packages = NULL,
        conda = conda
      )
      log_message(
        "Environment removed successfully using {.fn reticulate::conda_remove}",
        message_type = "success",
        verbose = verbose
      )
      TRUE
    },
    error = function(e) {
      log_message(
        "{.fn reticulate::conda_remove} failed for {.pkg {manager}}: {.val {e$message}}",
        message_type = "warning",
        verbose = verbose
      )
      FALSE
    }
  )

  if (result && dir.exists(env_path)) {
    log_message(
      "Conda left files at {.file {env_path}}. Inspect the directory before removing them.",
      message_type = "warning",
      verbose = verbose
    )
    result <- FALSE
  }

  if (result) {
    options(scop_env_cache = NULL)
    Sys.unsetenv("RETICULATE_PYTHON")
    log_message(
      "{.file {envname}} environment removed successfully",
      message_type = "success",
      verbose = verbose
    )
  } else {
    log_message(
      "Failed to remove {.file {envname}} environment",
      message_type = "error"
    )
  }

  return(invisible(result))
}

#' @title List conda-compatible Python environments
#'
#' @md
#' @inheritParams PrepareEnv
#' @return A data frame of conda-compatible Python environments.
#' @export
ListEnv <- function(conda = "auto") {
  conda <- resolve_conda(conda)
  if (!ensure_conda(conda, error_if_missing = TRUE)) {
    return(invisible(NULL))
  }

  envs_dirs <- get_conda_envs_dirs(conda = conda)
  conda_envs <- tryCatch(
    reticulate::conda_list(conda = conda),
    error = function(...) data.frame(name = character(), python = character())
  )
  conda_envs <- filter_conda_env_table(
    conda_envs = conda_envs,
    envs_dirs = envs_dirs,
    root_prefix = conda_root_prefix(conda = conda)
  )
  extra_rows <- list()
  seen_names <- conda_envs$name
  for (envs_dir in envs_dirs) {
    if (is.null(envs_dir) || !dir.exists(envs_dir)) {
      next
    }

    env_dirs <- list.dirs(envs_dir, full.names = FALSE, recursive = FALSE)

    for (env_dir in env_dirs) {
      if (!env_dir %in% seen_names) {
        env_path <- file.path(envs_dir, env_dir)
        python_path <- file.path(
          env_path,
          conda_env_python_suffix()
        )

        if (
          valid_conda_env_paths(env_path) &&
            file.exists(python_path)
        ) {
          seen_names <- c(seen_names, env_dir)
          extra_rows[[length(extra_rows) + 1L]] <- data.frame(
            name = env_dir,
            python = normalizePath(python_path, mustWork = FALSE),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  if (length(extra_rows) > 0L) {
    conda_envs <- rbind(conda_envs, do.call(rbind, extra_rows))
  }

  if (nrow(conda_envs) > 0) {
    conda_envs <- conda_envs[order(conda_envs$name), , drop = FALSE]
  }

  return(conda_envs)
}

accept_conda_tos <- function(conda = "auto") {
  conda <- resolve_conda(conda)
  if (!ensure_conda(conda, error_if_missing = FALSE)) {
    return(invisible(FALSE))
  }

  manager <- conda_manager_type(conda)
  if (!identical(manager, "conda")) {
    log_message(
      "Skipping conda Terms of Service acceptance for {.pkg {manager}}."
    )
    return(invisible(FALSE))
  }

  system2t <- get_namespace_fun("reticulate", "system2t")
  conda_version <- get_conda_version(conda)
  supports_tos <- conda_supports_tos(conda)

  if (!supports_tos) {
    version_text <- if (is.null(conda_version)) {
      "unknown"
    } else {
      as.character(conda_version)
    }
    log_message(
      "Skipping conda ToS acceptance because {.pkg conda} does not support the {.val tos} command (version: {.val {version_text}}).",
      message_type = "warning"
    )
    return(invisible(FALSE))
  }

  channels <- c(
    "https://repo.anaconda.com/pkgs/main",
    "https://repo.anaconda.com/pkgs/r",
    "https://repo.anaconda.com/pkgs/msys2"
  )

  log_message(
    "Accepting conda Terms of Service for required channels..."
  )

  for (channel in channels) {
    tryCatch(
      {
        args <- c("tos", "accept", "--override-channels", "--channel", channel)
        status <- system2t(conda, args, stdout = FALSE, stderr = FALSE)
        if (status == 0L) {
          log_message(
            "Accepted ToS for channel: {.val {channel}}",
            message_type = "success"
          )
        } else {
          log_message(
            "Failed to accept ToS for channel: {.val {channel}} [error code {.val {status}}]",
            message_type = "warning"
          )
        }
      },
      error = function(e) {
        log_message(
          "Failed to accept ToS for channel: {.val {channel}} ({.val {e$message}})",
          message_type = "warning"
        )
      }
    )
  }

  return(invisible(TRUE))
}
