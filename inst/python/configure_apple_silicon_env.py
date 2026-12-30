import importlib
import os
from pathlib import Path

try:
    from log_message import log_message
except ModuleNotFoundError as e:
    raise ImportError(
        "Cannot import 'log_message' from the thisutils R package. "
        "Install thisutils (>= 0.4.8) and configure the Python "
        "environment with ConfigureEnv()."
    ) from e


def configure_apple_silicon_env(
    scanpy_settings=False,
    scanpy_verbosity=False,
    numba_threading=False,
    numba_disable_jit=False,
    configure_numba_runtime=False,
    numba_runtime_optional=False,
    verbose=True,
):
    log_message(
        "Apple silicon detected: Applying specific configurations",
        message_type="info",
        verbose=verbose,
    )
    os.environ["PYTHONHASHSEED"] = "0"
    os.environ["PYTHONUNBUFFERED"] = "1"
    os.environ["MPLBACKEND"] = "Agg"
    os.environ["DISPLAY"] = ""

    if scanpy_settings:
        os.environ["SCANPY_SETTINGS"] = "scanpy_settings"
    if scanpy_verbosity:
        os.environ["SCANPY_SETTINGS_VERBOSITY"] = "1"
    if numba_disable_jit:
        os.environ["NUMBA_DISABLE_JIT"] = "1"
    if numba_threading:
        os.environ["NUMBA_NUM_THREADS"] = "1"
        threading_layer = "tbb"
        if importlib.util.find_spec("tbb") is None:
            threading_layer = "workqueue"
        os.environ["NUMBA_THREADING_LAYER"] = threading_layer
        os.environ["NUMBA_DEFAULT_NUM_THREADS"] = "1"

    if configure_numba_runtime:
        try:
            import numba

            numba.config.DISABLE_JIT = True
            numba.set_num_threads(1)
            log_message(
                "{.pkg NUMBA} configured for Apple silicon",
                message_type="success",
                verbose=verbose,
            )
        except ImportError:
            if not numba_runtime_optional:
                raise

    try:
        import ctypes
        import sys

        prefixes = []
        conda_prefix = os.environ.get("CONDA_PREFIX")
        if conda_prefix:
            prefixes.append(conda_prefix)
        if sys.prefix:
            prefixes.append(sys.prefix)

        prefixes = list(dict.fromkeys(prefixes))
        lib_dirs = [str(Path(p) / "lib") for p in prefixes if p]

        existing_fallback = os.environ.get("DYLD_FALLBACK_LIBRARY_PATH", "")
        existing_library = os.environ.get("DYLD_LIBRARY_PATH", "")
        merged_fallback = ":".join(
            lib_dirs + ([existing_fallback] if existing_fallback else [])
        )
        merged_library = ":".join(
            lib_dirs + ([existing_library] if existing_library else [])
        )
        if merged_fallback:
            os.environ["DYLD_FALLBACK_LIBRARY_PATH"] = merged_fallback
        if merged_library:
            os.environ["DYLD_LIBRARY_PATH"] = merged_library

        loaded_omp = False
        for prefix in prefixes:
            lib_dir = Path(prefix) / "lib"
            for lib_name in ("libomp.dylib", "libiomp5.dylib"):
                lib_path = lib_dir / lib_name
                if lib_path.exists():
                    try:
                        ctypes.CDLL(str(lib_path), mode=ctypes.RTLD_GLOBAL)
                        log_message(
                            "Loaded OpenMP runtime from {.val {%s}}" % lib_path,
                            message_type="info",
                            verbose=verbose,
                        )
                        loaded_omp = True
                        break
                    except Exception:
                        pass
            if loaded_omp:
                break
    except Exception:
        pass
