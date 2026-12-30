from log_message import log_message


def CellTypistModels(
    action="list",
    on_the_fly=False,
    model=None,
    force_update=False,
    cell_type=None,
    top_n=10,
    only_positive=True,
    keep_cell_types=None,
    exclude_cell_types=None,
    output_model_path=None,
    map_file=None,
    sep=",",
    convert_from=None,
    convert_to=None,
    unique_only=True,
    collapse="average",
    random_state=0,
    verbose=True,
):
    """
    Unified CellTypist model management.
    """
    import os
    import platform

    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"
    os.environ["KMP_WARNINGS"] = "0"
    os.environ["KMP_DUPLICATE_LIB_OK"] = "TRUE"

    is_apple_silicon = platform.system() == "Darwin" and platform.machine() == "arm64"
    if is_apple_silicon:
        from . import configure_apple_silicon_env

        configure_apple_silicon_env(verbose=verbose)

    try:
        import pandas as pd
        from celltypist import models
    except ImportError as e:
        log_message(
            "{.pkg celltypist} import failed: {.val {e}}",
            message_type="error",
            verbose=verbose,
        )
        raise

    def list_local_models():
        model_dir = os.path.expanduser(
            os.path.join("~", ".celltypist", "data", "models")
        )
        if not os.path.isdir(model_dir):
            return pd.DataFrame(columns=["model", "description", "source", "path"])

        model_files = sorted(
            [
                file_name
                for file_name in os.listdir(model_dir)
                if file_name.endswith(".pkl")
            ]
        )
        if not model_files:
            return pd.DataFrame(columns=["model", "description", "source", "path"])

        return pd.DataFrame(
            {
                "model": model_files,
                "description": [None] * len(model_files),
                "source": ["local"] * len(model_files),
                "path": [os.path.join(model_dir, name) for name in model_files],
            }
        )

    def resolve_model_reference(model_ref):
        if model_ref is None:
            return None
        if os.path.isfile(os.path.expanduser(model_ref)):
            return os.path.expanduser(model_ref)
        return models.get_model_path(model_ref)

    if action == "list":
        try:
            return models.models_description(on_the_fly=on_the_fly)
        except Exception as e:
            if (not on_the_fly) and (
                "SSL module is not available" in str(e)
                or "Can't connect to HTTPS URL" in str(e)
            ):
                log_message(
                    "Unable to retrieve remote CellTypist model list because Python SSL support is unavailable. Falling back to downloaded models only.",
                    message_type="warning",
                    verbose=verbose,
                )
                return list_local_models()
            log_message(
                "{.pkg celltypist} failed to get model list: {.val {e}}",
                message_type="error",
                verbose=verbose,
            )
            raise

    if action == "download":
        models.download_models(force_update=force_update, model=model)
        if model is None:
            return models.models_description(on_the_fly=True)
        model_names = [model] if isinstance(model, str) else list(model)
        return pd.DataFrame(
            {
                "model": model_names,
                "path": [models.get_model_path(name) for name in model_names],
            }
        )

    if model is None:
        raise ValueError("`model` must be provided for this action")

    model_path = resolve_model_reference(model) if isinstance(model, str) else None
    loaded_model = models.Model.load(model if model_path is None else model_path)

    if action == "info":
        description = None
        try:
            description = loaded_model.description
        except Exception:
            pass
        return {
            "model": model,
            "path": model_path,
            "description": description,
            "cell_types": list(loaded_model.cell_types),
            "features": list(loaded_model.features),
            "n_cell_types": len(loaded_model.cell_types),
            "n_features": len(loaded_model.features),
        }

    if action == "markers":
        markers = loaded_model.extract_top_markers(
            cell_type=cell_type,
            top_n=top_n,
            only_positive=only_positive,
        )
        return markers

    if action == "subset":
        if keep_cell_types is None and exclude_cell_types is None:
            raise ValueError(
                "`keep_cell_types` or `exclude_cell_types` must be provided for subset"
            )

        if keep_cell_types is not None and exclude_cell_types is not None:
            raise ValueError(
                "Use only one of `keep_cell_types` or `exclude_cell_types`"
            )

        target_path = output_model_path or model_path or model
        loaded_model.subset(
            keep_cell_types=keep_cell_types,
            exclude_cell_types=exclude_cell_types,
        )
        loaded_model.write(target_path)
        return {
            "model": model,
            "path": os.path.expanduser(target_path),
            "cell_types": list(loaded_model.cell_types),
            "n_cell_types": len(loaded_model.cell_types),
        }

    if action == "convert":
        if map_file is None:
            raise ValueError("`map_file` must be provided for convert")
        target_path = output_model_path or model_path or model
        loaded_model.convert(
            map_file=map_file,
            sep=sep,
            convert_from=convert_from,
            convert_to=convert_to,
            unique_only=unique_only,
            collapse=collapse,
            random_state=random_state,
        )
        loaded_model.write(target_path)
        return {
            "model": model,
            "path": os.path.expanduser(target_path),
            "n_features": len(loaded_model.features),
        }

    if action == "delete":
        delete_models = [model] if isinstance(model, str) else list(model)
        removed = []
        missing = []
        for model_name in delete_models:
            model_file = resolve_model_reference(model_name)
            if model_file and os.path.exists(model_file):
                os.remove(model_file)
                removed.append(model_file)
            else:
                missing.append(model_name)
        return {
            "removed": removed,
            "missing": missing,
        }

    raise ValueError(f"Unsupported action: {action}")
