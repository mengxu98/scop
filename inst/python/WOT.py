from log_message import log_message


def WOT(
    adata=None,
    h5ad=None,
    group_by=None,
    palette=None,
    time_field="Time",
    growth_iters=3,
    tmap_out="tmaps/tmap_out",
    time_from=None,
    time_to=None,
    get_coupling=False,
    recalculate=False,
    show_plot=True,
    dpi=300,
    save=False,
    dirpath="./",
    fileprefix="",
    verbose=True,
):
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

        configure_apple_silicon_env(
            scanpy_settings=True,
            configure_numba_runtime=True,
            verbose=verbose,
        )

    import matplotlib.pyplot as plt
    import scanpy as sc
    import pandas as pd
    import sys
    import importlib.abc

    class BlockTensorflowForWOT(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname == "tensorflow" or fullname.startswith("tensorflow."):
                raise ImportError("blocked tensorflow for WOT/POT import")
            return None

    tensorflow_blocker = BlockTensorflowForWOT()
    sys.meta_path.insert(0, tensorflow_blocker)
    try:
        import wot
    finally:
        if tensorflow_blocker in sys.meta_path:
            sys.meta_path.remove(tensorflow_blocker)

    import warnings

    warnings.simplefilter("ignore", category=UserWarning)
    warnings.simplefilter("ignore", category=FutureWarning)
    warnings.simplefilter("ignore", category=DeprecationWarning)

    import os

    prevdir = os.getcwd()
    expanded_path = os.path.expanduser(dirpath)
    os.makedirs(expanded_path, exist_ok=True)
    os.chdir(expanded_path)

    import platform

    if platform.system() == "Windows":
        import sys
        import re
        import multiprocessing

        if re.match(pattern=".*pythonw.exe$", string=sys.executable):
            pythonw = sys.executable
        else:
            pythonw = sys.executable.replace("python.exe", "pythonw.exe")
        sys.executable = pythonw
        sys._base_executable = pythonw
        multiprocessing.set_executable(pythonw)

    try:
        if adata is None and h5ad is None:
            log_message(
                "{.arg adata} or {.arg h5ad} must be provided", message_type="error"
            )
            exit()

        if adata is None:
            adata = sc.read(h5ad)

        if group_by is None:
            log_message("{.arg group_by} must be provided", message_type="error")
            exit()

        if time_field is None:
            log_message("{.arg time_field} must be provided", message_type="error")
            exit()

        adata.obs[group_by] = adata.obs[group_by].astype(dtype="category")
        time_labels = adata.obs[time_field].copy()
        if isinstance(time_labels.dtype, pd.CategoricalDtype):
            numeric_time = pd.to_numeric(time_labels.astype("object"), errors="coerce")
            if numeric_time[time_labels.notna()].notna().all():
                adata.obs["time_field"] = numeric_time
            else:
                adata.obs["time_field"] = time_labels.cat.codes
        elif not pd.api.types.is_numeric_dtype(time_labels):
            adata.obs["time_field"] = time_labels.astype(float)
        else:
            adata.obs["time_field"] = time_labels

        time_dict = dict(zip(time_labels, adata.obs["time_field"]))
        if time_from not in time_dict.keys():
            log_message("{.arg time_from} is incorrect", message_type="error")
            exit()

        ot_model = wot.ot.OTModel(
            adata, growth_iters=growth_iters, day_field="time_field"
        )

        tmap_model = None
        if recalculate is not True:
            try:
                tmap_model = wot.tmap.TransportMapModel.from_directory(tmap_out)
            except (FileNotFoundError, ValueError):
                pass
        if tmap_model is None:
            from . import _write_wot_maps

            _write_wot_maps(ot_model, tmap_out)
            tmap_model = wot.tmap.TransportMapModel.from_directory(tmap_out)

        import anndata
        if not hasattr(anndata, "read"):
            class H5ADMaps(dict):
                def get(self, key, default=None):
                    path = super().get(key, default)
                    if isinstance(path, str) and path.endswith(".h5ad"):
                        return anndata.read_h5ad(path)
                    return path

            tmap_model.tmaps = H5ADMaps(tmap_model.tmaps)

        expected_days = adata.obs["time_field"].dropna()
        cached_days = tmap_model.meta["day"]
        if (
            not cached_days.index.is_unique
            or len(cached_days) != len(expected_days)
            or not cached_days.reindex(expected_days.index).eq(expected_days).all()
        ):
            raise ValueError("Waddington-OT cache does not match the current cell times; use a new tmap_out prefix")

        cell_sets = {}
        for k, v in zip(adata.obs[group_by], adata.obs_names):
            if k not in cell_sets:
                cell_sets[k] = []
            cell_sets[k].append(v)

        from_populations = tmap_model.population_from_cell_sets(
            cell_sets, at_time=time_dict[time_from]
        )

        trajectory_ds = tmap_model.trajectories(from_populations)
        trajectory_df = pd.DataFrame(
            trajectory_ds.X,
            index=trajectory_ds.obs_names,
            columns=trajectory_ds.var_names,
        )
        adata.uns["trajectory_" + str(time_from)] = trajectory_df.reindex(
            adata.obs_names
        )

        fates_ds = tmap_model.fates(from_populations)
        fates_df = pd.DataFrame(
            fates_ds.X, index=fates_ds.obs_names, columns=fates_ds.var_names
        )
        existing_rows = fates_df.index.tolist()
        new_rows = list(set(adata.obs_names) - set(existing_rows))
        new_df = pd.DataFrame(0, index=new_rows, columns=fates_df.columns)
        fates_df = pd.concat([fates_df, new_df])
        adata.uns["fates_" + str(time_from)] = fates_df.reindex(adata.obs_names)

        if time_to is not None:
            if time_to not in time_dict.keys():
                log_message("{.arg time_to} is incorrect", message_type="error")
                exit()

            to_populations = tmap_model.population_from_cell_sets(
                cell_sets, at_time=time_dict[time_to]
            )
            transition_table = tmap_model.transition_table(
                from_populations, to_populations
            )
            transition_df = pd.DataFrame(
                transition_table.X,
                index=transition_table.obs_names,
                columns=transition_table.var_names,
            )
            adata.uns["transition_" + str(time_from) + "_to_" + str(time_to)] = (
                transition_df
            )
            if get_coupling is True:
                coupling = tmap_model.get_coupling(
                    time_dict[time_from], time_dict[time_to]
                )
                coupling_df = pd.DataFrame(
                    coupling.X, index=coupling.obs_names, columns=coupling.var_names
                )
                adata.uns["coupling_" + str(time_from) + "_to_" + str(time_to)] = (
                    coupling_df
                )

    finally:
        try:
            figures_dir = os.path.join(os.getcwd(), "figures")
            if os.path.exists(figures_dir) and os.path.isdir(figures_dir):
                if not os.listdir(figures_dir):
                    os.rmdir(figures_dir)
                    log_message(
                        "Removed empty figures directory: {.val {figures_dir}}",
                        message_type="info",
                        verbose=verbose,
                    )
        except Exception:
            pass

        os.chdir(prevdir)

    try:
        adata.__dict__["_raw"].__dict__["_var"] = (
            adata.__dict__["_raw"]
            .__dict__["_var"]
            .rename(columns={"_index": "features"})
        )
    except:
        pass

    return adata
