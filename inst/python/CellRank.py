from pathlib import Path
from log_message import log_message


def _cluster_states_with_fixed_seed(
    X,
    method="leiden",
    n_neighbors=20,
    resolution=0.1,
    n_clusters=None,
):
    import scanpy as sc
    from anndata import AnnData
    from sklearn.cluster import KMeans

    if method == "kmeans":
        if n_clusters is None:
            raise ValueError("Expected `n_clusters != None` when `method = 'kmeans'`.")
        return KMeans(n_clusters=n_clusters, random_state=0, n_init=10).fit(X).labels_
    if method == "leiden":
        adata_dummy = AnnData(X)
        sc.pp.neighbors(adata_dummy, use_rep="X", n_neighbors=n_neighbors, random_state=0)
        sc.tl.leiden(
            adata_dummy,
            flavor="igraph",
            n_iterations=2,
            directed=False,
            resolution=resolution,
            random_state=0,
        )
        return adata_dummy.obs["leiden"].cat.codes.values
    raise NotImplementedError(
        f"Invalid method `{method}`. Valid options are `kmeans` or `leiden`."
    )


def _has_scanpy_neighbors(adata):
    if "neighbors" not in adata.uns:
        return False
    neighbors = adata.uns["neighbors"]
    if not hasattr(neighbors, "get"):
        return False
    connectivities_key = neighbors.get(
        "connectivities_key", "connectivities"
    )
    distances_key = neighbors.get("distances_key", "distances")
    return (
        connectivities_key in adata.obsp
        and distances_key in adata.obsp
    )


def _scanpy_neighbors_connected(adata):
    if not _has_scanpy_neighbors(adata):
        return False
    from scipy.sparse.csgraph import connected_components

    neighbors = adata.uns["neighbors"]
    key = neighbors.get("connectivities_key", "connectivities")
    graph = adata.obsp[key]
    n_components, _ = connected_components(graph, directed=False)
    return int(n_components) == 1


def _write_cellrank_states(estimator, adata, verbose, attr_name, obs_key, empty_label):
    states = getattr(estimator, attr_name, None)
    if states is None:
        return
    try:
        import pandas as pd

        if hasattr(states, "to_series"):
            states_series = states.to_series()
        else:
            states_series = pd.Series(states, index=adata.obs_names)
        states_series = states_series.reindex(adata.obs_names).astype("object")
        states_series[pd.isna(states_series)] = empty_label
        adata.obs[obs_key] = pd.Categorical(states_series)
        log_message(
            "Stored {.pkg CellRank} {.val {attr_name}} in {.val {obs_key}}",
            message_type="info",
            verbose=verbose,
        )
    except Exception as e:
        log_message(
            "Failed to store {.pkg CellRank} {.val {attr_name}}: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )


def CellRank(
    adata=None,
    h5ad=None,
    group_by=None,
    palette=None,
    linear_reduction=None,
    nonlinear_reduction=None,
    basis=None,
    mode=["deterministic", "stochastic", "dynamical"],
    fitting_by="stochastic",
    magic_impute=False,
    knn=5,
    t=2,
    min_shared_counts=30,
    n_pcs=30,
    n_neighbors=30,
    stream_smooth=None,
    stream_density=2,
    arrow_size=5,
    arrow_length=5,
    arrow_density=0.5,
    calculate_velocity_genes=False,
    denoise=False,
    kinetics=False,
    n_jobs=1,
    show_plot=True,
    dpi=300,
    save=False,
    dirpath="./cellrank",
    fileprefix="",
    verbose=True,
    kernel_type="velocity",
    time_key="dpt_pseudotime",
    time_field="Time",
    time_values=None,
    moscot_args=None,
    realtime_args=None,
    growth_iters=3,
    tmap_out="tmaps/tmap_out",
    recalculate=False,
    estimator_type="GPCCA",
    use_connectivity_kernel=True,
    velocity_weight=0.8,
    connectivity_weight=0.2,
    softmax_scale=4,
    n_macrostates=None,
    schur_method="brandts",
    schur_n_components=None,
    n_cells_terminal=10,
    terminal_states=None,
    terminal_state_agg="top_n",
    driver_lineages=None,
    compute_lineage_drivers=True,
    recompute_neighbors=True,
    max_dense_gib=8,
    save_plot=False,
    plot_format="png",
    plot_dpi=600,
    plot_prefix="cellrank",
    legend_loc="on data",
    backward=False,
):
    import os
    import platform

    if isinstance(terminal_states, (str, bytes)):
        terminal_states = [terminal_states]
    if isinstance(driver_lineages, (str, bytes)):
        driver_lineages = [driver_lineages]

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
    import scvelo as scv
    import cellrank as cr
    import pandas as pd
    import numpy as np
    import scanpy as sc
    import random

    if estimator_type == "GPCCA" and schur_method == "krylov":
        try:
            import petsc4py  # noqa: F401
            import slepc4py  # noqa: F401
        except ImportError as exc:
            raise RuntimeError(
                "schur_method='krylov' requires petsc4py and slepc4py in the active Python environment; use brandts for small datasets"
            ) from exc

    random.seed(0)
    np.random.seed(0)

    try:
        import cellrank._utils._utils as cr_utils
        import cellrank.estimators.terminal_states._cflare as cr_cflare

        cr_utils._cluster_X = _cluster_states_with_fixed_seed
        cr_cflare._cluster_X = _cluster_states_with_fixed_seed
    except Exception as e:
        log_message(
            "Unable to patch {.pkg CellRank} CFLARE clustering random_state: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )

    import warnings

    warnings.simplefilter("ignore", category=UserWarning)
    warnings.simplefilter("ignore", category=FutureWarning)
    warnings.simplefilter("ignore", category=DeprecationWarning)

    prevdir = os.getcwd()

    if save_plot:
        expanded_path = os.path.expanduser(dirpath)
        if not os.path.exists(expanded_path):
            os.makedirs(expanded_path, exist_ok=True)
            log_message(
                "Created directory: {.val {expanded_path}}",
                message_type="info",
                verbose=verbose,
            )
        os.chdir(expanded_path)
        sc.settings.figdir = "."
        cr.settings.figdir = "."
    else:
        sc.settings.figdir = "."
        cr.settings.figdir = "."
    sc.settings.file_format_figs = plot_format
    sc.settings.autosave = save_plot
    log_message(
        "{.pkg CellRank} figdir set to: {.val {cr.settings.figdir}}",
        message_type="info",
        verbose=verbose,
    )

    if platform.system() == "Windows":
        import sys, multiprocessing, re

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
            adata = scv.read(h5ad)

        if group_by is None:
            log_message("{.arg group_by} must be provided", message_type="error")
            exit()

        if (
            linear_reduction is None
            and nonlinear_reduction is None
            and kernel_type != "moscot"
        ):
            log_message(
                "{.arg linear_reduction} or {.arg nonlinear_reduction} must be provided at least one",
                message_type="error",
            )
            exit()

        if basis is None:
            if nonlinear_reduction is not None:
                basis = nonlinear_reduction
            elif kernel_type == "moscot":
                # The OT and RealTimeKernel path does not require an embedding.
                # A basis can still be supplied explicitly for Python plots.
                basis = None
            else:
                basis = "basis"
                adata.obsm["basis"] = adata.obsm[linear_reduction][:, 0:2]

        if linear_reduction and linear_reduction in adata.obsm:
            n_pcs = min(int(n_pcs), int(adata.obsm[linear_reduction].shape[1]))

        mode = [mode] if isinstance(mode, str) else list(mode)
        if kinetics or denoise:
            mode.append("dynamical")
        if "dynamical" in mode:
            mode = [m for m in mode if m != "dynamical"] + [fitting_by, "dynamical"]
        mode = list(dict.fromkeys(mode))

        if not fitting_by in ["deterministic", "stochastic"]:
            log_message(
                "{.arg fitting_by} must be one of {.val deterministic} and {.val stochastic}.",
                message_type="error",
            )
            exit()

        if not mode or any(m not in ("deterministic", "stochastic", "dynamical") for m in mode):
            log_message(
                "Invalid mode name! Must be one of {.val deterministic}, {.val stochastic} or {.val dynamical}.",
                message_type="error",
            )
            exit()

        adata.obs[group_by] = adata.obs[group_by].astype(dtype="category")

        log_message(
            "Using {.arg kernel_type}: {.val {kernel_type}}",
            message_type="info",
            verbose=verbose,
        )

        use_velocity = False
        use_pseudotime = False
        use_cytotrace = False
        use_wot = False
        use_moscot = False
        temporal_metadata = None

        if kernel_type == "velocity":
            use_velocity = True
            velocity_mode = mode[-1]
            velocity_key = velocity_mode
            if velocity_weight > 0 or connectivity_weight <= 0:
                if (
                    velocity_key not in adata.layers
                    and "velocity" in adata.layers
                    and adata.uns.get("velocity_params", {}).get("mode") == velocity_mode
                ):
                    velocity_key = "velocity"
                has_fitted_velocity = (
                    velocity_key in adata.layers
                    and adata.uns.get(f"{velocity_key}_params", {}).get("mode", velocity_mode)
                    == velocity_mode
                    and "Ms" in adata.layers
                    and _has_scanpy_neighbors(adata)
                )
                if not has_fitted_velocity:
                    if not all(layer in adata.layers for layer in ("spliced", "unspliced")):
                        raise ValueError(
                            "VelocityKernel requires fitted velocity with moments and neighbors, "
                            "or spliced and unspliced layers. For RNA-only data use "
                            "kernel_type='cytotrace' or 'pseudotime'."
                        )
                    log_message(
                        "Running {.pkg scVelo} to compute RNA velocity...",
                        message_type="info",
                        verbose=verbose,
                    )
                    velocity_key = velocity_mode
                    from . import SCVELO

                    adata = SCVELO(
                        adata=adata,
                        group_by=group_by,
                        n_jobs=n_jobs,
                        linear_reduction=linear_reduction,
                        nonlinear_reduction=nonlinear_reduction,
                        basis=basis,
                        mode=mode,
                        fitting_by=fitting_by,
                        magic_impute=magic_impute,
                        knn=knn,
                        t=t,
                        min_shared_counts=min_shared_counts,
                        n_pcs=n_pcs,
                        n_neighbors=n_neighbors,
                        stream_smooth=stream_smooth,
                        stream_density=stream_density,
                        arrow_size=arrow_size,
                        arrow_length=arrow_length,
                        arrow_density=arrow_density,
                        denoise=denoise,
                        kinetics=kinetics,
                        calculate_velocity_genes=calculate_velocity_genes,
                        show_plot=show_plot,
                        save_plot=save_plot,
                        plot_format=plot_format,
                        plot_dpi=plot_dpi,
                        plot_prefix="scvelo",
                        dirpath=".",
                        legend_loc=legend_loc,
                        dpi=dpi,
                        save=save,
                        fileprefix=fileprefix,
                    )

        elif kernel_type == "pseudotime":
            use_pseudotime = True
            if linear_reduction and linear_reduction in adata.obsm:
                rep_key = linear_reduction
            else:
                log_message(
                    "{.arg linear_reduction} {.val {linear_reduction}} not found in adata.obsm",
                    message_type="error",
                    verbose=verbose,
                )
                exit()
            if recompute_neighbors:
                n_neighbors_use = min(int(n_neighbors), max(1, adata.n_obs - 1))
                while True:
                    sc.pp.neighbors(
                        adata,
                        n_neighbors=n_neighbors_use,
                        n_pcs=n_pcs,
                        use_rep=rep_key,
                        random_state=0,
                    )
                    if _scanpy_neighbors_connected(adata) or n_neighbors_use >= adata.n_obs - 1:
                        break
                    n_neighbors_use = min(
                        adata.n_obs - 1,
                        max(n_neighbors_use + 1, n_neighbors_use * 2),
                    )
                if not _scanpy_neighbors_connected(adata):
                    raise ValueError(
                        "Recomputed Scanpy neighbors remain disconnected; increase n_neighbors or provide a connected graph"
                    )
            else:
                if not _has_scanpy_neighbors(adata):
                    raise ValueError(
                        "Existing Scanpy neighbors are missing; set recompute_neighbors=True to build them"
                    )
                neighbors = adata.uns.get("neighbors", {})
                conn_key = neighbors.get("connectivities_key", "connectivities")
                dist_key = neighbors.get("distances_key", "distances")
                for graph_key in (conn_key, dist_key):
                    graph = adata.obsp.get(graph_key)
                    if graph is None or graph.shape != (adata.n_obs, adata.n_obs):
                        raise ValueError(
                            "Existing Scanpy neighbors do not match the current AnnData cell order; set recompute_neighbors=True"
                        )
                if not _scanpy_neighbors_connected(adata):
                    raise ValueError(
                        "Existing Scanpy neighbors are disconnected; set recompute_neighbors=True"
                    )
            if time_key not in adata.obs:
                log_message(
                    "Pseudotime {.val {time_key}} not found. Computing DPT pseudotime...",
                    message_type="info",
                    verbose=verbose,
                )
                sc.tl.diffmap(adata)
                adata.uns["iroot"] = 0
                sc.tl.dpt(adata)
                time_key = "dpt_pseudotime"
                adata.obs["cellrank_pseudotime"] = adata.obs["dpt_pseudotime"]
                log_message(
                    "{.pkg DPT} pseudotime computed and stored in {.val adata.obs['cellrank_pseudotime']}",
                    message_type="success",
                    verbose=verbose,
                )
            else:
                log_message(
                    "Using existing pseudotime from {.val adata.obs[{time_key}]}",
                    message_type="info",
                    verbose=verbose,
                )

        elif kernel_type == "cytotrace":
            use_cytotrace = True
            log_message(
                "Using {.pkg CytoTRACEKernel} for RNA-only data...",
                message_type="info",
                verbose=verbose,
            )

        elif kernel_type == "wot":
            use_wot = True
            log_message(
                "Using {.pkg RealTimeKernel} from {.pkg Waddington-OT} transport maps...",
                message_type="info",
                verbose=verbose,
            )

        elif kernel_type == "moscot":
            use_moscot = True
            if time_field is None or time_field not in adata.obs:
                raise ValueError(
                    f"{time_field!r} must be a column in adata.obs when kernel_type='moscot'"
                )
            if realtime_args is None:
                realtime_args = {}
            if moscot_args is None:
                moscot_args = {}
            # reticulate converts an empty R list() to an empty Python list.
            if isinstance(moscot_args, (list, tuple)) and not moscot_args:
                moscot_args = {}
            if isinstance(realtime_args, (list, tuple)) and not realtime_args:
                realtime_args = {}
            if not hasattr(moscot_args, "items"):
                raise TypeError("moscot_args must be a named mapping")
            if not hasattr(realtime_args, "items"):
                raise TypeError("realtime_args must be a named mapping")
            unknown_moscot = set(moscot_args).difference({"growth", "prepare", "solve"})
            unknown_realtime = set(realtime_args).difference({"from_moscot", "transition"})
            if unknown_moscot:
                raise ValueError(
                    "Unknown moscot_args section(s): " + ", ".join(sorted(unknown_moscot))
                )
            if unknown_realtime:
                raise ValueError(
                    "Unknown realtime_args section(s): " + ", ".join(sorted(unknown_realtime))
                )
            log_message(
                "Using {.pkg moscot} TemporalProblem with {.pkg RealTimeKernel}...",
                message_type="info",
                verbose=verbose,
            )

        log_message(
            "Using {.pkg CellRank} kernel-estimator architecture...",
            message_type="info",
            verbose=verbose,
        )

        main_kernel = None

        def get_rep_key():
            if linear_reduction and linear_reduction in adata.obsm:
                return linear_reduction
            else:
                log_message(
                    "{.arg linear_reduction} {.val {linear_reduction}} not found in adata.obsm",
                    message_type="error",
                    verbose=verbose,
                )
                exit()

        if use_pseudotime:
            log_message(
                "Creating {.pkg PseudotimeKernel} with {.arg time_key}={.val {time_key}}...",
                message_type="info",
                verbose=verbose,
            )
            try:
                pk = cr.kernels.PseudotimeKernel(adata, time_key=time_key, backward=backward)
                from . import compute_transition_matrix

                compute_transition_matrix(pk, verbose=verbose, show_progress_bar=verbose)
                main_kernel = pk
                log_message(
                    "{.pkg PseudotimeKernel} created successfully",
                    message_type="success",
                    verbose=verbose,
                )
            except Exception as e:
                log_message(
                    "{.pkg PseudotimeKernel} failed: {.val {e}}",
                    message_type="error",
                    verbose=verbose,
                )
                raise

        elif use_cytotrace:
            log_message(
                "Creating {.pkg CytoTRACEKernel} and computing {.pkg CytoTRACE} score...",
                message_type="info",
                verbose=verbose,
            )
            try:
                if "Ms" not in adata.layers:
                    log_message(
                        "Computing moments (required for {.pkg CytoTRACEKernel})...",
                        message_type="info",
                        verbose=verbose,
                    )
                    rep_key = get_rep_key()
                    if not _has_scanpy_neighbors(adata):
                        sc.pp.neighbors(
                            adata, n_neighbors=n_neighbors, n_pcs=n_pcs, use_rep=rep_key
                        )

                    import numpy as np
                    from scipy.sparse import csr_matrix, eye

                    log_message(
                        "Creating smoothed expression layer (Ms) for RNA-only data...",
                        message_type="info",
                        verbose=verbose,
                    )

                    connectivities = csr_matrix(adata.obsp["connectivities"])
                    connectivities = connectivities + eye(
                        connectivities.shape[0], format="csr", dtype=connectivities.dtype
                    )
                    row_sums = np.asarray(connectivities.sum(axis=1)).ravel()
                    connectivities.data /= np.repeat(row_sums, np.diff(connectivities.indptr))
                    moments = csr_matrix(connectivities @ adata.X)
                    moments.eliminate_zeros()
                    adata.layers["Ms"] = moments

                    log_message(
                        "Smoothed expression layer (Ms) created successfully",
                        message_type="success",
                        verbose=verbose,
                    )

                ctk = cr.kernels.CytoTRACEKernel(adata, backward=backward)
                ctk.compute_cytotrace(layer="Ms")
                ctk.compute_transition_matrix(show_progress_bar=verbose)
                main_kernel = ctk

                if "ct_score" in adata.obs:
                    adata.obs["cytotrace_score"] = adata.obs.pop("ct_score")
                    adata.obs["cytotrace_pseudotime"] = 1 - adata.obs["cytotrace_score"]
                    adata.obs["cellrank_pseudotime"] = adata.obs["cytotrace_pseudotime"]
                if "ct_pseudotime" in adata.obs:
                    del adata.obs["ct_pseudotime"]
                if "ct_num_exp_genes" in adata.obs:
                    adata.obs["cytotrace_num_exp_genes"] = adata.obs.pop(
                        "ct_num_exp_genes"
                    )

                log_message(
                    "{.pkg CytoTRACEKernel} created successfully",
                    message_type="success",
                    verbose=verbose,
                )
            except Exception as e:
                log_message(
                    "{.pkg CytoTRACEKernel} failed: {.val {e}}",
                    message_type="error",
                    verbose=verbose,
                )
                raise

        elif use_wot:
            log_message(
                "Creating {.pkg RealTimeKernel} from {.pkg Waddington-OT} with {.arg time_field}={.val {time_field}}...",
                message_type="info",
                verbose=verbose,
            )
            try:
                if not hasattr(cr.kernels, "RealTimeKernel"):
                    raise AttributeError(
                        "cellrank.kernels.RealTimeKernel is not available in the installed CellRank version"
                    )
                if time_field is None or time_field not in adata.obs:
                    log_message(
                        "{.arg time_field} must be a column in {.val adata.obs} when {.arg kernel_type}={.val wot}",
                        message_type="error",
                        verbose=verbose,
                    )
                    exit()

                import sys
                import importlib.abc

                class BlockTensorflowForWOT(importlib.abc.MetaPathFinder):
                    def find_spec(self, fullname, path=None, target=None):
                        if fullname == "tensorflow" or fullname.startswith(
                            "tensorflow."
                        ):
                            raise ImportError("blocked tensorflow for WOT/POT import")
                        return None

                tensorflow_blocker = BlockTensorflowForWOT()
                sys.meta_path.insert(0, tensorflow_blocker)
                try:
                    import wot
                finally:
                    if tensorflow_blocker in sys.meta_path:
                        sys.meta_path.remove(tensorflow_blocker)

                wot_time_key = "cellrank_wot_time"
                numeric_time = pd.to_numeric(adata.obs[time_field], errors="coerce")
                if not np.isfinite(numeric_time.to_numpy(dtype=float)).all():
                    raise ValueError(f"{time_field!r} must contain finite numeric time values for Waddington-OT")
                adata.obs[wot_time_key] = numeric_time.astype(float).astype("category")
                n_time_points = adata.obs[wot_time_key].nunique()
                if n_time_points < 2:
                    log_message(
                        "{.arg time_field} must contain at least 2 time points for {.pkg WOT}",
                        message_type="error",
                        verbose=verbose,
                    )
                    exit()

                expanded_tmap_out = os.path.abspath(os.path.expanduser(tmap_out))
                os.makedirs(expanded_tmap_out, exist_ok=True)
                wot_tmap_out = expanded_tmap_out
                if not wot_tmap_out.endswith(os.sep):
                    wot_tmap_out = wot_tmap_out + os.sep
                ot_model = wot.ot.OTModel(
                    adata,
                    growth_iters=int(growth_iters),
                    day_field=wot_time_key,
                )

                existing = {}
                if recalculate is not True:
                    for path in Path(expanded_tmap_out).glob("*.h5ad"):
                        try:
                            key = tuple(map(float, path.stem.rsplit("_", 2)[-2:]))
                        except ValueError as exc:
                            raise ValueError(f"Invalid WOT transport map name: {path.name}") from exc
                        if key in existing:
                            raise ValueError(f"Multiple WOT transport maps match {key}. Use a separate cache.")
                        existing[key] = path
                if not existing:
                    from . import _write_wot_maps

                    existing = _write_wot_maps(ot_model, wot_tmap_out)
                days = ot_model.timepoints
                expected = set(zip(days, days[1:]))
                if set(existing) != expected:
                    raise ValueError("WOT cache does not match the expected adjacent time points. Use a separate cache.")
                cells = {
                    day: adata.obs_names[numeric_time == day] for day in days
                }
                couplings = {}
                for (start, end), path in existing.items():
                    tmap = sc.read_h5ad(path)
                    if (not tmap.obs_names.is_unique or not tmap.var_names.is_unique
                            or set(tmap.obs_names) != set(cells[start])
                            or set(tmap.var_names) != set(cells[end])):
                        raise ValueError(f"WOT transport map does not match the cells: {path}")
                    couplings[start, end] = tmap

                rtk = cr.kernels.RealTimeKernel(
                    adata, couplings=couplings, time_key=wot_time_key, policy="sequential"
                )
                rtk.compute_transition_matrix(self_transitions="diagonal")
                main_kernel = rtk
                log_message(
                    "{.pkg RealTimeKernel} from {.pkg Waddington-OT} created successfully",
                    message_type="success",
                    verbose=verbose,
                )
            except Exception as e:
                log_message(
                    "{.pkg RealTimeKernel} from {.pkg Waddington-OT} failed: {.val {e}}",
                    message_type="error",
                    verbose=verbose,
                )
                raise

        elif use_moscot:
            log_message(
                "Creating {.pkg TemporalProblem} and solving adjacent experimental time points...",
                message_type="info",
                verbose=verbose,
            )
            try:
                from moscot.problems.time import TemporalProblem

                def _mapping(value, name):
                    if value is None:
                        return None
                    if hasattr(value, "items"):
                        return dict(value)
                    try:
                        return dict(value)
                    except Exception as exc:
                        raise TypeError(f"{name} must be a named mapping") from exc

                # RealTimeKernel requires categorical time values.  Keep the
                # numeric order supplied by the user instead of factor-code order.
                raw_time = adata.obs[time_field]
                time_mapping = _mapping(time_values, "time_values")
                if time_mapping is not None:
                    mapped = raw_time.map(time_mapping)
                    if mapped.isna().any():
                        missing = sorted(set(raw_time[mapped.isna()].astype(str)))
                        raise ValueError(
                            f"time_values has no numeric value for labels: {missing}"
                        )
                    numeric_time = pd.to_numeric(mapped, errors="coerce")
                else:
                    numeric_time = pd.to_numeric(raw_time, errors="coerce")
                    if numeric_time.isna().any():
                        raise ValueError(
                            f"{time_field!r} contains non-numeric labels; provide time_values"
                        )
                if not np.isfinite(numeric_time.to_numpy(dtype=float)).all():
                    raise ValueError(f"{time_field!r} contains missing or non-finite values")
                ordered_time = sorted(set(float(x) for x in numeric_time))
                if len(ordered_time) < 2:
                    raise ValueError("moscot requires at least two experimental time points")
                moscot_time_key = "cellrank_moscot_time"
                adata.obs[moscot_time_key] = pd.Categorical(
                    numeric_time.astype(float), categories=ordered_time, ordered=True
                )

                sections = {
                    "growth": _mapping(moscot_args.get("growth"), "moscot_args$growth"),
                    "prepare": _mapping(moscot_args.get("prepare"), "moscot_args$prepare"),
                    "solve": _mapping(moscot_args.get("solve"), "moscot_args$solve"),
                }
                tp = TemporalProblem(adata)
                growth_cfg = sections["growth"]
                if growth_cfg:
                    tp = tp.score_genes_for_marginals(**growth_cfg)

                prepare_cfg = dict(sections["prepare"] or {})
                if "time_key" in prepare_cfg and prepare_cfg["time_key"] != moscot_time_key:
                    raise ValueError(
                        "moscot_args$prepare$time_key is controlled by time_field/time_values"
                    )
                prepare_cfg["time_key"] = moscot_time_key
                policy = prepare_cfg.get("policy", "sequential")
                if policy != "sequential":
                    raise ValueError(
                        "The SCOP moscot entry point currently supports only policy='sequential'"
                    )
                prepare_cfg["policy"] = "sequential"
                tp = tp.prepare(**prepare_cfg)

                # Prepared moscot problems expose their source/target shapes;
                # use them to reject clearly unsafe dense OT work before solve.
                memory_limit = float(max_dense_gib)
                if not np.isfinite(memory_limit) or memory_limit <= 0:
                    raise ValueError("max_dense_gib must be a positive finite number")
                pair_shapes = []
                prepared_problems = getattr(tp, "problems", {})
                problem_items = (
                    prepared_problems.items()
                    if hasattr(prepared_problems, "items")
                    else []
                )
                for pair_key, problem in problem_items:
                    shape = getattr(problem, "shape", None)
                    if shape is not None and len(shape) == 2:
                        pair_shapes.append((str(pair_key), int(shape[0]), int(shape[1])))
                if pair_shapes:
                    largest_pair = max(pair_shapes, key=lambda x: x[1] * x[2])
                    estimated_gib = (
                        largest_pair[1] * largest_pair[2] * 8 * 3 / (1024**3)
                    )
                    if estimated_gib > memory_limit:
                        raise MemoryError(
                            "moscot OT pair "
                            f"{largest_pair[0]} ({largest_pair[1]} x {largest_pair[2]}) "
                            f"would require about {estimated_gib:.3f} GiB, exceeding max_dense_gib={memory_limit:.3f}"
                        )

                solve_cfg = {
                    "epsilon": 0.05,
                    "tau_a": 0.95,
                    "tau_b": 1.0,
                    "scale_cost": "mean",
                }
                solve_cfg.update(dict(sections["solve"] or {}))
                tp = tp.solve(**solve_cfg)

                from_cfg = _mapping(
                    realtime_args.get("from_moscot"), "realtime_args$from_moscot"
                ) or {}
                transition_cfg = {
                    "self_transitions": "all",
                    "conn_weight": 0.2,
                    "threshold": "auto",
                }
                transition_cfg.update(
                    _mapping(realtime_args.get("transition"), "realtime_args$transition")
                    or {}
                )
                if transition_cfg.get("self_transitions") in ("all",) and not (
                    0 < float(transition_cfg.get("conn_weight", 0.2)) < 1
                ):
                    raise ValueError(
                        "realtime_args$transition$conn_weight must be between 0 and 1 when self_transitions='all'"
                    )

                # RealTimeKernel uses molecular similarity for within-time
                # transitions.  Build the graph only when that transition mode
                # needs it; OT itself still uses moscot's per-pair local PCA.
                self_transition_mode = transition_cfg.get("self_transitions")
                needs_connectivities = self_transition_mode == "all" or isinstance(
                    self_transition_mode, (list, tuple)
                )
                if needs_connectivities and not _has_scanpy_neighbors(adata):
                    if linear_reduction and linear_reduction in adata.obsm:
                        neighbors_rep = linear_reduction
                    else:
                        pca_n = min(
                            int(n_pcs),
                            max(1, int(adata.n_obs) - 1),
                            max(1, int(adata.n_vars)),
                        )
                        sc.pp.pca(adata, n_comps=pca_n, random_state=0)
                        neighbors_rep = "X_pca"
                    neighbors_n = min(
                        max(1, int(n_neighbors)), max(1, int(adata.n_obs) - 1)
                    )
                    sc.pp.neighbors(
                        adata,
                        n_neighbors=neighbors_n,
                        use_rep=neighbors_rep,
                        random_state=0,
                    )
                    log_message(
                        "Computed molecular-similarity neighbors for {.pkg RealTimeKernel} self-transitions",
                        message_type="info",
                        verbose=verbose,
                    )

                rtk = cr.kernels.RealTimeKernel.from_moscot(tp, **from_cfg)
                # Do not route this through the generic SCOP transition
                # repair helper: it may add self-loops or renormalize an OT
                # matrix.  The strict moscot validation below must see the
                # RealTimeKernel output unchanged.
                rtk.compute_transition_matrix(**transition_cfg)
                main_kernel = rtk
                temporal_metadata = {
                    "time_field": str(time_field),
                    "time_key": moscot_time_key,
                    "time_values": ordered_time,
                    "time_pairs": [
                        [ordered_time[i], ordered_time[i + 1]]
                        for i in range(len(ordered_time) - 1)
                    ],
                    "pair_shapes": [
                        {
                            "pair": pair_key,
                            "source": source_n,
                            "target": target_n,
                        }
                        for pair_key, source_n, target_n in pair_shapes
                    ],
                    "growth": growth_cfg or {},
                    "prepare": prepare_cfg,
                    "solve": solve_cfg,
                    "from_moscot": from_cfg,
                    "transition": transition_cfg,
                    "n_cells": int(adata.n_obs),
                    "max_dense_gib": memory_limit,
                }
                adata.uns["scop_cellrank_temporal"] = temporal_metadata
                log_message(
                    "{.pkg RealTimeKernel} from {.pkg moscot} created successfully",
                    message_type="success",
                    verbose=verbose,
                )
            except Exception as e:
                log_message(
                    "{.pkg moscot} real-time analysis failed: {.val {e}}",
                    message_type="error",
                    verbose=verbose,
                )
                raise

        elif use_velocity:
            if velocity_weight <= 0 and connectivity_weight <= 0:
                log_message(
                    "Both kernel weights are <= 0. Using equal weights (0.5, 0.5).",
                    message_type="warning",
                    verbose=verbose,
                )
                velocity_weight = 0.5
                connectivity_weight = 0.5
            elif velocity_weight <= 0:
                log_message(
                    "{.arg velocity_weight <= 0}. Using {.pkg ConnectivityKernel} only",
                    message_type="info",
                    verbose=verbose,
                )
                use_velocity = False
                connectivity_weight = 1.0
            elif connectivity_weight <= 0:
                log_message(
                    "{.arg connectivity_weight <= 0}. Using {.pkg VelocityKernel} only.",
                    message_type="info",
                    verbose=verbose,
                )
                use_connectivity_kernel = False
                velocity_weight = 1.0
            else:
                total_weight = velocity_weight + connectivity_weight
                if abs(total_weight - 1.0) > 0.01:
                    log_message(
                        "Normalizing kernel weights ({.val {velocity_weight}}, {.val {connectivity_weight}}) to sum to 1.0",
                        message_type="info",
                        verbose=verbose,
                    )
                    velocity_weight = velocity_weight / total_weight
                    connectivity_weight = connectivity_weight / total_weight

        if use_velocity and velocity_weight > 0:
            log_message(
                "Creating {.pkg VelocityKernel} with {.arg vkey}={.val {velocity_key}}...",
                message_type="info",
                verbose=verbose,
            )
            main_kernel = cr.kernels.VelocityKernel(adata, backward=backward, vkey=velocity_key)
            main_kernel.compute_transition_matrix(
                softmax_scale=softmax_scale, show_progress_bar=verbose
            )

        def ensure_neighbors():
            if not _has_scanpy_neighbors(adata):
                log_message(
                    "Neighbors not found. Computing neighbors...",
                    message_type="info",
                    verbose=verbose,
                )
                rep_key = get_rep_key()
                sc.pp.neighbors(
                    adata, n_neighbors=n_neighbors, n_pcs=n_pcs, use_rep=rep_key
                )
                log_message(
                    "Neighbors computed successfully (n_neighbors={.val {n_neighbors}})",
                    message_type="success",
                    verbose=verbose,
                )

        preserve_transition = kernel_type in ("velocity", "cytotrace", "wot", "moscot")
        if (
            main_kernel is not None
            and use_connectivity_kernel
            and not use_moscot
            and connectivity_weight > 0
        ):
            try:
                log_message(
                    "Creating {.pkg ConnectivityKernel}...",
                    message_type="info",
                    verbose=verbose,
                )
                ensure_neighbors()
                ck = cr.kernels.ConnectivityKernel(adata)
                if preserve_transition:
                    ck.compute_transition_matrix()
                else:
                    from . import compute_transition_matrix

                    compute_transition_matrix(ck, verbose=verbose)
                final_kernel = velocity_weight * main_kernel + connectivity_weight * ck
                log_message(
                    "Combined kernels with weights: main={.val {format(velocity_weight, '.2f')}}, connectivity={.val {format(connectivity_weight, '.2f')}}",
                    message_type="success",
                    verbose=verbose,
                )
            except Exception as e:
                if preserve_transition:
                    raise
                log_message(
                    "Failed to combine kernels: {.val {e}}. Using main kernel only.",
                    message_type="warning",
                    verbose=verbose,
                )
                final_kernel = main_kernel
        elif main_kernel is not None:
            final_kernel = main_kernel
            log_message(
                "Using {.val {type(main_kernel).__name__}} only",
                message_type="info",
                verbose=verbose,
            )
        else:
            log_message(
                "Creating {.pkg ConnectivityKernel} using neighbors by {.pkg compute_transition_matrix}...",
                message_type="info",
                verbose=verbose,
            )
            ensure_neighbors()
            ck = cr.kernels.ConnectivityKernel(adata)
            ck.compute_transition_matrix()
            final_kernel = ck
            log_message(
                "Using {.pkg ConnectivityKernel} only (connectivity-based transitions)",
                message_type="warning",
                verbose=verbose,
            )

        try:
            import numpy as np
            from scipy.sparse import diags, issparse, csr_matrix

            tmat = final_kernel.transition_matrix
            matrix_modified = False

            if preserve_transition:
                raw_values = tmat.data if issparse(tmat) else np.asarray(tmat)
                if (
                    np.any(~np.isfinite(raw_values))
                    or np.any(raw_values < (-1e-12 if use_moscot else 0))
                ):
                    raise ValueError(
                        f"{kernel_type} produced non-finite or negative transition values"
                    )
                strict_row_sums = np.asarray(tmat.sum(axis=1)).reshape(-1)
                if not np.all(np.isfinite(strict_row_sums)) or np.any(strict_row_sums <= 0):
                    raise ValueError(
                        f"{kernel_type} produced zero or non-finite transition rows"
                    )
                if not np.allclose(strict_row_sums, 1.0, rtol=1e-6, atol=1e-8):
                    raise ValueError(
                        f"{kernel_type} transition rows are not normalized"
                    )

            log_message(
                "Validating and fixing transition matrix for {.pkg GPCCA} compatibility...",
                message_type="info",
                verbose=verbose,
            )

            if issparse(tmat):
                if np.any(np.isnan(tmat.data)) or np.any(np.isinf(tmat.data)):
                    log_message(
                        "Cleaning NaN/Inf values...",
                        message_type="warning",
                        verbose=verbose,
                    )
                    tmat.data[np.isnan(tmat.data)] = 0
                    tmat.data[np.isinf(tmat.data)] = 0
                    tmat.eliminate_zeros()
                    matrix_modified = True
            else:
                if np.any(np.isnan(tmat)) or np.any(np.isinf(tmat)):
                    log_message(
                        "Cleaning NaN/Inf values...",
                        message_type="warning",
                        verbose=verbose,
                    )
                    tmat[np.isnan(tmat)] = 0
                    tmat[np.isinf(tmat)] = 0
                    matrix_modified = True

            if issparse(tmat):
                if np.any(tmat.data < 0):
                    log_message(
                        "Clipping {.val {(tmat.data < 0).sum()}} negative values to zero...",
                        message_type="warning",
                        verbose=verbose,
                    )
                    tmat.data = np.maximum(tmat.data, 0)
                    matrix_modified = True
            else:
                if np.any(tmat < 0):
                    log_message(
                        "Clipping negative values to zero...",
                        message_type="warning",
                        verbose=verbose,
                    )
                    tmat = np.maximum(tmat, 0)
                    matrix_modified = True

            if issparse(tmat):
                diag_values = tmat.diagonal()
                min_self_loop = 0.01
                needs_self_loop = (diag_values < min_self_loop) if not preserve_transition else np.zeros_like(diag_values, dtype=bool)

                if np.any(needs_self_loop):
                    log_message(
                        "Adding self-loops to {.val {needs_self_loop.sum()}} cells for matrix primitivity...",
                        message_type="info",
                        verbose=verbose,
                    )

                    tmat = tmat.tolil()
                    for i in np.where(needs_self_loop)[0]:
                        tmat[i, i] = min_self_loop
                    tmat = tmat.tocsr()
                    matrix_modified = True

            row_sums = np.array(tmat.sum(axis=1)).flatten()
            zero_rows = row_sums < 1e-10

            if np.any(zero_rows) and not preserve_transition:
                log_message(
                    "Found {.val {zero_rows.sum()}} zero rows. Setting to self-loops...",
                    message_type="warning",
                    verbose=verbose,
                )

                if issparse(tmat):
                    tmat = tmat.tolil()
                    for i in np.where(zero_rows)[0]:
                        tmat[i, i] = 1.0
                    tmat = tmat.tocsr()
                else:
                    for i in np.where(zero_rows)[0]:
                        tmat[i, :] = 0
                        tmat[i, i] = 1.0

                row_sums = np.array(tmat.sum(axis=1)).flatten()
                matrix_modified = True

            if not np.allclose(row_sums, 1.0, rtol=1e-6, atol=1e-8) and not preserve_transition:
                log_message(
                    "Normalizing rows (current range: {.val {format(row_sums.min(), '.8f')}} - {.val {format(row_sums.max(), '.8f')}})...",
                    message_type="info",
                    verbose=verbose,
                )

                row_sums_safe = np.maximum(row_sums, 1e-10)

                if issparse(tmat):
                    tmat = diags(1.0 / row_sums_safe) @ tmat
                else:
                    tmat = tmat / row_sums_safe[:, np.newaxis]

                matrix_modified = True

            final_row_sums = np.array(tmat.sum(axis=1)).flatten()

            if issparse(tmat):
                has_negative = np.any(tmat.data < -1e-10)
            else:
                has_negative = np.any(tmat < -1e-10)

            rows_sum_to_one = np.allclose(final_row_sums, 1.0, rtol=1e-6, atol=1e-8)

            if has_negative:
                log_message(
                    "Warning: Matrix still has negative values after fixing",
                    message_type="warning",
                    verbose=verbose,
                )

            if not rows_sum_to_one:
                log_message(
                    "Warning: Matrix rows still don't sum to 1 (range: {.val {format(final_row_sums.min(), '.8f')}} - {.val {format(final_row_sums.max(), '.8f')}})",
                    message_type="warning",
                    verbose=verbose,
                )

            if matrix_modified:
                final_kernel._transition_matrix = tmat
                log_message(
                    "Matrix fixed and validated (row sums: {.val {format(final_row_sums.min(), '.8f')}} - {.val {format(final_row_sums.max(), '.8f')}})",
                    message_type="success",
                    verbose=verbose,
                )
            else:
                log_message(
                    "Matrix validation passed (row sums: {.val {format(final_row_sums.min(), '.8f')}} - {.val {format(final_row_sums.max(), '.8f')}})",
                    message_type="success",
                    verbose=verbose,
                )

        except Exception as e:
            if preserve_transition:
                raise
            log_message(
                "Matrix validation encountered error: {.val {e}}. Proceeding with original matrix...",
                message_type="warning",
                verbose=verbose,
            )

        log_message(
            "Creating {.val {estimator_type}} estimator...",
            message_type="info",
            verbose=verbose,
        )

        gpcca_failed = False

        if terminal_states is not None and estimator_type != "GPCCA":
            raise ValueError("terminal_states is supported only with estimator_type='GPCCA'")

        if estimator_type == "GPCCA":
            try:
                estimator = cr.estimators.GPCCA(final_kernel)

                log_message(
                    "Computing eigendecomposition...",
                    message_type="info",
                    verbose=verbose,
                )
                estimator.compute_eigendecomposition()

                if schur_n_components is not None:
                    n_states_schur = int(schur_n_components)
                    log_message(
                        "Using explicit n_states={.val {n_states_schur}} for Schur",
                        message_type="info",
                        verbose=verbose,
                    )
                elif n_macrostates is None:
                    n_cells = adata.n_obs
                    if n_cells < 100:
                        n_states_schur = 5
                    elif n_cells < 500:
                        n_states_schur = 8
                    elif n_cells < 2000:
                        n_states_schur = 10
                    else:
                        n_states_schur = 15

                    log_message(
                        "Auto-determined n_states={.val {n_states_schur}} for Schur (based on {.val {n_cells}} cells)",
                        message_type="info",
                        verbose=verbose,
                    )
                else:
                    n_states_schur = n_macrostates + 2
                    log_message(
                        "Using n_states={.val {n_states_schur}} for Schur (n_macrostates={.val {n_macrostates}} + 2)",
                        message_type="info",
                        verbose=verbose,
                    )

                log_message(
                    "Computing Schur decomposition (n_states={.val {n_states_schur}}, method={.val {schur_method}})...",
                    message_type="info",
                    verbose=verbose,
                )
                estimator.compute_schur(n_states_schur, method=schur_method)

                if n_macrostates is None:
                    n_macro = max(2, n_states_schur - 2)
                else:
                    n_macro = n_macrostates

                log_message(
                    "Computing macrostates (n_states={.val {n_macro}}, n_cells={.val {n_cells_terminal}})...",
                    message_type="info",
                    verbose=verbose,
                )
                try:
                    estimator.compute_macrostates(
                        n_states=n_macro, n_cells=n_cells_terminal,
                        cluster_key=group_by
                    )
                except ValueError as macro_error:
                    if "Discretizing leads to a cluster" in str(
                        macro_error
                    ) or "0 samples" in str(macro_error):
                        log_message(
                            "Macrostates computation failed: {.val {macro_error}}",
                            message_type="warning",
                            verbose=verbose,
                        )
                        log_message(
                            "Trying with fewer macrostates...",
                            message_type="info",
                            verbose=verbose,
                        )
                        n_macro_reduced = max(2, n_macro - 2)
                        try:
                            estimator.compute_macrostates(
                                n_states=n_macro_reduced, n_cells=n_cells_terminal,
                                cluster_key=group_by
                            )
                            log_message(
                                "Macrostates computed successfully with n_states={.val {n_macro_reduced}}",
                                message_type="success",
                                verbose=verbose,
                            )
                        except Exception as e2:
                            log_message(
                                "Reduced macrostates also failed: {.val {e2}}",
                                message_type="warning",
                                verbose=verbose,
                            )
                            raise
                    else:
                        raise

                if not gpcca_failed:
                    if terminal_states is not None:
                        available_states = [str(x) for x in estimator.macrostates.cat.categories]
                        requested_states = [str(x) for x in terminal_states]
                        missing_states = [x for x in requested_states if x not in available_states]
                        if missing_states:
                            raise ValueError(
                                "Requested terminal states are not present in computed macrostates: "
                                + ", ".join(missing_states)
                            )
                        estimator.set_terminal_states(
                            states=requested_states,
                            n_cells=n_cells_terminal,
                            agg=terminal_state_agg,
                            cluster_key=group_by,
                        )
                    else:
                        log_message(
                            "Setting terminal states (n_cells={.val {n_cells_terminal}})...",
                            message_type="info",
                            verbose=verbose,
                        )
                        estimator.set_terminal_states(n_cells=n_cells_terminal)

                if not gpcca_failed:
                    log_message(
                        "{.pkg GPCCA} estimator completed successfully",
                        message_type="success",
                        verbose=verbose,
                    )

            except (ValueError, RuntimeError) as e:
                if (
                    "not a transition matrix" in str(e).lower()
                    or "schur" in str(e).lower()
                    or "gpcca" in str(e).lower()
                    or "Discretizing leads to a cluster" in str(e)
                    or "0 samples" in str(e)
                    or "subspace_angles" in str(e).lower()
                    or "invariant subspace" in str(e).lower()
                ):
                    if not gpcca_failed:
                        log_message(
                            "{.pkg GPCCA} estimator failed: {.val {e}}",
                            message_type="warning",
                            verbose=verbose,
                        )
                        raise
                    else:
                        raise
                else:
                    log_message(
                        "{.pkg GPCCA} failed with unexpected error: {.val {e}}",
                        message_type="error",
                        verbose=verbose,
                    )
                    raise

        if estimator_type == "CFLARE":
            estimator = cr.estimators.CFLARE(final_kernel)

            log_message(
                "Computing eigendecomposition...", message_type="info", verbose=verbose
            )
            estimator.compute_eigendecomposition()

            predict_method = "kmeans" if kernel_type in ("wot", "moscot") else "leiden"
            log_message(
                "Predicting terminal states (use={.val {n_macrostates}}, method={.val {predict_method}})...",
                message_type="info",
                verbose=verbose,
            )

            try:
                estimator.predict(use=n_macrostates, method=predict_method)
            except Exception as e:
                log_message(
                    "Prediction with {.val {predict_method}} failed: {.val {e}}. Trying {.val kmeans}...",
                    message_type="warning",
                    verbose=verbose,
                )
                estimator.predict(use=n_macrostates, method="kmeans")

            if gpcca_failed:
                log_message(
                    "Successfully switched to {.pkg CFLARE} estimator",
                    message_type="success",
                    verbose=verbose,
                )

        log_message(
            "Computing fate probabilities...", message_type="info", verbose=verbose
        )
        fate_probabilities_available = True
        try:
            if kernel_type in ("wot", "moscot"):
                estimator.compute_fate_probabilities(solver="direct", use_petsc=False)
            else:
                estimator.compute_fate_probabilities()
        except ValueError as e:
            if (
                "do not sum to 1" not in str(e)
                and "negative" not in str(e).lower()
            ):
                raise
            if kernel_type in ("wot", "moscot"):
                fate_probabilities_available = False
                log_message(
                    "Skipping fate probabilities for {.val {kernel_type}} real-time kernel because CellRank could not normalize absorption probabilities: {.val {e}}",
                    message_type="warning",
                    verbose=verbose,
                )
            else:
                log_message(
                    "Fate probabilities did not normalize with the iterative solver. Retrying with {.val direct} solver...",
                    message_type="warning",
                    verbose=verbose,
                )
                estimator.compute_fate_probabilities(solver="direct", use_petsc=False)

        lineage_driver_result = None
        if fate_probabilities_available and compute_lineage_drivers:
            log_message(
                "Computing lineage drivers for {.arg cluster_key}={.val {group_by}}...",
                message_type="info",
                verbose=verbose,
            )
            try:
                lineage_driver_result = estimator.compute_lineage_drivers(
                    lineages=driver_lineages,
                    cluster_key=group_by,
                    use_raw=False,
                )
            except RuntimeError as e:
                if "Compute `.fate_probabilities`" in str(e):
                    log_message(
                        "Skipping lineage drivers computation (fate probabilities not available)",
                        message_type="warning",
                        verbose=verbose,
                    )
                else:
                    raise
        elif fate_probabilities_available:
            log_message(
                "Skipping lineage drivers by request",
                message_type="info",
                verbose=verbose,
            )
        else:
            log_message(
                "Skipping lineage drivers computation because fate probabilities are not available",
                message_type="warning",
                verbose=verbose,
            )

        log_message(
            "{.pkg CellRank} analysis completed",
            message_type="success",
            verbose=verbose,
        )

        _write_cellrank_states(estimator, adata, verbose, "macrostates", "macrostates_fwd", "unassigned")
        _write_cellrank_states(estimator, adata, verbose, "terminal_states", "term_states_fwd", "transient")

        if "cellrank_pseudotime" not in adata.obs:
            if "to_terminal_states" in adata.obsm or "lineages_fwd" in adata.obsm:
                try:
                    fate_probs_key = (
                        "to_terminal_states"
                        if "to_terminal_states" in adata.obsm
                        else "lineages_fwd"
                    )
                    fate_probs = adata.obsm[fate_probs_key]
                    if hasattr(fate_probs, "X"):
                        import numpy as np

                        max_probs = np.array(fate_probs.X.max(axis=1)).flatten()
                    else:
                        max_probs = np.array(fate_probs.max(axis=1)).flatten()
                    adata.obs["cellrank_pseudotime"] = max_probs
                    log_message(
                        "Created {.val cellrank_pseudotime} from fate probabilities",
                        message_type="info",
                        verbose=verbose,
                    )
                except Exception as e:
                    log_message(
                        "Failed to create {.val cellrank_pseudotime} from fate probabilities: {.val {e}}",
                        message_type="warning",
                        verbose=verbose,
                    )

        if save_plot:
            from . import _plot_cellrank

            _plot_cellrank(
                adata, estimator, final_kernel, estimator_type, basis, group_by, palette, n_jobs,
                plot_format, plot_prefix, legend_loc, plot_dpi, show_plot, verbose
            )

        log_message("Visualization completed!", message_type="success", verbose=verbose)

        if use_velocity:
            from . import _recover_latent_time

            _recover_latent_time(adata, estimator, mode, n_neighbors, n_jobs, verbose)
        else:
            log_message(
                "Skipping latent time computation (no velocity data available)",
                message_type="info",
                verbose=verbose,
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

        if save_plot:
            os.chdir(prevdir)

    from . import _cellrank_result

    return _cellrank_result(
        adata, estimator, final_kernel, lineage_driver_result, schur_method, estimator_type,
        n_states_schur if estimator_type == "GPCCA" else None,
        n_macro if estimator_type == "GPCCA" else None, n_macrostates, terminal_states, terminal_state_agg,
        driver_lineages, compute_lineage_drivers, recompute_neighbors, temporal_metadata, verbose
    )
