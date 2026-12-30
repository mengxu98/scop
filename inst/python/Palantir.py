from log_message import log_message


def Palantir(
    adata=None,
    h5ad=None,
    group_by=None,
    palette=None,
    linear_reduction=None,
    nonlinear_reduction=None,
    basis=None,
    n_pcs=30,
    n_neighbors=30,
    dm_n_components=10,
    dm_alpha=0,
    dm_n_eigs=None,
    early_group=None,
    terminal_groups=None,
    early_cell=None,
    terminal_cells=None,
    num_waypoints=1200,
    scale_components=True,
    use_early_cell_as_start=False,
    adjust_early_cell=False,
    adjust_terminal_cells=False,
    max_iterations=25,
    magic_impute=False,
    magic_layer="MAGIC_imputed_data",
    n_jobs=1,
    point_size=20,
    show_plot=True,
    dpi=300,
    save=False,
    plot_format="pdf",
    dirpath="./",
    fileprefix="",
    verbose=True,
    legend_loc="on data",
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
    import statistics
    from math import hypot
    import sys
    import importlib.abc

    class BlockTensorflowForUmap(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname == "tensorflow" or fullname.startswith("tensorflow."):
                raise ImportError("blocked tensorflow for non-parametric umap")
            return None

    tensorflow_blocker = BlockTensorflowForUmap()
    sys.meta_path.insert(0, tensorflow_blocker)
    try:
        import umap  # noqa: F401
    finally:
        if tensorflow_blocker in sys.meta_path:
            sys.meta_path.remove(tensorflow_blocker)

    import scanpy as sc
    import numpy as np
    import pandas as pd
    import palantir

    import warnings

    warnings.simplefilter("ignore", category=UserWarning)
    warnings.simplefilter("ignore", category=FutureWarning)
    warnings.simplefilter("ignore", category=DeprecationWarning)

    def as_list(value):
        if value is None:
            return None
        if isinstance(value, (str, bytes)):
            return [value]
        try:
            return list(value)
        except TypeError:
            return [value]

    prevdir = os.getcwd()
    expanded_path = os.path.expanduser(dirpath)
    os.makedirs(expanded_path, exist_ok=True)
    os.chdir(expanded_path)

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
            log_message("adata or h5ad must be provided", message_type="error")
            exit()

        if adata is None:
            adata = sc.read(h5ad)

        if group_by is None and (
            early_group is not None or terminal_groups is not None
        ):
            log_message("{.arg group_by} must be provided", message_type="error")
            exit()

        if linear_reduction is None and nonlinear_reduction is None:
            log_message(
                "{.arg linear_reduction} or {.arg nonlinear_reduction} must be provided at least one",
                message_type="error",
            )
            exit()


        if basis is None:
            if nonlinear_reduction is not None:
                basis = nonlinear_reduction
            else:
                basis = linear_reduction

        if point_size is None:
            point_size = min(100000 / adata.shape[0], 20)

        if early_group is not None and early_cell is None:
            early_groups = as_list(early_group)
            early_group_mask = adata.obs[group_by].isin(early_groups)
            if not early_group_mask.any():
                log_message(
                    "{.arg early_group} has no matching cells",
                    message_type="error",
                    verbose=verbose,
                )
                exit()
            cell = adata.obs[group_by].index.values[early_group_mask]
            early_group_cell = adata.obsm[basis][early_group_mask,][:, [0, 1]]
            x = statistics.median(early_group_cell[:, 0])
            y = statistics.median(early_group_cell[:, 1])
            diff = np.array((x - early_group_cell[:, 0], y - early_group_cell[:, 1]))
            dist = []
            for i in range(diff.shape[1]):
                dist.append(hypot(diff[0, i], diff[1, i]))

            early_cell = cell[dist.index(min(dist))]

        if early_cell is None:
            log_message("{.arg early_cell} must be provided", message_type="error")
            exit()
        else:
            log_message(
                "{.arg early_cell}: {.val {early_cell}}",
                message_type="info",
                verbose=verbose,
            )

        terminal_cells_dict = dict()
        if terminal_groups is not None and terminal_cells is None:
            terminal_groups = as_list(terminal_groups)
            for n in range(len(terminal_groups)):
                terminal_group = terminal_groups[n]
                terminal_group_label = str(terminal_group)
                terminal_group_mask = adata.obs[group_by] == terminal_group
                if not terminal_group_mask.any():
                    log_message(
                        "{.arg terminal_groups} contains a group with no matching cells: "
                        + terminal_group_label,
                        message_type="error",
                        verbose=verbose,
                    )
                    exit()
                cell = adata.obs[group_by].index.values[
                    terminal_group_mask
                ]
                terminal_group_cell = adata.obsm[basis][
                    terminal_group_mask,
                ][:, [0, 1]]
                x = statistics.median(terminal_group_cell[:, 0])
                y = statistics.median(terminal_group_cell[:, 1])
                diff = np.array(
                    (x - terminal_group_cell[:, 0], y - terminal_group_cell[:, 1])
                )
                dist = []
                for i in range(diff.shape[1]):
                    dist.append(hypot(diff[0, i], diff[1, i]))
                terminal_cells_dict[cell[dist.index(min(dist))]] = (
                    terminal_group_label.replace(" ", ".") + "_diff_potential"
                )

            terminal_cells = list(terminal_cells_dict.keys())

        terminal_cells = as_list(terminal_cells)

        if terminal_cells is None:
            log_message(
                "{.arg terminal_cells}: None", message_type="info", verbose=verbose
            )
        else:
            log_message(
                "{.arg terminal_cells}: {.val {terminal_cells}}",
                message_type="info",
                verbose=verbose,
            )

        pca_projections = pd.DataFrame(
            adata.obsm[linear_reduction][:, :n_pcs], index=adata.obs_names
        )
        log_message("Running diffusion maps", message_type="info", verbose=verbose)
        dm_res = palantir.utils.run_diffusion_maps(
            pca_projections,
            n_components=dm_n_components,
            knn=n_neighbors,
            alpha=dm_alpha,
        )
        ms_data = palantir.utils.determine_multiscale_space(dm_res, n_eigs=dm_n_eigs)
        if magic_impute:
            palantir.utils.run_magic_imputation(
                adata,
                dm_res,
                imputation_key=magic_layer,
                n_jobs=n_jobs,
            )
            if magic_layer not in adata.layers:
                raise RuntimeError(
                    f"Palantir did not create the requested MAGIC layer {magic_layer!r}"
                )
        log_message("Running palantir", message_type="info", verbose=verbose)
        pr_res = palantir.core.run_palantir(
            data=ms_data,
            early_cell=early_cell,
            terminal_states=terminal_cells,
            knn=n_neighbors,
            num_waypoints=num_waypoints,
            scale_components=scale_components,
            use_early_cell_as_start=use_early_cell_as_start,
            max_iterations=max_iterations,
            n_jobs=n_jobs,
        )

        if adjust_early_cell is True or adjust_terminal_cells is True:
            if adjust_early_cell is True:
                early_cell_group = adata.obs[group_by][early_cell]
                cells = adata.obs[group_by].index.values[
                    adata.obs[group_by] == early_cell_group
                ]
                early_cell = pr_res.pseudotime[cells].index.values[
                    pr_res.pseudotime[cells] == min(pr_res.pseudotime[cells])
                ][0]
            if adjust_terminal_cells is True:
                terminal_cells_dict = dict()
                for n in range(len(terminal_cells)):
                    terminal_cell = terminal_cells[n]
                    terminal_cell_group = adata.obs[group_by][terminal_cell]
                    cells = adata.obs[group_by].index.values[
                        adata.obs[group_by] == terminal_cell_group
                    ]
                    terminal_cells_dict[
                        pr_res.pseudotime[cells].index.values[
                            pr_res.pseudotime[cells] == max(pr_res.pseudotime[cells])
                        ][0]
                    ] = terminal_cell_group.replace(" ", ".") + "_diff_potential"
                terminal_cells = list(terminal_cells_dict.keys())

            pr_res = palantir.core.run_palantir(
                data=ms_data,
                early_cell=early_cell,
                terminal_states=terminal_cells,
                knn=n_neighbors,
                num_waypoints=num_waypoints,
                scale_components=scale_components,
                use_early_cell_as_start=use_early_cell_as_start,
                max_iterations=max_iterations,
                n_jobs=n_jobs,
            )

        adata.obsm["palantir_dm"] = dm_res["T"].toarray()
        adata.uns["dm_kernel"] = dm_res["kernel"]
        if len(terminal_cells_dict) > 0:
            pr_res.branch_probs = pr_res.branch_probs.rename(
                columns=terminal_cells_dict
            )
        adata.uns["scop_palantir_parameters"] = {
            "early_cell": str(early_cell),
            "actual_start_cell": str(pr_res.waypoints[0]),
            "terminal_cells": [str(x) for x in (terminal_cells or [])],
            "terminal_groups": [str(x) for x in (terminal_groups or [])],
            "branch_names": [str(x) for x in pr_res.branch_probs.columns],
            "magic_impute": bool(magic_impute),
            "magic_layer": str(magic_layer) if magic_impute else None,
            "versions": {
                "palantir": str(getattr(palantir, "__version__", "unknown")),
                "scanpy": str(getattr(sc, "__version__", "unknown")),
            },
        }
        for term in np.append(
            pr_res.branch_probs.columns.values,
            np.array(["palantir_pseudotime", "palantir_diff_potential"]),
        ):
            if term in adata.obs.columns:
                adata.obs.drop(term, axis=1, inplace=True)
        adata.obs = adata.obs.join(pr_res.pseudotime.to_frame("palantir_pseudotime"))
        adata.obs = adata.obs.join(pr_res.entropy.to_frame("palantir_diff_potential"))
        adata.obs = adata.obs.join(pr_res.branch_probs)

        plot_format = plot_format if plot_format in ["png", "pdf", "svg"] else "pdf"

        def save_embedding(color, suffix, **kwargs):
            fig = sc.pl.embedding(
                adata,
                basis=basis,
                color=color,
                size=point_size,
                show=False,
                return_fig=True,
                **kwargs,
            )
            if save:
                filename = ".".join(filter(None, [fileprefix, suffix + "." + plot_format]))
                fig.savefig("./" + filename, dpi=dpi, bbox_inches="tight")
            if show_plot:
                plt.show()
            plt.close(fig)

        save_embedding("palantir_pseudotime", "palantir_pseudotime")
        save_embedding("palantir_diff_potential", "palantir_diff_potential")
        save_embedding(pr_res.branch_probs.columns.values, "palantir_probs")

        if group_by is not None:
            save_embedding(
                group_by,
                "palantir_group_by",
                palette=palette,
                legend_loc=legend_loc,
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
