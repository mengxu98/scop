from log_message import log_message


def _compute_moments(adata, n_pcs, n_neighbors, use_rep, verbose):
    import scanpy as sc
    from scipy import sparse

    log_message(
        "Computing {.pkg scvelo} moments with the fallback implementation...",
        message_type="warning",
        verbose=verbose,
    )
    sc.pp.neighbors(
        adata, n_pcs=n_pcs, n_neighbors=n_neighbors, use_rep=use_rep
    )

    connectivities = adata.obsp["connectivities"]
    if sparse.issparse(adata.layers["spliced"]):
        Ms = connectivities @ adata.layers["spliced"]
        Mu = connectivities @ adata.layers["unspliced"]
    else:
        Ms = connectivities @ sparse.csr_matrix(adata.layers["spliced"])
        Mu = connectivities @ sparse.csr_matrix(adata.layers["unspliced"])

    adata.layers["Ms"] = Ms
    adata.layers["Mu"] = Mu


def SCVELO(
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
    filter_genes=True,
    min_counts=3,
    min_counts_u=3,
    normalize_per_cell=True,
    log_transform=True,
    use_raw=False,
    diff_kinetics=False,
    stream_smooth=None,
    stream_density=2,
    arrow_length=5,
    arrow_size=5,
    arrow_density=0.5,
    denoise=False,
    denoise_topn=3,
    kinetics=False,
    kinetics_topn=100,
    calculate_velocity_genes=False,
    compute_velocity_confidence=True,
    compute_terminal_states=True,
    compute_pseudotime=True,
    compute_paga=True,
    top_n=6,
    n_jobs=1,
    show_plot=True,
    save_plot=False,
    plot_format="png",
    plot_dpi=600,
    plot_prefix="scvelo",
    dirpath="./scvelo",
    save=False,
    dpi=300,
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

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scvelo as scv
    import scanpy as sc
    import numpy as np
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
    else:
        sc.settings.figdir = "."
    sc.settings.file_format_figs = plot_format
    sc.settings.autosave = save_plot

    log_message(
        "Starting {.pkg scVelo} analysis...", message_type="running", verbose=verbose
    )
    try:
        if adata is None and h5ad is None:
            raise ValueError("Either {.arg adata} or {.arg h5ad} must be provided")

        if adata is None:
            adata = scv.read(h5ad)

        if group_by is None:
            raise ValueError("{.arg group_by} must be provided")

        if linear_reduction is None and nonlinear_reduction is None:
            raise ValueError(
                "At least one of {.arg linear_reduction} or {.arg nonlinear_reduction} must be provided"
            )

        if basis is None:
            if nonlinear_reduction is not None:
                if nonlinear_reduction in adata.obsm:
                    basis = nonlinear_reduction
                else:
                    log_message(
                        "{.val {nonlinear_reduction}} not found in adata.obsm. Available keys: {.val {list(adata.obsm.keys())}}",
                        message_type="error",
                        verbose=verbose,
                    )
                    raise ValueError(
                        f"nonlinear_reduction '{nonlinear_reduction}' not found in adata.obsm"
                    )
            else:
                if linear_reduction in adata.obsm:
                    basis = linear_reduction
                else:
                    log_message(
                        "{.val {linear_reduction}} not found in adata.obsm. Available keys: {.val {list(adata.obsm.keys())}}",
                        message_type="error",
                        verbose=verbose,
                    )
                    raise ValueError(
                        f"linear_reduction '{linear_reduction}' not found in adata.obsm"
                    )

        if basis not in adata.obsm:
            log_message(
                "basis {.val {basis}} not found in adata.obsm. Available keys: {.val {list(adata.obsm.keys())}}",
                message_type="error",
                verbose=verbose,
            )
            if linear_reduction in adata.obsm:
                adata.obsm["basis"] = adata.obsm[linear_reduction][:, 0:2]

                basis = "basis"
            else:
                raise ValueError(
                    f"Cannot find suitable basis. Available obsm keys: {list(adata.obsm.keys())}"
                )

        log_message("Using basis: {.val {basis}}", message_type="info", verbose=verbose)
        log_message(
            "Available embeddings in adata.obsm: {.val {list(adata.obsm.keys())}}",
            message_type="info",
            verbose=verbose,
        )

        adata.obs[group_by] = adata.obs[group_by].astype("category")

        missing_layers = [
            layer for layer in ("spliced", "unspliced") if layer not in adata.layers
        ]
        if len(missing_layers) > 0:
            log_message(
                "The {.cls AnnData} object has no {.val {missing_layers}} layer(s), so {.pkg scVelo} cannot estimate velocity. Available layers: {.val {list(adata.layers.keys())}}. Convert the object with {.fn srt_to_adata}/{.fn RunSCVELO} and {.arg assay_y} = c('spliced', 'unspliced'), which also accepts these matrices stored as layers of {.arg assay_x}",
                message_type="error",
                verbose=verbose,
            )

        log_message("Starting preprocessing", message_type="running", verbose=verbose)

        if filter_genes:
            log_message("Filtering genes...", message_type="info", verbose=verbose)
            scv.pp.filter_genes(adata, min_counts=min_counts)
            scv.pp.filter_genes(adata, min_counts_u=min_counts_u)

        if normalize_per_cell:
            log_message("Normalizing per cell...", message_type="info", verbose=verbose)
            scv.pp.normalize_per_cell(adata)

        if log_transform:
            log_message("Log transforming...", message_type="info", verbose=verbose)
            sc.pp.log1p(adata)

        if magic_impute:
            log_message(
                "Performing {.pkg magic-impute} imputation...",
                message_type="info",
                verbose=verbose,
            )
            try:
                import magic

                magic_operator = magic.MAGIC(knn=knn, t=t, random_state=42)
                adata.layers["spliced_raw"] = adata.layers["spliced"].copy()
                adata.layers["unspliced_raw"] = adata.layers["unspliced"].copy()
                adata.layers["spliced"] = magic_operator.fit_transform(
                    adata.layers["spliced"]
                )
                adata.layers["unspliced"] = magic_operator.transform(
                    adata.layers["unspliced"]
                )
            except ImportError:
                log_message(
                    "{.pkg magic-impute} not installed. Skipping imputation",
                    message_type="warning",
                    verbose=verbose,
                )

        log_message(
            "Computing {.pkg scvelo} neighbors and moments...",
            message_type="info",
            verbose=verbose,
        )

        use_rep = None
        if linear_reduction in adata.obsm:
            rep_dims = adata.obsm[linear_reduction].shape[1]
            if rep_dims >= n_pcs:
                use_rep = linear_reduction
                log_message(
                    "Using {.val {linear_reduction}} with {.val {rep_dims}} dimensions",
                    message_type="info",
                    verbose=verbose,
                )
            else:
                log_message(
                    "{.val {linear_reduction}} has only {.val {rep_dims}} dimensions, need {.val {n_pcs}}",
                    message_type="warning",
                    verbose=verbose,
                )

        if use_rep is None:
            pca_candidates = [
                key
                for key in adata.obsm.keys()
                if "pca" in key.lower() and "umap" not in key.lower()
            ]
            for candidate in pca_candidates:
                rep_dims = adata.obsm[candidate].shape[1]
                if rep_dims >= n_pcs:
                    use_rep = candidate
                    log_message(
                        "Using PCA representation {.val {candidate}} with {.val {rep_dims}} dimensions",
                        message_type="info",
                        verbose=verbose,
                    )
                    break

        if use_rep is None:
            max_dims = 0
            for key in adata.obsm.keys():
                if "pca" in key.lower() and "umap" not in key.lower():
                    dims = adata.obsm[key].shape[1]
                    if dims > max_dims:
                        max_dims = dims
                        use_rep = key

            if use_rep and max_dims > 0:
                n_pcs = min(n_pcs, max_dims)
                log_message(
                    "Reducing {.arg n_pcs} to {.val {n_pcs}} to match available dimensions in {.val {use_rep}}",
                    message_type="info",
                    verbose=verbose,
                )
            else:
                use_rep = None
                n_pcs = min(n_pcs, adata.X.shape[1])
                log_message(
                    "Using raw data with {.arg n_pcs}={.val {n_pcs}}",
                    message_type="info",
                    verbose=verbose,
                )

        try:
            scv.pp.moments(adata, n_pcs=n_pcs, n_neighbors=n_neighbors, use_rep=use_rep)
        except Exception as e:
            log_message(
                "{.pkg scvelo} moments failed ({.val {e}}), using manual computation...",
                message_type="warning",
                verbose=verbose,
            )

        if "Ms" not in adata.layers or "Mu" not in adata.layers:
            _compute_moments(adata, n_pcs, n_neighbors, use_rep, verbose)

        log_message(
            "Starting {.pkg velocity} estimation",
            message_type="running",
            verbose=verbose,
        )

        for m in mode:
            log_message(
                "Processing mode: {.val {m}}", message_type="info", verbose=verbose
            )

            if m == "dynamical":
                log_message(
                    "Performing {.pkg velocity} dynamical modeling...",
                    message_type="info",
                    verbose=verbose,
                )
                selection_key = f"{fitting_by}_genes"
                if selection_key in adata.var and adata.var[selection_key].any():
                    scv.tl.recover_dynamics(
                        adata, var_names=selection_key, use_raw=use_raw, n_jobs=n_jobs
                    )
                else:
                    scv.tl.recover_dynamics(
                        adata, use_raw=use_raw, n_jobs=n_jobs
                    )
                if "fit_alpha" not in adata.var or not adata.var["fit_alpha"].notna().any():
                    raise ValueError("scVelo fitted no genes for dynamical velocity")

            log_message(
                "Computing {.pkg velocity} {.val {m}} velocity...",
                message_type="info",
                verbose=verbose,
            )
            scv.tl.velocity(adata, vkey=m, mode=m, diff_kinetics=diff_kinetics)
            adata.layers["velocity"] = adata.layers[m]
            adata.uns["velocity_params"] = adata.uns[f"{m}_params"]
            if f"{m}_u" in adata.layers:
                adata.layers["velocity_u"] = adata.layers[f"{m}_u"]
            if f"variance_{m}" in adata.layers:
                adata.layers["variance_velocity"] = adata.layers[f"variance_{m}"]
            for key in ("gamma", "beta", "offset", "offset2", "r2", "genes", "qreg_ratio"):
                source = f"{m}_{key}"
                if source in adata.var:
                    adata.var[f"velocity_{key}"] = adata.var[source]

            log_message(
                "Computing {.pkg velocity} {.val {m}} graph...",
                message_type="info",
                verbose=verbose,
            )
            scv.tl.velocity_graph(adata, vkey=m, n_neighbors=n_neighbors, n_jobs=n_jobs)

            log_message(
                "Downstream analysis for {.pkg velocity} {.val {m}}",
                message_type="running",
                verbose=verbose,
            )

            log_message(
                "Computing {.pkg velocity} embedding...",
                message_type="info",
                verbose=verbose,
            )
            if basis not in adata.obsm:
                log_message(
                    "Basis {.val {basis}} not found in adata.obsm. Available keys: {.val {list(adata.obsm.keys())}}",
                    message_type="error",
                    verbose=verbose,
                )
                raise ValueError(
                    f"Basis '{basis}' not found in adata.obsm. Available keys: {list(adata.obsm.keys())}"
                )

            basis_embedding = adata.obsm[basis]
            if basis_embedding.shape[1] < 2:
                log_message(
                    "Basis {.val {basis}} has only {.val {basis_embedding.shape[1]}} dimensions, need at least 2 for velocity embedding",
                    message_type="error",
                    verbose=verbose,
                )
                raise ValueError(
                    f"Basis '{basis}' must have at least 2 dimensions for velocity embedding"
                )

            x_basis_key = f"X_{basis}"
            if x_basis_key not in adata.obsm:
                adata.obsm[x_basis_key] = basis_embedding
                log_message(
                    "Created {.val {x_basis_key}} in adata.obsm for scvelo compatibility",
                    message_type="info",
                    verbose=verbose,
                )

            scv.tl.velocity_embedding(adata, basis=basis, vkey=m)

            if compute_velocity_confidence:
                log_message(
                    "Computing {.pkg velocity} confidence...",
                    message_type="info",
                    verbose=verbose,
                )
                try:
                    scv.tl.velocity_confidence(adata, vkey=m)
                except Exception as e:
                    log_message(
                        "velocity confidence failed ({.val {e}}), using default values",
                        message_type="warning",
                        verbose=verbose,
                    )
                    n_obs = adata.n_obs
                    adata.obs[m + "_length"] = np.ones(n_obs) * 0.5
                    adata.obs[m + "_confidence"] = np.ones(n_obs) * 0.5

            if compute_terminal_states:
                log_message(
                    "Computing terminal states...", message_type="info", verbose=verbose
                )
                try:
                    scv.tl.terminal_states(adata, vkey=m)
                    for term in ["root_cells", "end_points"]:
                        if term in adata.obs.columns:
                            adata.obs[m + "_" + term] = adata.obs[term]
                            adata.obs.drop(term, axis=1, inplace=True)
                except Exception as e:
                    log_message(
                        "Terminal states computation failed: {.val {e}}",
                        message_type="warning",
                        verbose=verbose,
                    )

            if compute_pseudotime:
                log_message(
                    "Computing {.pkg velocity} pseudotime...",
                    message_type="info",
                    verbose=verbose,
                )
                try:
                    root_key = (
                        m + "_root_cells"
                        if (m + "_root_cells") in adata.obs.columns
                        else None
                    )
                    end_key = (
                        m + "_end_points"
                        if (m + "_end_points") in adata.obs.columns
                        else None
                    )
                    scv.tl.velocity_pseudotime(
                        adata, vkey=m, root_key=root_key, end_key=end_key
                    )
                except Exception as e:
                    log_message(
                        "Pseudotime computation failed: {.val {e}}",
                        message_type="warning",
                        verbose=verbose,
                    )

            if compute_paga:
                log_message(
                    "Computing {.pkg PAGA}...", message_type="info", verbose=verbose
                )
                try:
                    if "neighbors" not in adata.uns:
                        adata.uns["neighbors"] = {}
                    adata.uns["neighbors"]["distances"] = adata.obsp["distances"]
                    adata.uns["neighbors"]["connectivities"] = adata.obsp[
                        "connectivities"
                    ]

                    if m + "_graph" in adata.uns:
                        adata.uns["velocity_graph"] = adata.uns[m + "_graph"]

                    adata.obs[group_by] = adata.obs[group_by].astype(dtype="category")

                    sc.tl.paga(adata, groups=group_by, use_rna_velocity=True)
                except Exception as e:
                    log_message(
                        "{.pkg PAGA} computation failed ({.val {e}})",
                        message_type="warning",
                        verbose=verbose,
                    )

            if calculate_velocity_genes:
                log_message(
                    "Ranking {.pkg velocity} genes...",
                    message_type="info",
                    verbose=verbose,
                )
                try:
                    if m != "dynamical":
                        scv.tl.rank_velocity_genes(adata, vkey=m, groupby=group_by)
                        if "spearmans_score" in adata.var.columns:
                            adata.var[m + "_score"] = adata.var["spearmans_score"]
                    else:
                        scv.tl.rank_dynamical_genes(adata, groupby=group_by)
                except Exception as e:
                    log_message(
                        "{.pkg velocity} genes ranking failed ({.val {e}})",
                        message_type="warning",
                        verbose=verbose,
                    )

            if show_plot:
                log_message(
                    "Generating plots for {.pkg {m}}...",
                    message_type="info",
                    verbose=verbose,
                )

                groups = (
                    adata.obs[group_by].cat.categories
                    if hasattr(adata.obs[group_by], "cat")
                    else adata.obs[group_by].unique()
                )
                if palette is None:
                    palette = dict(
                        zip(groups, plt.cm.tab10(np.linspace(0, 1, len(groups))))
                    )

                def get_scvelo_save_path(name):
                    if save_plot:
                        ext = (
                            plot_format
                            if plot_format in ["png", "pdf", "svg"]
                            else "png"
                        )
                        save_path = os.path.abspath(f"{plot_prefix}_{m}_{name}.{ext}")
                        return save_path
                    return False

                try:
                    scv.pl.velocity_embedding_stream(
                        adata,
                        vkey=m,
                        basis=basis,
                        title=f"{m} velocity",
                        color=group_by,
                        palette=palette,
                        smooth=stream_smooth,
                        density=stream_density,
                        legend_loc=legend_loc,
                        save=False,
                        show=show_plot,
                        dpi=plot_dpi,
                    )
                    if save_plot:
                        save_path = get_scvelo_save_path("stream")
                        try:
                            plt.savefig(save_path, dpi=plot_dpi, bbox_inches="tight")
                        except Exception as pdf_error:
                            if os.path.exists(save_path):
                                try:
                                    os.remove(save_path)
                                except Exception:
                                    pass
                            save_path_png = save_path.replace(".pdf", ".png")
                            plt.savefig(
                                save_path_png, dpi=plot_dpi, bbox_inches="tight"
                            )
                            log_message(
                                "PDF save failed, saved as PNG instead: {.val {save_path_png}}",
                                message_type="warning",
                                verbose=verbose,
                            )
                    plt.close()
                except Exception as e:
                    log_message(
                        "Stream plot failed ({.val {e}})",
                        message_type="warning",
                        verbose=verbose,
                    )
                    if plt is not None:
                        plt.close()

                try:
                    scv.pl.velocity_embedding(
                        adata,
                        vkey=m,
                        basis=basis,
                        title=f"{m} velocity",
                        color=group_by,
                        palette=palette,
                        arrow_length=arrow_length,
                        arrow_size=arrow_size,
                        density=arrow_density,
                        linewidth=0.3,
                        legend_loc=legend_loc,
                        save=False,
                        show=show_plot,
                        dpi=plot_dpi,
                    )
                    if save_plot:
                        save_path = get_scvelo_save_path("arrow")
                        try:
                            plt.savefig(save_path, dpi=plot_dpi, bbox_inches="tight")
                        except Exception as pdf_error:
                            if os.path.exists(save_path):
                                try:
                                    os.remove(save_path)
                                except Exception:
                                    pass
                            save_path_png = save_path.replace(".pdf", ".png")
                            plt.savefig(
                                save_path_png, dpi=plot_dpi, bbox_inches="tight"
                            )
                            log_message(
                                "PDF save failed, saved as PNG instead: {.val {save_path_png}}",
                                message_type="warning",
                                verbose=verbose,
                            )
                    plt.close()
                except Exception as e:
                    log_message(
                        "Arrow plot failed ({.val {e}})",
                        message_type="warning",
                        verbose=verbose,
                    )
                    if plt is not None:
                        plt.close()

                if compute_velocity_confidence:
                    for metric in ["length", "confidence"]:
                        color_key = f"{m}_{metric}"
                        if color_key in adata.obs.columns:
                            try:
                                scv.pl.scatter(
                                    adata,
                                    basis=basis,
                                    color=color_key,
                                    title=f"{m} {metric}",
                                    cmap="viridis",
                                    legend_loc="right margin",
                                    save=get_scvelo_save_path(metric),
                                    show=show_plot,
                                )
                            except Exception as e:
                                log_message(
                                    "{.pkg {metric}} plot failed ({.val {e}})",
                                    message_type="warning",
                                    verbose=verbose,
                                )

        log_message(
            "{.pkg scVelo} analysis completed", message_type="success", verbose=verbose
        )

    except Exception as e:
        log_message(
            "Error in {.pkg scVelo} analysis: {.val {e}}",
            message_type="error",
            verbose=verbose,
        )
        raise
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

    try:
        if hasattr(adata, "_raw") and adata._raw is not None:
            if hasattr(adata._raw, "_var"):
                adata._raw._var = adata._raw._var.rename(columns={"_index": "features"})
    except Exception:
        pass

    return adata
