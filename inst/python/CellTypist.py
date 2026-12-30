from log_message import log_message


def CellTypist(
    adata=None,
    h5ad=None,
    model="Immune_All_Low.pkl",
    mode="best match",
    p_thres=0.5,
    majority_voting=False,
    over_clustering=None,
    min_prop=0,
    use_GPU=False,
    insert_labels=True,
    insert_conf=True,
    insert_conf_by="predicted_labels",
    insert_prob=False,
    insert_decision=False,
    prefix="",
    return_obs=False,
    verbose=True,
    return_assignment=False,
):
    """
    Run CellTypist cell type annotation.

    Parameters
    ----------
    adata : AnnData
        AnnData object (required if h5ad is not provided).
    h5ad : str
        Path to h5ad file (optional).
    model : str
        Model name or path. Default is 'Immune_All_Low.pkl'.
        Supports three formats:
        1. Model name (e.g., 'Immune_All_Low.pkl'): automatically searched in ~/.celltypist/data/models/
        2. Full path (contains '/'): use the provided path directly
        3. None: use default model via celltypist.models.get_default_model()
    mode : str
        Prediction mode: 'best match' or 'prob match'. Default is 'best match'.
    p_thres : float
        Probability threshold for 'prob match' mode. Default is 0.5.
    majority_voting : bool
        Whether to use majority voting. Default is False.
    over_clustering : str, list, or None
        Over-clustering result. Can be:
        - String: column name in adata.obs
        - List/array: over-clustering labels
        - None: use heuristic over-clustering
    min_prop : float
        Minimum proportion for majority voting. Default is 0.
    use_GPU : bool
        Whether to use GPU for over-clustering. Default is False.
    insert_labels : bool
        Whether to insert predicted labels into AnnData. Default is True.
    insert_conf : bool
        Whether to insert confidence scores. Default is True.
    insert_conf_by : str
        Which prediction type to base confidence on. Default is 'predicted_labels'.
    insert_prob : bool
        Whether to insert probability matrix. Default is False.
    insert_decision : bool
        Whether to insert decision matrix. Default is False.
    prefix : str
        Prefix for inserted columns. Default is empty string.
    return_obs : bool
        Whether to return only ``adata.obs`` after inserting predictions.
        Default is False.
    verbose : bool
        Whether to show detailed information. Default is True.

    Returns
    -------
    AnnData
        AnnData object with CellTypist predictions inserted.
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

        configure_apple_silicon_env(
            scanpy_settings=True,
            scanpy_verbosity=True,
            numba_threading=True,
            numba_disable_jit=True,
            configure_numba_runtime=True,
            numba_runtime_optional=True,
            verbose=verbose,
        )

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        log_message(
            "matplotlib setup failed: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )
        plt = None

    try:
        import celltypist
        from celltypist import models
    except ImportError as e:
        log_message(
            "{.pkg celltypist} import failed: {.val {e}}",
            message_type="error",
            verbose=verbose,
        )
        raise

    import warnings

    warnings.simplefilter("ignore", category=UserWarning)
    warnings.simplefilter("ignore", category=FutureWarning)
    warnings.simplefilter("ignore", category=DeprecationWarning)

    try:
        if adata is None and h5ad is None:
            log_message(
                "{.arg adata} or {.arg h5ad} must be provided",
                message_type="error",
                verbose=verbose,
            )
            return None

        if adata is None:
            import scanpy as sc

            adata = sc.read(h5ad)

        import numpy as np
        import scanpy as sc

        needs_preprocessing = False

        if adata.X is not None:
            sample_size = min(100, adata.n_obs)
            try:
                if hasattr(adata.X, "toarray"):
                    sample_data = adata.X[:sample_size].toarray()
                else:
                    sample_data = adata.X[:sample_size]

                min_val = float(np.min(sample_data))
                max_val = float(np.max(sample_data))

                if min_val < 0 or max_val > 9.22:
                    needs_preprocessing = True
                    log_message(
                        "Data format invalid for CellTypist (min={.val {format(min_val, '.2f')}}, max={.val {format(max_val, '.2f')}}). Will attempt to preprocess...",
                        message_type="warning",
                        verbose=verbose,
                    )
            except Exception as e:
                log_message(
                    "Could not check data format: {.val {e}}. Attempting preprocessing...",
                    message_type="warning",
                    verbose=verbose,
                )
                needs_preprocessing = True

        if needs_preprocessing:
            log_message(
                "Preprocessing data for CellTypist (normalize to 10000 counts per cell and log1p transform)...",
                message_type="info",
                verbose=verbose,
            )

            if adata.raw is not None:
                log_message(
                    "Using .raw data for preprocessing",
                    message_type="info",
                    verbose=verbose,
                )
                adata = adata.raw.to_adata()
            elif adata.X is not None:
                try:
                    if hasattr(adata.X, "toarray"):
                        sample_check = adata.X[: min(10, adata.n_obs)].toarray()
                    else:
                        sample_check = adata.X[: min(10, adata.n_obs)]

                    if np.all(sample_check >= 0) and np.max(sample_check) > 20:
                        adata.raw = adata.copy()
                        log_message(
                            "Detected raw counts in .X, storing in .raw",
                            message_type="info",
                            verbose=verbose,
                        )
                except:
                    pass

            sc.pp.normalize_total(adata, target_sum=1e4, inplace=True)
            sc.pp.log1p(adata)

        if model is None:
            model = models.get_default_model()
            log_message(
                "Using default model: {.val {model}}",
                message_type="info",
                verbose=verbose,
            )
        elif "/" not in model:
            try:
                all_models = models.get_all_models()
                if model in all_models:
                    model = models.get_model_path(model)
                    log_message(
                        "Using model: {.val {model}}",
                        message_type="info",
                        verbose=verbose,
                    )
                else:
                    log_message(
                        "Model {.val {model}} not found in downloaded models. Will try to use as path or download if needed.",
                        message_type="warning",
                        verbose=verbose,
                    )
            except Exception as e:
                log_message(
                    "Could not check model list: {.val {e}}. Using model as provided.",
                    message_type="warning",
                    verbose=verbose,
                )

        over_clustering_value = None
        if over_clustering is not None:
            if isinstance(over_clustering, str):
                if over_clustering in adata.obs.columns:
                    over_clustering_value = adata.obs[over_clustering].values
                else:
                    log_message(
                        "{.val {over_clustering}} not found in adata.obs. Will use heuristic over-clustering.",
                        message_type="warning",
                        verbose=verbose,
                    )
            else:
                over_clustering_value = over_clustering

        if majority_voting and over_clustering_value is None:
            has_neighbors_uns = isinstance(adata.uns.get("neighbors"), dict)
            has_graph_in_obsp = (
                "connectivities" in adata.obsp and "distances" in adata.obsp
            )

            if not has_neighbors_uns:
                if has_graph_in_obsp:
                    adata.uns["neighbors"] = {
                        "connectivities_key": "connectivities",
                        "distances_key": "distances",
                        "params": {
                            "method": "umap",
                            "metric": "euclidean",
                        },
                    }
                    log_message(
                        "Added missing {.field adata.uns['neighbors']} from existing graph in {.field adata.obsp} for majority voting.",
                        message_type="info",
                        verbose=verbose,
                    )
                else:
                    log_message(
                        "No precomputed neighbors graph found; computing neighbors for CellTypist majority voting...",
                        message_type="info",
                        verbose=verbose,
                    )
                    sc.pp.neighbors(adata, n_neighbors=15)

        log_message("Running {.pkg CellTypist} annotation...", verbose=verbose)

        predictions = celltypist.annotate(
            filename=adata,
            model=model,
            mode=mode,
            p_thres=p_thres,
            majority_voting=majority_voting,
            over_clustering=over_clustering_value,
            min_prop=min_prop,
            use_GPU=use_GPU,
        )

        adata = predictions.to_adata(
            insert_labels=insert_labels,
            insert_conf=insert_conf,
            insert_conf_by=insert_conf_by,
            insert_decision=insert_decision,
            insert_prob=insert_prob,
            prefix=prefix,
        )

        log_message(
            "CellTypist annotation completed successfully",
            message_type="success",
            verbose=verbose,
        )

        result = adata.obs if return_obs else adata
        if return_assignment:
            frame = predictions.predicted_labels
            assigned = frame["predicted_labels"].notna()
            if mode == "prob match":
                assigned &= (predictions.probability_matrix > p_thres).any(axis=1)
            if majority_voting and "majority_voting" in frame:
                groups = frame["over_clustering"]
                labels = frame["predicted_labels"]
                counts = labels.groupby([groups, labels], observed=True).transform("size")
                support = counts.groupby(groups, observed=True).transform("max")
                size = labels.groupby(groups, observed=True).transform("size")
                voters = assigned & (labels.astype(str) == frame["majority_voting"].astype(str))
                assigned = voters.groupby(groups, observed=True).transform("any") & (support >= min_prop * size)
            return [result, assigned.to_numpy(dtype=bool), frame.index.to_numpy(dtype=str)]
        return result

    except Exception as e:
        log_message(
            "CellTypist annotation failed: {.val {e}}",
            message_type="error",
            verbose=verbose,
        )
        raise
