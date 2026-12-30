from log_message import log_message


def TrainCellTypist(
    adata=None,
    h5ad=None,
    labels=None,
    genes=None,
    transpose_input=False,
    with_mean=True,
    check_expression=True,
    C=1.0,
    solver=None,
    max_iter=None,
    n_jobs=1,
    use_SGD=False,
    alpha=0.0001,
    use_GPU=False,
    mini_batch=False,
    batch_number=100,
    batch_size=1000,
    epochs=10,
    balance_cell_type=False,
    feature_selection=False,
    top_genes=300,
    date="",
    details="",
    url="",
    source="",
    version="",
    model_path=None,
    return_model=False,
    verbose=True,
):
    """
    Train a CellTypist model.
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
            verbose=verbose,
        )

    try:
        import celltypist
        import scanpy as sc
    except ImportError as e:
        log_message(
            "{.pkg celltypist} import failed: {.val {e}}",
            message_type="error",
            verbose=verbose,
        )
        raise

    if adata is None and h5ad is None:
        raise ValueError("One of `adata` or `h5ad` must be provided")

    if adata is None:
        adata = sc.read(h5ad)

    train_labels = labels
    if isinstance(labels, str):
        if labels not in adata.obs.columns:
            raise ValueError(f"labels column '{labels}' not found in adata.obs")
        train_labels = labels
    elif labels is None:
        raise ValueError("`labels` must be provided")

    log_message(
        "Training {.pkg CellTypist} model...",
        message_type="running",
        verbose=verbose,
    )

    kwargs = dict(
        X=adata,
        labels=train_labels,
        genes=genes,
        transpose_input=transpose_input,
        with_mean=with_mean,
        check_expression=check_expression,
        C=C,
        n_jobs=n_jobs,
        use_SGD=use_SGD,
        alpha=alpha,
        use_GPU=use_GPU,
        mini_batch=mini_batch,
        batch_number=batch_number,
        batch_size=batch_size,
        epochs=epochs,
        balance_cell_type=balance_cell_type,
        feature_selection=feature_selection,
        top_genes=top_genes,
        date=date,
        details=details,
        url=url,
        source=source,
        version=version,
    )

    if solver is not None:
        kwargs["solver"] = solver
    if max_iter is not None:
        kwargs["max_iter"] = max_iter

    model = celltypist.train(**kwargs)

    saved_path = None
    if model_path:
        model.write(model_path)
        saved_path = os.path.expanduser(model_path)
        log_message(
            "Saved {.pkg CellTypist} model to {.file {%s}}" % saved_path,
            message_type="success",
            verbose=verbose,
        )

    if return_model:
        return model

    cell_types = []
    features = []
    description = None
    try:
        cell_types = list(model.cell_types)
    except Exception:
        pass
    try:
        features = list(model.features)
    except Exception:
        pass
    try:
        description = model.description
    except Exception:
        pass

    return {
        "model_path": saved_path,
        "cell_types": cell_types,
        "n_cell_types": len(cell_types),
        "n_features": len(features),
        "description": description,
    }
