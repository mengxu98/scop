def CellRankTrends(
    adata,
    fate_probabilities,
    fate_columns,
    genes,
    lineage,
    time_key="palantir_pseudotime",
    n_points=200,
    norm=True,
    resolution=0.7,
    max_iter=1000,
    spline_order=3,
    n_knots=8,
    n_jobs=1,
    random_state=0,
    show_plot=False,
    save=None,
    distribution="gamma",
    link="log",
    fallback_distribution="normal",
):
    """Fit and cluster CellRank GAM trends and return plain R-friendly arrays."""
    import numpy as np
    import cellrank as cr
    from anndata import AnnData
    from matplotlib import pyplot as plt

    if lineage not in list(fate_columns):
        raise ValueError(f"Lineage {lineage!r} is not present in fate probabilities")
    genes = [str(g) for g in genes]
    missing = [g for g in genes if g not in adata.var_names]
    if missing:
        raise ValueError("Trend genes are absent from AnnData: " + ", ".join(missing[:10]))
    if time_key not in adata.obs:
        raise ValueError(f"Missing pseudotime column {time_key!r}")

    fate = np.asarray(fate_probabilities, dtype=float)
    if fate.ndim != 2 or fate.shape[0] != adata.n_obs:
        raise ValueError("Fate probabilities must be cells x lineages and match AnnData")
    lineage_names = [str(x) for x in fate_columns]
    from cellrank._utils._lineage import Lineage

    lineage_array = Lineage(fate, names=lineage_names)
    adata.obsm["to_terminal_states"] = lineage_array
    adata.obsm["lineages_fwd"] = lineage_array

    key = f"lineage_{lineage}_trend"
    model_kwargs = {
        "max_iter": int(max_iter),
        "spline_order": int(spline_order),
        "n_knots": int(n_knots),
        "distribution": distribution,
        "link": link,
    }
    dropped_genes = []
    dropped_errors = []
    first_error = None
    headless = not show_plot and save is None
    prior_result = adata.uns.get(key)
    prior_figures = set(plt.get_fignums()) if headless else set()
    try:
        model = cr.models.GAM(adata, **model_kwargs)
        distribution_used = distribution
        cr.pl.cluster_trends(
            adata,
            model=model,
            genes=genes,
            lineage=lineage,
            time_key=time_key,
            n_points=int(n_points),
            norm=bool(norm),
            recompute=True,
            random_state=int(random_state),
            n_jobs=int(n_jobs),
            backend="threading",
            clustering_kwargs={"resolution": float(resolution), "random_state": int(random_state)},
            show_progress_bar=False,
            save=save,
        )
    except Exception as trend_error:
        result = adata.uns.get(key)
        completed = (
            result is not prior_result
            and isinstance(result, AnnData)
            and result.n_obs > 0
            and result.n_vars == int(n_points)
            and result.obs_names.is_unique
            and result.obs_names.isin(genes).all()
            and "clusters" in result.obs
            and result.obs["clusters"].notna().all()
            and "x_test" in result.var
            and result.var["x_test"].dtype.kind in "fiu"
            and np.isfinite(result.var["x_test"]).all()
            and isinstance(result.X, np.ndarray)
            and result.X.dtype.kind in "fiu"
            and np.isfinite(result.X).all()
        )
        if completed and not headless:
            raise
        if not completed:
            first_error = trend_error
    finally:
        if headless:
            for number in set(plt.get_fignums()) - prior_figures:
                plt.close(number)
    if first_error is not None:
        if not fallback_distribution or fallback_distribution == distribution:
            raise first_error
        adata.uns.pop(key, None)
        dropped_genes = []
        dropped_errors = []
        distribution_used = fallback_distribution
        from sklearn.cluster import KMeans

        curves = []
        fitted_genes = []
        prediction_times = None
        for gene in genes:
            try:
                fallback_model = cr.models.GAM(
                    adata,
                    **dict(model_kwargs, distribution=fallback_distribution, link="identity")
                )
                fallback_model.prepare(
                    gene=gene,
                    lineage=lineage,
                    time_key=time_key,
                    n_test_points=int(n_points),
                )
                fallback_model.fit()
                curve = np.asarray(fallback_model.predict(), dtype=float).reshape(-1)
                if curve.size != int(n_points) or not np.all(np.isfinite(curve)):
                    raise ValueError("GAM prediction is not finite")
                times = np.asarray(fallback_model.x_test, dtype=float).reshape(-1)
                if times.size != curve.size or not np.all(np.isfinite(times)):
                    raise ValueError("GAM prediction times are missing or invalid")
                if prediction_times is None:
                    prediction_times = times
                elif not np.array_equal(times, prediction_times):
                    raise ValueError("GAM prediction times do not match the lineage grid")
                curves.append(curve)
                fitted_genes.append(gene)
            except Exception as gene_error:
                dropped_genes.append(gene)
                dropped_errors.append(f"{gene}: {type(gene_error).__name__}: {gene_error}")
        if len(curves) < 2:
            raise RuntimeError(
                "CellRank GAM could not fit at least two genes for this lineage: "
                + " | ".join(dropped_errors[:5])
            ) from first_error
        curves = np.asarray(curves, dtype=float)
        if norm:
            curves = (curves - curves.mean(axis=1, keepdims=True)) / np.maximum(
                curves.std(axis=1, keepdims=True), np.finfo(float).eps
            )
        n_clusters = min(
            len(fitted_genes),
            max(2, int(round(float(resolution) * 3))),
        )
        assignments = KMeans(
            n_clusters=n_clusters,
            random_state=int(random_state),
            n_init=10,
        ).fit_predict(curves)
        trend_adata = AnnData(curves)
        trend_adata.obs_names = fitted_genes
        trend_adata.var["x_test"] = prediction_times
        trend_adata.obs["clusters"] = assignments.astype(str)
        adata.uns[key] = trend_adata
        genes = fitted_genes
        distribution_used = f"{fallback_distribution}+kmeans"
    if key not in adata.uns:
        raise RuntimeError(f"CellRank did not create trend result {key!r}")
    trend_adata = adata.uns[key]
    trend_matrix = trend_adata.X.toarray() if hasattr(trend_adata.X, "toarray") else np.asarray(trend_adata.X)
    clusters = np.asarray(trend_adata.obs["clusters"].astype(str)).tolist()
    time_coordinates = np.asarray(
        trend_adata.var["x_test"] if "x_test" in trend_adata.var else trend_adata.var_names,
        dtype=float,
    ).reshape(-1)
    if time_coordinates.size != trend_matrix.shape[1] or not np.all(np.isfinite(time_coordinates)):
        raise ValueError("CellRank trend prediction times are missing or invalid")
    return {
        "trend_matrix": trend_matrix,
        "genes": [str(x) for x in trend_adata.obs_names],
        "time": time_coordinates.tolist(),
        "clusters": clusters,
        "lineage": str(lineage),
        "parameters": {
            "time_key": time_key,
            "n_points": int(n_points),
            "norm": bool(norm),
            "resolution": float(resolution),
            "max_iter": int(max_iter),
            "spline_order": int(spline_order),
            "n_knots": int(n_knots),
            "random_state": int(random_state),
            "distribution_requested": distribution,
            "distribution_used": distribution_used,
            "fallback_error": str(first_error) if distribution_used != distribution else None,
            "dropped_genes": dropped_genes,
            "dropped_errors": dropped_errors,
        },
    }
