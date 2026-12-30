def fit_multimap(rna, atac, params):
    import pandas as pd

    try:
        import MultiMAP as multimap
    except ModuleNotFoundError as exc:
        if exc.name != "MultiMAP":
            raise
        import multimap

    joint = multimap.Integration(
        [rna, atac],
        use_reps=["representation", "representation"],
        embedding=True,
        **params,
    )
    return pd.DataFrame(joint.obsm["X_multimap"], index=joint.obs_names), None
