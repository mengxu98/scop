def fit_scvi(data, params):
    import scvi

    if params["cores"] is not None:
        scvi.settings.num_threads = params["cores"]
    scvi.settings.seed = params["seed"]
    namespace = scvi.external if params["model"] == "POISSONVI" else scvi.model
    backend = getattr(namespace, params["model"])
    backend.setup_anndata(data, batch_key="batch")
    model = backend(data, **dict(params["model_params"]))
    model.train(**dict(params["train_params"]))
    return model
