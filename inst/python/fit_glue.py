def fit_glue(rna, atac, params):
    import pandas as pd
    import scglue

    for data in (rna, atac):
        options = {"use_highly_variable": False, "use_rep": "representation"}
        if "batch" in data.obs:
            options["use_batch"] = "batch"
        scglue.models.configure_dataset(data, "NB", **options)
    guidance = scglue.genomics.rna_anchored_guidance_graph(
        rna, atac, propagate_highly_variable=False
    )
    graph = guidance.subgraph(list(rna.var_names) + list(atac.var_names)).copy()
    if not any(a != b for a, b in graph.edges()):
        raise ValueError("GLUE requires genomic links between the two modalities")
    model = scglue.models.fit_SCGLUE({"rna": rna, "atac": atac}, graph, **params)
    embeddings = [
        pd.DataFrame(model.encode_data(key, data), index=data.obs_names)
        for key, data in (("rna", rna), ("atac", atac))
    ]
    return pd.concat(embeddings), graph.number_of_nodes()
