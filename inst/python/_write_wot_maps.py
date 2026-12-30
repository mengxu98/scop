import os


def _write_wot_maps(model, tmap_out):
    import pandas as pd

    map_dir, prefix = os.path.split(tmap_out)
    map_dir, prefix = map_dir or ".", prefix or "tmaps"
    os.makedirs(map_dir, exist_ok=True)
    days = model.timepoints
    files = {}
    growth = []
    for start, end in zip(days, days[1:]):
        tmap = model.compute_transport_map(start, end)
        tmap.obs_names.name = tmap.var_names.name = "index"
        path = os.path.join(map_dir, f"{prefix}_{start}_{end}.h5ad")
        tmap.write_h5ad(path)
        files[start, end] = path
        if model.ot_config["growth_iters"] > 1:
            growth.append(tmap.obs)
    if growth:
        pd.concat(growth).to_csv(
            os.path.join(map_dir, f"{prefix}_g.txt"), sep="\t", index_label="id"
        )
    return files
