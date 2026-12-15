"""Subprocess runner for the pinned official SpatialDM backend.

The runner deliberately has a method-specific filename and exchanges only
plain files with R.  AnnData objects and the optional backend never enter the
Seurat object directly.
"""

from __future__ import annotations

import importlib.metadata
import random
from pathlib import Path
from types import SimpleNamespace

import anndata
import numpy as np
import pandas as pd
import spatialdm as sdm
from scipy import sparse
from scipy.io import mmread, mmwrite

from runner_io import configuration_path, read_ids as _read_ids, read_json, read_staged_tsv, validate_ids, write_manifest as _write_json


def _read_json(path: Path) -> dict:
    return read_json(path, object_label="SpatialDM")


def _build_adata(config: dict) -> tuple[anndata.AnnData, sparse.csr_matrix]:
    cells = _read_ids(Path(config["cells_path"]), "cell table")
    features = _read_ids(Path(config["features_path"]), "feature table")
    coordinates = read_staged_tsv(config["coordinates_path"])
    if list(coordinates.columns) != ["cell_id", "x", "y"]:
        raise ValueError("coordinate columns must be cell_id, x and y")
    if validate_ids(coordinates["cell_id"].tolist(), "coordinate cell IDs") != cells:
        raise ValueError("coordinate IDs are not identically ordered with cell IDs")
    xy = coordinates[["x", "y"]].to_numpy(dtype=float)
    if not np.isfinite(xy).all():
        raise ValueError("raw coordinates must be finite")

    expression = sparse.csr_matrix(mmread(config["expression_path"])).transpose().tocsr()
    counts = sparse.csr_matrix(mmread(config["counts_path"])).transpose().tocsr()
    expected = (len(cells), len(features))
    if expression.shape != expected or counts.shape != expected:
        raise ValueError("expression dimensions do not match cell and feature IDs")
    for matrix, label in ((expression, "normalized expression"), (counts, "count expression")):
        if matrix.data.size and (not np.isfinite(matrix.data).all() or (matrix.data < 0).any()):
            raise ValueError(f"{label} must contain finite non-negative values")

    obs = pd.DataFrame(index=pd.Index(cells, name="cell_id"))
    var = pd.DataFrame(index=pd.Index(features, name="feature"))
    adata = anndata.AnnData(X=expression, obs=obs.copy(), var=var.copy())
    adata.obsm["spatial"] = xy
    return adata, counts


def _custom_lr(adata: anndata.AnnData, path: Path, min_cell: int, mean: str) -> None:
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    required = {"ligand", "receptor", "annotation"}
    if not required.issubset(table.columns) or table.empty:
        raise ValueError("custom LR table requires ligand, receptor and annotation columns")
    genes = set(adata.var_names.astype(str))
    supported = {"Cell-Cell Contact", "ECM-Receptor", "Secreted Signaling"}
    if not set(table["annotation"]).issubset(supported):
        raise ValueError("custom LR annotation must be Cell-Cell Contact, ECM-Receptor or Secreted Signaling")
    table = table.sort_values("annotation", kind="stable")

    def detected(components: list[str]) -> int:
        present = adata[:, components].X > 0
        expressed = np.asarray(present.sum(axis=1)).ravel()
        return int(np.count_nonzero(expressed >= (len(components) if mean == "geometric" else 1)))

    def components(value: str) -> list[str]:
        return [item.strip() for item in str(value).replace(",", ";").split(";") if item.strip()]

    rows = []
    ligands = []
    receptors = []
    for idx, row in table.iterrows():
        ligand = [gene for gene in components(row["ligand"]) if gene in genes]
        receptor = [gene for gene in components(row["receptor"]) if gene in genes]
        if not ligand or not receptor:
            continue
        if min(detected(ligand), detected(receptor)) < min_cell:
            continue
        interaction = str(row.get("interaction", "")) or "_".join(ligand + receptor)
        rows.append({
            "interaction_name": interaction,
            "annotation": str(row["annotation"]),
            "pathway_name": str(row.get("pathway_name", "")),
        })
        ligands.append(ligand)
        receptors.append(receptor)
    if not rows:
        raise ValueError("No custom LR pairs remain after feature and expression filtering")
    index = pd.Index([row["interaction_name"] for row in rows], name="interaction")
    if index.has_duplicates:
        raise ValueError("custom LR interaction names must be unique")
    max_l = max(map(len, ligands))
    max_r = max(map(len, receptors))
    ldf = pd.DataFrame([[genes[i] if i < len(genes) else None for i in range(max_l)] for genes in ligands], index=index)
    rdf = pd.DataFrame([[genes[i] if i < len(genes) else None for i in range(max_r)] for genes in receptors], index=index)
    ldf.columns = [f"Ligand{i}" for i in range(max_l)]
    rdf.columns = [f"Receptor{i}" for i in range(max_r)]
    adata.uns["mean"] = mean
    adata.uns["ligand"] = ldf
    adata.uns["receptor"] = rdf
    adata.uns["geneInter"] = pd.DataFrame(rows, index=index)
    adata.uns["num_pairs"] = len(rows)


class _AlgebraLRView:
    def __init__(self, adata: anndata.AnnData):
        self._expression = adata.X.tocsc()
        self.uns = adata.uns
        self.var_names = adata.var_names

    def __getitem__(self, key):
        rows, genes = key
        matrix = self._expression[:, self.var_names.get_indexer(genes)].tocsr()[rows]

        def mean(axis):
            return np.asarray(matrix.mean(axis=axis)).ravel()

        return SimpleNamespace(X=SimpleNamespace(mean=mean))


def _write_matrix(frame: pd.DataFrame, path: Path) -> None:
    frame.to_csv(path, sep="\t", index=True, na_rep="NaN")


def _write_empty_matrix(path: Path, rows: list[str], columns: list[str]) -> None:
    _write_matrix(pd.DataFrame(index=pd.Index(rows, name="interaction"), columns=columns, dtype=float), path)


def _weight_summary(matrix: sparse.spmatrix, xy: np.ndarray) -> dict:
    coo = sparse.coo_matrix(matrix)
    if coo.nnz:
        distance = np.sqrt(np.square(xy[coo.row] - xy[coo.col]).sum(axis=1))
        finite = distance[np.isfinite(distance)]
        max_distance = float(finite.max()) if finite.size else None
        median_degree = float(np.median(np.bincount(coo.row, minlength=xy.shape[0])))
    else:
        max_distance = None
        median_degree = 0.0
    return {"nnz": int(coo.nnz), "median_degree": median_degree, "effective_range": max_distance}


def _spatial_weights(xy, l, cutoff, n_neighbors, n_layers, single_cell, eff_dist):
    from sklearn.neighbors import NearestNeighbors

    if l is None:
        l = np.sqrt(-eff_dist / (2 * np.log(cutoff)))
    model = NearestNeighbors(algorithm="ball_tree", metric="euclidean").fit(xy)

    def weights(k, clip):
        graph = model.kneighbors_graph(xy, n_neighbors=k, mode="distance")
        nonzero = graph.data != 0
        graph.data[nonzero] = np.exp(-graph.data[nonzero] ** 2 / (2 * l ** 2))
        graph.setdiag(np.zeros(graph.shape[0]) if single_cell
                      else np.exp(-graph.diagonal() ** 2 / (2 * l ** 2)))
        if clip:
            graph.data[graph.data < cutoff] = 0
        return graph * xy.shape[0] / graph.sum()

    return weights(n_neighbors, True), weights(n_layers, False)


def _local_permutation(adata, selected, n_perm, nproc):
    from scipy.stats.mstats import gmean
    from scanpy.pp import scale
    from spatialdm.utils import _standardise, norm_max
    from threadpoolctl import threadpool_limits

    if int(n_perm / nproc) != (n_perm / nproc):
        raise ValueError("n_perm should be divisible by nproc")
    ligand = adata.uns["ligand"].loc[selected]
    receptor = adata.uns["receptor"].loc[selected]
    raw = anndata.AnnData(adata.raw.X, var=adata.raw.var)
    geometric = adata.uns["mean"] == "geometric"

    def expression(table):
        values = []
        for row in table.itertuples(index=False, name=None):
            genes = [gene for gene in row if pd.notna(gene)]
            x = raw[:, genes].X.toarray()
            if len(genes) == 1:
                values.append(x[:, 0].astype(np.float64))
            else:
                values.append(gmean(x, axis=1) if geometric else x.mean(axis=1))
        return np.array(values)

    n_short = (adata.uns["geneInter"].loc[selected, "annotation"] != "Secreted Signaling").sum()
    groups = ((slice(0, n_short), "nearest_neighbors"),
              (slice(n_short, len(selected)), "weight"))
    local_i = np.empty((adata.n_obs, len(selected)))
    local_i_r = np.empty_like(local_i)
    p = np.empty((len(selected), adata.n_obs))
    with threadpool_limits(limits=nproc, user_api="blas"):
        raw.X = sparse.csr_matrix([norm_max(x) for x in raw.X.T]).T
        scale(raw, zero_center=False)
        lig, rec = expression(ligand), expression(receptor)
        for rows, name in groups:
            if rows.start == rows.stop:
                continue
            x = _standardise(lig[rows].T, Local=True, axis=0)
            y = _standardise(rec[rows].T, Local=True, axis=0)
            weight = adata.obsp[name]
            weight.sum_duplicates()
            w = sparse.csc_matrix(weight)
            local_i[:, rows] = (w @ y) * x
            local_i_r[:, rows] = (w @ x) * y
            observed = local_i[:, rows] + local_i_r[:, rows]
            hits = np.zeros(observed.shape, dtype=np.intp)
            for _ in range(n_perm):
                order = np.random.permutation(adata.n_obs)
                null = (w @ y[order, :]) * x
                null += (w @ x[order, :]) * y
                hits += observed <= null
            p[rows] = np.where((x > 0) | (y > 0), hits / n_perm, 1).T
    adata.uns["local_stat"] = {"local_I": local_i, "local_I_R": local_i_r}
    adata.uns["local_perm_p"] = pd.DataFrame(p, index=ligand.index, columns=adata.obs_names)


def run(config: dict) -> None:
    seed = int(config.get("seed", 1))
    np.random.seed(seed)
    random.seed(seed)
    output_dir = Path(config["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    adata, counts = _build_adata(config)

    l = config.get("l")
    eff_dist = config.get("eff_dist")
    if l is None and eff_dist is None:
        raise ValueError("At least one of l and eff_dist must be supplied")
    n_neighbors = config.get("n_neighbors")
    if n_neighbors is None:
        n_neighbors = min(6 * 31, max(2, adata.n_obs))
    n_neighbors = int(n_neighbors)
    if n_neighbors < 2 or n_neighbors > adata.n_obs:
        raise ValueError("n_neighbors must be between 2 and the number of spots")
    n_neighbor_layers = min(int(config.get("n_neighbor_layers", 6)), adata.n_obs)
    if n_neighbor_layers < 1:
        raise ValueError("n_neighbor_layers must be positive")

    single_cell = bool(config.get("single_cell", False))
    adata.uns["single_cell"] = single_cell
    spatial_w, nearest = _spatial_weights(
        adata.obsm["spatial"], None if l is None else float(l),
        float(config.get("cutoff", 0.1)), n_neighbors, n_neighbor_layers,
        single_cell, None if eff_dist is None else float(eff_dist),
    )
    adata.obsp["weight"] = spatial_w
    adata.obsp["nearest_neighbors"] = nearest

    custom_path = config.get("custom_lr_path")
    complex_mean = str(config.get("complex_mean", "algebra"))
    if custom_path:
        _custom_lr(adata, Path(custom_path), int(config.get("min_cell", 3)), complex_mean)
    else:
        sdm.extract_lr(
            _AlgebraLRView(adata) if complex_mean == "algebra" else adata,
            str(config["species"]),
            mean=complex_mean,
            min_cell=int(config.get("min_cell", 3)),
            datahost="package",
        )

    method = str(config.get("method", "z-score"))
    n_perm = int(config.get("n_perm", 1000))
    nproc = int(config.get("nproc", 1))
    genes = pd.concat((adata.uns["ligand"], adata.uns["receptor"]), axis=1).to_numpy().ravel()
    keep = adata.var_names.isin(genes)
    analysis = anndata.AnnData(adata.X[:, keep], obs=adata.obs, var=adata.var.loc[keep],
                              uns=adata.uns, obsp=adata.obsp)
    sdm.spatialdm_global(analysis, n_perm=n_perm, method=method, nproc=nproc)
    adata.uns.update(analysis.uns)
    sdm.sig_pairs(
        adata,
        method=method,
        fdr=bool(config.get("global_fdr", True)),
        threshold=float(config.get("global_threshold", 0.1)),
    )

    global_result = adata.uns["global_res"].copy()
    gene_inter = pd.DataFrame(adata.uns["geneInter"])
    for column in ("annotation", "pathway_name"):
        if column in gene_inter.columns and column not in global_result.columns:
            global_result[column] = gene_inter.loc[global_result.index, column].to_numpy()
    global_result.insert(0, "interaction", global_result.index.astype(str))
    global_result["moran_r"] = np.asarray(adata.uns["global_I"], dtype=float)
    p_col = "z_pval" if method == "z-score" else "perm_pval"
    if p_col in global_result.columns:
        global_result["pvalue"] = pd.to_numeric(global_result[p_col], errors="coerce")
    else:
        raise ValueError(f"SpatialDM global output is missing {p_col}")
    global_result["z_score"] = pd.to_numeric(global_result.get("z", np.nan), errors="coerce")
    global_result["score_type"] = "spatial_association"
    global_result["n_spots"] = 0

    selected = global_result.loc[global_result["selected"].astype(bool), "interaction"].tolist()
    if bool(config.get("run_local", True)) and selected:
        partners = set()
        for role in ("ligand", "receptor"):
            partners.update(adata.uns[role].loc[selected].to_numpy().ravel())
        keep = adata.var_names.isin(partners)
        adata.raw = anndata.AnnData(counts[:, keep], obs=adata.obs, var=adata.var.loc[keep])
        if method == "permutation":
            _local_permutation(adata, selected, n_perm, nproc)
        else:
            sdm.spatialdm_local(adata, n_perm=n_perm, method=method, nproc=nproc)
        sdm.sig_spots(
            adata,
            method=method,
            fdr=bool(config.get("local_fdr", False)),
            threshold=float(config.get("local_threshold", 0.1)),
        )
        local_p = adata.uns["local_z_p"] if method == "z-score" else adata.uns["local_perm_p"]
        local_z = adata.uns.get("local_z")
        if local_z is None:
            local_z = np.full((len(selected), adata.n_obs), np.nan)
        local_i = np.asarray(adata.uns["local_stat"]["local_I"], dtype=float).T
        local_i_r = np.asarray(adata.uns["local_stat"]["local_I_R"], dtype=float).T
        _write_matrix(pd.DataFrame(local_i, index=selected, columns=adata.obs_names), output_dir / "local_i.tsv")
        _write_matrix(pd.DataFrame(local_i_r, index=selected, columns=adata.obs_names), output_dir / "local_i_r.tsv")
        _write_matrix(pd.DataFrame(np.asarray(local_z, dtype=float), index=selected, columns=adata.obs_names), output_dir / "local_z.tsv")
        _write_matrix(pd.DataFrame(np.asarray(local_p, dtype=float), index=selected, columns=adata.obs_names), output_dir / "local_p.tsv")
        selected_spots = pd.DataFrame(np.asarray(adata.uns["selected_spots"], dtype=int), index=selected, columns=adata.obs_names)
        _write_matrix(selected_spots, output_dir / "selected_spots.tsv")
        n_spots = selected_spots.sum(axis=1).rename("n_spots")
        n_spots.to_csv(output_dir / "n_spots.tsv", sep="\t", header=True)
        global_result.loc[global_result["interaction"].isin(n_spots.index), "n_spots"] = global_result.loc[
            global_result["interaction"].isin(n_spots.index), "interaction"
        ].map(n_spots).fillna(0).astype(int)
    else:
        _write_empty_matrix(output_dir / "local_i.tsv", [], list(adata.obs_names))
        _write_empty_matrix(output_dir / "local_i_r.tsv", [], list(adata.obs_names))
        _write_empty_matrix(output_dir / "local_z.tsv", [], list(adata.obs_names))
        _write_empty_matrix(output_dir / "local_p.tsv", [], list(adata.obs_names))
        _write_empty_matrix(output_dir / "selected_spots.tsv", [], list(adata.obs_names))
        pd.DataFrame({"n_spots": []}, index=pd.Index([], name="interaction")).to_csv(output_dir / "n_spots.tsv", sep="\t")

    global_result.to_csv(output_dir / "global.csv", index=False)

    mmwrite(output_dir / "weight.mtx", sparse.coo_matrix(spatial_w))
    mmwrite(output_dir / "nearest_neighbors.mtx", sparse.coo_matrix(nearest))
    pd.DataFrame({"cell_id": adata.obs_names.astype(str), "x": adata.obsm["spatial"][:, 0], "y": adata.obsm["spatial"][:, 1]}).to_csv(output_dir / "coordinates.tsv", sep="\t", index=False)
    versions = {}
    for package in ("SpatialDM", "anndata", "numpy", "pandas", "scipy", "scanpy", "SparseAEH"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = None
    manifest = {
        "schema_version": 1,
        "backend": "SpatialDM",
        "species": str(config.get("species")),
        "method": method,
        "database_name": "custom" if custom_path else "CellChatDB",
        "database_source": "input table" if custom_path else "SpatialDM package",
        "cell_ids": adata.obs_names.astype(str).tolist(),
        "feature_ids": adata.var_names.astype(str).tolist(),
        "n_obs": int(adata.n_obs),
        "n_vars": int(adata.n_vars),
        "n_candidate_pairs": int(len(adata.uns["geneInter"])),
        "n_selected_pairs": int(len(selected)),
        "n_local_spots": int(sum(pd.read_csv(output_dir / "n_spots.tsv", sep="\t").iloc[:, -1])) if selected else 0,
        "coordinate_space": "raw",
        "parameters": {key: config.get(key) for key in ("l", "eff_dist", "cutoff", "n_neighbors", "n_neighbor_layers", "single_cell", "min_cell", "complex_mean", "global_fdr", "global_threshold", "local_fdr", "local_threshold", "seed")},
        "weight_summary": {"secreted": _weight_summary(spatial_w, adata.obsm["spatial"]), "contact": _weight_summary(nearest, adata.obsm["spatial"])},
        "versions": versions,
    }
    _write_json(manifest, output_dir / "manifest.json")


def main() -> None:
    run(_read_json(configuration_path()))


if __name__ == "__main__":
    main()
