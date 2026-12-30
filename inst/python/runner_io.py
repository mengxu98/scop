from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any


def read_json(path: Path, object_label: str | None = None) -> Any:
    with path.open("r", encoding="utf-8") as handle:
        value = json.load(handle)
    if object_label is not None and not isinstance(value, dict):
        raise ValueError(f"{object_label} configuration must be a JSON object")
    return value


def write_manifest(value: dict, path: Path) -> None:
    temporary = path.with_name(f".{path.name}.tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(value, handle, indent=2, ensure_ascii=False, allow_nan=False)
    temporary.replace(path)



def read_staged_tsv(path: str | Path):
    import pandas as pd

    return pd.read_csv(
        path, sep="\t", dtype=str, keep_default_na=False, skip_blank_lines=False
    )


def validate_ids(values: list[str], label: str) -> list[str]:
    if not values or any(not value for value in values) or len(values) != len(set(values)):
        raise ValueError(f"{label} must contain unique non-empty IDs")
    return values


def read_ids(path: Path, label: str) -> list[str]:
    frame = read_staged_tsv(path)
    if frame.shape[1] != 1:
        raise ValueError(f"{label} must contain exactly one column")
    return validate_ids(frame.iloc[:, 0].tolist(), label)



def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()



def configuration_path(description: str | None = None) -> Path:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--config", required=True, type=Path)
    return parser.parse_args().config


def read_modality(name):
    import anndata as ad

    data = ad.read_h5ad(f"{name}.h5ad")
    if not data.obs_names.is_unique or not data.var_names.is_unique:
        raise ValueError(f"Duplicate identifiers in {name} input")
    validate_ids(data.obs["measurement"].tolist(), "Measurement identifiers")
    if "batch" in data.obs:
        data.obs["batch"] = data.obs["batch"].astype("category")
    return data


def run_analysis(method, backend):
    import numpy as np
    import pandas as pd

    request = read_json(Path("request.json"), method)
    if method == "DoubletDetection":
        cells = validate_ids(request["cells"], "Cell identifiers")
        if Path("counts.h5ad").exists():
            import anndata as ad

            data = ad.read_h5ad("counts.h5ad")
            if data.obs_names.tolist() != cells:
                raise ValueError("Misaligned DoubletDetection input cells")
            counts = data.X
        else:
            from scipy.io import mmread

            counts = mmread("counts.mtx").T.tocsr()
        if counts.shape[0] != len(cells):
            raise ValueError("Misaligned DoubletDetection input cells")
        labels, scores = backend.fit_doublets(counts.astype(np.float64, copy=False), request["params"])
        pd.DataFrame({"cell": cells, "label": labels, "score": scores}).to_csv(
            "calls.csv", index=False, na_rep="NA", float_format="%.17g"
        )
    elif method == "scVI":
        import anndata as ad
        import h5py

        data = ad.read_h5ad("counts.h5ad")
        data.obs["batch"] = data.obs["batch"].astype("category")
        model = backend.fit_scvi(data, request)
        if request["corrected"]:
            expression = model.get_normalized_expression()
            if not expression.index.equals(data.obs_names) or not expression.columns.equals(data.var_names):
                raise ValueError("Misaligned normalized expression")
            with h5py.File("expression.h5", "w") as output:
                output.create_dataset("expression", data=expression.to_numpy())
        latent = model.get_latent_representation()
        pd.DataFrame(latent, index=data.obs_names).to_csv(
            "latent.csv", index_label="cell", float_format="%.17g"
        )
    elif method in ("GLUE", "MultiMAP"):
        import random

        random.seed(request["seed"])
        np.random.seed(request["seed"])
        rna, atac = read_modality("rna"), read_modality("atac")
        if not rna.obs_names.equals(atac.obs_names):
            raise ValueError("Mismatched paired cell identifiers")
        for data in (rna, atac):
            data.obs_names = data.obs["measurement"].astype(str).to_numpy()
        fit = backend.fit_glue if method == "GLUE" else backend.fit_multimap
        values, count = fit(rna, atac, request["params"])
        values.to_csv("embedding.csv", index_label="measurement")
        write_manifest({"graph_vertices": count}, Path("result.json"))
    else:
        raise ValueError("Unknown analysis method")


if __name__ == "__main__":
    import sys
    from fit_doublets import fit_doublets
    from fit_glue import fit_glue
    from fit_multimap import fit_multimap
    from fit_scvi import fit_scvi

    run_analysis(sys.argv[1], sys.modules[__name__])
