from pathlib import Path
from log_message import log_message


def ExtractSCENICPlusTables(scplus_object, output_dir, verbose=True):
    """Extract common official SCENIC+ result tables to a standardized folder."""
    import re
    import tempfile

    output_dir = Path(str(output_dir)).expanduser()
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".scenicplus-", dir=output_dir.parent) as temporary:
        generated = Path(temporary) / "tables"
        _extract_scenicplus_tables(scplus_object, generated, verbose=False)
        output_dir.mkdir(parents=True, exist_ok=True)
        tables = sorted(generated.iterdir())
        for table in tables:
            destination = output_dir / table.name
            if destination.exists() and not destination.is_file():
                raise ValueError(f"SCENIC+ table destination is not a file: {destination}")
        pattern = re.compile(r"(?:tf_gene|region_gene|tf_region|triplets|auc|eregulons)\.(?:tsv|csv|txt)(?:\.(?:gz|bz2|xz))?", re.IGNORECASE)
        previous = [p for p in output_dir.iterdir() if (p.is_file() or p.is_symlink()) and pattern.fullmatch(p.name)]
        backup = Path(tempfile.mkdtemp(prefix=".scenicplus-backup-", dir=output_dir.parent))
        published = []
        try:
            for table in previous:
                table.replace(backup / table.name)
            for table in tables:
                destination = output_dir / table.name
                table.replace(destination)
                published.append(destination)
        except BaseException:
            for table in published:
                table.unlink()
            for table in backup.iterdir():
                table.replace(output_dir / table.name)
            backup.rmdir()
            raise
        else:
            import shutil

            shutil.rmtree(backup)
    log_message(
        "Exported SCENIC+ standardized tables to {.val {%s}}" % output_dir,
        message_type="success",
        verbose=verbose,
    )
    return {"output_dir": str(output_dir)}


def _extract_scenicplus_tables(scplus_object, output_dir, verbose=True):
    import pickle
    import pandas as pd

    scplus_object = Path(str(scplus_object)).expanduser()
    output_dir = Path(str(output_dir)).expanduser()
    output_dir.mkdir(parents=True, exist_ok=True)

    if scplus_object.suffix.lower() == ".h5mu":
        try:
            import mudata
        except ModuleNotFoundError as error:
            if error.name != "mudata":
                raise
            import muon as mudata
        obj = mudata.read(str(scplus_object))
    else:
        with open(scplus_object, "rb") as handle:
            obj = pickle.load(handle)

    def _get(container, key):
        if container is None:
            return None
        if isinstance(container, dict):
            return container.get(key)
        if hasattr(container, key):
            return getattr(container, key)
        try:
            return container[key]
        except Exception:
            return None

    uns = _get(obj, "uns")
    def _first_value(*values):
        for value in values:
            if value is not None:
                return value
        return None

    metadata_parts = [
        _get(uns, key)
        for key in ("direct_e_regulon_metadata", "extended_e_regulon_metadata")
        if _get(uns, key) is not None
    ]
    metadata = pd.concat(metadata_parts, ignore_index=True) if metadata_parts else _first_value(
        _get(uns, "eRegulon_metadata_filtered"),
        _get(uns, "eRegulon_metadata"),
        _get(obj, "eRegulon_metadata"),
    )
    mods = _get(obj, "mod")
    auc_parts = [
        _get(mods, key).to_df()
        for key in ("direct_gene_based_AUC", "extended_gene_based_AUC")
        if _get(mods, key) is not None
    ]
    auc = _first_value(
        _get(uns, "eRegulon_AUC"),
        _get(uns, "eRegulon_AUC_filtered"),
        _get(obj, "eRegulon_AUC"),
        pd.concat(auc_parts, axis=1) if auc_parts else None,
    )

    if metadata is None:
        raise ValueError(
            "Could not find eRegulon metadata in the SCENIC+ object. "
            "Export official tables manually to python_result_dir instead."
        )
    metadata = pd.DataFrame(metadata)
    if metadata.empty:
        raise ValueError("SCENIC+ eRegulon metadata is empty.")

    def _first_existing(columns):
        for col in columns:
            if col in metadata.columns:
                return col
        return None

    tf_col = _first_existing(["TF", "tf", "transcription_factor", "Gene_signature_name"])
    gene_col = _first_existing(["Gene", "gene", "target", "Target"])
    region_col = _first_existing(["Region", "region", "region_name", "peak"])
    tf2g_score_col = _first_existing([
        "TF2G_importance",
        "TF2G_importance_x_abs_rho",
        "TF2G_importance_x_rho",
        "TF2G_rho",
        "importance_TF2G",
        "importance_x_abs_rho_TF2G",
        "importance_x_rho_TF2G",
        "importance",
        "score",
    ])
    r2g_score_col = _first_existing([
        "R2G_importance_x_abs_rho",
        "R2G_importance",
        "R2G_importance_x_rho",
        "R2G_rho",
        "importance_R2G",
        "importance_x_abs_rho_R2G",
        "importance_x_rho_R2G",
        "rho",
        "importance",
        "score",
    ])
    if tf_col is None:
        raise ValueError("SCENIC+ eRegulon metadata has no recognizable TF column.")

    def _dedupe_score(df, keys, score_col, out_score_col):
        if score_col is not None and score_col in df.columns:
            tmp = df[list(keys) + [score_col]].dropna().copy()
            tmp[score_col] = pd.to_numeric(tmp[score_col], errors="coerce")
            tmp = tmp.dropna(subset=[score_col])
            if not tmp.empty:
                tmp = tmp.groupby(list(keys), as_index=False)[score_col].max()
                tmp = tmp.rename(columns={score_col: out_score_col})
                return tmp
        tmp = df[list(keys)].dropna().drop_duplicates().copy()
        tmp[out_score_col] = 1.0
        return tmp

    if gene_col is not None:
        tf_gene = _dedupe_score(metadata, [tf_col, gene_col], tf2g_score_col, "importance")
        tf_gene = tf_gene.rename(columns={tf_col: "TF", gene_col: "target"})
        tf_gene.to_csv(output_dir / "tf_gene.tsv", sep="\t", index=False)
    if region_col is not None and gene_col is not None:
        region_gene = _dedupe_score(metadata, [region_col, gene_col], r2g_score_col, "score")
        region_gene = region_gene.rename(columns={region_col: "region", gene_col: "gene"})
        region_gene.to_csv(output_dir / "region_gene.tsv", sep="\t", index=False)
    if region_col is not None:
        tf_region = metadata[[tf_col, region_col]].dropna().drop_duplicates()
        tf_region.columns = ["TF", "region"]
        tf_region["score"] = 1.0
        tf_region.to_csv(output_dir / "tf_region.tsv", sep="\t", index=False)
    if region_col is not None and gene_col is not None:
        triplets = _dedupe_score(metadata, [tf_col, region_col, gene_col], r2g_score_col, "score")
        triplets = triplets.rename(columns={tf_col: "TF", region_col: "region", gene_col: "gene"})
        triplets.to_csv(output_dir / "triplets.tsv", sep="\t", index=False)

    if auc is None:
        raise ValueError(
            "Could not find eRegulon AUC in the SCENIC+ object. "
            "Export auc.tsv manually to python_result_dir instead."
        )
    if isinstance(auc, dict):
        auc = _first_value(
            auc.get("Gene_based"),
            auc.get("Region_based"),
            next(iter(auc.values())) if len(auc) > 0 else None,
        )
    if hasattr(auc, "mod") and hasattr(auc, "obs"):
        auc = _first_value(
            _get(auc, "Gene_based"),
            _get(auc, "Region_based"),
        )
    if hasattr(auc, "to_df"):
        auc = auc.to_df()
    elif hasattr(auc, "to_pandas"):
        auc = auc.to_pandas()
    auc = pd.DataFrame(auc)
    auc.to_csv(output_dir / "auc.tsv", sep="\t", float_format="%.17g")

    auc_columns = {str(value) for value in auc.columns}
    regulon_col = None
    for candidate in ["Gene_signature_name", "eRegulon_name", "Regulon", "regulon"]:
        if candidate not in metadata.columns:
            continue
        values = {str(value) for value in metadata[candidate].dropna().unique()}
        if values & auc_columns:
            regulon_col = candidate
            break
    if regulon_col is None:
        regulon_col = _first_existing(["Gene_signature_name", "eRegulon_name", "Regulon", "regulon"])
    if regulon_col is not None:
        if gene_col is not None:
            eregulons = (
                metadata[[regulon_col, gene_col]]
                .dropna()
                .drop_duplicates()
                .rename(columns={regulon_col: "regulon", gene_col: "target"})
            )
            counts = eregulons.groupby("regulon")["target"].nunique().reset_index()
            counts.columns = ["regulon", "target_count"]
            eregulons = eregulons.merge(counts, on="regulon", how="left")
        else:
            eregulons = metadata[[regulon_col]].dropna().drop_duplicates()
            eregulons.columns = ["regulon"]
            eregulons["target_count"] = None
        eregulons.to_csv(output_dir / "eregulons.tsv", sep="\t", index=False)

    required = ["tf_gene.tsv", "region_gene.tsv", "tf_region.tsv", "triplets.tsv", "auc.tsv"]
    missing = [name for name in required if not (output_dir / name).exists()]
    if missing:
        raise ValueError(
            "Could not extract required SCENIC+ table(s): "
            + ", ".join(missing)
            + ". Export official tables manually to python_result_dir."
        )
    log_message(
        "Exported SCENIC+ standardized tables to {.val {%s}}" % output_dir,
        message_type="success",
        verbose=verbose,
    )
    return {"output_dir": str(output_dir)}
