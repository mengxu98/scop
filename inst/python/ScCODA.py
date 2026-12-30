def _sccoda_parse_comparison(comparison):
    if isinstance(comparison, str):
        parts = comparison.split("_vs_")
    else:
        try:
            parts = list(comparison)
        except TypeError as exc:
            raise ValueError(
                f"Invalid scCODA comparison {comparison!r}; expected a pair"
            ) from exc
    if len(parts) != 2:
        raise ValueError(
            f"Invalid scCODA comparison {comparison!r}; expected a pair"
        )
    return str(parts[0]), str(parts[1])


def _sccoda_formula(condition_key, reference):
    return f"C({condition_key}, Treatment({str(reference)!r}))"


def _sccoda_reverse_result_rows(rows):
    reversed_rows = []
    for source in rows:
        target = dict(source)
        for column in ("obs_log2FD", "boot_mean_log2FD"):
            if column in source and source[column] is not None:
                target[column] = -source[column]
        lower = source.get("boot_CI_2.5")
        upper = source.get("boot_CI_97.5")
        if upper is not None:
            target["boot_CI_2.5"] = -upper
        if lower is not None:
            target["boot_CI_97.5"] = -lower
        reversed_rows.append(target)
    return reversed_rows


def _sccoda_set_random_seed(seed):
    import random
    import tensorflow as tf

    seed = int(seed)
    random.seed(seed)
    tf.keras.utils.set_random_seed(seed)
    try:
        tf.config.experimental.enable_op_determinism()
    except (AttributeError, RuntimeError):
        pass


def _sccoda_resolve_reference(reference_cell_type, cell_types):
    if reference_cell_type is None:
        ref_cell = "automatic"
    else:
        ref_cell = str(reference_cell_type).strip()
        if ref_cell in ("", "None"):
            ref_cell = "automatic"

    if ref_cell != "automatic" and ref_cell not in cell_types:
        raise ValueError(
            "Unknown scCODA reference cell type "
            f"'{ref_cell}'. Choose one of {list(cell_types)} or 'automatic'."
        )
    return ref_cell


def ScCODA(
    counts,
    metadata,
    condition_key="condition",
    sample_key="sample",
    comparisons=None,
    reference_cell_type="automatic",
    credible_effect_threshold=0.95,
    random_seed=11,
    mcmc_samples=20000,
    reuse_reverse_comparisons=True,
    verbose=True,
):
    import numpy as np
    import pandas as pd

    np.random.seed(int(random_seed))
    _sccoda_set_random_seed(random_seed)

    counts_df = pd.DataFrame(counts).copy()
    meta_df = pd.DataFrame(metadata).copy()

    if sample_key not in meta_df.columns:
        if meta_df.index.name is None:
            meta_df[sample_key] = meta_df.index.astype(str)
        else:
            meta_df[sample_key] = meta_df.index.astype(str)
    meta_df[sample_key] = meta_df[sample_key].astype(str)

    if condition_key not in meta_df.columns:
        raise ValueError(f"condition_key '{condition_key}' not found in metadata")

    if counts_df.index is None or counts_df.index.dtype == "int64":
        counts_df.index = meta_df[sample_key].astype(str).values
    else:
        counts_df.index = counts_df.index.astype(str)

    common_samples = [s for s in meta_df[sample_key].astype(str).tolist() if s in counts_df.index]
    if len(common_samples) == 0:
        raise ValueError("No overlapping samples between counts and metadata")

    meta_df = meta_df.set_index(sample_key).loc[common_samples].copy()
    counts_df = counts_df.loc[common_samples].copy()
    counts_df = counts_df.apply(pd.to_numeric, errors="coerce").fillna(0.0)

    if comparisons is None:
        groups = sorted(meta_df[condition_key].dropna().astype(str).unique().tolist())
        comparisons = []
        for i in range(len(groups)):
            for j in range(i + 1, len(groups)):
                comparisons.append((groups[i], groups[j]))
                comparisons.append((groups[j], groups[i]))

    result_map = {}
    sccoda_ok = []
    pair_cache = {}
    reused_reverse = []
    fit_count = 0

    try:
        import sccoda.util.comp_ana as comp_ana
        import sccoda.util.cell_composition_data as cell_composition_data
    except Exception as e:
        raise ImportError(f"Unable to import scCODA: {e}") from e

    for comparison in comparisons:
        cluster_1, cluster_2 = _sccoda_parse_comparison(comparison)
        comp_name = f"{cluster_1}_vs_{cluster_2}"
        pair_key = tuple(sorted((cluster_1, cluster_2)))
        cached = pair_cache.get(pair_key) if bool(reuse_reverse_comparisons) else None
        if cached is not None:
            cached_cluster_1, cached_cluster_2, cached_rows = cached
            if cluster_1 == cached_cluster_1 and cluster_2 == cached_cluster_2:
                result_rows = [dict(row) for row in cached_rows]
            elif cluster_1 == cached_cluster_2 and cluster_2 == cached_cluster_1:
                result_rows = _sccoda_reverse_result_rows(cached_rows)
                reused_reverse.append(comp_name)
            else:
                raise RuntimeError(f"Invalid cached scCODA pair for '{comp_name}'")
            result_map[comp_name] = result_rows
            sccoda_ok.append(comp_name)
            continue

        keep = meta_df[condition_key].isin([cluster_1, cluster_2])
        sub_meta = meta_df.loc[keep].copy()
        sub_counts = counts_df.loc[sub_meta.index].copy()
        if len(sub_meta[condition_key].dropna().unique()) < 2:
            raise ValueError(f"Comparison '{comp_name}' does not contain two groups")

        comp_input = sub_counts.copy()
        comp_input[condition_key] = sub_meta[condition_key].astype(str).values

        cdata = cell_composition_data.from_pandas(
            comp_input,
            covariate_columns=[condition_key],
        )

        ref_cell = _sccoda_resolve_reference(
            reference_cell_type,
            sub_counts.columns,
        )

        model = comp_ana.CompositionalAnalysis(
            cdata,
            formula=_sccoda_formula(condition_key, cluster_2),
            reference_cell_type=ref_cell,
        )

        fit = model.sample_hmc(
            num_results=int(mcmc_samples),
            num_burnin=max(1, min(5000, int(mcmc_samples) // 4)),
            verbose=bool(verbose),
        )
        fit_count += 1
        _, effects_df = fit.summary_prepare()
        effects_df = pd.DataFrame(effects_df).reset_index()

        cluster_col = "Cell Type" if "Cell Type" in effects_df.columns else effects_df.columns[1]
        effect_col = "log2-fold change" if "log2-fold change" in effects_df.columns else "Final Parameter"
        inclusion_candidates = [
            x for x in effects_df.columns if "inclusion" in str(x).lower()
        ]
        inclusion_col = inclusion_candidates[0] if len(inclusion_candidates) > 0 else None
        lower_candidates = [x for x in effects_df.columns if "hdi" in str(x).lower() and "3" in str(x)]
        upper_candidates = [x for x in effects_df.columns if "hdi" in str(x).lower() and "97" in str(x)]

        summary_df = pd.DataFrame({
            "clusters": effects_df[cluster_col].astype(str),
            "obs_log2FD": pd.to_numeric(effects_df[effect_col], errors="coerce"),
            "pval": np.nan,
            "FDR": np.nan,
            "inclusion_prob": (
                pd.to_numeric(effects_df[inclusion_col], errors="coerce")
                if inclusion_col is not None
                else np.where(pd.to_numeric(effects_df["Final Parameter"], errors="coerce") != 0, 1.0, 0.0)
            ),
            "boot_mean_log2FD": np.nan,
            "boot_CI_2.5": (
                pd.to_numeric(effects_df[lower_candidates[0]], errors="coerce")
                if len(lower_candidates) > 0
                else np.nan
            ),
            "boot_CI_97.5": (
                pd.to_numeric(effects_df[upper_candidates[0]], errors="coerce")
                if len(upper_candidates) > 0
                else np.nan
            ),
        })
        summary_df["credible"] = (
            pd.to_numeric(summary_df["inclusion_prob"], errors="coerce")
            >= float(credible_effect_threshold)
        )
        result_rows = summary_df.to_dict(orient="records")
        if bool(reuse_reverse_comparisons):
            pair_cache[pair_key] = (cluster_1, cluster_2, result_rows)
        result_map[comp_name] = result_rows
        sccoda_ok.append(comp_name)

    return {
        "engine": "sccoda",
        "successful_sccoda_comparisons": sccoda_ok,
        "unique_sccoda_fits": fit_count,
        "reuse_reverse_comparisons": bool(reuse_reverse_comparisons),
        "reused_reverse_comparisons": reused_reverse,
        "results": result_map,
    }
