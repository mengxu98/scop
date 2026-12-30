from log_message import log_message


def _cellrank_result(
    adata, estimator, final_kernel, lineage_driver_result, schur_method, estimator_type,
    n_states_schur, n_macro, n_macrostates, terminal_states, terminal_state_agg,
    driver_lineages, compute_lineage_drivers, recompute_neighbors, temporal_metadata, verbose
):
    import numpy as np
    import pandas as pd

    try:
        adata.__dict__["_raw"].__dict__["_var"] = (
            adata.__dict__["_raw"]
            .__dict__["_var"]
            .rename(columns={"_index": "features"})
        )
    except:
        pass

    def _cellrank_array(value):
        if value is None:
            return None
        if hasattr(value, "X"):
            value = value.X
        if hasattr(value, "toarray"):
            value = value.toarray()
        if hasattr(value, "to_numpy"):
            value = value.to_numpy()
        return np.asarray(value)

    def _cellrank_frame(value, columns=None):
        if value is None:
            return None
        index = [str(x) for x in getattr(value, "index", [])]
        out_columns = [str(x) for x in getattr(value, "columns", [])]
        if columns is not None and len(out_columns) == 0:
            out_columns = [str(x) for x in columns]
        return {
            "values": _cellrank_array(value),
            "index": index,
            "columns": out_columns,
        }

    fate = getattr(estimator, "fate_probabilities", None)
    fate_columns_for_payload = None
    if fate is not None:
        fate_array = _cellrank_array(fate)
        fate_columns_for_payload = [str(x) for x in getattr(fate, "names", [])]
        if not fate_columns_for_payload:
            fate_columns_for_payload = [str(x) for x in getattr(fate, "columns", [])]
        if fate_array is not None and fate_array.ndim == 2:
            if len(fate_columns_for_payload) == fate_array.shape[1]:
                adata.obsm["to_terminal_states"] = pd.DataFrame(
                    fate_array,
                    index=adata.obs_names,
                    columns=fate_columns_for_payload,
                )
            else:
                adata.obsm["to_terminal_states"] = fate_array
            if fate_columns_for_payload:
                adata.uns["scop_cellrank_fate_columns"] = fate_columns_for_payload

    try:
        adata.obsp["cellrank_transition"] = final_kernel.transition_matrix
    except Exception:
        pass

    fate_names_for_payload = fate_columns_for_payload
    macro_obj = getattr(estimator, "macrostates", None)
    terminal_obj = getattr(estimator, "terminal_states", None)
    initial_obj = getattr(estimator, "initial_states", None)

    def _categorical_values(value):
        if value is None:
            return []
        categories = getattr(getattr(value, "cat", None), "categories", None)
        if categories is not None:
            return [str(x) for x in categories]
        return []

    payload = {
        "fate_probabilities": _cellrank_frame(
            fate,
            fate_names_for_payload,
        ),
        "lineage_drivers": _cellrank_frame(
            lineage_driver_result
            if lineage_driver_result is not None
            else getattr(estimator, "lineage_drivers", None)
        ),
        "macrostates": [str(x) for x in getattr(macro_obj, "to_list", lambda: [])()],
        "terminal_states": [str(x) for x in getattr(terminal_obj, "to_list", lambda: [])()],
        "initial_states": [
            str(x)
            for x in getattr(
                getattr(estimator, "initial_states", None), "to_list", lambda: []
            )()
        ],
        "macrostate_names": _categorical_values(macro_obj),
        "terminal_state_names": _categorical_values(terminal_obj),
        "initial_state_names": _categorical_values(initial_obj),
        "parameters": {
            "schur_method": schur_method,
            "schur_n_components": int(n_states_schur) if estimator_type == "GPCCA" else None,
            "n_macrostates": int(n_macro) if estimator_type == "GPCCA" else n_macrostates,
            "terminal_states": terminal_states,
            "terminal_state_agg": terminal_state_agg,
            "driver_lineages": driver_lineages,
            "compute_lineage_drivers": bool(compute_lineage_drivers),
            "recompute_neighbors": bool(recompute_neighbors),
        },
        "temporal": temporal_metadata,
        "transition_key": "cellrank_transition",
        "versions": {},
    }
    for package_name in ("cellrank", "scanpy", "palantir", "pandas", "moscot"):
        try:
            from importlib.metadata import version as package_version
            payload["versions"][package_name] = package_version(package_name)
        except Exception:
            pass

    log_message(
        "Returning adata, estimator, kernel, and normalized CellRank payload",
        message_type="info",
        verbose=verbose,
    )
    return adata, estimator, final_kernel, payload
