from log_message import log_message


def _recover_latent_time(adata, estimator, mode, n_neighbors, n_jobs, verbose):
    import scvelo as scv

    try:
        if "dynamical" not in mode:
            log_message(
                "Running recover_dynamics for latent time computation...",
                message_type="info",
                verbose=verbose,
            )
            try:
                vkey = mode[-1] if isinstance(mode, list) else mode
                velocity_graph_key = vkey + "_graph"

                if velocity_graph_key in adata.uns:
                    adata.uns["velocity_graph"] = adata.uns[velocity_graph_key]
                    if velocity_graph_key + "_neg" in adata.uns:
                        adata.uns["velocity_graph_neg"] = adata.uns[
                            velocity_graph_key + "_neg"
                        ]
                    else:
                        log_message(
                            "{.val velocity_graph_neg} not found, computing velocity graph...",
                            message_type="info",
                            verbose=verbose,
                        )
                        scv.tl.velocity_graph(
                            adata,
                            vkey=vkey,
                            n_neighbors=n_neighbors,
                            n_jobs=n_jobs,
                        )
                elif "velocity_graph" not in adata.uns:
                    log_message(
                        "{.val velocity_graph} not found, computing velocity graph...",
                        message_type="info",
                        verbose=verbose,
                    )
                    scv.tl.velocity_graph(
                        adata, vkey=vkey, n_neighbors=n_neighbors, n_jobs=n_jobs
                    )

                scv.tl.recover_dynamics(adata, use_raw=False, n_jobs=n_jobs)
                terminal_key = (
                    "to_terminal_states_probs"
                    if hasattr(estimator, "terminal_states_probabilities")
                    else "terminal_states_probs"
                )
                initial_key = (
                    "to_initial_states_probs"
                    if hasattr(estimator, "initial_states_probabilities")
                    else "initial_states_probs"
                )

                scv.tl.recover_latent_time(
                    adata,
                    root_key=initial_key,
                    end_key=terminal_key,
                )
                if "latent_time" in adata.obs:
                    adata.obs["cellrank_pseudotime"] = adata.obs["latent_time"]
                log_message(
                    "Latent time computed successfully",
                    message_type="success",
                    verbose=verbose,
                )
            except Exception as e:
                log_message(
                    "{.pkg recover_dynamics} failed ({.val {e}}), skipping latent time computation...",
                    message_type="warning",
                    verbose=verbose,
                )
        else:
            terminal_key = (
                "to_terminal_states_probs"
                if hasattr(estimator, "terminal_states_probabilities")
                else "terminal_states_probs"
            )
            initial_key = (
                "to_initial_states_probs"
                if hasattr(estimator, "initial_states_probabilities")
                else "initial_states_probs"
            )

            scv.tl.recover_latent_time(
                adata, root_key=initial_key, end_key=terminal_key
            )
            if "latent_time" in adata.obs:
                adata.obs["cellrank_pseudotime"] = adata.obs["latent_time"]
            log_message(
                "Latent time computed successfully",
                message_type="success",
                verbose=verbose,
            )
    except Exception as e:
        log_message(
            "Latent time computation failed: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )
