from log_message import log_message


def _plot_cellrank(
    adata, estimator, final_kernel, estimator_type, basis, group_by, palette, n_jobs,
    plot_format, plot_prefix, legend_loc, plot_dpi, show_plot, verbose
):
    import os
    import cellrank as cr
    import matplotlib.pyplot as plt
    import numpy as np

    log_message(
        "Generating visualizations...", message_type="info", verbose=verbose
    )

    def get_save_path(name):
        ext = plot_format if plot_format in ["png", "pdf", "svg"] else "png"
        save_path = os.path.abspath(f"{plot_prefix}_{name}.{ext}")
        log_message(
            "Save path for {.val {name}}: {.val {save_path}}",
            message_type="info",
            verbose=verbose,
        )
        return save_path

    try:
        log_message(
            "Plotting eigenvalue spectrum...",
            message_type="info",
            verbose=verbose,
        )
        estimator.plot_spectrum(
            real_only=True, dpi=plot_dpi, save=get_save_path("spectrum")
        )
        if show_plot:
            plt.show()
        plt.close()
    except Exception as e:
        log_message(
            "Failed to plot spectrum: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )

    if estimator_type == "GPCCA":
        try:
            log_message(
                "Plotting Schur matrix...",
                message_type="info",
                verbose=verbose,
            )
            estimator.plot_schur_matrix(
                dpi=plot_dpi, save=get_save_path("schur_matrix")
            )
            if show_plot:
                plt.show()
            plt.close()
        except Exception as e:
            log_message(
                "Failed to plot Schur matrix: {.val {e}}",
                message_type="warning",
                verbose=verbose,
            )

        try:
            log_message(
                "Plotting coarse-grained transition matrix...",
                message_type="info",
                verbose=verbose,
            )
            estimator.plot_coarse_T(
                show_initial_dist=True,
                show_stationary_dist=True,
                dpi=plot_dpi,
                save=get_save_path("coarse_T"),
            )
            if show_plot:
                plt.show()
            plt.close()
        except Exception as e:
            log_message(
                "Failed to plot coarse T: {.val {e}}",
                message_type="warning",
                verbose=verbose,
            )

    try:
        log_message(
            "Plotting all macrostates...",
            message_type="info",
            verbose=verbose,
        )
        estimator.plot_macrostates(
            which="all",
            basis=basis,
            dpi=plot_dpi,
            save=get_save_path("macrostates_all"),
        )
        if show_plot:
            plt.show()
        plt.close()

        log_message(
            "Plotting terminal states...",
            message_type="info",
            verbose=verbose,
        )
        estimator.plot_macrostates(
            which="terminal",
            basis=basis,
            dpi=plot_dpi,
            save=get_save_path("macrostates_terminal"),
        )
        if show_plot:
            plt.show()
        plt.close()
    except Exception as e:
        log_message(
            "Failed to plot macrostates: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )

    try:
        log_message(
            "Plotting fate probabilities...",
            message_type="info",
            verbose=verbose,
        )
        estimator.plot_fate_probabilities(
            basis=basis,
            ncols=3,
            dpi=plot_dpi,
            save=get_save_path("fate_probabilities"),
        )
        if show_plot:
            plt.show()
        plt.close()
    except Exception as e:
        log_message(
            "Failed to plot fate probabilities: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )

    try:
        fate_probs_key = (
            "to_terminal_states"
            if not hasattr(estimator, "backward") or not estimator.backward
            else "from_terminal_states"
        )
        if fate_probs_key in adata.obsm:
            lineages = adata.obsm[fate_probs_key].names
            log_message(
                "Plotting lineage drivers for {.val {len(lineages)}} lineages...",
                message_type="info",
                verbose=verbose,
            )

            for lineage in lineages:
                try:
                    estimator.plot_lineage_drivers(
                        lineage=lineage,
                        n_genes=8,
                        dpi=plot_dpi,
                        save=get_save_path(f"lineage_drivers_{lineage}"),
                    )
                    if show_plot:
                        plt.show()
                    plt.close()
                except Exception as e:
                    log_message(
                        "Failed to plot lineage drivers for {.val {lineage}}: {.val {e}}",
                        message_type="warning",
                        verbose=verbose,
                    )
    except Exception as e:
        log_message(
            "Failed to plot lineage drivers: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )

    try:
        log_message(
            "Plotting aggregate fate probabilities ({.arg mode}={.val paga_pie})...",
            message_type="info",
            verbose=verbose,
        )
        cr.pl.aggregate_fate_probabilities(
            adata,
            mode="paga_pie",
            cluster_key=group_by,
            basis=basis,
            dpi=plot_dpi,
            save=get_save_path("aggregate_fates_paga_pie"),
        )
        if show_plot:
            plt.show()
        plt.close()
    except Exception as e:
        log_message(
            "Failed to plot aggregate fates: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )

    if "cellrank_pseudotime" in adata.obs:
        try:
            log_message(
                "Plotting gene expression trends...",
                message_type="info",
                verbose=verbose,
            )

            driver_key = "to_terminal_states_lineage_drivers"
            if driver_key in adata.varm:
                drivers_df = adata.varm[driver_key]
                top_genes = drivers_df.nlargest(
                    20, columns=drivers_df.columns[0]
                ).index.tolist()
                log_message(
                    "Using top {.val {len(top_genes)}} driver genes",
                    message_type="info",
                    verbose=verbose,
                )

                model = cr.models.GAM()
                cr.pl.gene_trends(
                    adata,
                    model=model,
                    genes=top_genes[:20],
                    time_key="cellrank_pseudotime",
                    n_jobs=n_jobs,
                    dpi=plot_dpi,
                    save=get_save_path("gene_trends"),
                )
                if show_plot:
                    plt.show()
                plt.close()
            else:
                log_message(
                    "No lineage drivers found, skipping gene trends",
                    message_type="warning",
                    verbose=verbose,
                )
        except Exception as e:
            log_message(
                "Failed to plot gene trends: {.val {e}}",
                message_type="warning",
                verbose=verbose,
            )

    try:
        log_message(
            "Plotting kernel projection...",
            message_type="info",
            verbose=verbose,
        )
        proj_basis = basis
        log_message(
            "Using basis: {.val {proj_basis}} for projection",
            message_type="info",
            verbose=verbose,
        )
        if final_kernel is not None:
            log_message(
                "Final kernel type: {.val {type(final_kernel).__name__}}",
                message_type="info",
                verbose=verbose,
            )

            plot_palette = palette
            if plot_palette is None and group_by is not None:
                groups = (
                    adata.obs[group_by].cat.categories
                    if hasattr(adata.obs[group_by], "cat")
                    else adata.obs[group_by].unique()
                )
                plot_palette = dict(
                    zip(groups, plt.cm.tab10(np.linspace(0, 1, len(groups))))
                )
                log_message(
                    "Created default palette for {.val {len(groups)}} groups",
                    message_type="info",
                    verbose=verbose,
                )

            plot_kwargs = {}
            ext = (
                plot_format
                if plot_format in ["png", "pdf", "svg"]
                else "png"
            )
            save_path = os.path.abspath(
                f"{plot_prefix}_projection_{proj_basis}.{ext}"
            )
            plot_kwargs["save"] = save_path
            log_message(
                "Will save projection to: {.val {save_path}}",
                message_type="info",
                verbose=verbose,
            )
            if plot_dpi:
                plot_kwargs["dpi"] = plot_dpi
                log_message(
                    "Using DPI: {.val {plot_dpi}}",
                    message_type="info",
                    verbose=verbose,
                )

            if group_by is not None:
                plot_kwargs["color"] = group_by
                if plot_palette is not None:
                    plot_kwargs["palette"] = plot_palette
                plot_kwargs["legend_loc"] = legend_loc
                log_message(
                    "Adding color information: color={.val {group_by}}, palette={.val {'provided' if palette is not None else 'default'}}",
                    message_type="info",
                    verbose=verbose,
                )

            log_message(
                "Calling {pkg final_kernel.plot_projection()}...",
                message_type="info",
                verbose=verbose,
            )
            try:
                final_kernel.plot_projection(
                    basis=proj_basis,
                    recompute=True,
                    **plot_kwargs,
                )
                if show_plot:
                    import matplotlib.pyplot as plt

                    plt.show()
                if plot_format == "pdf":
                    save_path = plot_kwargs.get("save")
                    if save_path and save_path.endswith(".pdf"):
                        png_path = save_path.replace(".pdf", ".png")
                        if os.path.exists(png_path) and not os.path.exists(
                            save_path
                        ):
                            if os.path.exists(save_path):
                                try:
                                    os.remove(save_path)
                                except Exception:
                                    pass
                            log_message(
                                "PDF save failed, {.pkg CellRank} saved as PNG: {.val {png_path}}",
                                message_type="warning",
                                verbose=verbose,
                            )
                log_message(
                    "Projection plot completed successfully",
                    message_type="success",
                    verbose=verbose,
                )
            except Exception as e:
                log_message(
                    "Failed to plot projection: {.val {e}}",
                    message_type="warning",
                    verbose=verbose,
                )
        else:
            log_message(
                "Cannot plot projection: kernel object is None",
                message_type="warning",
                verbose=verbose,
            )
    except Exception as e:
        import traceback

        log_message(
            "Failed to plot projection: {.val {e}}",
            message_type="warning",
            verbose=verbose,
        )

        log_message(
            "Projection error traceback: {.val {traceback.format_exc()}}",
            message_type="warning",
            verbose=verbose,
        )
