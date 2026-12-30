from pathlib import Path
from log_message import log_message


def RunSCENICGrn(
    expression_mtx,
    regulators,
    adj_output,
    n_rounds=5000,
    learning_rate=0.01,
    max_depth=3,
    max_features=0.1,
    subsample=0.9,
    early_stop_window_length=25,
    cores=1,
    seed=1234,
    force=False,
    verbose=True,
):
    """Run GRNBoost2 via arboreto Python API."""
    expression_mtx = str(Path(expression_mtx).expanduser())
    regulators = str(Path(regulators).expanduser())
    adj_output = str(Path(adj_output).expanduser())
    Path(adj_output).parent.mkdir(parents=True, exist_ok=True)

    if force or not Path(adj_output).exists():
        import pandas as pd
        from arboreto.algo import grnboost2, SGBM_KWARGS
        from dask.distributed import Client, LocalCluster

        SGBM_KWARGS["n_estimators"] = int(n_rounds)
        SGBM_KWARGS["learning_rate"] = float(learning_rate)
        SGBM_KWARGS["max_depth"] = int(max_depth)
        SGBM_KWARGS["max_features"] = float(max_features)
        SGBM_KWARGS["subsample"] = float(subsample)
        early_stop_window_length = int(early_stop_window_length)
        cores = max(1, int(cores))

        data = pd.read_csv(expression_mtx, index_col=0)
        with open(regulators) as f:
            tf_names = [line.strip() for line in f if line.strip()]

        from . import SCENICGrnClusterConfig

        cluster_config = SCENICGrnClusterConfig(cores)
        cluster = LocalCluster(**cluster_config)
        client = Client(cluster)
        try:
            network = grnboost2(
                expression_data=data,
                tf_names=tf_names,
                client_or_address=client,
                early_stop_window_length=early_stop_window_length,
                seed=int(seed),
                verbose=verbose,
            )
            network.to_csv(adj_output, sep="\t", index=False)
        finally:
            client.close()
            cluster.close()
    else:
        log_message(
            "Reusing existing GRNBoost2 output",
            verbose=verbose,
        )

    return {"adj_output": adj_output}
