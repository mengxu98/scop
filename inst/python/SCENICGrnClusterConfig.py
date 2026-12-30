def SCENICGrnClusterConfig(cores=1):
    """Return the Dask LocalCluster configuration used by SCENIC GRNBoost2."""
    cores = max(1, int(cores))
    return {
        "n_workers": cores,
        "threads_per_worker": 1,
        "processes": True,
        "dashboard_address": ":0",
    }
