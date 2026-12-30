import sys
from importlib import import_module
from pathlib import Path

__path__ = [str(Path(__file__).resolve().parent)]


__all__ = (
    "CellRank", "CellRankTrends", "CellTypist", "CellTypistModels", "CellphoneDB",
    "ExtractSCENICPlusTables", "PAGA", "Palantir", "RunGNIPLR", "RunSCENICAUCell",
    "RunSCENICCtx", "RunSCENICGrn", "RunSEACells", "SCENICGrnClusterConfig",
    "SCENICRankingGenes", "SCENICRegulonsToFiles", "SCVELO", "ScCODA",
    "TrainCellTypist", "WOT", "compute_transition_matrix", "configure_apple_silicon_env",
    "fit_doublets", "fit_glue", "fit_multimap", "fit_scvi", "fix_transition_matrix",
)


def __dir__():
    return sorted(set(globals()).union(__all__))


def __getattr__(name):
    if name in __all__ or name in ("_write_wot_maps", "_cellrank_result", "_plot_cellrank", "_recover_latent_time"):
        module = name
    elif name.startswith("_sccoda_"):
        module = "ScCODA"
    elif name.startswith("_cpdb_"):
        module = "CellphoneDB"
    elif name == "_check_paga_pynndescent_runtime":
        module = "PAGA"
    elif name == "_extract_scenicplus_tables":
        module = "ExtractSCENICPlusTables"
    elif name == "_scenic_motif_logo":
        module = "SCENICRegulonsToFiles"
    elif name.startswith("_scenic_"):
        module = "_scenic_run_command"
    else:
        raise AttributeError(name)
    source = import_module(f".{module}", __name__)
    globals()[module] = getattr(source, module)
    value = getattr(source, name)
    globals()[name] = value
    return value


if __name__ == "__main__":
    import runner_io

    runner_io.run_analysis(sys.argv[1], sys.modules[__name__])
