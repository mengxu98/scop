from pathlib import Path
from log_message import log_message


def RunSCENICAUCell(
    expression_mtx,
    regulons_gmt,
    auc_output,
    cores=1,
    seed=None,
    force=False,
    verbose=True,
):
    """Run pySCENIC AUCell scoring."""
    from . import (
        _scenic_backend_name,
        _scenic_find_executable,
        _scenic_run_command,
    )

    expression_mtx = str(Path(expression_mtx).expanduser())
    regulons_gmt = str(Path(regulons_gmt).expanduser())
    auc_output = str(Path(auc_output).expanduser())
    Path(auc_output).parent.mkdir(parents=True, exist_ok=True)

    if force or not Path(auc_output).exists():
        scenic = _scenic_find_executable([_scenic_backend_name()])
        command = [
            scenic,
            "aucell",
            expression_mtx,
            regulons_gmt,
            "--output",
            auc_output,
            "--num_workers",
            max(1, int(cores)),
        ]
        if seed is not None:
            command.extend(["--seed", str(int(seed))])
        _scenic_run_command(
            command,
            verbose=verbose,
            label="SCENIC AUCell scoring",
        )
    else:
        log_message(
            "Reusing existing SCENIC AUCell output",
            verbose=verbose,
        )

    return {"auc_output": auc_output}
