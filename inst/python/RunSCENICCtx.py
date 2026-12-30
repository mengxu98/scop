from pathlib import Path
from log_message import log_message


def RunSCENICCtx(
    expression_mtx,
    ranking_dbs,
    motif_annotations,
    adj_output,
    ctx_output,
    cores=1,
    force=False,
    verbose=True,
):
    """Run SCENIC cisTarget pruning."""
    from . import (
        _scenic_backend_name,
        _scenic_find_executable,
        _scenic_run_command,
    )

    expression_mtx = str(Path(expression_mtx).expanduser())
    motif_annotations = str(Path(motif_annotations).expanduser())
    ranking_dbs = [str(Path(x).expanduser()) for x in ranking_dbs]
    adj_output = str(Path(adj_output).expanduser())
    ctx_output = str(Path(ctx_output).expanduser())
    Path(ctx_output).parent.mkdir(parents=True, exist_ok=True)

    if force or not Path(ctx_output).exists():
        scenic = _scenic_find_executable([_scenic_backend_name()])
        num_workers = max(int(cores), len(ranking_dbs))
        if num_workers != int(cores):
            log_message(
                "SCENIC ctx requires at least one worker per ranking database; using %d workers"
                % num_workers,
                message_type="warning",
                verbose=verbose,
            )
        _scenic_run_command(
            [
                scenic,
                "ctx",
                adj_output,
                *ranking_dbs,
                "--annotations_fname",
                motif_annotations,
                "--expression_mtx_fname",
                expression_mtx,
                "--output",
                ctx_output,
                "--num_workers",
                num_workers,
            ],
            verbose=verbose,
            label="SCENIC cisTarget pruning",
        )
    else:
        log_message(
            "Reusing existing SCENIC ctx output",
            verbose=verbose,
        )

    return {"ctx_output": ctx_output}
