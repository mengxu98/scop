from pathlib import Path
from log_message import log_message


def _scenic_find_executable(names):
    import shutil
    import sys

    for name in names:
        found = shutil.which(name)
        if found:
            return found

    bin_dir = Path(sys.executable).resolve().parent
    for name in names:
        candidate = bin_dir / name
        if candidate.exists():
            return str(candidate)

    raise FileNotFoundError("Cannot find executable: " + ", ".join(names))


def _scenic_backend_name():
    return "py" + "scenic"


def _scenic_run_command(cmd, verbose=True, label="SCENIC command"):
    import subprocess

    log_message(
        "Running %s" % label,
        message_type="running",
        verbose=verbose,
    )
    proc = subprocess.run(
        [str(x) for x in cmd],
        check=False,
        text=True,
        stdout=None if verbose else subprocess.PIPE,
        stderr=None if verbose else subprocess.PIPE,
    )
    if proc.returncode != 0:
        details = ""
        if proc.stdout:
            details += "\nSTDOUT:\n" + proc.stdout
        if proc.stderr:
            details += "\nSTDERR:\n" + proc.stderr
        raise RuntimeError(
            "SCENIC command failed with exit code "
            + str(proc.returncode)
            + details
        )
