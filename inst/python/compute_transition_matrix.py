from log_message import log_message


def compute_transition_matrix(kernel, verbose=True, **kwargs):
    """
    Compute transition matrix

    Parameters
    ----------
    kernel : cellrank.kernels.Kernel
        The kernel object
    verbose : bool
        Whether to log messages

    Returns
    -------
    bool
        True if matrix was computed, False otherwise
    """
    from . import fix_transition_matrix

    try:
        kernel.compute_transition_matrix(**kwargs)
        return fix_transition_matrix(kernel, verbose=verbose)
    except ValueError as e:
        if "not row stochastic" in str(e):
            if verbose:
                log_message(
                    "Transition matrix validation failed: {.val {e}}. Attempting to fix...",
                    message_type="warning",
                    verbose=verbose,
                )
            try:
                import numpy as np
                from scipy.sparse import issparse

                if hasattr(kernel, "connectivity"):
                    conn = kernel.connectivity
                elif hasattr(kernel, "_conn"):
                    conn = kernel._conn
                else:
                    if (
                        hasattr(kernel, "adata")
                        and "connectivities" in kernel.adata.obsp
                    ):
                        conn = kernel.adata.obsp["connectivities"]
                    else:
                        raise ValueError("Cannot access connectivity matrix")

                if issparse(conn):
                    row_sums = np.array(conn.sum(axis=1)).flatten()
                    row_sums_safe = np.maximum(row_sums, 1e-10)
                    from scipy.sparse import diags

                    tmat = diags(1.0 / row_sums_safe) @ conn
                else:
                    row_sums = conn.sum(axis=1, keepdims=True)
                    row_sums_safe = np.maximum(row_sums, 1e-10)
                    tmat = conn / row_sums_safe

                kernel._transition_matrix = tmat

                fix_transition_matrix(kernel, verbose=verbose)

                if verbose:
                    log_message(
                        "Transition matrix fixed successfully",
                        message_type="success",
                        verbose=verbose,
                    )
                return True
            except Exception as fix_error:
                if verbose:
                    log_message(
                        "Failed to fix transition matrix: {.val {fix_error}}",
                        message_type="error",
                        verbose=verbose,
                    )
                raise
        else:
            raise
