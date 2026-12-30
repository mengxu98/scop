from log_message import log_message


def fix_transition_matrix(kernel, verbose=True):
    """
    Fix transition matrix to be row stochastic (rows sum to 1).

    This function ensures the transition matrix is valid for CellRank estimators
    by cleaning NaN/Inf values, clipping negatives, adding self-loops where needed,
    and normalizing rows to sum to 1.

    Parameters
    ----------
    kernel : cellrank.kernels.Kernel
        The kernel object with a transition_matrix attribute
    verbose : bool
        Whether to log messages

    Returns
    -------
    bool
        True if matrix was modified, False otherwise
    """
    try:
        import numpy as np
        from scipy.sparse import diags, issparse

        tmat = kernel.transition_matrix
        matrix_modified = False

        if verbose:
            log_message(
                "Validating and fixing transition matrix...",
                message_type="info",
                verbose=verbose,
            )

        if issparse(tmat):
            if np.any(np.isnan(tmat.data)) or np.any(np.isinf(tmat.data)):
                if verbose:
                    log_message(
                        "Cleaning NaN/Inf values...",
                        message_type="warning",
                        verbose=verbose,
                    )
                tmat.data[np.isnan(tmat.data)] = 0
                tmat.data[np.isinf(tmat.data)] = 0
                tmat.eliminate_zeros()
                matrix_modified = True
        else:
            if np.any(np.isnan(tmat)) or np.any(np.isinf(tmat)):
                if verbose:
                    log_message(
                        "Cleaning NaN/Inf values...",
                        message_type="warning",
                        verbose=verbose,
                    )
                tmat[np.isnan(tmat)] = 0
                tmat[np.isinf(tmat)] = 0
                matrix_modified = True

        if issparse(tmat):
            if np.any(tmat.data < 0):
                if verbose:
                    log_message(
                        "Clipping {.val {(tmat.data < 0).sum()}} negative values to zero...",
                        message_type="warning",
                        verbose=verbose,
                    )
                tmat.data = np.maximum(tmat.data, 0)
                matrix_modified = True
        else:
            if np.any(tmat < 0):
                if verbose:
                    log_message(
                        "Clipping negative values to zero...",
                        message_type="warning",
                        verbose=verbose,
                    )
                tmat = np.maximum(tmat, 0)
                matrix_modified = True

        if issparse(tmat):
            diag_values = tmat.diagonal()
            min_self_loop = 0.01
            needs_self_loop = diag_values < min_self_loop

            if np.any(needs_self_loop):
                if verbose:
                    log_message(
                        "Adding self-loops to {.val {needs_self_loop.sum()}} cells for matrix primitivity...",
                        message_type="info",
                        verbose=verbose,
                    )

                tmat = tmat.tolil()
                for i in np.where(needs_self_loop)[0]:
                    tmat[i, i] = min_self_loop
                tmat = tmat.tocsr()
                matrix_modified = True

        row_sums = np.array(tmat.sum(axis=1)).flatten()
        zero_rows = row_sums < 1e-10

        if np.any(zero_rows):
            if verbose:
                log_message(
                    "Found {.val {zero_rows.sum()}} zero rows. Setting to self-loops...",
                    message_type="warning",
                    verbose=verbose,
                )

            if issparse(tmat):
                tmat = tmat.tolil()
                for i in np.where(zero_rows)[0]:
                    tmat[i, i] = 1.0
                tmat = tmat.tocsr()
            else:
                for i in np.where(zero_rows)[0]:
                    tmat[i, :] = 0
                    tmat[i, i] = 1.0

            row_sums = np.array(tmat.sum(axis=1)).flatten()
            matrix_modified = True

        if not np.allclose(row_sums, 1.0, rtol=1e-6, atol=1e-8):
            log_message(
                "Normalizing rows (current range: {.val {format(row_sums.min(), '.8f')}} - {.val {format(row_sums.max(), '.8f')}})...",
                message_type="info",
                verbose=verbose,
            )

            row_sums_safe = np.maximum(row_sums, 1e-10)

            if issparse(tmat):
                tmat = diags(1.0 / row_sums_safe) @ tmat
            else:
                tmat = tmat / row_sums_safe[:, np.newaxis]

            matrix_modified = True

        final_row_sums = np.array(tmat.sum(axis=1)).flatten()

        if issparse(tmat):
            has_negative = np.any(tmat.data < -1e-10)
        else:
            has_negative = np.any(tmat < -1e-10)

        rows_sum_to_one = np.allclose(final_row_sums, 1.0, rtol=1e-6, atol=1e-8)

        if has_negative and verbose:
            log_message(
                "Warning: Matrix still has negative values after fixing",
                message_type="warning",
                verbose=verbose,
            )

        if not rows_sum_to_one and verbose:
            log_message(
                "Warning: Matrix rows still don't sum to 1 (range: {.val {format(final_row_sums.min(), '.8f')}} - {.val {format(final_row_sums.max(), '.8f')}})",
                message_type="warning",
                verbose=verbose,
            )

        if matrix_modified:
            kernel._transition_matrix = tmat
            if verbose:
                log_message(
                    "Matrix fixed and validated (row sums: {.val {format(final_row_sums.min(), '.8f')}} - {.val {format(final_row_sums.max(), '.8f')}})",
                    message_type="success",
                    verbose=verbose,
                )
        elif verbose:
            log_message(
                "Matrix validation passed (row sums: {.val {format(final_row_sums.min(), '.8f')}} - {.val {format(final_row_sums.max(), '.8f')}})",
                message_type="success",
                verbose=verbose,
            )

        return matrix_modified

    except Exception as e:
        if verbose:
            log_message(
                "Matrix validation encountered error: {.val {e}}. Proceeding with original matrix...",
                message_type="warning",
                verbose=verbose,
            )
        return False
