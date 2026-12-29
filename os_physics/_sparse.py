"""Sparse assembly of repeated element blocks and scaled static solves."""
import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu


def matrix(indices, blocks, size):
    """Sum element contributions with duplicate COO entries."""
    indices = np.asarray(indices)
    width = indices.shape[1]
    rows = np.repeat(indices, width, axis=1).ravel()
    columns = np.tile(indices, (1,width)).ravel()
    operator = coo_matrix((np.asarray(blocks).ravel(), (rows, columns)),
                          shape=(size,size)).tocsr()
    operator.eliminate_zeros()
    return operator


def factor(A, hint):
    """Scale a symmetric positive definite operator and reject tiny pivots."""
    diagonal = A.diagonal()
    if np.any(diagonal <= 0) or not np.isfinite(diagonal).all():
        raise ValueError(hint)
    scale = 1/np.sqrt(diagonal)
    D = diags(scale)
    try:
        lu = splu((D @ A @ D).tocsc(), permc_spec="MMD_AT_PLUS_A",
                  diag_pivot_thresh=0, options={"SymmetricMode":True})
    except RuntimeError as exc:
        raise ValueError(hint) from exc
    pivots = lu.U.diagonal()
    if not np.isfinite(pivots).all() or min(pivots) <= len(scale)*np.finfo(float).eps:
        raise ValueError(hint)

    def solve(rhs):
        return scale * lu.solve(scale * rhs)
    return solve
