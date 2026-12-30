"""How much does local flux smoothing change the frozen thermal solution?"""
import argparse
import json

import numpy as np
from scipy.sparse import diags, vstack

from .fixture_feedback import study
from .fixture_hex import _responses
from .fixture_weighted import average


def compare(A, top, loss, direct, weighted):
    """Test the energy estimate using independent temperatures with a common top.

    A is the smoothed matrix. A+loss is the direct one. Loss acts only
    on free nodes. Temperatures share the same reference.
    """
    loss = loss.tocsr(copy=True)
    loss.eliminate_zeros()
    ids = np.unique(loss.nonzero())
    if np.intersect1d(ids, top).size:
        raise ValueError("expected free contact nodes")
    if len(ids):
        # Pull back to just the contact nodes without a dense volume inverse.
        rhs = np.zeros((A.shape[0], len(ids)))
        rhs[ids] = np.eye(len(ids))
        R = np.linalg.cholesky(_responses(A, top, rhs)[ids])
        values = np.linalg.eigvalsh(R.T @ (loss[ids][:, ids] @ R))
        low, high = values[0], values[-1]
    else:
        low = high = 0.
    delta = weighted-direct
    residual = loss @ direct
    return dict(support=len(ids), min_ratio=low, max_ratio=high,
                lost_WK=direct @ residual, upper_WK=high*(direct @ residual),
                energy_WK=delta @ (A @ delta), max_delta_K=abs(delta).max(),
                closure_K=abs(delta-_responses(A, top, residual)).max())


def rebalance(K, top, background, area, heater, H, points, force, plane):
    """Reassemble both Robin operators, using the same top, heater and pressure."""
    from .fixture_feedback import _cool

    _, d, _, B = average(points, force, H, plane)
    base = K+background.T @ diags(2500*area) @ background
    # Background cooling also contributes to the bath load in _cool.
    direct, weighted = [_cool(K, top, vstack([background, G]), np.r_[2500*area, .4*f], heater)
                        for G, f in ((H, force), (B, d))]
    reduced = B.T @ diags(.4*d) @ B
    loss = H.T @ diags(.4*force) @ H-reduced
    return compare(base+reduced, top, loss, direct, weighted)


if __name__ == "__main__":
    from .fixture_trace_exact import frozen

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--ratios", type=int, nargs="+", default=[1, 2])
    args = parser.parse_args()
    source = study("P1", 4, 8, 1, 4, trilinear=True, reverse_z=args.reverse_z,
                   heater_W=1.e-5, include_temperature=True,
                   initial_delta_K=np.full(41*9*9, .1))
    print(json.dumps(frozen(source, args.ratios, variance=True), allow_nan=False))
