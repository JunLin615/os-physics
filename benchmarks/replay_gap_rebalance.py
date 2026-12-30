"""Rebalance an oblique coupon with adaptive P2 surface integration."""
import argparse
from functools import partial
import json

import numpy as np
from scipy.sparse import eye, kron

from benchmarks.replay_gap_patch import audit
from os_physics import _sparse
from os_physics.contact_range import contact_matrix


def update(k, f, t, field, faces, gaps, spring, *, level, tolerance_N):
    if not np.isfinite(tolerance_N) or tolerance_N <= 0:
        raise ValueError("choose positive residual tolerance in N")
    project = kron(eye(len(gaps)), [[.6, .8, 0.]], format="csr")
    normal = project @ t
    base = t.T @ k @ t
    history = []
    for step in range(65):
        excess = project @ field-np.asarray(gaps, float)
        blocks = [contact_matrix(excess[face], depth=level) for face in faces]
        stiffness = _sparse.matrix(faces, blocks, len(gaps))*(spring*.01**2/len(faces))
        load = stiffness @ excess
        residual = t.T @ (k @ field-f)+normal.T @ load
        norm = float(max(abs(residual)))
        history.append(dict(residual_N=norm, compression_N=float(load.sum()),
                            share=float(stiffness.sum()/(spring*.01**2))))
        if norm <= tolerance_N or step == 64:
            break
        solve = _sparse.factor(base+normal.T @ stiffness @ normal, "coupon tangent")
        field = field-t @ solve(residual)
    return field, dict(level=level, within=norm <= tolerance_N, history=history)


def study(level, subdivisions=0, depth=10, tolerance_N=1.e-9):
    return audit(subdivisions, depth, update=partial(update, level=level, tolerance_N=tolerance_N))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, nargs="+", default=[0, 2, 4, 6, 8])
    parser.add_argument("--subdivisions", type=int, default=0)
    parser.add_argument("--depth", type=int, default=10)
    parser.add_argument("--tolerance-N", type=float, default=1.e-9)
    args = vars(parser.parse_args())
    levels = args.pop("levels")
    print(json.dumps([study(level, **args) for level in levels], allow_nan=False))
