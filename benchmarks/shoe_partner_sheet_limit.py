"""Can any depth-uniform P1 sheet reproduce the full platen thermal load?"""
import argparse
import json

import numpy as np
from scipy.optimize import linprog


# In free (y,z) corner order take four normal loads and the four
# independent lateral components y10, z01, z11, y11. The other four
# lateral components are their negatives. Scale 7/30 N/K follows from
# E alpha/(1-2 nu) times V (one sixth of 1e-7 m³) divided by .01 m.
H = np.array([[0, 0, 0, -10, -10, 0], [0, 0, 0, 0, 0, -10],
              [0, 0, -10, 0, 0, 0], [-10, -10, 0, 0, 0, 0],
              [1, 0, 0, 0, 0, 1], [0, 1, 1, 0, 0, 0],
              [1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0]])
P = np.array([[1, 0, 1, 2], [1, 1, 0, 2], [1, 2, 0, 1],
              [2, 1, 0, 1], [2, 0, 1, 1], [1, 0, 2, 1]])/4
W = np.array([0, 1, -1, 0, 0, 0, 20, -20])
SCALE = 7/30


def estimate(means, nonnegative):
    """Analytical lower estimates and primal minimax replay for one snapshot."""
    m = np.asarray(means, float)
    if m.shape != (6,) or not np.isfinite(m).all() or type(nonnegative) is not bool:
        raise ValueError("six finite platen cell means and boolean sign constraint required")
    M = H @ P
    b = H @ m
    # W M = 0 for every sheet, including those that change total heat.
    floor = abs(W @ b)/np.sum(abs(W))
    if nonnegative:
        # M[0] + 2.5 sum(P, axis=0) = [-5, 0, 0, 0].
        floor = max(floor, b[0]+2.5*m.sum())
    scale = abs(m).max() or 1.
    result = linprog([0.]*4+[1.], A_ub=np.c_[np.vstack([M, -M]), -np.ones(16)],
                     b_ub=np.r_[b, -b]/scale,
                     A_eq=np.r_[P.sum(axis=0), 0.][None, :], b_eq=[m.sum()/scale],
                     bounds=[(0. if nonnegative else None, None)]*4+[(0., None)])
    report = dict(nonnegative=nonnegative, lower_N=float(SCALE*floor), status=int(result.status))
    if result.success:
        T = result.x[:4]*scale
        # Independently evaluate this candidate in physical units.
        error = SCALE*abs(H @ (P @ T-m)).max()
        report.update(sheet_K=T.tolist(), load_error_N=float(error), min_K=float(T.min()),
                      heat_error_J=float(.1*(P @ T-m).mean()))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("overlap", help="shoe_partner_return --transfer overlap output")
    with open(parser.parse_args().overlap, encoding="utf-8") as stream:
        fields = np.array(json.load(stream)["cell_means_K"])
    if fields.ndim != 2 or fields.shape[1] != 12:
        raise ValueError("expected paired six-cell snapshots")
    print(json.dumps([[estimate(m, flag) for flag in (False, True)] for m in fields[:, 6:]],
                     allow_nan=False))
