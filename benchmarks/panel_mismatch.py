"""Refit one immutable synthetic observation vector with competing probe dynamics."""
import argparse
from functools import lru_cache
import json
import math

import numpy as np
from scipy.optimize import linprog

from os_physics.panel_partition import solve
from .panel_scenarios import experiment
from .panel_volume import experiment as reference


def minimum_error(table, observed, bias):
    """Diagnostic minimax fit. Exact interval feasibility is tested separately."""
    names = list(observed)
    a = np.array([table[k]+[1., 0.] for k in names])
    b = np.array([observed[k] for k in names])
    constraints = np.vstack((a, -a))
    constraints[:, -1] = -1
    fit = linprog([0., 0., 0., 0., 1.], constraints, np.r_[b, -b],
                  A_eq=[[1., 1., 1., 0., 0.]], b_eq=[1.],
                  bounds=[(0., 1.)]*3+[bias, (0., None)])
    if not fit.success:
        return dict(unresolved=fit.message)
    residual = a @ fit.x-b
    return dict(error_K=float(max(abs(residual))), fractions=fit.x[:3].tolist(),
                bias_K=float(fit.x[3]), residual_K=dict(zip(names, residual.tolist())))


@lru_cache(maxsize=256)
def _table(ny, nz, capacity, lag, c):
    # Reference wire refinement changes only the observations.
    columns = [experiment(ny, nz, 1.e4, a, b, c, wire_J_K=capacity, lag_s=lag)
               for a, b in ((0., 0.), (1., 0.), (0., 1.))]
    return {k: [v[k] for v in columns] for k in columns[0]}


def compare(observed, *, ny=32, nz=16, capacities=(None, 0., .002),
            lags=(0., .003), contrasts=(-.5, 0., .5), allowance=.00025):
    if not (0 <= allowance < math.inf):
        raise ValueError("check reading allowance")
    if set(observed) != {"switch", "final", "short", "cooling"}:
        raise ValueError("expected both readings of both pulses")
    bias = [-.0005, .0005]
    bands = {k: [v-allowance, v+allowance] for k, v in observed.items()}
    for capacity in capacities:
        for lag in lags:
            for c in contrasts:
                row = dict(wire_J_K=capacity, lag_s=lag, depth_contrast=c, ny=ny, nz=nz)
                try:
                    table = _table(ny, nz, capacity, lag, c)
                    params = dict(source="synthetic fixed readings", responses_K=table,
                                  shared_bias_K=bias)
                    train = solve(**params, observations_K={k: bands[k] for k in ("switch", "final")})
                    joint = solve(**params, observations_K=bands)
                    row.update(training=train, joint=joint, minimax=minimum_error(table, observed, bias))
                except ArithmeticError as exc:
                    row["unresolved"] = str(exc)
                yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--volume", nargs=3, type=int, default=[16, 40, 16])
    p.add_argument("--cells", nargs="+", type=int, default=[64])
    p.add_argument("--ny", type=int, default=32)
    p.add_argument("--nz", type=int, default=16)
    p.add_argument("--lags", nargs="+", type=float, default=[0., .003])
    p.add_argument("--allowance", type=float, default=.00025)
    args = p.parse_args()
    for cells in args.cells:
        sensor = dict(depth_contrast=.5, wire_J_K=.002, lag_s=.003, cells=cells)
        result = dict(volume=args.volume, reference=sensor, allowance_K=args.allowance)
        try:
            values = reference(*args.volume, **sensor)
            result.update(observations_K=values, fits=list(compare(
                values, ny=args.ny, nz=args.nz, lags=args.lags, allowance=args.allowance)))
        except ArithmeticError as exc:
            result["unresolved"] = str(exc)
        print(json.dumps(result, allow_nan=False), flush=True)
