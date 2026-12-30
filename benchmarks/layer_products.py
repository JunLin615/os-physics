"""Exact mixed mass entries for small transfer grids, including accumulation."""
from collections import defaultdict
from fractions import Fraction as Q
import json

import numpy as np

from os_physics._rational_overlay import Overlay
from os_physics.thermal_overlap import _candidates, _grid, operators
from .layer_rational import grids


def mixed(source, target):
    sx, sc, *_ = _grid(source)
    tx, tc, *_ = _grid(target)
    if any(not np.array_equal(source[k], target[k]) for k in ("frame", "origin_m", "size_m")):
        raise ValueError("same box and frame required")
    axes = [np.unique(tx[:, :, i]) for i in range(3)]
    overlay = Overlay(sx, tx)
    entries = defaultdict(Q)
    for i, xyz in enumerate(sx):
        for j in _candidates(xyz, axes, target["shape"]):
            for u, v, f in overlay.cut(i, j, xyz, tx[j], exact=True):
                # E[lambda_a lambda_b]=(1+delta_ab)/20 on a tetrahedron.
                block = v.T @ u+np.outer(v.sum(axis=0), u.sum(axis=0))
                block *= f*overlay.source[i]/20
                for (r, c), val in np.ndenumerate(block):
                    entries[int(tc[j, r]), int(sc[i, c])] += val
    overlay.check()
    if sum(entries.values()) != sum(overlay.source):
        raise ArithmeticError("mixed masses fail partition of unity")
    return dict(entries)


def compare(source, target):
    exact = mixed(source, target)
    if exact != {(j, i): v for (i, j), v in mixed(target, source).items()}:
        raise ArithmeticError("reverse integrals disagree")
    result = dict(entries=len(exact))
    for key, flag in (("floating", False), ("rational", True)):
        m = operators(source, target, rational_clip=flag)["cross_m3"].tocoo()
        actual = {(int(i), int(j)): Q(v) for i, j, v in zip(m.row, m.col, m.data) if v}
        errors = [abs(actual.get(k, 0)-exact.get(k, 0)) for k in actual.keys() | exact.keys()]
        result[key] = dict(missing=len(exact.keys()-actual.keys()),
                           spurious=len(actual.keys()-exact.keys()),
                           different=sum(float(v) != actual.get(k, 0) for k, v in exact.items()),
                           max_abs_m3=float(max(errors)), total_abs_m3=float(sum(errors)))
    return result


if __name__ == "__main__":
    for label, a, b in grids():
        print(json.dumps(dict(name=label, **compare(a, b)), allow_nan=False), flush=True)
