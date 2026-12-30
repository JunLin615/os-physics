"""Enclose the remaining nodal imbalance after rebalanced P2 quadrature."""
import argparse
from fractions import Fraction as Q
from functools import partial
import json
from math import inf, nextafter

from benchmarks.replay_gap_patch import audit
from benchmarks.replay_gap_rebalance import update
from benchmarks.replay_gap_coupled import _apply, _rows
from os_physics.contact_range import contact_weights


def assess(k, f, t, field, faces, gaps, spring, *, depth, level, estimate=None):
    field, report = update(k, f, t, field, faces, gaps, spring, level=level, tolerance_N=1.e-9)
    xyz = list(map(Q, field.tolist()))
    excess, lo, hi, scale = imbalance(k, f, xyz, faces, gaps, spring, depth)
    # Cartesian free coordinates only, each row selects a single DOF.
    select = _rows(t.T)
    if not all(len(row) == 1 and row[0][1] == 1 for row in select):
        raise ValueError("expected Cartesian free coordinates")
    lower = upper = Q(0)
    for ((i, _),) in select:
        lower = max(lower, lo[i], -hi[i])
        upper = max(upper, -lo[i], hi[i])
    report["integrated_residual_inf_N"] = [max(0., nextafter(float(lower), -inf)),
                                            nextafter(float(upper), inf)]
    if estimate is not None:
        report["error"] = estimate(k, [row[0][0] for row in select], lo, hi, scale*len(faces))
    return field, report


def imbalance(k, f, xyz, faces, gaps, spring, depth):
    """Enclose the full-face imbalance without rounding a corrected field."""
    excess = [(3*xyz[3*i]+4*xyz[3*i+1])/5-g for i, g in enumerate(gaps)]
    residual = [v-Q(float(load)) for v, load in zip(_apply(_rows(k), xyz), f)]
    lo, hi = residual.copy(), residual.copy()
    scale = Q(spring)*Q(.01)**2/len(faces)
    for nodes in faces:
        rows = contact_weights([excess[i] for i in nodes], depth=depth)
        for i, (a, b) in zip(nodes, rows):
            for axis, n in enumerate((Q(3, 5), Q(4, 5))):
                lo[3*i+axis] += n*scale*a
                hi[3*i+axis] += n*scale*b
    return excess, lo, hi, scale


def study(level, depth=8):
    return audit(0, depth, update=partial(assess, depth=depth, level=level))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=8)
    parser.add_argument("--levels", type=int, nargs="+", default=[0, 2, 4, 6])
    args = parser.parse_args()
    print(json.dumps([study(level, args.depth) for level in args.levels], allow_nan=False))
