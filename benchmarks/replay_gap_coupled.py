"""Retain corrections to the sampled contact solution below a displacement ulp."""
import argparse
from fractions import Fraction as Q
import json
from math import ulp
from unittest.mock import patch

import numpy as np
from scipy.sparse import diags

from benchmarks.replay_gap import coupon, reference, solve
from os_physics import _sparse, _stops


def _rows(a):
    csr = a.tocsr()
    return [[(j, Q(float(v))) for j, v in zip(csr.indices[p:q], csr.data[p:q])]
            for p, q in zip(csr.indptr, csr.indptr[1:])]


def _apply(rows, x):
    return [sum((v*x[j] for j, v in row), Q(0)) for row in rows]


def refine(k, f, b, stiffness, gap, steps):
    """Undamped Newton corrections with exact residuals on stored operators."""
    if type(steps) is not int or steps < 0:
        raise ValueError("choose nonnegative correction count")
    x = list(map(Q, _sparse.factor(k, "detached bar")(f).tolist()))
    bulk, normal, scatter = map(_rows, (k, b, b.T))
    rhs = list(map(Q, f.tolist()))
    springs = list(map(Q, stiffness.tolist()))
    history = []
    for step in range(steps+1):
        excess = [v-Q(gap) for v in _apply(normal, x)]
        active = [i for i, d in enumerate(excess) if d > 0]
        loads = [s*max(d, 0) for s, d in zip(springs, excess)]
        residual = [v-a-c for v, a, c in zip(rhs, _apply(bulk, x), _apply(scatter, loads))]
        history.append(dict(active=active, compression_N=float(sum(loads)),
                            min_abs_excess_m=float(min(map(abs, excess))),
                            residual_inf_N=float(max(map(abs, residual)))))
        if step == steps:
            break
        tangent = k+b.T @ diags(stiffness*np.array([d > 0 for d in excess])) @ b
        dx = _sparse.factor(tangent, "contact tangent")(np.array(residual, float))
        x = [v+Q(float(d)) for v, d in zip(x, dx)]
    rounded = np.array(x, float)
    stored = [v-Q(gap) for v in _apply(normal, list(map(Q, rounded.tolist())))]
    return dict(history=history, rounded_active=[i for i, d in enumerate(stored) if d > 0],
                projected_active=np.flatnonzero(b @ rounded > gap).tolist())


def audit(offset, steps=4):
    model = coupon()
    gap = 2.4e-6+offset*ulp(2.4e-6)
    model["anchors"]["right"]["stop"]["gap_m"] = gap
    original = _stops.equilibrium
    row = dict(offset=offset, reference=reference(gap, True), gap_hex=gap.hex())

    def observe(groups, x, cells, edges, k, f, u, t, hint):
        if u.any():
            raise ValueError("expected homogeneous supports")
        b, area, _, patches = _stops._samples(groups, x, cells, edges, len(u))
        (_, _, spring, _, _), = patches
        row.update(refine(t.T @ k @ t, t.T @ f, b @ t, area*spring, gap, steps))
        result = original(groups, x, cells, edges, k, f, u, t, hint)
        row["native"] = dict(active=np.flatnonzero(b @ u > gap).tolist(),
                             compression_N=-result[1][0]["normal_force_N"])
        return result

    with patch.object(_stops, "equilibrium", observe):
        try:
            solve(model)
        except ValueError as exc:
            if not str(exc).startswith("stop equilibrium did not converge"):
                raise
            row["native"] = dict(unresolved=str(exc))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=int, nargs="+", default=[16, 23, 25])
    parser.add_argument("--steps", type=int, default=4)
    args = parser.parse_args()
    print(json.dumps([audit(i, args.steps) for i in args.offsets], allow_nan=False))
