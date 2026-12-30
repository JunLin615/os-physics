"""Bound total compression throughout an affine gap box on one P2 mesh."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import inf, nextafter

import numpy as np

from benchmarks.replay_gap_coupled import _apply, _rows
from benchmarks.replay_gap_energy import _upper_root, study
from benchmarks.replay_gap_patch import audit
from os_physics import _sparse
from os_physics.contact_range import contact_range


def adjoint(k, f, t, field, faces, gaps, spring, *, lam):
    """Bound mean detached approach and peak adjoint normal compliance."""
    # In the mean of each quadratic triangle only edge nodes have weight.
    direction = (Q(3, 5), Q(4, 5))
    rhs = [Q(0)]*len(field)
    for face in faces:
        for i in face[3:]:
            for j, component in enumerate(direction):
                rhs[3*i+j] += component/(3*len(faces))
    free = []
    for row in _rows(t.T):
        if len(row) != 1 or row[0][1] != 1:
            raise ValueError("expected Cartesian free coordinates")
        free.append(row[0][0])
    a = k[free][:, free].T
    load = [rhs[i] for i in free]
    solve = _sparse.factor(a, "mean approach adjoint")
    w = list(map(Q, solve(np.array(load, float)).tolist()))
    rows = _rows(a)

    def residual():
        return [x-y for x, y in zip(load, _apply(rows, w))]

    correction = solve(np.array(residual(), float))
    w = [x+Q(v) for x, v in zip(w, correction.tolist())]
    error = Q(_upper_root(sum(x*x for x in residual())/Q(lam)**2))
    full = [Q(0)]*len(field)
    for i, value in zip(free, w):
        full[i] = value
    mean = sum(x*Q(v) for x, v in zip(full, f.tolist()))
    mean -= error*sum(abs(Q(v)) for v in f.tolist())
    profile = [(3*x+4*y)/5 for x, y in zip(full[::3], full[1::3])]
    peak = max(contact_range([profile[i] for i in face], 0)[1] for face in faces)
    peak += Q(5, 3)*error
    mean_gap = sum(gaps[i] for face in faces for i in face[3:])/(3*len(faces))
    coefficient = 1/(Q(spring)*Q(.01)**2)+peak
    if coefficient <= 0:
        raise ValueError("nonpositive compliance")
    return field, dict(lower_N=max(0., nextafter(float((mean-mean_gap)/coefficient), -inf)),
                       peak_m_N=nextafter(float(peak), inf))


def box(shape):
    first = None

    def verify(k, f, t, faces, coords, spring):
        nonlocal first
        state = (_rows(k), f.tolist(), _rows(t), faces, coords, spring)
        if first is None:
            first = state
        elif first != state:
            raise ValueError("cannot combine different stored systems")

    corners = [study(0, 2, verify=verify, signs=(-1, y, z), shape=shape)
               for y, z in product((-1, 1), repeat=2)]
    result = dict(shape=shape, small_offset=corners)
    if not all(row.get("minimum_excess_m", -inf) > 0 for row in corners):
        return dict(result, unresolved="strictly closed lower-offset face not established")
    upper = max(row["equilibrium_force_N"][1] for row in corners)
    lam = corners[0]["rebalanced"]["error"]["coercivity_N_m"]
    # Same stored bulk operator on every call. Average each profile exactly
    # rather than assuming that stored coordinates integrate to the midpoint.
    def check(*args):
        return adjoint(*args, lam=lam)
    rows = [audit(0, 0, verify=verify, signs=(1, y, z), shape=shape, update=check)
            for y, z in product((-1, 1), repeat=2)]
    if not all("rebalanced" in row for row in rows):
        return dict(result, unresolved="missing adjoint")
    lower = min(row["rebalanced"]["lower_N"] for row in rows)
    return dict(result, compression_N=[lower, upper], adjoints=[r["rebalanced"] for r in rows])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", type=int, nargs=3, default=[4, 2, 1])
    print(json.dumps(box(parser.parse_args().shape), allow_nan=False))
