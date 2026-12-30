"""Pair of square displacement gauges on the top of the sprung plate."""
from functools import partial
import json
from pathlib import Path

import numpy as np

from .bow_piecewise import matrices
from .bow_transient import transient


def mean(n, p, length, center, width):
    """Average an even piecewise trace over a physical interval in metres."""
    a, b = center-width/2, center+width/2
    if not -length/2 <= a < b <= length/2:
        raise ValueError("positive interval fully on face required")
    nodes = np.linspace(-length/2, length/2, n+1)
    t, w = np.polynomial.legendre.leggauss(p+1)
    V = np.polynomial.legendre.legvander
    coeff = np.linalg.inv(V(np.linspace(-1, 1, p+1), p))
    row = np.zeros(n*p+1)
    for i, (left, right) in enumerate(zip(nodes, nodes[1:])):
        lo, hi = max(a, left), min(b, right)
        if lo < hi:
            x = ((lo-left)+(hi-left)+(hi-lo)*t)/(right-left)-1
            row[p*i:p*(i+1)+1] += ((hi-lo)/(b-a)/2*w) @ V(x, p) @ coeff
    # Fold symmetric node pairs, retaining any center node only once.
    half = len(row)//2
    row[:half] += row[::-1][:half]
    return row[:len(row)-half]


def sensor(n, p, length, d, width):
    if not 0 < d < length/2:
        raise ValueError("positive separation within face required")
    center = mean(n, p, length, 0., width)
    offset = mean(n, p, length, d, width)
    return -length/d**2*np.kron(offset-center, np.kron(center, np.eye(n*p+1)[-1]))


def assembly(case, thermal_degree, lateral_degree, *, n, p, d, width):
    *forms, row = matrices(case, thermal_degree, lateral_degree, cells=(n,)*3, orders=(p,)*3)
    if d is not None:
        top = sensor(n, p, case["width_m"], d, width)
        row[:] = 0.
        row[-len(top):] = top
    return (*forms, row)


def study(n, p, d, width=.0001):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    build = partial(assembly, n=n, p=p, d=d, width=width)
    out = dict(cells=n, order=p, separation_m=d, width_m=width if d is not None else None)
    for key in ("frozen", "coupled"):
        out[key] = transient(case, feedback=key=="coupled", thermal_degree=6,
                             lateral_degree=4, assembly=build)
    out["feedback_rad"] = [b["mean_change_rad"]-a["mean_change_rad"]
                           for a, b in zip(out["frozen"]["windows"],
                                           out["coupled"]["windows"], strict=True)]
    return out


if __name__ == "__main__":
    for n, p in [(1, 4), (2, 2), (3, 2), (2, 3)]:
        for distance in (None, .00025, .0004):
            print(json.dumps(study(n, p, distance), allow_nan=False), flush=True)
