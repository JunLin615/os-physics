"""Separate in-plane heat modes from elastic resolution of a sprung plate."""
import json
from pathlib import Path

import numpy as np

from .bow_ramp import ramp
from .bow_transient import matrices, transient


def reference(case, q, lateral):
    """B, C, G by exact Legendre identities in each coordinate, no quadrature."""
    p, L, H = case["degree"], case["width_m"], case["thickness_m"]
    n = max(p, q, lateral)+1
    i = np.arange(n)
    mass = np.diag(1/(2*i+1))
    # dPj/dx = sum (2i+1) Pi for j>i and j-i odd on [-1,1].
    derivative = ((i[:, None] < i) & ((i[:, None]+i) % 2 == 1))*(2*i[:, None]+1)
    xy = np.eye(n)[:, :lateral+1:2]
    z = np.eye(n)[:, :q+1]
    z[:2, :2] = [[.5, .5], [-.5, .5]]
    z[:, 2:] -= np.eye(n)[:, :q-1]
    basis = (xy, xy, z)
    lengths = L, L, H

    def product(factors):
        a, b, c = factors
        return np.kron(a, np.kron(b, c))

    gram = [v.T @ mass @ v for v in basis]
    capacity = 2.4e6*L*L*H*product(gram)
    faces = np.vstack(((-1.)**i, np.ones(n))) @ z
    conductance = 1e4*L*L*product([*gram[:2], faces.T @ faces])
    blocks = []
    for axis, length in enumerate(lengths):
        grad = 2/length*derivative
        diff = grad @ basis[axis]
        factors = gram.copy()
        factors[axis] = diff.T @ mass @ diff
        conductance += 150*L*L*H*product(factors)
        overlap = []
        for j, v in enumerate(basis):
            modes = np.eye(n)[:, :p+1]
            if j < 2:
                modes = modes[:, int(j == axis)::2]
            if j == axis:
                modes = grad @ modes
            overlap.append(modes.T @ mass @ v)
        blocks.append(product(overlap))
    coupling = case["E_Pa"]*case["alpha_per_K"]/(1-2*case["nu"])*L*L*H*np.vstack(blocks)
    return coupling, capacity, conductance


def study(p, lateral, q=6):
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["degree"] = p
    direct = matrices(case, q, lateral)[3:6]
    exact = reference(case, q, lateral)
    errors = {name: float(np.max(abs(x-y))/np.max(abs(y)))
              for name, x, y in zip("BCG", direct, exact, strict=True)}
    settings = dict(thermal_degree=q, lateral_degree=lateral)
    instant = transient(case, **settings)["windows"]
    runs = []
    for duration in (0., .5, 2.):
        coupled = ramp(case, duration, **settings)
        frozen = ramp(case, duration, feedback=False, thermal_degree=q)
        delta = [x["mean_change_rad"]-y["mean_change_rad"]
                 for x, y in zip(coupled, frozen, strict=True)]
        runs.append(dict(duration_us=duration, feedback_rad=delta, coupled=coupled,
                         frozen_rad=[y["mean_change_rad"] for y in frozen]))
    difference = max(abs(x["mean_change_rad"]-y["mean_change_rad"])
                     for x, y in zip(instant, runs[0]["coupled"], strict=True))
    return dict(degree=p, thermal_degree=q, lateral_degree=lateral, relative_max=errors,
                instant_difference_rad=difference, runs=runs)


if __name__ == "__main__":
    for p in (3, 4):
        for lateral in (0, 2, 4):
            print(json.dumps(study(p, lateral), allow_nan=False), flush=True)
