"""Continuous tensor heat elements independent of mechanical cell boundaries."""
from functools import partial, reduce
import json
from math import lcm
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import legder, leggauss, legvander

from .bow_three import assembly as mechanics
from .bow_transient import transient


def basis(cells, order, length, x):
    """Nodal values and physical slopes, x in (0,1) away from cell ends."""
    i = (x*cells).astype(int)
    nodes = np.linspace(-1, 1, order+1)
    c = np.linalg.inv(legvander(nodes, order))
    t = 2*(x*cells-i)-1
    u = np.zeros((len(x), cells*order+1))
    d = np.zeros_like(u)
    indices = (np.arange(len(x))[:, None], order*i[:, None]+np.arange(order+1))
    u[indices] = legvander(t, order) @ c
    d[indices] = legvander(t, order-1) @ legder(c)*(2*cells/length)
    return u, d


def line(n, p, m, q, length, vertical):
    # Every mechanical and thermal break occurs on this uniform refinement.
    k = lcm(n, m)
    t, w = leggauss(max(p, q)+1)
    x = (np.arange(k)[:, None]+(1+t)/2).ravel()/k
    w = np.tile(w*length/(2*k), k)
    u, d = basis(n, p, length, x)
    f, g = basis(m, q, length, x)
    if vertical:
        # The first two coordinates prescribe bottom and top means.
        z = np.linspace(0, 1, m*q+1)
        transform = np.column_stack((1-z, z, np.eye(len(z))[:, 1:-1]))
    else:
        def parity(count, sign):
            eye = np.eye(count)
            out = (eye+sign*eye[::-1])[:, :count//2]
            if sign == 1 and count % 2:
                out = np.column_stack((out, eye[:, count//2]))
            return out

        u = u @ parity(u.shape[1], 1)
        d = d @ parity(d.shape[1], -1)
        # Replace the innermost pair (or center) by unity. Remove
        # the mean from every other mode to preserve face readings.
        modes = parity(f.shape[1], 1)[:, :-1]
        transform = np.column_stack((np.ones(f.shape[1]), modes-w @ f @ modes/length))
    f, g = f @ transform, g @ transform
    weighted = w[:, None]*f
    return f.T @ weighted, g.T @ (w[:, None]*g), u.T @ weighted, d.T @ weighted


def thermal(case, n, p, m, q, *, heat_capacity=2.4e6, conductivity=150., film=1e4):
    if type(m) is not int or m < 1 or type(q) is not int or q not in (1, 2, 3, 4):
        raise ValueError("positive heat cell count and order 1 through 4 required")
    L, H = case["width_m"], case["thickness_m"]
    xy = line(n, p, m, q, L, False)
    z = line(n, p, m, q, H, True)
    axes = xy, xy, z

    def product(i, start):
        return reduce(np.kron, (axis[start+int(i == j)] for j, axis in enumerate(axes)))

    capacity = heat_capacity*product(None, 0)
    conductance = conductivity*sum(product(i, 0) for i in range(3))
    faces = np.eye(m*q+1)[:2]
    conductance += film*reduce(np.kron, (xy[0], xy[0], faces.T @ faces))
    scale = case["E_Pa"]*case["alpha_per_K"]/(1-2*case["nu"])
    coupling = scale*np.vstack([product(i, 2) for i in range(3)])
    return coupling, capacity, conductance


def assembly(case, thermal_degree, lateral_degree, *, n, p, m, q, density=2700.,
             heat_capacity=2.4e6, conductivity=150., film=1e4):
    mass, old, new, *_, row = mechanics(case, 1, 0, n=n, p=p, density=density)
    heat = thermal(case, n, p, m, q, heat_capacity=heat_capacity, conductivity=conductivity, film=film)
    return mass, old, new, *heat, row


def study(case, n, p, m, q):
    build = partial(assembly, n=n, p=p, m=m, q=q)
    frozen, coupled = [transient(case, feedback=flag, thermal_degree=m*q, assembly=build)
                       for flag in (False, True)]
    delta = [b["mean_change_rad"]-a["mean_change_rad"]
             for a, b in zip(frozen["windows"], coupled["windows"], strict=True)]
    return dict(cells=n, order=p, heat_cells=m, heat_order=q, feedback_rad=delta,
                frozen=frozen, coupled=coupled)


if __name__ == "__main__":
    case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
    case["patches_m"] = [.00025, .0002, .0002]
    for n, p in [(3, 2), (2, 3)]:
        for m, q in [(1, 4), (2, 2), (3, 2), (2, 3)]:
            print(json.dumps(study(case, n, p, m, q), allow_nan=False), flush=True)
