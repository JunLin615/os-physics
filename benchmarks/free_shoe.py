"""Free cooling against a tilted shoe, independent P1 and time references."""
import argparse
import json

import numpy as np
from scipy.linalg import expm

from os_physics import solve
if __package__:
    from .local_pulse import pulse
else:
    from local_pulse import pulse


def case(layers=4, steps=8, depth=1):
    data = pulse()
    data["source"] = "synthetic free cooling with prescribed x travel linear in y"
    data["parts"]["bar"]["shape"] = [layers, 1, 1]
    data["anchors"]["shoe"]["stop"].update(gap_m=3.7e-6, subdivisions=depth)
    data["thermal"].update(fixed_K={}, initial_K=310.,
                           times_s=np.linspace(0., 1., steps+1).tolist())
    return data


def reference(mesh, steps, uniform=False):
    # Only geometry/connectivity are shared. Reassemble the heat operator
    # from affine basis gradients and a clipped face integral.
    x = np.array(mesh["nodes_m"])
    capacity = np.zeros(len(x))
    H = np.zeros((len(x), len(x)))
    nodes, weights = np.polynomial.legendre.leggauss(3)
    rule = list(zip((nodes+1)/2, weights/2))
    for cell in mesh["tetrahedra"]:
        xyz = x[cell]
        basis = np.column_stack([np.ones(4), xyz])
        volume = abs(np.linalg.det(basis))/6
        grad = np.linalg.inv(basis)[1:]
        capacity[cell] += 1e6*volume/4
        H[np.ix_(cell, cell)] += 10*volume*(grad.T @ grad)
        face = np.array(cell)[xyz[:, 0] == .02]
        if len(face) != 3:
            continue
        # At each normalized y the triangle spans the interval between
        # its horizontal edge and diagonal. Integrate in z first.
        yz = x[face, 1:]/.01
        interpolate = np.linalg.inv(np.column_stack([np.ones(3), yz]))
        edge = float(yz[:, 1].sum() == 2)
        diagonal_up = np.any((yz == [0., 0.]).all(axis=1)) and np.any(
            (yz == [1., 1.]).all(axis=1))
        start = 0. if uniform else .37
        for a, wa in rule:
            y = start+(1-start)*a
            width = (y if diagonal_up else 1-y)-edge
            h = 1e4*.63**2 if uniform else 2e4*(y-.37)
            for b, wb in rule:
                shape = [1., y, edge+width*b] @ interpolate
                area = 1e-4*(1-start)*abs(width)*wa*wb
                H[np.ix_(face, face)] += area*h*np.outer(shape, shape)
    generator = -H/capacity[:, None]
    initial = np.full(len(x), 10.)
    exact = expm(generator) @ initial
    discrete = np.linalg.matrix_power(np.linalg.inv(np.eye(len(x))-generator/steps), steps) @ initial
    return (float(capacity @ (initial-exact)), float(capacity @ (initial-discrete)),
            discrete+300)


def compare(layers, steps, depth):
    result = solve(case(layers, steps, depth))
    mesh, fields = result["case"]["structure"], result["fields"]
    exact, implicit, temperature = reference(mesh, steps)
    uniform = reference(mesh, steps, True)[0]
    heat = sum(row["stop_feedback"]["heat_J"] for row in fields["intervals"])
    return dict(layers=layers, steps=steps, depth=depth, heat_J=heat, exact_time_J=exact,
                time_error_J=implicit-exact, quadrature_error_J=heat-implicit,
                max_node_error_vs_implicit_K=float(np.max(abs(temperature-fields["temperature_K"]))),
                uniform_minus_local_J=uniform-exact)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(case()))
    else:
        for args in [(4, n, 1) for n in (1, 4, 8, 16)] + [
                (4, 8, d) for d in (0, 2, 3)] + [(n, 8, 1) for n in (1, 2, 8, 16, 32)]:
            print(json.dumps(compare(*args)))
