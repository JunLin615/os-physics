"""Prescribe identical cooling on a synthetic plate and test against harmonic fields."""
import argparse
import json

import numpy as np
from scipy.sparse import diags

from os_physics import solve
from os_physics.assembly import _conduction
from .fixture_hex import _line, _responses, _tensor

L, W, D = .020, .008, .004
A, B = 5*np.pi/L, np.pi/W


def flux(x, y):
    """Positive outward flux on z=0, W/m²."""
    return 2500.+400.*np.cos(A*x)*(1.+np.cos(B*y))


def offset(x, y, z):
    """Exact temperature relative to the isothermal top, in K."""
    dz = D-z

    def depth(k):
        return np.sinh(k*dz)/(k*np.cosh(k*D))

    return -(2500.*dz+400.*np.cos(A*x)*(
        depth(A)+np.cos(B*y)*depth(np.hypot(A, B))))/100.


def _brick(counts, order):
    lines = [_line(n, h) for n, h in zip(counts, (L, W, D))]
    stiffness = 100.*sum(_tensor(*(
        line[int(i == j)].T @ diags(line[2]) @ line[int(i == j)]
        for j, line in enumerate(lines))) for i in range(3))
    shape = tuple(2*n+1 for n in counts)
    xyz = np.stack(np.meshgrid(*(np.linspace(0, h, n)
                                  for h, n in zip((L, W, D), shape)), indexing="ij"), -1)
    grid = np.arange(np.prod(shape)).reshape(shape)
    u, _, wx = _line(counts[0], L, order)
    v, _, wy = _line(counts[1], W, order)
    face = _tensor(u, v)
    bottom = grid[:, :, 0].ravel()
    x, y = (face @ xyz.reshape(-1, 3)[bottom, :2]).T
    power = np.kron(wx, wy)*flux(x, y)
    loads = np.zeros(grid.size)
    loads[bottom] = face.T @ power
    corners = grid[::2, ::2, ::2].ravel()
    return xyz.reshape(-1, 3), stiffness, loads, corners, power[x > .018].sum()


def _tetra(counts, order):
    mesh = solve(dict(kind="mesh", shape=list(counts), frame="bench", size_m=[L, W, D]))
    xyz = np.array(mesh["nodes_m"])
    cells = np.array(mesh["tetrahedra"])
    stiffness, _, _ = _conduction(xyz, cells, [0]*len(cells), np.array([100.]))
    # A square mapped to a reference triangle has Jacobian 1-u.
    s, w = np.polynomial.legendre.leggauss(order)
    u, v = (a.ravel() for a in np.meshgrid((1+s)/2, (1+s)/2, indexing="ij"))
    basis = np.column_stack((u, (1-u)*v, (1-u)*(1-v)))
    faces = np.array(mesh["faces"]["z-"])
    vertices = xyz[faces]
    a, b, c = vertices.transpose(1, 0, 2)
    jac = np.linalg.norm(np.cross(b-a, c-a), axis=1)
    x, y = np.moveaxis(basis @ vertices[:, :, :2], -1, 0)
    power = jac[:, None]*np.kron(w, w)/4*(1-u)*flux(x, y)
    loads = np.bincount(faces.ravel(), (power @ basis).ravel(), minlength=len(xyz))
    return xyz, stiffness, loads, np.arange(len(xyz)), power[x > .018].sum()


def study(plane=2, layers=2, order=8):
    """Check boundary integration separately from temperature at common corners."""
    if any(type(n) is not int or n < 1 for n in (plane, layers, order)) or order < 2:
        raise ValueError("positive mesh counts and integration order >= 2 required")
    counts = (10*plane, 2*plane, layers)
    exact = 2500.*L*W
    shoe = W*(2500.*.002-400./A)
    # Integral of x cos(Ax) from 0 to L is -2/A².
    moment = exact*L/2-800.*W/A**2
    rows = []
    for method, assemble in (("Q2", _brick), ("P1", _tetra)):
        xyz, stiffness, loads, corners, patch = assemble(counts, order)
        top = np.flatnonzero(np.isclose(xyz[:, 2], D, atol=1e-14, rtol=0.))
        delta = _responses(stiffness, top, -loads)
        error = delta[corners]-offset(*xyz[corners].T)
        rows.append(dict(method=method, power_error_W=loads.sum()-exact,
                         shoe_error_W=patch-shoe, x_moment_error_Wm=loads @ xyz[:, 0]-moment,
                         balance_W=(stiffness[top] @ delta).sum()-loads.sum(),
                         corner_count=len(corners), max_corner_error_K=np.max(np.abs(error)),
                         rms_corner_error_K=np.sqrt(np.mean(error**2))))
    return dict(plane=plane, layers=layers, order=order, exact_W=exact,
                exact_shoe_W=shoe, exact_x_moment_Wm=moment, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plane", type=int, default=2)
    parser.add_argument("--layers", type=int, default=2)
    parser.add_argument("--order", type=int, default=8)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
