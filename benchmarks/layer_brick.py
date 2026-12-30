"""Independent tensor-product elasticity for the synthetic bonded rod."""
import json

import numpy as np
from scipy.sparse import bmat, csr_matrix, kron
from scipy.sparse.linalg import spsolve

from .layer_sections import case

GRIDS = ((2, 1), (4, 1), (2, 2), (4, 2), (6, 2), (6, 4), (12, 4))
KNOTS = np.linspace(0, .02, 4)


def basis(grid, cell, x):
    """One-sided quadratic Lagrange functions and spatial derivatives."""
    h = grid[cell+1]-grid[cell]
    t = 2*(x-grid[cell])/h-1
    out = np.zeros((2, 2*len(grid)-1))
    out[:, 2*cell:2*cell+3] = [[t*(t-1)/2, 1-t*t, t*(t+1)/2],
                                [(2*t-1)/h, -4*t/h, (2*t+1)/h]]
    return out


def rule(grid, start, end, cuts=()):
    points, weights = np.polynomial.legendre.leggauss(3)
    for cell, (a, b) in enumerate(zip(grid, grid[1:])):
        a, b = max(start, a), min(end, b)
        if a >= b:
            continue
        ends = [a, *(c for c in cuts if a < c < b), b]
        for l, r in zip(ends, ends[1:]):
            for p, w in zip(points, weights):
                x = (l+r+(r-l)*p)/2
                yield x, w*(r-l)/2, basis(grid, cell, x)


def tensor(factors):
    a, b, c = factors
    if a.ndim == 1:
        return np.kron(np.kron(a, b), c)
    return kron(kron(csr_matrix(a), csr_matrix(b)), csr_matrix(c), format="csr")


def assemble(grids, side, law, profile, joint=.01):
    # Per-axis integrals of derivatives against values, and load vectors.
    maps, loads, thermal = [], [], []
    for k, grid in enumerate(grids):
        start, end = ((joint, .02) if side else (0., joint)) if not k else (0., .01)
        rows = list(rule(grid, start, end, KNOTS if not k else ()))
        maps.append(sum(w*np.einsum("ai,bj->abij", v, v) for x, w, v in rows))
        loads.append(sum(w*v for x, w, v in rows))
        thermal.append(loads[-1] if k else
                       sum(w*np.interp(x, KNOTS, profile)*v for x, w, v in rows))

    def form(i, j):
        return tensor([m[int(i == k), int(j == k)] for k, m in enumerate(maps)])

    nu, E = law["nu"], law["E_Pa"]
    mu = E/(2*(1+nu))
    lam = 2*mu*nu/(1-2*nu)
    gradients = [[form(i, j) for j in range(3)] for i in range(3)]
    laplace = sum(gradients[i][i] for i in range(3))
    K = bmat([[lam*gradients[i][j]+mu*gradients[j][i]+(mu*laplace if i == j else 0)
               for j in range(3)] for i in range(3)], format="csr")
    pressure = (3*lam+2*mu)*law["alpha_per_K"]
    f = pressure*np.array([tensor([v[int(k == i)] for k, v in enumerate(thermal)])
                           for i in range(3)])
    f[0] -= 350000*law["rho_kg_m3"]*tensor([v[0] for v in loads])
    if side:
        f[0] += 7e6*tensor([basis(grids[0], len(grids[0])-2, .02)[0],
                             loads[1][0], loads[2][0]])
    return K, f.ravel()


def section(grids, U, spec, laws, profile):
    x, y, z = spec["lower_m"]
    _, Y, Z = spec["upper_m"]
    k = int(np.searchsorted(grids[0], x))
    if grids[0][k] != x:
        raise ValueError("expected a grid plane")
    cell = k-int(spec["side"] == "-")
    law = laws[int(cell >= len(grids[0])//2)]
    means = [basis(grids[0], cell, x)]
    for grid, lo, hi in zip(grids[1:], (y, z), (Y, Z)):
        means.append(sum(w*v for _, w, v in rule(grid, lo, hi))/(hi-lo))
    grad = np.column_stack([U @ tensor([v[int(k == i)] for k, v in enumerate(means)])
                            for i in range(3)])
    strain = (grad+grad.T)/2-law["alpha_per_K"]*np.interp(x, KNOTS, profile)*np.eye(3)
    E, nu = law["E_Pa"], law["nu"]
    stress = E/(1+nu)*(strain+nu/(1-2*nu)*np.trace(strain)*np.eye(3))
    return dict(mean_stress_Pa=stress[[0, 1, 2, 0, 1, 2], [0, 1, 2, 1, 2, 0]].tolist(),
                positive_normal_force_N=((Y-y)*(Z-z)*stress[:, 0]).tolist())


def solution(a, t, heated):
    if (a, t) not in GRIDS:
        raise ValueError("unregistered brick grid")
    grids = [np.linspace(0, .02, a+1), *[np.linspace(0, .01, t+1) for _ in range(2)]]
    return fitted(grids, heated, .01)


def fitted(grids, heated, joint):
    if (len(grids) != 3 or not 0 < joint < .02 or joint not in grids[0]
            or any(g[0] != 0 or g[-1] != end or not np.all(np.diff(g) > 0)
                   for g, end in zip(grids, (.02, .01, .01)))):
        raise ValueError("expected increasing rod axes with fitted joint")
    data = case(heated=heated)
    laws = data["mechanics"]["materials"]
    profile = data["rise_K"][:4]
    left, right = [assemble(grids, i, law, profile, joint) for i, law in enumerate(laws)]
    K, f = (x+y for x, y in zip(left, right))
    cross = (2*len(grids[1])-1)*(2*len(grids[2])-1)
    free = np.arange(len(f)).reshape(3, -1)[:, cross:].ravel()
    u = np.zeros_like(f)
    u[free] = spsolve(K[free][:, free], f[free])
    index = 2*int(np.searchsorted(grids[0], joint))
    at_joint = slice(index*cross, (index+1)*cross)
    weak = [(block @ u-load).reshape(3, -1)[:, at_joint].sum(axis=1).tolist()
            for block, load in (left, right)]
    residual = K @ u-f
    return grids, u.reshape(3, -1), residual.reshape(3, -1), laws, profile, data, weak, free


def study(a, t, heated):
    grids, U, residual, laws, profile, data, weak, free = solution(a, t, heated)
    return dict(shape=[a, t, t], heated=heated, dofs=U.size, weak_N=weak,
                free_residual_N=float(abs(residual.ravel()[free]).max()),
                sections={key: section(grids, U, spec, laws, profile)
                          for key, spec in data["stress_sections"].items()})


if __name__ == "__main__":
    for a, t in GRIDS:
        for hot in (False, True):
            print(json.dumps(study(a, t, hot), allow_nan=False), flush=True)
