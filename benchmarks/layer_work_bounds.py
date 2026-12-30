"""Continuum virtual-work estimates from complementary stress and Q2 lifts."""
import json

import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.sparse.linalg import splu

from .layer_brick import assemble, basis
from .layer_clamp import radial
from .layer_sections import case


def trials(a, t, hot, *, corner=False, spans=(1, 1), single=False):
    model = case(heated=hot)
    laws = model["mechanics"]["materials"]
    profile = model["rise_K"][:4]
    grids = [np.linspace(0, .02, a+1), *[np.linspace(0, .01, t+1) for _ in range(2)]]
    parts = [assemble(grids, i, law, profile) for i, law in enumerate(laws)]
    K, f = (x+y for x, y in zip(*parts))
    axis = np.linspace(0., .01, 2*t+1)
    cross = len(axis)**2
    free = np.arange(len(f)).reshape(3, -1)[:, cross:].ravel()
    fields = np.zeros((len(f), 2))
    if corner:
        if t != 4:
            raise ValueError("corner footprint needs four transverse cells")
        if len(spans) != 2 or any(type(n) is not int or n not in (1, 2) for n in spans):
            raise ValueError("two spans of one or two cells required")

        def weight(n):
            edge = np.maximum(0., 1-np.arange(9)/(2*n))**2
            return edge if single else (edge+edge[::-1])/2

        fields[:cross, 1] = np.kron(*map(weight, spans))
    else:
        if single or spans != (1, 1):
            raise ValueError("specify corner for footprint options")
        fields[:cross, 1] = radial(np.repeat(axis, len(axis)), np.tile(axis, len(axis)))
    loads = np.column_stack((f, np.zeros_like(f)))
    fields[free] = splu(K[free][:, free].tocsc()).solve((loads-K @ fields)[free])
    weak = fields[:, 1] @ (f-K @ fields[:, 0])
    return grids, laws, profile, fields.reshape(3, 2*a+1, 2*t+1, 2*t+1, 2), float(weak)


def quadrature(grid, order):
    # Degree six bubbles need seven points to integrate products.
    p, w = np.polynomial.legendre.leggauss(order)
    rows = []
    for k, (a, b) in enumerate(zip(grid, grid[1:])):
        for r, s in zip(p, w):
            x = (a+b+(b-a)*r)/2
            rows.append((x, s*(b-a)/2, basis(grid, k, x)))
    axis, weights, functions = map(np.array, zip(*rows))
    return axis, weights, functions


def airy(x, cell, axis):
    """Columns of equilibrated stress in xx, yy, zz, xy, yz, zx order."""
    h = .02/6
    r = (x-cell*h)/h
    s = P([0, 1])
    hermite = [1-3*s**2+2*s**3, s*(1-s)**2, 3*s**2-2*s**3, s**2*(s-1)]
    eta = 2*axis/.01-1
    bubbles = [(1-s**2)**2*f for f in (P([1]), s**2)]
    modes = [np.ones_like(eta), eta**2]
    faces = [[p.deriv(j)(eta)*(2*h/.01)**j for j in range(3)] for p in bubbles]
    columns, ids = [], []
    for k, poly in enumerate(hermite):
        node = 2*cell+k
        if node >= 12:
            continue  # zero value and derivative at loaded end
        a, b, c = [poly.deriv(j)(r) for j in range(3)]
        for m, (u, v, w) in enumerate(faces):
            for n, spectator in enumerate(modes):
                # Airy potentials on xy and xz. The third variable is passive.
                z = np.zeros((len(axis), len(axis), 6))
                z[:, :, 0] = a*np.outer(w, spectator)
                z[:, :, 1] = c*np.outer(u, spectator)
                z[:, :, 3] = -b*np.outer(v, spectator)
                columns.extend([z, z.transpose(1, 0, 2)[:, :, [0, 2, 1, 5, 4, 3]]])
                index = 8*node+4*m+2*n
                ids.extend([index, index+1])
    # An independent transverse potential on each axial slab. Its jump
    # at a slab boundary produces no traction on the x-normal interface.
    for m, (u, v, w) in enumerate(faces):
        for n, (a, b, c) in enumerate(faces):
            z = np.zeros((len(axis), len(axis), 6))
            z[:, :, 1] = np.outer(u, c)
            z[:, :, 2] = np.outer(w, a)
            z[:, :, 4] = -np.outer(v, b)
            columns.append(z)
            ids.append(96+4*cell+2*m+n)
    return ids, np.stack(columns, axis=-1)


def stresses(fields, law, rise, xbasis, functions):
    def derivative(i):
        return np.einsum("axyzk,x,iy,jz->ijak", fields, xbasis[int(i == 0)],
                         functions[:, int(i == 1)], functions[:, int(i == 2)], optimize=True)
    grad = np.stack([derivative(i) for i in range(3)], axis=3)
    eps = (grad+grad.swapaxes(2, 3))/2
    eps[..., 0] -= law["alpha_per_K"]*rise*np.eye(3)
    E, nu = law["E_Pa"], law["nu"]
    values = eps[:, :, [0, 1, 2, 0, 1, 2], [0, 1, 2, 1, 2, 0], :]
    values[:, :, :3] += nu/(1-2*nu)*values[:, :, :3].sum(axis=2, keepdims=True)
    return E/(1+nu)*values


def candidate(a, t, hot, *, extra=0, corner=False, spans=(1, 1), single=False):
    if (a, t) not in ((6, 2), (6, 4), (12, 4)):
        raise ValueError("expected a registered knot-aligned grid")
    grids, laws, profile, fields, weak = trials(a, t, hot, corner=corner, spans=spans, single=single)
    if type(extra) is not int or extra < 0:
        raise ValueError("nonnegative additional quadrature order required")
    axis, weights, functions = quadrature(grids[1], 7+extra)
    gram = np.zeros((122, 122))
    # Cubic axial potentials enter quadratically, hence four points.
    for x, wx, shape in zip(*quadrature(grids[0], 4+extra)):
        cell = int(6*x/.02)
        law = laws[cell//3]
        rise = np.interp(x, np.linspace(0., .02, 4), profile)
        diff = stresses(fields, law, rise, shape, functions)
        diff[:, :, 0, 0] -= 350e6*x
        ids, corrections = airy(x, cell, axis)
        ids += [120, 121]
        block = np.concatenate([corrections, diff], axis=-1)
        E, nu = law["E_Pa"], law["nu"]
        compliance = (1+nu)*np.diag([1., 1., 1., 2., 2., 2.])
        compliance[:3, :3] -= nu
        root = np.linalg.cholesky(compliance/E).T
        rows = np.einsum("ijab,ca->ijcb", block, root, optimize=True)
        rows *= np.sqrt(wx*np.outer(weights, weights))[:, :, None, None]
        rows = rows.reshape(-1, len(ids))
        gram[np.ix_(ids, ids)] += rows.T @ rows

    return gram, weak, fields


def study(a, t, hot, *, extra=0, corner=False, spans=(1, 1), single=False):
    gram, weak, _ = candidate(a, t, hot, extra=extra, corner=corner, spans=spans, single=single)

    def estimate(ids):
        terms = gram[-2:, -2:].copy()
        if ids:
            rhs = gram[ids, -2:]
            terms -= rhs.T @ np.linalg.solve(gram[np.ix_(ids, ids)], rhs)
        if np.any(terms.diagonal() < 0):
            raise ArithmeticError("unresolved energy subtraction")
        # Base equilibrated stress 350e6*x has zero clamp traction.
        # Pair the mismatch directly to avoid nodal cancellation.
        center = -gram[-2, -1]+terms[0, 1]/2
        radius = np.sqrt(terms[0, 0]*terms[1, 1])/2
        return dict(center_N=float(center), radius_N=float(radius),
                    limits_N=[float(center-radius), float(center+radius)],
                    mismatch_J=float(terms[0, 0]), lift_N_m=float(terms[1, 1]))

    return dict(shape=[a, t, t], heated=hot, weak_N=weak,
                direct_N=float(-gram[-2, -1]), axial=estimate([]),
                longitudinal=estimate(list(range(96))), all_planes=estimate(list(range(120))))


if __name__ == "__main__":
    for a, t, hot in ((6, 2, False), (6, 2, True), (6, 4, True), (12, 4, True)):
        print(json.dumps(study(a, t, hot), allow_nan=False), flush=True)
