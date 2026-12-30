"""Audit Q2 support assembly, eigenpairs and clock witnesses with tensor products."""
import argparse
import json
from math import ceil

import numpy as np
from scipy.linalg import eigh

from .base_critical import support
from .base_hex import _trace, assemble
from .base_rates import bound
from .base_sync import _propagate


real = np.longdouble


def _line(cells, h):
    # Integrals of Ni Nj, Ni' Nj', Ni' Nj on consecutive Q2 elements.
    m, k, b = np.zeros((3, 2*cells+1, 2*cells+1), dtype=real)
    for i in range(cells):
        u = slice(2*i, 2*i+3)
        m[u, u] += h*np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]])/30
        k[u, u] += np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]])/(3*h)
        b[u, u] += np.array([[-3, -4, 1], [4, 0, -4], [-1, 4, 3]], dtype=real)/6
    return m, k, b


def _tensor(x, y, z):
    return np.kron(x, np.kron(y, z))


def _inverse(m):
    # Small SPD one-dimensional factors, preserving long double arithmetic.
    block = np.hstack([m, np.eye(len(m), dtype=real)])
    for i in range(len(m)):
        block[i] /= block[i, i]
        col = block[:, i].copy()
        col[i] = 0
        block -= col[:, None]*block[i]
    return block[:, len(m):]


def tensor(n, *, transverse=None):
    """Unwarped Q2 bricks, x=0 clamped. Keep all three rigid load columns."""
    counts = (n, n, n) if transverse is None else (n, *transverse)
    if len(counts) != 3 or any(type(i) is not int or i not in (1, 2) for i in counts):
        raise ValueError("dense audit supports divisions 1 and 2 per axis")
    x, y, z = [_line(mult*i, real(1)/(10*i)) for mult, i in zip((2, 1, 1), counts)]
    grams = [[a[1:, 1:] for a in x], y, z]
    factors = [g[0] for g in grams]
    mass = 1200*_tensor(*factors)
    inv = _tensor(*map(_inverse, factors))/1200
    fx, fy, fz = x[0].sum(axis=1)[1:], y[0].sum(axis=1), z[0].sum(axis=1)
    load = 1200*_tensor(fx, fy, fz)
    read = _tensor(np.eye(1, len(fx), len(fx)-1, dtype=real).ravel(), fy, fz)*500
    eye = np.eye(3, dtype=real)

    def gradient(i, j):
        # Test derivative i, trial derivative j.
        return _tensor(*(g[1] if i == j == d else g[2] if i == d else
                         g[2].T if j == d else g[0] for d, g in enumerate(grams)))

    # E=1.2 MPa, nu=1/4 gives lambda=mu=480000 Pa.
    laplace = sum(gradient(i, i) for i in range(3))
    k = np.block([[gradient(i, j)+gradient(j, i)+(laplace if i == j else 0)
                   for j in range(3)] for i in range(3)])*480000
    return (np.kron(eye, mass), k, np.kron(eye, load[:, None]),
            np.kron(eye[2], read), np.kron(eye, inv))


def _max(x):
    return abs(x).max()


def residuals(m, k, square, vectors):
    """Relative infinity norm residual per eigenpair, scaled by actual products."""
    v = vectors.astype(real)
    mv, kv = m @ v, k @ v
    rhs = mv*square
    error = abs(kv-rhs).max(axis=0)/(abs(kv).max(axis=0)+abs(rhs).max(axis=0))
    return dict(max_relative=float(error.max()), worst_index=int(error.argmax()),
                first_relative=float(error[0]), mass_gram_max=float(_max(v.T @ mv-np.eye(len(v)))))


def taylor(elastic, base, weights, times, drive, damping, tau, samples, step_s, degree, *, integrate=False):
    """Direct physical-coordinate polynomial propagation, restarting at every ramp."""
    times, drive, samples = (np.asarray(a, dtype=real) for a in (times, drive, samples))
    if (not 0 < step_s < np.inf or type(degree) is not int or degree < 2
            or not np.all((samples >= times[0]) & (samples <= times[-1]))):
        raise ValueError("need in-range samples, positive step and degree >= 2")
    u, v = np.zeros((2, weights.shape[-1]), dtype=real)
    y = np.zeros(weights.shape[:-1], dtype=real)
    area = np.zeros_like(y)
    values = {times[0]: y.copy()}
    grid = np.unique(np.r_[times[times <= max(samples)], samples])
    for a, b in zip(grid, grid[1:]):
        i = np.searchsorted(times, a, side="right")-1
        slope = (drive[i+1]-drive[i])/(times[i+1]-times[i])
        steps = ceil((b-a)/step_s)
        dt = (b-a)/steps
        for j in range(steps):
            loads = [base @ (drive[i]+(a-times[i]+j*dt)*slope), base @ (dt*slope)]
            du, dv, dy = u.copy(), v.copy(), y
            for r in range(degree):
                factor = dt/(r+1)
                if integrate:
                    area += factor*dy
                acc = -(elastic @ du)-damping*dv
                if r < 2:
                    acc -= loads[r]
                du, dv, dy = factor*dv, factor*acc, factor*(weights @ du-dy)/tau
                u += du
                v += dv
                y += dy
        values[b] = (area if integrate else y).copy()
    return np.array([values[t] for t in samples])


def study(divisions=1):
    if np.finfo(real).nmant <= np.finfo(float).nmant:
        raise RuntimeError("requires extended-precision long double")
    m, k, load, weights, inv = tensor(divisions)
    M, K, F, W, _, order = assemble(divisions, return_permutation=True)
    square, vectors = eigh(K.toarray(), M.toarray())
    damping = 216.83874299135
    _, _, times, drive, tau = support(1)
    knots, signal = _trace(M, K, F, W, times, drive, damping, tau)
    report = bound(knots, signal)
    rows = [report[key] for key in ("minimum", "maximum")]
    samples = np.concatenate([row["samples_s"] for row in rows])
    modal = _propagate(square, W @ vectors, -drive @ F.T @ vectors, times, samples,
                       damping, tau, False)
    args = inv @ k, inv @ load, weights, times, drive, damping, tau, samples
    coarse = taylor(*args, .0001, 24)
    fine = taylor(*args, .00005, 32)
    for i, row in enumerate(rows):
        def difference(values):
            return values[2*i]-values[2*i+1]

        y = difference(fine)
        row.update(taylor_rad=float(y), taylor_change_rad=float(y-difference(coarse)),
                   dop853_minus_taylor_rad=float(row["witness_rad"]-y),
                   modal_minus_taylor_rad=float(difference(modal)-y))
    M, K = (a.toarray()[np.ix_(order, order)].astype(real) for a in (M, K))
    F, W, vectors = F[order], W[order], vectors[order]
    err = {name: float(_max(a-b)/_max(a)) for name, a, b in
           (("mass", m, M), ("stiffness", k, K),
            ("inertia", load, F), ("chord", weights, W))}
    return dict(divisions=divisions, significand_bits=np.finfo(real).nmant+1,
                relative_max_entry=err, mass_inverse_error=float(_max(inv @ m-np.eye(len(m)))),
                assembled=residuals(M, K, square, vectors),
                tensor=residuals(m, k, square, vectors), **report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=1)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
