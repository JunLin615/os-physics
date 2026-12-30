"""Separate free stop travel errors at fixed time before continuum contact."""
import argparse
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import roots_jacobi

from .shoe_face import heat_capacity
from .shoe_face_clock import background_matrix
from .shoe_folds import dense_coupon, geometry
from .shoe_free_bath import rise_bounds


def profile(x, modes):
    """Detached continuum rise at 2.5 s, x in fractions of the rod length."""
    value = np.full_like(x, 20., dtype=float)
    for i in range(modes):
        a = np.pi*i
        z = brentq(lambda u: (a+u)*np.sin(u)-8*np.cos(u), 0., np.pi/2)
        mu = a+z
        amplitude = 2*np.sin(mu)/(mu+np.sin(mu)*np.cos(mu))
        value -= 20*amplitude*np.exp(-mu**2/16)*np.cos(mu*x)
    return value


def means(x, cells, modes, order):
    """Uniform tetrahedron measure projects to a beta law between two planes."""
    coords = x[cells]
    lo, hi = coords.min(axis=1), coords.max(axis=1)
    count = (coords == hi[:, None]).sum(axis=1)
    if not np.all((coords == lo[:, None]) | (coords == hi[:, None])) or np.any(lo == hi):
        raise ValueError("each cell must span two distinct planes")
    out = np.zeros(len(cells))
    for k in (1, 2, 3):
        mask = count == k
        z, w = roots_jacobi(order, 3-k, k-1)
        positions = lo[mask, None]+(hi-lo)[mask, None]*(1+z)/2
        out[mask] = profile(positions, modes)@(w/w.sum())
    return out


def study(divisions=2, modes=12, order=12):
    if type(modes) is not int or modes < 1 or type(order) is not int or order < 1:
        raise ValueError("positive integer modes and quadrature order required")
    grid = geometry(divisions)
    x = np.asarray(grid["nodes_m"])[:, 0]/.02
    travel, P, volume, H, ds = dense_coupon(nodal=True, divisions=divisions, detached=True)
    B = background_matrix(divisions, 4000.)
    C = heat_capacity(P, volume, "lumped")
    rate, vectors = eigh(H+B, C)
    cold = vectors@((-np.expm1(-2.5*rate)/rate)*(vectors.T@B.sum(axis=1)*20))

    def rhs(t, rise):
        effective = C+P.T@((volume*2e-5*(300+P@rise))[:, None]*ds)
        return np.linalg.solve(effective, B@(20-rise)-H@rise)

    ode = solve_ivp(rhs, (0., 2.5), np.zeros(len(x)), method="DOP853", rtol=1e-10, atol=1e-12)
    if not ode.success:
        raise RuntimeError(ode.message)
    rows = {}
    for name, temperatures in (
            ("integrated", means(x, np.asarray(grid["tetrahedra"]), modes, order)),
            ("interpolated", P@profile(x, modes)),
            ("lumped", P@cold), ("reversible", P@ode.y[:, -1])):
        mean = float(np.average(temperatures, weights=volume))
        u = travel@temperatures
        rows[name] = dict(mean_K=mean, uniform_travel_m=4e-7*mean,
                          min_m=float(u.min()), max_m=float(u.max()),
                          peak_node=int(np.flatnonzero(x == 1.)[u.argmax()]),
                          free_overlap_m=float(u.max()-2e-6))
    return dict(divisions=divisions, modes=modes, order=order, time_s=2.5,
                continuum_K=rise_bounds(2.5, modes), cases=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=2)
    p.add_argument("--modes", type=int, default=12)
    p.add_argument("--order", type=int, default=12)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
