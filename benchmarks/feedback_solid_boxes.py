"""Search the full synthetic film range in a reflected 2 by 2 cell model."""
import argparse
import json

import numpy as np
from mpmath import iv
from scipy.optimize import root

from .feedback_solid_parity import full_kernel
from .feedback_solid_rebalance import film


def table(bins):
    edges = np.linspace(300., 360., bins+1)
    centers = (edges[1:]+edges[:-1])/2
    q, slope = film(centers)
    width = np.diff(edges)/2
    curvature = np.array([float(abs(film(iv.mpf([a, b]), iv, curvature=True)[2]).b)
                          for a, b in zip(edges[:-1], edges[1:], strict=True)])
    change = curvature*width
    radius = width*(abs(slope)+change/2)
    return edges, np.column_stack([q-radius, q+radius, curvature])


def search(watts=3.995, modes=128, bins=1200, budget=10000):
    if not 0 < watts < np.inf or modes < 1 or bins < 600 or budget < 1:
        raise ValueError("positive power, modes and budget and at least 600 bins required")
    G = full_kernel(1, modes)
    # Mirror cell zero into cell three across the prism hypotenuse.
    index = [0, 1, 2, 0]
    A = watts*G[:3] @ np.eye(3)[index]
    if np.any(A < 0):
        raise ArithmeticError("nonpositive kernel entry")
    edges, data = table(bins)
    if not np.isfinite(data).all():
        raise ArithmeticError("interval table overflow")
    stack = [(np.full(3, 300.), np.full(3, 360.))]
    trials, excluded, roots, unresolved = 0, 0, [], []
    I = np.eye(3)
    while stack and trials < budget:
        low, high = stack.pop()
        trials += 1
        ranges = []
        for a, b in zip(low, high, strict=True):
            subset = data[max(0, edges.searchsorted(a)-1):edges.searchsorted(b, side="right")]
            ranges.append([subset[:, 0].min(), subset[:, 1].max(), subset[:, 2].max()])
        qmin, qmax, curvature = np.array(ranges).T
        lo = np.maximum(low, 300.+A @ qmin)
        hi = np.minimum(high, 300.+A @ qmax)
        if np.any(lo > hi):
            excluded += 1
            continue
        center, radius = (lo+hi)/2, (hi-lo)/2
        value, slope = film(center)
        J = I-A*slope
        try:
            B = np.linalg.inv(J)
        except np.linalg.LinAlgError:
            B = I
        fixed = center-B @ (center-300.-A @ value)
        bound = abs(I-B @ J)+abs(B @ A)*(curvature*radius)
        delta = bound @ radius
        if np.max(bound.sum(axis=1)) < 1 and np.all(abs(fixed-center)+delta < radius):
            fit = root(lambda x: x-300.-A @ film(x)[0], center, tol=1e-11)
            T = fit.x[index]
            error = float(abs(T-300.-watts*G @ film(T)[0]).max())
            if fit.success and error < 1e-8 and np.all(abs(fit.x-center) < radius):
                roots.append(dict(low_K=lo.tolist(), high_K=hi.tolist(), temperature_K=T.tolist(),
                                  residual_K=error, inversion_K=float(abs(T[1]-T[2]))))
            else:
                unresolved.append(dict(low_K=lo.tolist(), high_K=hi.tolist(), reason="verification"))
            continue
        lo, hi = np.maximum(lo, fixed-delta), np.minimum(hi, fixed+delta)
        if np.any(lo > hi):
            excluded += 1
        elif np.max(hi-lo) < 1e-8:
            unresolved.append(dict(low_K=lo.tolist(), high_K=hi.tolist(), reason="width"))
        elif np.max(hi-lo) < .65*np.max(high-low):
            stack.append((lo, hi))
        else:
            j = int(np.argmax(hi-lo))
            a, b = hi.copy(), lo.copy()
            a[j] = b[j] = (lo[j]+hi[j])/2
            stack.extend([(lo, a), (b, hi)])
    unresolved.extend(dict(low_K=a.tolist(), high_K=b.tolist(), reason="budget") for a, b in stack)
    return dict(watts=watts, modes=modes, bins=bins, budget=budget, trials=trials,
                excluded=excluded, candidates=roots, unresolved=unresolved)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--watts", type=float, default=3.995)
    p.add_argument("--modes", type=int, default=128)
    p.add_argument("--bins", type=int, default=1200)
    p.add_argument("--budget", type=int, default=10000)
    print(json.dumps(search(**vars(p.parse_args())), allow_nan=False))
