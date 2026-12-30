"""Construct numerical fits to eight transform pairs, then audit additional conditions."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, vstack

from .fin_rates import C, D, L, RHO, RATES, SECOND, SHA256, weights

K = 15.
GAMMA = 4*(39.1085/3.74382)*K/(D*RHO*C)


def ratio(p, spacing_mm):
    q = np.sqrt(4*(39.1085/3.74382)/D+RHO*C*p/K)
    return np.cosh(q*(L-.007-.001*spacing_mm))/np.cosh(q*(L-.007))


def groups(t):
    return np.searchsorted(np.geomspace(.1, 810., 100), t)


def projection(t):
    # Last corrected reading persists for the entire unobserved tail.
    w = RATES[:, None]*weights(t, "linear", RATES)
    w[:, -1] += np.exp(-RATES*t[-1])
    w = np.vstack((w, np.eye(1, len(t))))
    bins = groups(t)
    return w, np.array([np.bincount(bins, weights=row) for row in w])


def audit(t, corrected, zeros, initial, gain, spacing_mm, rates):
    """Reintegrate by parts, without the fitted nodal weights."""
    p = rates[:, None]
    slopes = np.diff(corrected, axis=0)/np.diff(t)[:, None]
    decay = np.exp(-p*t)
    moments = corrected[0]-np.diff(decay, axis=1)@slopes/p
    start = np.array([initial, gain*initial])
    driven = moments-zeros-p/(p+GAMMA)*start
    residual = driven[:, 1]-gain*ratio(rates, spacing_mm)*driven[:, 0]
    samples = corrected-zeros-np.exp(-GAMMA*t[:, None])*start
    return dict(max_error_K=float(max(abs(residual))), residual_K=residual.tolist(),
                min_moment_K=driven.min(0).tolist(), min_sample_K=samples.min(0).tolist(),
                first_error_K=samples[0].tolist(), constant_tail_K=corrected[-1].tolist())


def fit(data, gain=.95, spacing_mm=7.8, nonnegative=False):
    if not .95 <= gain <= 1.05 or not 6. <= spacing_mm <= 8.:
        raise ValueError("check relative gain and TC3 position with TC2 fixed at 7 mm")
    projections = [projection(t) for t, y in data]
    w = block_diag(*(m for full, m in projections))
    a, b = np.vstack([full@y for (t, y), (full, m) in zip(data, projections, strict=True)]).T
    # Variables u,v,U1,U2, grouped near corrections, grouped far corrections, e.
    # Each block ends with a first-value equation for the far channel.
    alpha = np.r_[RATES/(RATES+GAMMA), 1.]
    r = np.tile(np.r_[ratio(RATES, spacing_mm), 0.], 2)
    initial = np.repeat(np.eye(2), len(alpha), axis=0)*np.tile(alpha, 2)[:, None]
    eq = np.c_[r*gain, -np.ones_like(r), initial*((r-1)*gain)[:, None], -gain*r[:, None]*w, w]
    ix = [len(alpha)-1, 2*len(alpha)-1]
    near = np.c_[-np.ones(2), np.zeros(2), -np.eye(2), w[ix], np.zeros_like(w[ix])]
    eq = np.vstack([eq, near])
    rhs = np.r_[r*gain*a-b, -a[ix]]
    n = eq.shape[1]-4
    box = np.c_[np.zeros((2*n, 4)), np.vstack([np.eye(n), -np.eye(n)]), -np.ones(2*n)]
    limits = np.zeros(2*n)
    if nonnegative:
        offset = 0
        blocks = [box]
        for j, (t, y) in enumerate(data):
            bins = groups(t)
            ids = np.arange(len(t))
            for i, scale in enumerate((1., gain)):
                # zero + initial*decay - correction <= observed
                cols = np.r_[np.full(len(t), i), np.full(len(t), 2+j), 4+offset+i*(n//2)+bins]
                values = np.r_[np.ones(len(t)), scale*np.exp(-GAMMA*t), -np.ones(len(t))]
                blocks.append(coo_matrix((values, (np.tile(ids, 3), cols)), shape=(len(t), n+5)))
                limits = np.r_[limits, y[:, i]]
            offset += bins.max()+1
        box = vstack(blocks)
    res = linprog(np.r_[np.zeros(n+4), 1.], box, limits, np.c_[eq, np.zeros(len(rhs))], rhs,
                  bounds=[(-.5, .5)]*4+[(None, None)]*n+[(0, None)],
                  options=dict(primal_feasibility_tolerance=1e-9))
    if not res.success:
        return dict(unresolved=res.message)
    zeros = res.x[:2]
    errors = res.x[4:-1].reshape(2, -1).T
    runs = []
    extra = np.array([.005, .01, .2, .3, .5, 1.])
    for (t, y), start, (full, m) in zip(data, res.x[2:4], projections, strict=True):
        correction, errors = errors[:m.shape[1]], errors[m.shape[1]:]
        values = y+correction[groups(t)]
        args = t, values, zeros, start, gain, spacing_mm
        runs.append(dict(initial_K=float(start), corrections_K=correction.tolist(),
                         fitted=audit(*args, RATES), extra=audit(*args, extra)))
    return dict(nonnegative=nonnegative, gain=gain, spacing_mm=spacing_mm, zeros_K=zeros.tolist(), runs=runs,
                radius_K=float(res.fun), extra_rates_per_s=extra.tolist())


def study(first, second, **options):
    data = []
    for path, expected in ((first, SHA256), (second, SECOND)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("expected unchanged v1 50ss1 and 50ss2 in order")
        block = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(0, 2, 3))
        data.append((block[:, 0], block[:, 1:]))
    return fit(data, **options)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--nonnegative", action="store_true")
    parser.add_argument("--gain", type=float, default=.95)
    parser.add_argument("--spacing-mm", type=float, default=7.8)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
