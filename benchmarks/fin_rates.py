"""Necessary error budgets for common sensor calibration on two used rod records."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from .fin_holdout import C, D, L, RHO, SHA256, X
from .fin_ratio import weights
from .fin_transfer import SECOND

RATES = np.array([.015, .02, .03, .04, .05, .075, .1, .15])


def transform(path, expected, bound):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("expected unchanged 50ss1 and 50ss2 v1 in order")
    t, a, b = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(0, 2, 3), unpack=True)
    decay = np.exp(-RATES*t[-1])
    w = RATES[:, None]*weights(t, "linear", RATES)
    return np.column_stack((RATES, w@a, w@b, bound*decay, 1-decay)), w


def moments(path, expected, bound):
    return transform(path, expected, bound)[0]


def constraints_for(records, k, shift_mm, gain_radius, offset_K, spacing_change_mm=None):
    """Relax shared location, tails and sample errors across frequencies."""
    if not (0 <= shift_mm < 3.5 and 0 <= gain_radius < 1 and 0 <= offset_K < np.inf
            and k > 0 and records.ndim == 2 and records.shape[1] == 5 and len(records)
            and np.isfinite(records).all()):
        raise ValueError("check sensor budgets, conductivity and moments")
    p, a, b, tail, mass = records.T
    if np.any((p <= 0) | (tail < 0) | (mass <= 0) | (mass > 1)):
        raise ValueError("check transform rates, tails and weights")
    q = np.sqrt(4*(39.1085/3.74382)/D+RHO*C*p/k)
    def response(near, far):
        return (np.exp(q*(near-far))*(1+np.exp(-2*q*(L-far)))/
                (1+np.exp(-2*q*(L-near))))

    if spacing_change_mm is None:
        spacing_change_mm = (-2*shift_mm, 2*shift_mm)
    a_mm, b_mm = spacing_change_mm
    if not -2*shift_mm <= a_mm <= b_mm <= 2*shift_mm:
        raise ValueError("spacing change incompatible with position budgets")
    s, low, high = .001*shift_mm, .001*a_mm, .001*b_mm
    # At fixed spacing the ratio increases toward the insulated end.
    # Widest pair at earliest positions and closest pair at latest positions.
    lo = response(X[1]-s+max(0., -high), X[2]-s+max(0., high))
    hi = response(X[1]+s-max(0., low), X[2]+s-max(0., -low))
    # Variables g, g*zero_near, zero_far, common per-sample radius e.
    # Intersect [b±r-zero_far] with [lo*g*(a-r-zero_near), hi*g*(a+r-zero_near)]
    # and [0,infinity), r=tail+mass*e. Relax g*e upwards to g_max*e.
    gmax = 1+gain_radius
    one = np.ones_like(a)
    zero = np.zeros_like(a)
    constraints = np.vstack((
        np.c_[lo*(a-tail), -lo, one, -mass*(1+lo*gmax)],
        np.c_[-hi*(a+tail), hi, -one, -mass*(1+hi*gmax)],
        np.c_[-(a+tail), one, zero, -mass*gmax],
        np.c_[zero, zero, one, -mass],
        [[-offset_K, 1, 0, 0], [-offset_K, -1, 0, 0]]))
    rhs = np.r_[b+tail, tail-b, zero, b+tail, 0., 0.]
    return constraints, rhs, lo, hi


def floor(records, k, shift_mm=0., gain_radius=.05, offset_K=.5, *,
          spacing_change_mm=None, initial=None):
    """Relax shared location, tails and sample errors across frequencies."""
    constraints, rhs, _, _ = constraints_for(
        records, k, shift_mm, gain_radius, offset_K, spacing_change_mm)
    gmax = 1+gain_radius
    if initial is not None:
        starts = np.asarray(initial, float)
        if starts.ndim != 2 or starts.shape[1] != 2 or not len(starts) or not np.isfinite(starts).all():
            raise ValueError("expected initial TC2 and TC3 for each record")
        for near, far in starts:
            constraints = np.vstack((constraints, [[near, -1, 0, -gmax], [-near, 1, 0, -gmax],
                                                   [0, 0, -1, -1], [0, 0, 1, -1]]))
            rhs = np.r_[rhs, 0., 0., -far, far]
    result = linprog([0., 0., 0., 1.], constraints, rhs,
                     bounds=[(1-gain_radius, gmax), (None, None), (-offset_K, offset_K), (0, None)],
                     options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
    if not result.success:
        raise ArithmeticError(result.message)
    g, u, v, e = result.x
    return dict(shift_mm=shift_mm, gain_radius=gain_radius, offset_K=offset_K,
                relaxed_floor_K=float(e), gain=float(g), zeros_K=[float(u/g), float(v)],
                max_violation_K=float(max(0., np.max(constraints@result.x-rhs))))


def study(first, second, tail_bound_K=50.):
    if not 0 <= tail_bound_K < np.inf:
        raise ValueError("finite nonnegative tail bound required")
    data = np.vstack([moments(first, SHA256, tail_bound_K), moments(second, SECOND, tail_bound_K)])
    return dict(rates_per_s=RATES.tolist(), tail_bound_K=tail_bound_K,
                candidates=[dict(k_W_mK=k if np.isfinite(k) else "fast",
                                 cases=[floor(data, k, s, g, z) for s, g, z in
                                        ((0., 0., 0.), (0., 0., .5), (0., .05, .5),
                                         (.25, .05, .5), (.5, .05, .5), (1., .05, .5))])
                            for k in (3.74382, 15., np.inf)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("--tail-bound-K", type=float, default=50.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
