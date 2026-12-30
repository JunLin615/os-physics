"""Shared positions and fixed channel biases on two already scored rod tails."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from .fin_holdout import D, L, X
from .fin_steady import study as tails


def common_floor(first, second):
    """Min error over all common profiles with nonnegative run scales and free zeros."""
    # Minimize half range of (1-z)*second-z*first for z=A1/(A0+A1).
    # Order changes only at intersections. Include both zero-amplitude endpoints.
    a, b = np.asarray(first, float), np.asarray(second, float)
    if a.ndim != 1 or a.shape != b.shape or not a.size or not np.isfinite([a, b]).all():
        raise ValueError("expected equal finite nonempty profiles")
    total = a+b
    i, j = np.where(total[:, None] > total)
    knots = (b[i]-b[j])/(total[i]-total[j])
    z = np.r_[0., 1., knots[(knots > 0) & (knots < 1)]]
    errors = np.ptp(b-z[:, None]*total, axis=1)/2
    k = errors.argmin()
    return dict(error_K=float(errors[k]), second_fraction=float(z[k]))


def shared(first, second, shift_mm, bias_K, ratio):
    """Prescribe the second/first amplitude ratio. Return a joint minimax witness."""
    y = np.array([first, second], float)
    if (y.shape != (2, 6) or not np.isfinite(y).all() or not 0 <= shift_mm < 3.5
            or not 0 <= bias_K < np.inf or not 0 < ratio < np.inf):
        raise ValueError("check profiles, position, offset and scale ratio")
    m = np.sqrt(4*(39.1085/3.74382)/D)
    def shape(x):
        return np.cosh(m*(L-x))/np.cosh(m*L)

    # Unknowns: A, two datums, six scaled shape values, six offsets, max error.
    amp, d0, d1, *rest = np.eye(16)
    field, bias, error = np.array(rest[:6]), np.array(rest[6:12]), rest[-1]
    limits = [field-shape(np.maximum(0., X-shift_mm*.001))[:, None]*amp,
              shape(X+shift_mm*.001)[:, None]*amp-field]
    model = np.vstack((field+bias+d0, ratio*field+bias+d1))
    result = linprog(error, np.vstack([*limits, model-error, -model-error]),
                     np.r_[np.zeros(12), y.ravel(), -y.ravel()],
                     bounds=[(0, None)]+[(None, None)]*2+[(0, None)]*6+
                     [(-bias_K, bias_K)]*6+[(0, None)],
                     options=dict(primal_feasibility_tolerance=1e-10,
                                  dual_feasibility_tolerance=1e-10))
    if not result.success:
        raise RuntimeError(result.message)
    a, u, v = result.x[:3]
    pos = X if a == 0 else L-np.arccosh(np.maximum(1., field@result.x/a*np.cosh(m*L)))/m
    # Reconstruct at actual positions after clipping solver roundoff at limits.
    pos = np.clip(pos, np.maximum(0., X-shift_mm*.001), X+shift_mm*.001)
    offsets = np.clip(bias@result.x, -bias_K, bias_K)
    pred = a*np.array([1., ratio])[:, None]*shape(pos)+np.array([u, v])[:, None]+offsets
    return dict(shift_mm=shift_mm, bias_K=bias_K, ratio=ratio, amplitude_K=float(a),
                datum_K=[float(u), float(v)], site_mm=(pos*1000).tolist(),
                offsets_K=offsets.tolist(), residual_K=(pred-y).tolist(),
                max_error_K=float(abs(pred-y).max()), objective_K=float(result.fun))


def study(first, second):
    runs = tails(first, second)
    out = []
    for a, b in zip(*runs, strict=True):
        x, y = a["mean_K"], b["mean_K"]
        floor = common_floor(x, y)
        z = floor["second_fraction"]
        out.append(dict(rows=a["rows"], unrestricted_shape_no_bias=floor,
                        equal_amplitude_floor_K=float(np.ptp(np.subtract(x, y))/4),
                        cases=[shared(x, y, s, bias, ratio)
                               for ratio in (1., z/(1-z))
                               for s in (0., .5, 1.) for bias in (0., .1)]))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
