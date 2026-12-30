"""Post-score checks of the two used Tomanek/Stutts records at their own ends."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from .fin_holdout import D, L, SHA256, X
from .fin_transfer import SECOND


def recurrence_floor(values):
    """Necessary site error for any uniform steady fin plus common baseline."""
    y = np.asarray(values, dtype=float)
    if y.ndim != 1 or len(y) < 4 or not np.isfinite(y).all():
        raise ValueError("need four or more finite site means")
    drops = -np.diff(y)
    # Divide the drop recurrence by the L1 norm of its site coefficients.
    # z = 1/(2 + 2 cosh(m dx)). Minimize the upper envelope of signed lines.
    slope = (drops[:-2]+2*drops[1:-1]+drops[2:])/2
    intercept = -drops[1:-1]/2
    a, b = np.r_[slope, -slope], np.r_[intercept, -intercept]
    i, j = np.where(a[:, None] > a)
    cross = (b[j]-b[i])/(a[i]-a[j])
    z = np.r_[0., .25, cross[(cross > 0) & (cross < .25)]]
    return float(np.max(a[:, None]*z+b[:, None], axis=0).min())


def profile_fit(values, shift_m=0., h_over_k=39.1085/3.74382):
    """Minimax site discrepancy with independent location intervals and free datum."""
    y = np.asarray(values, dtype=float)
    if (y.shape != X.shape or not np.isfinite(y).all() or
            not 0 <= shift_m < .0035 or not 0 < h_over_k < np.inf):
        raise ValueError("need six finite means, shift below half pitch and positive h/k")
    m = np.sqrt(4*h_over_k/D)

    def profile(x):
        return np.cosh(m*(L-x))/np.cosh(m*L)

    lo, hi = profile(X+shift_m), profile(np.maximum(0., X-shift_m))
    # For amplitude A>=0, the required baseline intervals are
    # [y-A hi-e, y-A lo+e]. Their intersection requires each lower
    # endpoint <= each upper endpoint. Solve for A by pairwise slopes.
    gradient = hi[:, None]-lo
    difference = y[:, None]-y

    def interval(e):
        pos, neg = gradient > 0, gradient < 0
        lower = max(0., ((difference[pos]-2*e)/gradient[pos]).max())
        upper = ((difference[neg]-2*e)/gradient[neg]).min()
        return lower, upper

    left, right = 0., np.ptp(y)/2
    for _ in range(60):
        mid = (left+right)/2
        low, high = interval(mid)
        if low <= high:
            right = mid
        else:
            left = mid
    amplitude = interval(right)[0]
    baseline = ((y-amplitude*hi).max()+(y-amplitude*lo).min())/2
    adjusted = np.clip(y-baseline, amplitude*lo, amplitude*hi)
    residual = baseline+adjusted-y
    sites = X if amplitude == 0 else L-np.arccosh(
        np.maximum(1., adjusted/amplitude*np.cosh(m*L)))/m
    return dict(site_mm=(1000*sites).tolist(), max_error_K=float(abs(residual).max()), baseline_K=float(baseline),
                amplitude_K=float(amplitude), residual_K=residual.tolist())


def diagnostic(data, rows):
    if rows < 2 or rows % 2 or rows > len(data):
        raise ValueError("expected an even tail length within the record")
    block = data[-rows:]
    y = block[:, 1:]
    change = y[rows//2:].mean(0)-y[:rows//2].mean(0)
    mean = y.mean(0)
    return dict(rows=rows, start_s=block[0, 0], end_s=block[-1, 0],
                mean_K=mean.tolist(), half_change_K=change.tolist(),
                drop_change_K=(-np.diff(change)).tolist(),
                recurrence_floor_K=recurrence_floor(mean),
                fixed_ratio=[dict(shift_mm=s, **profile_fit(mean, s*.001))
                             for s in (0., .25, .5, 1.)])


def study(first, second):
    result = []
    for path, expected in ((first, SHA256), (second, SECOND)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError("expected unchanged v1 50ss1 and 50ss2 in order")
        data = np.loadtxt(path, delimiter=",", skiprows=1, usecols=range(7))
        result.append([diagnostic(data, rows) for rows in (250, 500, 1000)])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
