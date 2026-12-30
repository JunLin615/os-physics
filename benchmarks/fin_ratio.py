"""Retrospective two-rate transform of 50ss1 TC2 and TC3 only."""
import argparse
import json
from pathlib import Path

import numpy as np

from .fin_holdout import C, D, L, RHO, X, training

P = np.array([.02, .05])


def prediction(k, sites=X[1:3]):
    """Uniform rod, insulated tip, common transfer, zero initial state."""
    if not k > 0:
        raise ValueError("positive conductivity required")
    q = np.sqrt(4*(39.1085/3.74382)/D+RHO*C*P/k)
    near, far = sites
    ratio = np.cosh(q*(L-far))/np.cosh(q*(L-near))
    return float(ratio[1]/ratio[0])


def weights(times, interpolation, rates=P):
    """Positive nodal weights for each finite Laplace integral."""
    t = np.asarray(times, float)
    if (t.ndim != 1 or len(t) < 2 or t[0] != 0 or not np.isfinite(t).all()
            or np.any(np.diff(t) <= 0)):
        raise ValueError("expected increasing finite clock from zero")
    p = np.asarray(rates, float)
    if p.ndim != 1 or not p.size or not np.all(np.isfinite(p) & (p > 0)):
        raise ValueError("positive finite rates required")
    p = p[:, None]
    h = np.diff(t)
    a = p*h
    area = -np.expm1(-a)/p
    if interpolation == "linear":
        # Integral of (t/h) exp(-pt) on [0,h], series near zero.
        tiny = a < 1e-3
        right = np.where(tiny, h*(.5-a/3+a*a/8-a**3/30+a**4/144),
                         (area-h*np.exp(-a))/a)
    elif interpolation in ("left", "right"):
        right = area if interpolation == "right" else np.zeros_like(area)
    else:
        raise ValueError("expected left, linear or right")
    decay = np.exp(-p*t[:-1])
    return np.pad(decay*(area-right), ((0, 0), (0, 1))) + np.pad(
        decay*right, ((0, 0), (1, 0)))


def channel(w, y, tail, sample, offset):
    """Enclose H(p2)/H(p1) preserving identical sample errors across rates."""
    h = w@y
    radius = (sample+offset)*w.sum(axis=1)+tail
    out = dict(H_K_s=h.tolist(), lower_K_s=(h-radius).tolist(),
               upper_K_s=(h+radius).tolist(), ratio=None)
    if np.any(h <= radius):
        return out
    bounds = []
    for sign in (-1, 1):
        lo, hi = 0., (h[1]+radius[1])/(h[0]-radius[0])
        for _ in range(60):
            q = (lo+hi)/2
            d = w[1]-q*w[0]
            spread = sample*np.abs(d).sum()+offset*abs(d.sum())+tail[1]+q*tail[0]
            if h[1]-q*h[0]+sign*spread > 0:
                lo = q
            else:
                hi = q
        bounds.append(lo if sign < 0 else hi)
    out["ratio"] = bounds
    return out


def compare(t, y, interpolation="linear", sample=0., offset=0., tail_bound=50.):
    w = weights(t, interpolation)
    if y.shape != (len(t), 2) or not np.isfinite(y).all():
        raise ValueError("expected finite TC2, TC3 values")
    if not all(0 <= a < np.inf for a in (sample, offset, tail_bound)):
        raise ValueError("finite nonnegative budgets required")
    tail = tail_bound*np.exp(-P*t[-1])/P
    near, far = [channel(w, row, tail, sample, offset) for row in y.T]
    a, b = near["ratio"], far["ratio"]
    return dict(interpolation=interpolation, sample_K=sample, offset_K=offset,
                tail_bound_K=tail_bound, tail_K_s=tail.tolist(), TC2=near, TC3=far,
                double_ratio=None if a is None or b is None else [b[0]/a[1], b[1]/a[0]])


def study(first):
    t, train = training(first)
    y = train[:, 1:]
    result = dict(end_s=t[-1], initial_K=y[0].tolist(),
                  predictions=[prediction(k) for k in (3.74382, 15., np.inf)])
    for name, values in (("raw", y), ("subtract_first", y-y[0])):
        result[name] = [compare(t, values, method) for method in ("left", "linear", "right")]
        result[name].extend(compare(t, values, sample=s, offset=o) for s, o in
                            ((.005, 0.), (.1, 0.), (0., .1), (.1, .4), (1., 1.)))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
