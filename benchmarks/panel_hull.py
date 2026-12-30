"""Conditional continuous lag, cutoff and gain-change bounds for a bead pulse."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json

import numpy as np
from scipy.optimize import linprog

from os_physics.panel_partition import _range
from .panel_followup import direct_rise


def table(fit, times, jumps, cuts, lags, *, rise=None):
    if any(len(axis) < 2 or not all(0 <= a < b < np.inf for a, b in zip(axis, axis[1:]))
           for axis in (jumps, cuts, lags)) or lags[0] == 0 or jumps[-1] > cuts[0]:
        raise ValueError("check jump, cutoff and lag grids")
    if not fit["joint"]["feasible"]:
        raise ValueError("need compatible calibration")
    rows = []
    for tau in lags:
        @lru_cache(None)
        def step(t):
            return (rise or direct_rise)(dict(fit, lag_s=tau), t) if t > 0 else 0.

        def samples(delay):
            return [step(t-delay) for t in times]
        rows.append(dict(full=samples(0.), jump=list(map(samples, jumps)),
                         stop=list(map(samples, cuts))))
    return dict(rows=rows, bias_K=fit["joint"]["bias_K"], jumps=jumps, cuts=cuts, lags=lags)


def gains(relative, cap):
    lo, hi = 1-F(relative), 1+F(relative)
    delta = min(F(cap), hi-lo)
    if not 0 <= lo <= hi or delta < 0:
        raise ValueError("check gain and jump limits")
    return sorted({(lo, lo), (lo, lo+delta), (lo+delta, lo),
                   (hi, hi), (hi, hi-delta), (hi-delta, hi)})


def error(data, i, relative, cap):
    """Bilinear interpolation remainder per reading, 100 mW into 2.05 mJ/K."""
    def width(v):
        return max(F(b)-F(a) for a, b in zip(v, v[1:]))

    tau = F(data["lags"][0])
    # The unfiltered driving-point step has slope in [0, P/C].
    # A first-order lag gives |R_tt| <= P/(C*tau) and
    # |R_tautau| <= 4 P/(C*tau) by differentiating its kernel.
    scale = F(2000, 41)/tau/8
    lag = 4*width(data["lags"])**2
    cut = width(data["cuts"][i:i+2])**2
    jump = width(data["jumps"])**2
    return scale*((1+F(relative))*(2*lag+cut)+min(F(cap), 2*F(relative))*(lag+jump))


def vertices(data, i, corners, project):
    offsets = [project([b]*len(data["rows"][0]["full"])) for b in data["bias_K"]]
    for row in data["rows"]:
        full = project(row["full"])
        jumps = list(map(project, row["jump"]))
        stops = list(map(project, row["stop"][i:i+2]))
        for j, s, (a, b), bias in product(jumps, stops, corners, offsets):
            yield a*(full-j)+b*(j-s)+bias


def bound(left, right, i, j, relative, cap, allowance):
    """Choose a contrast numerically and verify its support with rational arithmetic."""
    if not 0 <= allowance < np.inf:
        raise ValueError("check readout allowance")
    corners = gains(relative, cap)
    floating = [(float(a), float(b)) for a, b in corners]
    x, y = [np.array(list(vertices(m, k, floating, np.asarray)))
            for m, k in ((left, i), (right, j))]
    n = x.shape[1]
    # Maximize min w.x - max w.y with ||w||_1 <= 1.
    matrix = np.vstack((np.c_[-x, x, np.ones(len(x)), np.zeros(len(x))],
                        np.c_[y, -y, np.zeros(len(y)), -np.ones(len(y))],
                        np.r_[np.ones(2*n), 0., 0.]))
    result = linprog([0.]*(2*n)+[-1., 1.], matrix, [0.]*(len(matrix)-1)+[1.],
                     bounds=[(0., None)]*(2*n)+[(None, None)]*2)
    if not result.success:
        return dict(unresolved=result.message)
    w = list(map(F, result.x[:n]-result.x[n:2*n]))
    norm = sum(map(abs, w))
    if not norm:
        return dict(unresolved="no separating direction")

    def project(row):
        return sum(v*F(r) for v, r in zip(w, row, strict=True))/norm

    gap = min(vertices(left, i, corners, project))-max(vertices(right, j, corners, project))
    penalty = error(left, i, relative, cap)+error(right, j, relative, cap)
    margin = gap-penalty-2*F(allowance)
    return dict(weights=list(map(float, w)), interpolation_K=_range([penalty]),
                lower_gap_K=_range([margin]), separated=margin > 0)


def study(fits, times, cells=4):
    if type(cells) is not int or cells < 1 or not times or not all(0 < t < np.inf for t in times):
        raise ValueError("positive cells and finite positive times required")
    cuts = np.linspace(.05-.00005, .05+.00005, cells+1).tolist()
    models = []
    for k, (a, b) in zip((32, 35), ((.0125, .015), (.0075, .01))):
        fit = fits[k]
        if "unresolved" in fit:
            models.append(dict(unresolved=fit["unresolved"]))
            continue
        tau = fit["lag_s"]
        if tau <= .00001:
            raise ValueError("need positive lag throughout")
        try:
            models.append(table(fit, times, np.linspace(a, b, cells+1).tolist(),
                                cuts, [tau-.00001, tau+.00001]))
        except ArithmeticError as exc:
            models.append(dict(unresolved=str(exc)))
    rows = []
    for i, j in product(range(cells), repeat=2):
        if any("unresolved" in m for m in models):
            result = dict(unresolved="missing step table")
        else:
            result = bound(*models, i, j, .05, .01, .00025)
        rows.append(dict(indices=[i, j], cutoff_s=[cuts[i:i+2], cuts[j:j+2]], **result))
    return dict(times_s=times, models=[32, 35], tables=models, relative=.05,
                cap=.01, allowance_K=.00025, boxes=rows,
                remaining=[r["indices"] for r in rows if not r.get("separated")])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", help="panel_mismatch with four lag settings")
    p.add_argument("--cells", type=int, default=4)
    p.add_argument("--times", type=float, nargs="+",
                   default=[.003, .005, .01, .02, .05, .052, .055, .06, .065, .1])
    args = p.parse_args()
    with open(args.file, encoding="utf8") as stream:
        record = json.load(stream)
    print(json.dumps(study(record["fits"], args.times, args.cells), allow_nan=False))
