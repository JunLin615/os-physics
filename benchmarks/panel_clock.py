"""All calibration survivors with a separate observation of heater switch-off."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json

import numpy as np
from scipy.optimize import linprog

from os_physics.panel_partition import _range
from .panel_hull import error, gains, table
from .panel_patch import response
from .panel_transform import invert
from .panel_volume import model, step

TIMES = [.003, .005, .01, .02, .05, .052, .055, .06, .065, .1]
JUMPS = [.004, .005, .0075, .01, .0125, .015, .0175, .02]


def kernel(fit, *, inverse=None):
    """Cache only the unfiltered transfer functions, shared by several lags."""
    common = dict(depth_contrast=fit["depth_contrast"], wire_J_K=fit["wire_J_K"])
    if "q2" in fit:
        base = lru_cache(None)(model(*fit["q2"], cells=fit["cells"], direct_W=.1, **common))
        inverse = step if inverse is None else inverse
        return lambda f, t: inverse(lambda s: base(s)/(1+f["lag_s"]*s), t)
    off, on = [lru_cache(None)(response(fit["ny"], fit["nz"], (0., .5),
                                        to_bead=a, rejected=1-a, **common)) for a in (0., 1.)]

    inverse = invert if inverse is None else inverse

    def rise(f, t):
        def filtered(g):
            return inverse(lambda s: g(s)/(1+f["lag_s"]*s), t)
        return filtered(on)-filtered(off)
    return rise


def build(fits, cells):
    if type(cells) is not int or cells < 1:
        raise ValueError("positive subdivision count required")
    cuts = np.linspace(.05-.00005, .05+.00005, cells+1).tolist()
    jumps = [JUMPS[0]]
    for a, b in zip(JUMPS, JUMPS[1:]):
        jumps.extend(np.linspace(a, b, cells+1).tolist()[1:])
    tables, excluded, failed, cache = {}, [], {}, {}
    for i, f in enumerate(fits):
        if "unresolved" in f:
            failed[i] = f["unresolved"]
        elif not f["joint"]["feasible"]:
            excluded.append(i)
        elif f["lag_s"] <= .00001:
            failed[i] = "lag interval reaches zero"
        else:
            key = (f["ny"], f["nz"], f["wire_J_K"], f["depth_contrast"],
                   tuple(f.get("q2", [])), f.get("cells"))
            try:
                if key not in cache:
                    cache[key] = kernel(f)
                tau = f["lag_s"]
                tables[i] = table(f, TIMES, jumps, cuts, [tau-.00001, tau+.00001],
                                  rise=cache[key])
            except ArithmeticError as exc:
                failed[i] = str(exc)
    hypotheses = [{k: f[k] for k in ("wire_J_K", "depth_contrast", "lag_s",
                                      "ny", "nz", "q2", "cells") if k in f} for f in fits]
    return dict(tables=tables, excluded=excluded, failed=failed, cells=cells,
                hypotheses=hypotheses,
                times_s=TIMES, jump_edges_s=JUMPS)


def section(data, i, cells):
    span = slice(i*cells, (i+1)*cells+1)
    return dict(data, jumps=data["jumps"][span],
                rows=[dict(row, jump=row["jump"][span]) for row in data["rows"]])


def cloud(data, corners):
    """Thermometer K with one extra column at 10 K/s for conditioning."""
    parts = []
    stops = 10*(np.asarray(data["cuts"])-.05)
    for row in data["rows"]:
        jump = np.asarray(row["jump"])[:, None, None, :]
        stop = np.asarray(row["stop"])[None, :, None, :]
        bias = np.asarray(data["bias_K"])[None, None, :, None]
        for a, b in corners:
            temp = float(a)*(row["full"]-jump)+float(b)*(jump-stop)+bias
            clock = np.broadcast_to(stops[None, :, None, None], temp.shape[:-1]+(1,))
            parts.append(np.concatenate([temp, clock], axis=-1).reshape(-1, temp.shape[-1]+1))
    return np.vstack(parts)


def minimum(data, corners, w, rate):
    """Exact minimum over the product of gain, bias and timing vertices."""
    def project(v):
        return sum(a*F(t) for a, t in zip(w, v, strict=True))

    offset = min(sum(w)*F(b) for b in data["bias_K"])
    best = []
    for row in data["rows"]:
        full = project(row["full"])
        jumps = list(map(project, row["jump"]))
        stops = list(zip(map(project, row["stop"]), map(F, data["cuts"]), strict=True))
        for a, b in corners:
            best.append(a*full+min((b-a)*v for v in jumps)+min(rate*t-b*v for v, t in stops))
    return min(best)+offset


def bound(x, y, clock_s, relative=.05, cap=.01, allowance=.00025):
    if not 0 <= clock_s < np.inf or not 0 <= allowance < np.inf:
        raise ValueError("check allowances")
    corners = gains(relative, cap)
    a, b = cloud(x, corners), cloud(y, corners)
    n = a.shape[1]
    # Normalize only temperature weights. Price the clock contrast at
    # twice the single-measurement uncertainty, allowing either sign.
    unit = np.r_[np.ones(n-1), 0.]
    cost = np.r_[np.zeros(n-1), 20*clock_s]
    matrix = np.vstack([np.c_[-a, a, np.ones(len(a)), np.zeros(len(a))],
                        np.c_[b, -b, np.zeros(len(b)), -np.ones(len(b))],
                        np.r_[unit, unit, 0., 0.]])
    lp = linprog(np.r_[cost, cost, -1., 1.], matrix, np.r_[np.zeros(len(a)+len(b)), 1.],
                 bounds=[(0., None)]*(2*n)+[(None, None)]*2)
    if not lp.success:
        return dict(unresolved=lp.message)
    weights = lp.x[:n]-lp.x[n:2*n]
    w = list(map(F, weights[:-1]))
    rate = F(float(10*weights[-1]))
    norm = sum(map(abs, w))
    if not norm:
        return dict(unresolved="no separating direction")
    support = minimum(x, corners, w, rate)+minimum(y, corners, [-v for v in w], -rate)
    penalty = sum(max(error(d, i, relative, cap) for i in range(len(d["cuts"])-1))
                  for d in (x, y))
    margin = (support-2*abs(rate)*F(clock_s))/norm-penalty-2*F(allowance)
    return dict(weights=weights[:-1].tolist(), clock_K_s=float(rate),
                interpolation_K=_range([penalty]), lower_gap_K=_range([margin]),
                separated=margin > 0)


def scan(data, clock_s, *, relative=.05, cap=.01, allowance=.00025):
    if not 0 <= clock_s < np.inf or not 0 <= allowance < np.inf:
        raise ValueError("check allowances")
    gains(relative, cap)
    bins = range(len(data["jump_edges_s"])-1)
    tables = data["tables"]
    checks = []
    for a, b in combinations(tables, 2):
        for i, j in product(bins, repeat=2):
            x, y = section(tables[a], i, data["cells"]), section(tables[b], j, data["cells"])
            checks.append(dict(models=[int(a), int(b)], bins=[i, j], **bound(
                x, y, clock_s, relative, cap, allowance)))
    return dict(data, clock_s=clock_s, checks=checks, relative=relative, cap=cap,
                allowance_K=allowance, competing=len(tables) >= 2,
                remaining=[i for i, r in enumerate(checks) if not r.get("separated")])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", help="panel_mismatch record")
    p.add_argument("--clock", type=float, default=.00001)
    p.add_argument("--cells", type=int, default=4)
    p.add_argument("--relative", type=float, default=.05)
    p.add_argument("--cap", type=float, default=.01)
    p.add_argument("--allowance", type=float, default=.00025)
    args = p.parse_args()
    with open(args.file, encoding="utf8") as stream:
        record = json.load(stream)
        result = build(record["fits"], args.cells)
        result.update(observations_K=record["observations_K"],
                      calibration_allowance_K=record["allowance_K"])
    print(json.dumps(scan(result, args.clock, relative=args.relative, cap=args.cap,
                          allowance=args.allowance), allow_nan=False))
