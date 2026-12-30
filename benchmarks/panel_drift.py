"""Resolve heater gain changes around two synthetic readings."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json

from os_physics.panel_partition import _range, solve
from .panel_excitation import design, direct
from .panel_patch import response
from .panel_transform import invert


def threshold(x, y, bias_x, bias_y, relative, allowance):
    """Return first admissible absolute gain jump at which readings overlap.

    Each row holds the two step responses then both delayed responses.
    A triple omits the zero first delayed response for a jump at t1. The two
    predictions may have different unknown scales and offsets.
    """
    if not (0 <= relative <= 1 and 0 <= allowance < float("inf")):
        raise ValueError("check gain and readout tolerances")
    relative, allowance = F(relative), F(allowance)
    a, b, l, r = [tuple(map(F, w)) for w in (x, y, bias_x, bias_y)]
    if len(l) != 2 or len(r) != 2 or l[0] > l[1] or r[0] > r[1]:
        raise ValueError("expected ordered bias intervals")

    def split(row):
        first, second, left, right = (*row[:2], 0, row[2]) if len(row) == 3 else row
        return ((first, second), (first-left, second-right), (left, right))

    A, B = split(a), split(b)
    limit = F(0)
    for u, v in (*A, *B, (1, 1), (1, 0), (0, 1)):
        if not (u or v):
            continue
        for sign in (-1, 1):
            def dot(pair):
                return sign*(v*pair[0]-u*pair[1])
            p, e, f = map(dot, A)
            q, g, h = map(dot, B)
            gap = (p-q+min(dot((i-j, i-j)) for i in l for j in r)
                   -relative*(abs(p)+abs(q))-2*allowance*(abs(u)+abs(v)))
            if gap <= 0:
                continue
            # A square of half-width relative clipped to |early-late|<=jump
            # is the sum of a common segment of radius relative-jump/2
            # and independent early and late segments of radius jump/2.
            slope = (abs(e)+abs(f)-abs(p)+abs(g)+abs(h)-abs(q))/2
            if not slope or gap > 2*relative*slope:
                return dict(always_separate=True)
            limit = max(limit, gap/slope)
    return dict(always_separate=False, first_overlap=_range([limit]))


def study(times, nz=16, relative=.05, allowance=.00025, *,
          jumps=None, ny=32, volume=(16, 40, 16), wire_J_K=None, lag_s=0.):
    if jumps is not None and (not jumps or not all(0 <= j < float("inf") for j in jumps)):
        raise ValueError("specify finite nonnegative jump times")
    if len(set(times)) != len(times) or len(times) < 2:
        raise ValueError("use distinct positive times")
    contrasts = [-.5, 0., .5]
    data, rows = design(sorted(times), .1, relative, allowance, nz=nz, ny=ny, volume=volume,
                        require_pair=False, wire_J_K=wire_J_K, lag_s=lag_s)
    fits = solve(**data)["models"]
    offsets = {k: v["bias_K"] for k, v in fits.items() if v["feasible"]}
    cache = {(k, p["time_s"]): v for p in rows for k, v in p["rise_K"].items()}
    def delayed(name, c, dt):
        if dt <= 0:
            return 0.
        if (name, dt) not in cache:
            def build(a, b):
                f = response(ny, nz, (0., .5), to_bead=a, rejected=b, depth_contrast=c,
                             wire_J_K=wire_J_K, lag_s=lag_s)
                return lambda t: invert(f, t)
            cache[name, dt] = direct(build, dt, .1)
        return cache[name, dt]
    for p, q in combinations(rows, 2):
        t, end = p["time_s"], q["time_s"]
        for jump in ([t] if jumps is None else jumps):
            values = {}
            for k, c in zip(fits, contrasts, strict=True):
                if k in offsets:
                    steps = [p["rise_K"][k], q["rise_K"][k]]
                    if jumps is not None:
                        steps.append(delayed(k, c, t-jump))
                    values[k] = steps+[delayed(k, c, end-jump)]
            limits = [dict(models=[i, j], **threshold(values[i], values[j], offsets[i], offsets[j],
                                                      relative, allowance))
                      for i, j in combinations(values, 2)]
            yield dict(wire_J_K=wire_J_K, lag_s=lag_s,
                       jump_s=jump, ny=ny, volume=volume, excluded=sorted(set(fits)-set(offsets)),
                       times_s=[t, end], relative=relative, nz=nz, allowance_K=allowance,
                       bias_K=offsets, steps_K=values, pairs=limits)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--times", type=float, nargs="+", default=[.001, .005, .02, .05, .1, .2])
    parser.add_argument("--nz", type=int, default=16)
    parser.add_argument("--jumps", type=float, nargs="+")
    parser.add_argument("--ny", type=int, default=32)
    parser.add_argument("--volume", type=int, nargs=3, default=[16, 40, 16])
    parser.add_argument("--wire-J-K", type=float)
    parser.add_argument("--lag-s", type=float, default=0.)
    args = parser.parse_args()
    for row in study(**vars(args)):
        print(json.dumps(row, allow_nan=False))
