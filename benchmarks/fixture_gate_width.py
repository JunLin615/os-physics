"""Joint exposure duration and common trigger bounds for saved pulse histories."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json

from os_physics.panel_partition import _range
from .fixture_gate import CONTRASTS, _controls, _primitive


def _clip(points, width, sign):
    out = []
    if points:
        for a, b in zip(points[-1:]+points[:-1], points):
            u, v = (sign*(y-x-width) for x, y in (a, b))
            if u*v < 0:
                out.append(tuple(x+(y-x)*u/(u-v) for x, y in zip(a, b)))
            if v >= 0:
                out.append(b)
    return out


def _triangles(starts, ends, short, long):
    for a, b in zip(starts, starts[1:]):
        for c, d in zip(ends, ends[1:]):
            if d-a <= short or c-b >= long:
                continue
            poly = _clip([(a, c), (b, c), (b, d), (a, d)], short, 1)
            poly = _clip(poly, long, -1)
            for i in range(2, len(poly)):
                yield poly[0], poly[i-1], poly[i]


def _ratios(triangle, primitive):
    """Degree-three Bernstein controls of integral divided by those of duration."""
    widths = [y-x for x, y in triangle]
    corners = [primitive(y)-primitive(x) for x, y in triangle]
    ratios = [v/w for v, w in zip(corners, widths)]
    edge_sum = F(0)
    for i, (a, b) in enumerate(triangle):
        j = (i+1)%3
        c, d = triangle[j]
        left = _controls(a, c, primitive)
        right = _controls(b, d, primitive)
        for k in (1, 2):
            area = right[k]-left[k]
            edge_sum += area
            ratios.append(3*area/((3-k)*widths[i]+k*widths[j]))
    x, y = [sum(coords)/3 for coords in zip(*triangle)]
    center = (27*(primitive(y)-primitive(x))-sum(corners)-3*edge_sum)/6
    return ratios+[center/(y-x)]


def _split(triangle):
    def length(i):
        return sum((x-y)**2 for x, y in zip(triangle[i], triangle[i-1]))
    i = max(range(3), key=length)
    a, b, c = triangle[i], triangle[i-1], triangle[(i+1)%3]
    mid = tuple((x+y)/2 for x, y in zip(a, b))
    return (a, mid, c), (mid, b, c)


def bounds(traces, first_s, last_s, short_s, long_s, *, contrast="interaction", tolerance_nrad=1.e-10, budget=128):
    first, last, short, long, tol = map(F, (first_s, last_s, short_s, long_s, tolerance_nrad))
    if not (first < last and 0 < short < long and tol >= 0 and type(budget) is int and budget >= 0):
        raise ValueError("check increasing trigger and width ranges, tolerance and budget")
    cuts, terms = set(), []
    if contrast not in CONTRASTS:
        raise ValueError("unknown pulse contrast")
    for key, sign in CONTRASTS[contrast]:
        knots, primitive = _primitive(traces[key])
        if first < knots[0] or last+long > knots[-1]:
            raise ValueError("incomplete coverage of joint trigger and width range")
        cuts.update(knots)
        terms.append((sign, primitive))

    @lru_cache(None)
    def area(t):
        return sum(s*p(t) for s, p in terms)

    starts = sorted({first, last} | {t for t in cuts if first < t < last})
    ends = sorted({first+short, last+long} | {t for t in cuts if first+short < t < last+long})
    cells = {tri: _ratios(tri, area) for tri in _triangles(starts, ends, short, long)}
    for n in range(budget+1):
        low = min(cells, key=lambda t: min(cells[t]))
        high = max(cells, key=lambda t: max(cells[t]))
        lower, upper = min(cells[low]), max(cells[high])
        hits = {xy: value for tri, controls in cells.items() for xy, value in zip(tri, controls[:3])}
        a, b = min(hits, key=hits.get), max(hits, key=hits.get)
        gaps = hits[a]-lower, upper-hits[b]
        if max(gaps) <= tol or n == budget:
            break
        parent = low if gaps[0] > gaps[1] else high
        del cells[parent]
        for tri in _split(parent):
            cells[tri] = _ratios(tri, area)

    out = dict(trigger_s=[first_s, last_s], width_s=[short_s, long_s], splits=n,
               budget=budget, tolerance_nrad=tolerance_nrad, triangles=len(cells),
               minimum_nrad=_range([lower, hits[a]]), maximum_nrad=_range([hits[b], upper]),
               sampled_min_endpoints_s=list(map(str, a)), sampled_max_endpoints_s=list(map(str, b)))
    if contrast != "interaction":
        out["contrast"] = contrast
    if max(gaps) > tol:
        out["unresolved"] = "joint subdivision budget exhausted"
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    for key in ("first_s", "last_s", "short_s", "long_s"):
        parser.add_argument(key, type=float)
    parser.add_argument("--tolerance-nrad", type=float, default=1.e-10)
    parser.add_argument("--contrast", choices=CONTRASTS, default="interaction")
    parser.add_argument("--budget", type=int, default=128)
    args = vars(parser.parse_args())
    with open(args.pop("file"), encoding="utf8") as source:
        run = json.load(source)
    result = (dict(unresolved=run["unresolved"]) if "unresolved" in run
              else bounds(run["angle_traces"], **args))
    print(json.dumps(result, allow_nan=False))
