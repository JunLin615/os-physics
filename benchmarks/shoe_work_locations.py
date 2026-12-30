"""Bound simultaneous shared work subject to platen material coordinates."""
import argparse
from collections import Counter
from fractions import Fraction as Q
import json
from math import comb
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_deposit_moments import replay
from .shoe_partner_contrast import compare
from .shoe_work_overlap import overlap
from .shoe_work_rates import profile, minimum


def _polynomials(row, start, stop):
    """Quadratic Bernstein numerator and denominator controls on [start,stop]."""
    nodes = ((0., 0.), (.01, 0.), (0., .01), (.01, .01))
    values = [[Q()]*3 for _ in range(3)]
    for node, poly in zip(row["nodes"], row["bary"], strict=True):
        if not 0 <= node < len(nodes):
            raise ValueError("unknown platen chart node")
        c, l, q = map(Q, poly)
        for i, (x, y) in enumerate(((start, start), (start, stop), (stop, stop))):
            w = c+l*(x+y)/2+q*x*y
            for out, coord in zip(values, (*nodes[node], 1)):
                out[i] += Q(coord)*w
    return values


def controls(row, start, stop):
    """Validate positivity before division or comparison on a physical interval."""
    values = _polynomials(row, start, stop)
    if min(values[2]) <= 0:
        raise ValueError("positive chart denominator controls required")
    return values


def product(a, b):
    """Degree-four Bernstein coefficients of a product of quadratics."""
    out = [Q()]*5
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y*comb(2, i)*comb(2, j)/comb(4, i+j)
    return out


def constraints(left, right, start, stop, tolerance, y_window=None):
    """Require all four polynomials to be nonnegative."""
    yield from _inequalities(controls(left, start, stop), controls(right, start, stop),
                             tolerance, y_window)


def _inequalities(first, second, tolerance, y_window):
    a, b, d = first
    u, v, e = second
    scale = product(d, e)
    symmetric = (-tolerance, tolerance)
    for x, y, interval in ((a, u, symmetric if y_window is None else y_window), (b, v, symmetric)):
        lo, hi = interval
        delta = [i-j for i, j in zip(product(x, e), product(y, d))]
        yield [hi*t-r for t, r in zip(scale, delta)]
        yield [r-lo*t for t, r in zip(scale, delta)]


def halve(poly):
    left, right = [], []
    while poly:
        left.append(poly[0])
        right.append(poly[-1])
        poly = [(x+y)/2 for x, y in zip(poly, poly[1:])]
    return left, right[::-1]


def spans(polys, lo, hi, depth):
    # Nonpositive, nonzero polynomials are strictly negative in the interior.
    if any(max(p) <= 0 and min(p) < 0 for p in polys):
        return
    if all(min(p) >= 0 for p in polys):
        yield lo, hi, "inside"
    elif not depth:
        yield lo, hi, "unresolved"
    else:
        left, right = zip(*(halve(p) for p in polys))
        mid = (lo+hi)/2
        yield from spans(left, lo, mid, depth-1)
        yield from spans(right, mid, hi, depth-1)


def locate(left, right, tolerance, depth, *, y_window=None):
    tolerance = Q(tolerance)
    if tolerance < 0 or type(depth) is not int or depth < 0:
        raise ValueError("nonnegative tolerance and subdivision depth required")
    lo = max(Q(row["fraction"][0]) for row in (left, right))
    hi = min(Q(row["fraction"][1]) for row in (left, right))
    if lo >= hi:
        return
    y_window = (-tolerance, tolerance) if y_window is None else tuple(map(Q, y_window))
    if len(y_window) != 2 or y_window[0] > y_window[1]:
        raise ValueError("ordered y difference window required")
    polys = list(constraints(left, right, lo, hi, tolerance, y_window))
    # Isolated roots have zero mass at finite rate.
    if (not tolerance and any(polys[2])) or (y_window[0] == y_window[1] and any(polys[0])):
        return
    yield from spans(polys, lo, hi, depth)


def match(left, right, tolerance=None, depth=0):
    """Without a coordinate tolerance, compare ordered face nodes instead."""
    tables = [{row["piece"]: row for row in rows} for rows in (left, right)]
    counts = Counter()
    ambiguous = Q()
    clean = {}

    def capacity(i, j):
        nonlocal ambiguous
        a, b = tables[0][i], tables[1][j]
        if tolerance is None:
            return _round(minimum(a["rate"], b["rate"]))
        value = Q()
        for lo, hi, label in locate(a, b, tolerance, depth):
            part = minimum(a["rate"], b["rate"], lo, hi)
            counts[label] += 1
            value += part
            if label == "unresolved":
                ambiguous += Q(_round(part))
        return _round(value)

    def edge(i, j):
        value = capacity(i, j)
        if tables[0][i]["status"] == tables[1][j]["status"] == "within":
            clean[i, j] = value
        return value

    result = overlap(left, right, positive=True, edge_limit=edge, same_nodes=tolerance is None)
    # Remove all edges touching a flagged piece. Any full-flow optimum
    # uses at most this much energy on the remaining edges.
    restricted = overlap(left, right, positive=True,
                         edge_limit=lambda i, j: clean.get((i, j), 0))["common_J"]
    flagged = result["common_J"]-restricted
    return dict(**result, spans=counts, unresolved_edge_sum_J=_round(ambiguous),
                upper_J=_round(result["common_J"]), within_upper_J=_round(restricted),
                flagged_at_optimum_lower_J=_round(flagged, -1))


def paths(reference, trial, before, after):
    """Rebuild the two sets of final charts and eight-panel rate envelopes."""
    runs = []
    for report, motion in ((reference, before), (trial, after)):
        records = report["history"][-1]["capacity_audit"]["records"]
        rows = []
        for row, pulse in zip(records, replay(report, motion), strict=True):
            if pulse["steps"] != 4 or pulse["step"] != row["source_bin"]:
                raise ValueError("one contact step per leg required")
            rate, status = profile(row, 8)
            rows.append(dict(row, bary=pulse["bary"], rate=rate, status=status))
        runs.append(rows)
    return runs


def study(reference, trial, before, after):
    check = compare(reference, trial)
    runs = paths(reference, trial, before, after)
    check["same_nodes"] = match(*runs)
    check["rate_flags"] = [Counter(r["status"] for r in rows) for rows in runs]
    check["location"] = [dict(tolerance_pm=t, depth=d, **match(*runs, Q(t, 10**12), d))
                         for t in (0, 1, 10, 100) for d in ((0, 6) if t else (0,))]
    return check


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in vars(parser.parse_args()).items()}),
                     default=float, allow_nan=False))
