"""Necessary conditions on a single joint mean of local time and platen position."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
import math
from pathlib import Path

from os_physics.project import loads
from .shoe_deposit_moments import replay


def _controls(bary, points, interval):
    """Form the four Bernstein controls of (sD, Ny, Nz, D) on local s in [0,1]."""
    a, b = map(Q, interval)
    if not 0 <= a < b <= 1:
        raise ValueError("positive subinterval required")
    quadratic = [[Q() for _ in range(3)] for _ in range(3)]
    for poly, point in zip(bary, points, strict=True):
        c, l, q = map(Q, poly)
        y, z = map(Q, point)
        for row, (u, v) in zip(quadratic, ((a, a), (a, b), (b, b))):
            w = c+l*(u+v)/2+q*u*v
            row[0] += w*y
            row[1] += w*z
            row[2] += w
    if any(row[2] <= 0 for row in quadratic):
        raise ValueError("positive homogeneous control weights required")
    result = []
    for j in range(4):
        left, right = quadratic[max(j-1, 0)], quadratic[min(j, 2)]
        y, z, d = [j*x+(3-j)*v for x, v in zip(left, right)]
        result.append((j*left[2]/3, y/3, z/3, d/3))
    return result


def controls(bary, points, interval):
    return [(t/d, y/d, z/d) for t, y, z, d in _controls(bary, points, interval)]


def _rounding(x):
    q = Q(x)
    return [(q+Q(math.nextafter(x, sign*math.inf)))/2 for sign in (-1, 1)]


def _moments(columns, targets):
    # Each column multiplies one cubic Bernstein moment of dμ/D.
    rows = [list(a)+list(b) for a, b in zip(zip(*columns), zip(*targets), strict=True)]
    for i in range(4):
        pivot = next((j for j in range(i, 4) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [v/rows[i][i] for v in rows[i]]
        for j in range(4):
            if j != i and rows[j][i]:
                rows[j] = [a-rows[j][i]*b for a, b in zip(rows[j], rows[i])]
    return [(a+b+c+d, (b+2*c)/3+d, c/3+d, d) for a, b, c, d in zip(*(r[4:] for r in rows))]


def excluded(moments):
    """Rule out a PSD localizing matrix throughout an affine image of a box."""
    for complement in (False, True):
        triples = [(a-b, b-c, c-d) if complement else (b, c, d)
                   for a, b, c, d in moments]
        x, y, z = zip(*triples)
        distance = max(Q(), min(y), -max(y))
        if max(x) < 0 or max(z) < 0 or max(x)*max(z) < distance**2:
            return True
    return False


def moment_checks(row, pulse):
    from itertools import product
    a, b = map(Q, row["fraction"])
    nodes = ((0., 0.), (.01, 0.), (0., .01), (.01, .01))
    columns = _controls(pulse["bary"], [nodes[i] for i in row["nodes"]], (a, b))
    lo, hi = map(Q, pulse["direction"]["time"])
    dt = Q(pulse["step_s"])
    saved = (Q(pulse["offset_s"])/dt-a)/(b-a)
    y, z = pulse["platen_yz_m"]
    target = [(saved, Q(y), Q(z), Q(1))]
    left, right = [(x/dt-a)/(b-a) for x in _rounding(pulse["offset_s"])]
    times = max(left, lo), min(right, hi)
    target.extend((t, u, v, Q(1)) for t, u, v in product(times, _rounding(y), _rounding(z)))
    moments = _moments(columns, target)

    def check(outside, candidates):
        if outside:
            return "time"
        if candidates is None:
            return "rank_deficient"
        return "moment" if excluded(candidates) else "unresolved"

    return (check(not lo <= saved <= hi, moments and moments[:1]),
            check(times[0] > times[1], moments and moments[1:]))


def time_slice(vertices, point):
    """Min and max time in the hull at fixed y,z, including degenerate projections."""
    y, z = map(Q, point)
    offsets = [(t, u-y, v-z) for t, u, v in vertices]
    # Extreme feasible mixtures use at most three independent columns
    # under the sum, y and z equalities. Include vertices and segments.
    times = [t for t, a, b in offsets if not a and not b]
    for (t, a, b), (u, c, d) in combinations(offsets, 2):
        if a*d == b*c and a*c+b*d < 0:
            weight = a/(a-c) if a else b/(b-d)
            times.append(t+(u-t)*weight)
    for (t, a, b), (u, c, d), (v, e, f) in combinations(offsets, 3):
        i, j, k = c*f-d*e, e*b-f*a, a*d-b*c
        if (min(i, j, k) >= 0 or max(i, j, k) <= 0) and i+j+k:
            times.append((i*t+j*u+k*v)/(i+j+k))
    return (min(times), max(times)) if times else None


def classify(row, pulse):
    nodes = ((0., 0.), (.01, 0.), (0., .01), (.01, .01))
    a, b = map(Q, row["fraction"])
    hull = controls(pulse["bary"], [nodes[i] for i in row["nodes"]], (a, b))
    feasible = time_slice(hull, pulse["platen_yz_m"])
    if feasible is None:
        return "outside_position"
    lo, hi = map(Q, pulse["direction"]["time"])
    if not 0 <= lo <= hi <= 1:
        raise ValueError("invalid direction time")
    left, right = max(lo, feasible[0]), min(hi, feasible[1])
    if left > right:
        return "outside_direction"
    saved = (Q(pulse["offset_s"])/Q(pulse["step_s"])-a)/(b-a)
    if saved < left or saved > right:
        return "outside_offset"
    return "unresolved"


def study(report, motion):
    records = report["history"][-1]["capacity_audit"]["records"]
    groups = {k: [] for k in ("outside_position", "outside_direction", "outside_offset", "unresolved")}
    checks = {key: {k: [] for k in ("time", "rank_deficient", "moment", "unresolved")}
              for key in ("exact", "rounded")}
    for row, pulse in zip(records, replay(report, motion), strict=True):
        if pulse["steps"] != 4 or row["source_bin"] != pulse["step"]:
            raise ValueError("one contact step per leg required")
        groups[classify(row, pulse)].append(row["piece"])
        for group, label in zip(checks.values(), moment_checks(row, pulse), strict=True):
            group[label].append(row["piece"])
    return dict(hull=groups, **checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("motion", type=Path)
    args = parser.parse_args()
    print(json.dumps(study(loads(args.report.read_text()), loads(args.motion.read_text()))))
