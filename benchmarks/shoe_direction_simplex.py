"""Check saved direction boxes before clipping or normalizing a deposit."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from os_physics.project import loads
from .shoe_deposit_moments import replay
from .shoe_joint_hull import _controls, _moments, excluded
from .shoe_joint_moment import chord, project


def vertices(bounds):
    """Extrema on the sum-one plane require two independent active faces."""
    if len(bounds) != 3 or any(lo > hi for lo, hi in bounds):
        raise ValueError("three ordered intervals required")
    points = set()
    for i, (lo, hi) in enumerate(bounds):
        j, k = (i+1) % 3, (i+2) % 3
        for x, y in product(bounds[j], bounds[k]):
            remaining = 1-Q(x)-Q(y)
            if lo <= remaining <= hi:
                v = [None]*3
                v[i], v[j], v[k] = remaining, Q(x), Q(y)
                points.add(tuple(v))
    return points


def classify(row, pulse):
    box = pulse["direction"]
    bary, interval = pulse["bary"], row["fraction"]
    times = tuple(map(Q, box["time"]))
    bounds = [(Q(x)-Q(r), Q(x)+Q(r))
              for x, r in zip(box["centre"], box["radius"], strict=True)]
    if not vertices(bounds):
        return "sum"
    # Test each rational barycentric function against the same time interval.
    refined = []
    for i, (lo, hi) in enumerate(bounds):
        line = chord(bary, [int(i == j) for j in range(3)], interval)
        a, b = project(line, (Q(), Q()), times)[:2]
        if max(a, lo) > min(b, hi):
            return "coordinate"
        refined.append((max(a, lo), min(b, hi)))
    points = vertices(refined)
    if not points:
        return "joint_sum"
    # Two independent coordinates determine the third on the sum-one plane.
    columns = _controls(bary, [(1, 0), (0, 1), (0, 0)], interval)
    target = [(t, x, y, Q(1)) for t in times for x, y, _ in points]
    moments = _moments(columns, target)
    if moments is None:
        return "rank_deficient"
    return "moment" if excluded(moments) else "unresolved"


def study(report, motion):
    groups = {k: [] for k in ("sum", "coordinate", "joint_sum", "rank_deficient",
                              "moment", "unresolved")}
    records = report["history"][-1]["capacity_audit"]["records"]
    for row, pulse in zip(records, replay(report, motion), strict=True):
        if pulse["steps"] != 4 or pulse["step"] != row["source_bin"]:
            raise ValueError("one contact step per leg required")
        groups[classify(row, pulse)].append(row["piece"])
    return groups


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("motion", type=Path)
    args = parser.parse_args()
    print(json.dumps(study(loads(args.report.read_text()), loads(args.motion.read_text()))))
