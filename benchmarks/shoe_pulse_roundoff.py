"""Exact ledger for four-leg deposits conditional on saved direction boxes."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np

from os_physics.project import loads
from .shoe_deposit_moments import replay
from .shoe_joint_hull import _controls, _moments, excluded


NODES = ((0., 0.), (.01, 0.), (0., .01), (.01, .01))


def ledger(row, pulse, midpoint):
    """Signed increments in seconds and metres from the unnormalized box centre."""
    a, b = row["fraction"]
    box = pulse["direction"]
    lo, hi = box["time"]
    dt = pulse["step_s"]
    if not (0 <= a < b <= 1 and 0 <= lo <= hi <= 1 and dt > 0):
        raise ValueError("invalid time data")
    mean = Q(1, 2) if midpoint else (Q(lo)+Q(hi))/2
    total = sum(box["time"])
    m = .5 if midpoint else total/2
    width = b-a
    step = width*m
    t = a+step
    clipped = min(max(t, 0.), 1.)
    if dt*clipped != pulse["offset_s"]:
        raise ValueError("offset replay differs")
    w = Q(b)-Q(a)
    time = dict(time_sum=0 if midpoint else (Q(total)/2-mean)*w,
                halve=0 if midpoint else (Q(m)-Q(total)/2)*w,
                width=(Q(width)-w)*Q(m), product=Q(step)-Q(width)*Q(m),
                add=Q(t)-Q(a)-Q(step), clip=Q(clipped)-Q(t))
    time = {key: Q(dt)*x for key, x in time.items()}
    time["offset"] = Q(pulse["offset_s"])-Q(dt)*Q(clipped)
    original = Q(dt)*(Q(a)+w*mean)
    if original+sum(time.values()) != Q(pulse["offset_s"]):
        raise ArithmeticError("time ledger")

    center = list(map(Q, box["centre"]))
    radii = list(map(Q, box["radius"]))
    coords = np.maximum(0., box["centre"])
    mass = coords.sum()
    if mass <= 0 or min(radii) < 0:
        raise ValueError("invalid direction box")
    positive = list(map(Q, coords.tolist()))
    weights = list(map(Q, (coords/mass).tolist()))
    nodes = [NODES[i] for i in row["nodes"]]
    positions = []
    for axis, saved in zip(zip(*nodes), pulse["platen_yz_m"], strict=True):
        def dot(values):
            return sum(Q(x)*v for x, v in zip(axis, values, strict=True))

        raw = dot(center)
        cut = dot(positive)
        scaled = cut/sum(positive)
        rounded = cut/Q(float(mass))
        projection = dot(weights)
        changes = dict(clip=cut-raw, normalize=scaled-cut, mass=rounded-scaled,
                       divide=projection-rounded, dot=Q(saved)-projection)
        if raw+sum(changes.values()) != Q(saved):
            raise ArithmeticError("position ledger")
        positions.append((changes, dot(radii)))
    return (time, Q() if midpoint else Q(dt)*w*(Q(hi)-Q(lo))/2), *positions


def classify(row, pulse, entries, include_box):
    a, b = map(Q, row["fraction"])
    dt = Q(pulse["step_s"])
    values = (pulse["offset_s"], *pulse["platen_yz_m"])
    bounds = []
    for value, (changes, radius) in zip(values, entries, strict=True):
        margin = sum(map(abs, changes.values())) + (radius if include_box else 0)
        bounds.append((Q(value)-margin, Q(value)+margin))
    low, high = ((x/dt-a)/(b-a) for x in bounds[0])
    lo, hi = map(Q, pulse["direction"]["time"])
    times = max(lo, low), min(hi, high)
    if times[0] > times[1]:
        return "time"
    columns = _controls(pulse["bary"], [NODES[i] for i in row["nodes"]], (a, b))
    moments = _moments(columns, product(times, *bounds[1:], (Q(1),)))
    if moments is None:
        return "rank_deficient"
    return "moment" if excluded(moments) else "unresolved"


def study(report, motion):
    records = report["history"][-1]["capacity_audit"]["records"]
    peak = {k: {} for k in ("time_s", "y_m", "z_m")}
    checks = {key: {k: [] for k in ("time", "rank_deficient", "moment", "unresolved")}
              for key in ("arithmetic", "with_box")}
    for row, pulse in zip(records, replay(report, motion), strict=True):
        if pulse["steps"] != 4 or row["source_bin"] != pulse["step"]:
            raise ValueError("one contact step per leg required")
        entries = ledger(row, pulse, report["inputs"].get("midpoint", False))
        for item, (changes, radius) in zip(peak.values(), entries, strict=True):
            for name, x in dict(changes, radius=radius).items():
                item[name] = max(item.get(name, Q()), abs(x))
        for key, group in checks.items():
            label = classify(row, pulse, entries, key == "with_box")
            group[label].append(row["piece"])
    return dict(peak_absolute=peak, **checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("motion", type=Path)
    args = parser.parse_args()
    print(json.dumps(study(loads(args.report.read_text()), loads(args.motion.read_text())),
                     default=float, allow_nan=False))
