"""Separate time-only and chart-only evidence with inherited shear and a shared clock shift."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_disjoint_flow import bounds
from .shoe_inherited import key, links
from .shoe_partner_contrast import compare
from .shoe_power_flow import envelope
from .shoe_work_locations import controls, paths
from .shoe_work_overlap import _flow
from .shoe_work_rates import minimum


def retime(row, lag, side):
    """Map the union of two four-leg runs to [0,1], preserving joules."""
    lag = Q(lag)
    width = 4+abs(lag)
    leg = row["source_bin"]
    if type(leg) is not int or not 0 <= leg < 4:
        raise ValueError("expected a leg index from zero to three")
    origin = leg+side*lag-min(lag, 0)

    def clock(t):
        return (Q(t)+origin)/width

    def chart(poly):
        # Original leg fraction = width * common fraction - origin.
        c, l, q = map(Q, poly)
        return [c-l*origin+q*origin**2, width*(l-2*q*origin), q*width**2]

    return dict(row, source_bin=0, fraction=list(map(clock, row["fraction"])),
                rate=[(clock(l), clock(r), width*Q(u), width*Q(v)) for l, r, u, v in row["rate"]],
                bary=list(map(chart, row["bary"])))


def position_only(left, right, eps, shift):
    """Relax time entirely. A disjoint coordinate hull excludes a pair."""
    groups = defaultdict(lambda: [{}, {}])
    for side, rows in enumerate((left, right)):
        for row in rows:
            y, z, w = controls(row, *row["fraction"])
            box = []
            for coords, offset in ((y, side*shift), (z, 0)):
                values = [x/d+offset for x, d in zip(coords, w)]
                box.append((min(values), max(values)))
            energy = Q(row["shoe_J"])+Q(row["platen_J"])
            cap = min(energy, minimum(row["rate"], row["rate"]))
            groups[tuple(row["shoe_yz_m"])][side][side, row["piece"]] = box, cap
    total = Q()
    for a, b in groups.values():
        graph = {("source", i): u for i, (_, u) in a.items()}
        graph.update({(j, "sink"): v for j, (_, v) in b.items()})
        for i, (p, u) in a.items():
            for j, (q, v) in b.items():
                if all(max(x, y) <= min(r, s)+eps for (x, r), (y, s) in zip(p, q)):
                    graph[i, j] = min(u, v)
        total += _flow(graph)[0]
    return _round(total)


def evidence(left, right, tolerance, depth, *, lag=0, shift=0, markings=None):
    eps, shift = Q(tolerance), Q(shift)
    runs = [[retime(row, lag, side) for row in rows] for side, rows in enumerate((left, right))]
    joint = bounds(*runs, eps, depth, markings=markings, y_window=(shift-eps, shift+eps))
    flat = [[dict(row, nodes=[0], bary=[[1, 0, 0]]) for row in rows] for rows in runs]
    time = bounds(*flat, 0, 0)["matched_J"]
    space = position_only(*runs, eps, shift)
    if joint["matched_J"][0] > min(space, time[1]):
        raise ArithmeticError("joint lower bound exceeds an independent ceiling")
    return dict(lag_legs=str(Q(lag)), offset_m=str(shift), tolerance_m=str(eps),
                time_only_J=time, position_only_upper_J=space, joint=joint)


def inherit(rows, lookup, side, flags, *, rounded_caps=False):
    for row in rows:
        index = key(row["shoe_yz_m"], row["source_bin"], row["nodes"], row["chord"])
        matches = lookup.get(index, [])
        if len(matches) != 1:
            raise ValueError("ambiguous stroke assignment")
        link, cells = matches[0]
        if cells is None:
            flags[link["status"]].add((side, row["piece"]))
        rate, excluded = envelope(row, incoming=cells, fixed_caps=not rounded_caps)
        if excluded:
            flags["excluded_disk"].add((side, row["piece"]))
        if minimum(rate, rate) < Q(row["shoe_J"])+Q(row["platen_J"]):
            flags["insufficient_capacity"].add((side, row["piece"]))
        yield dict(row, rate=rate)


def inherited_runs(reference, trial, before, after, *, rounded_caps=False):
    compare(reference, trial)
    settings = reference["inputs"]
    if settings["strip_order"] != 2 or settings["cuts_m"] != [1e-5, 2e-5, 3e-5]:
        raise ValueError("expected order-two default strips")
    flags = defaultdict(set)
    runs = []
    histories = []
    for side, (rows, motion) in enumerate(zip(paths(reference, trial, before, after), (before, after))):
        lookup, history = links(motion, rounded_caps=rounded_caps)
        histories.append(history)
        runs.append(list(inherit(rows, lookup, side, flags, rounded_caps=rounded_caps)))
    return runs, histories, flags


def study(reference, trial, before, after, *, tolerance_fm=1, depth=6, offset_fm=0, lag=0):
    runs, histories, flags = inherited_runs(reference, trial, before, after)
    result = evidence(*runs, Q(tolerance_fm, 10**15), depth,
                      shift=Q(offset_fm)/10**15, lag=lag, markings=flags)
    return dict(**result, histories=histories, flags={k: sorted(ids) for k, ids in flags.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--tolerance-fm", type=int, default=1)
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--offset-fm", type=Q, default=0)
    parser.add_argument("--lag", type=Q, default=0, help="trial delay in leg durations")
    args = vars(parser.parse_args())
    inputs = {k: loads(args.pop(k).read_text()) for k in ("reference", "trial", "before", "after")}
    print(json.dumps(study(**inputs, **args), allow_nan=False))
