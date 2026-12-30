"""Enclose changes in direct matched work under one shared platen y translation."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_disjoint_flow import bounds
from .shoe_partner_contrast import compare
from .shoe_work_locations import paths


def sweep(left, right, tolerance, depth, offset_m, divisions):
    """Translate the right platen chart by a single unknown y offset."""
    a, b = map(Q, offset_m)
    eps = Q(tolerance)
    if a > b or eps < 0 or type(divisions) is not int or divisions < 1:
        raise ValueError("ordered offsets, nonnegative tolerance and positive divisions required")
    cache = {}

    def evaluate(lo, hi):
        if hi < lo:
            return [0., 0.]
        if (lo, hi) not in cache:
            cache[lo, hi] = bounds(left, right, eps, depth, y_window=(lo, hi))["matched_J"]
        return cache[lo, hi]

    mesh = [a+(b-a)*i/divisions for i in range(divisions+1)]
    points = [dict(offset_m=str(x), matched_J=evaluate(x-eps, x+eps)) for x in mesh]
    intervals = []
    for l, r in zip(mesh, mesh[1:]):
        # Intersection of every allowed band versus union over all offsets.
        guaranteed = evaluate(r-eps, l+eps)[0]
        possible = evaluate(l-eps, r+eps)[1]
        intervals.append(dict(offset_m=[_round(l, -1), _round(r)], matched_J=[guaranteed, possible]))
    return dict(points=points, intervals=intervals, independent_J=evaluate(a-eps, b+eps),
                minimum_J=[min(r["matched_J"][0] for r in intervals),
                           min(r["matched_J"][1] for r in points)],
                maximum_J=[max(r["matched_J"][0] for r in points),
                           max(r["matched_J"][1] for r in intervals)])


def maximize(left, right, tolerance, depth, offset_m, splits):
    """Bisect the most promising interval, keeping all sibling bounds."""
    a, b = map(Q, offset_m)
    eps = Q(tolerance)
    if a > b or eps < 0 or type(splits) is not int or splits < 0:
        raise ValueError("ordered offsets and nonnegative tolerance and split count required")

    def evaluate(lo, hi):
        return bounds(left, right, eps, depth, y_window=(lo-eps, hi+eps))["matched_J"]

    independent = evaluate(a, b)
    samples = {x: evaluate(x, x) for x in {a, b}}
    live = {(a, b): independent[1]}
    for _ in range(splits):
        l, r = max(live, key=lambda pair: (live[pair], pair[1]-pair[0]))
        if l == r or live[l, r] <= max(row[0] for row in samples.values()):
            break
        ceiling = live.pop((l, r))
        mid = (l+r)/2
        samples[mid] = evaluate(mid, mid)
        for interval in ((l, mid), (mid, r)):
            live[interval] = min(ceiling, evaluate(*interval)[1])
    best = max(sorted(samples), key=lambda x: samples[x][0])
    lower, upper = samples[best][0], max(live.values())
    if lower > upper:
        raise ArithmeticError("point bound exceeds interval cover")
    return dict(independent_J=independent, maximum_J=[lower, upper],
                witness_m=str(best), witness_J=samples[best],
                cover=[dict(offset_m=[str(l), str(r)], upper_J=v)
                       for (l, r), v in sorted(live.items())])


def study(reference, trial, before, after, *, tolerance_fm=1, depth=6, offset_fm=(-1, 1), divisions=2,
          splits=None):
    compare(reference, trial)
    runs = paths(reference, trial, before, after)
    if splits is not None:
        return maximize(*runs, Q(tolerance_fm, 10**15), depth, [Q(x, 10**15) for x in offset_fm], splits)
    return sweep(*runs, Q(tolerance_fm, 10**15), depth, [Q(x, 10**15) for x in offset_fm], divisions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--tolerance-fm", type=int, default=1)
    parser.add_argument("--offset-fm", type=int, nargs=2, default=[-1, 1])
    parser.add_argument("--depth", type=int, default=6)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--divisions", type=int, default=2)
    mode.add_argument("--splits", type=int, help="adaptively bound the maximum only")
    args = vars(parser.parse_args())
    inputs = {k: loads(args.pop(k).read_text()) for k in ("reference", "trial", "before", "after")}
    print(json.dumps(study(**inputs, **args), allow_nan=False))
