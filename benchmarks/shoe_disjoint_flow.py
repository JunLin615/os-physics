"""Exact time integration for nonoverlapping material histories at finite chart tolerance."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_partner_contrast import compare
from .shoe_unmatched import minimum as minimum_cost
from .shoe_work_locations import locate, paths
from .shoe_work_overlap import _flow
from .shoe_work_rates import minimum
from .shoe_work_shared import _prepare


def bounds(left, right, tolerance, depth, *, markings=None, y_window=None):
    groups, totals = _prepare(left, right, tolerance, depth)
    costs = {name: [Q(), Q()] for name in markings or {}}
    known = {i for rows in groups.values() for i in rows}
    for name in costs:
        if not markings[name] <= known:
            raise ValueError("unknown side and piece ID")
    low = high = Q()
    uncertain = 0
    for rows in groups.values():
        graph = {}
        sides = defaultdict(list)
        for i, row in rows.items():
            graph[(i, "sink") if i[0] else ("source", i)] = row["energy"]
            sides[i[0]].append(row["fraction"])
        for intervals in sides.values():
            intervals.sort()
            if any(b > c for (_, b), (c, _) in zip(intervals, intervals[1:])):
                raise ValueError("same-side supports overlap at one material point")
        inner, outer = dict(graph), dict(graph)
        for i, p in rows.items():
            if i[0]:
                continue
            for j, q in rows.items():
                if not j[0]:
                    continue
                inside = possible = Q()
                for a, b, flag in locate(p, q, tolerance, depth, y_window=y_window):
                    area = minimum(p["rate"], q["rate"], a, b)
                    possible += area
                    if flag == "inside":
                        inside += area
                    elif area:
                        uncertain += 1
                if possible:
                    outer[i, j] = possible
                if inside:
                    inner[i, j] = inside
        floor, ceiling = _flow(inner)[0], _flow(outer)[0]
        low += floor
        high += ceiling
        pairs = outer.keys()-graph.keys()
        for name, limits in costs.items():
            marked = markings[name]
            selected = {(i, j) for i, j in pairs if i in marked or j in marked}
            if not selected:
                continue
            # Any optimum restricts to an outer subflow of size floor.
            # Both marked and complementary amounts can only decrease.
            limits[0] += minimum_cost(outer, selected, floor)
            limits[1] += ceiling-minimum_cost(outer, pairs-selected, floor)
    if not 0 <= low <= high <= min(totals):
        raise ArithmeticError("invalid matched amount")
    extra = {}
    if costs:
        extra["involved_J"] = {name: [_round(a, -1), _round(b)] for name, (a, b) in costs.items()}
    return dict(**extra, groups=len(groups), depth=depth, unresolved_spans=uncertain,
                matched_J=[_round(low, -1), _round(high)], gap_J=_round(high-low),
                unmatched_lower_J=[_round(t-high, -1) for t in totals])


def study(reference, trial, before, after, *, tolerance_fm=1, depths=(6, 12, 18)):
    compare(reference, trial)
    runs = paths(reference, trial, before, after)
    return [bounds(*runs, Q(tolerance_fm, 10**15), depth) for depth in depths]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--tolerance-fm", type=int, default=1)
    parser.add_argument("--depths", type=int, nargs="+", default=[6, 12, 18])
    args = vars(parser.parse_args())
    tolerance = args.pop("tolerance_fm")
    depths = args.pop("depths")
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in args.items()},
                           tolerance_fm=tolerance, depths=depths), allow_nan=False))
