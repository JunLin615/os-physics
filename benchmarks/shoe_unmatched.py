"""Bound work necessarily involving flagged records at optimal relaxed matching."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_partner_contrast import compare
from .shoe_transport import _group
from .shoe_work_locations import paths
from .shoe_work_shared import _prepare


def _shortest(graph, start=None):
    """Bellman-Ford. None adds a virtual source to check all residual cycles."""
    dist = {i: 0 for i in graph} if start is None else {start: 0}
    parent = {}
    for _ in graph:
        changed = False
        for i, arcs in graph.items():
            if i not in dist:
                continue
            for j, (amount, weight) in arcs.items():
                cost = dist[i]+weight
                if amount and (j not in dist or cost < dist[j]):
                    parent[j] = i
                    dist[j] = cost
                    changed = True
        if not changed:
            return parent
    raise ArithmeticError("negative residual cycle")


def minimum(graph, selected, target):
    """Cheapest flow of a prescribed rational size. Count selected edges once."""
    residual = {}
    for (i, j), amount in graph.items():
        if i == j or (j, i) in graph or amount < 0:
            raise ValueError("expected nonnegative capacities without opposite edges")
        weight = int((i, j) in selected)
        residual.setdefault(i, {})[j] = [Q(amount), weight]
        residual.setdefault(j, {})[i] = [Q(), -weight]
    remaining = Q(target)
    if remaining < 0:
        raise ValueError("negative target")
    while remaining:
        parent = _shortest(residual, "source")
        if "sink" not in parent:
            raise ValueError("unreachable flow target")
        path = []
        j = "sink"
        while j != "source":
            i = parent[j]
            path.append((i, j))
            j = i
        delta = min(remaining, min(residual[i][j][0] for i, j in path))
        for i, j in path:
            residual[i][j][0] -= delta
            residual[j][i][0] += delta
        remaining -= delta
    if residual:
        _shortest(residual)
    return sum((residual[j][i][0] for i, j in selected), Q())


def audit(left, right, tolerance, depth, *, subdivisions=1, flagged_ids=None):
    if type(subdivisions) is not int or subdivisions <= 0:
        raise ValueError("expected positive subdivisions")
    groups, _ = _prepare(left, right, tolerance, depth)
    if flagged_ids is not None:
        flagged_ids = set(flagged_ids)
        if flagged_ids.difference(i for rows in groups.values() for i in rows):
            raise ValueError("unknown side and piece ID")
    flagged = [Q(), Q()]
    lower = [Q()]*3
    upper = [Q()]*3
    total = [Q(), Q()]
    for rows in groups.values():
        bad = ({i for i, row in rows.items() if row["status"] != "within"}
               if flagged_ids is None else flagged_ids.intersection(rows))
        for i in bad:
            flagged[i[0]] += rows[i]["energy"]

        def costs(graph, pairs, low, high):
            for k in (0, 1, 2):
                chosen = {e for e in pairs if any(e[j][0] in bad for j in (0, 1)
                                                   if j == k or k == 2)}
                # Every optimal relaxed match admits a subflow of size low
                # on the outer graph. Nonnegative costs survive enlargement.
                lower[k] += minimum(graph, chosen, low) if chosen else Q()
                if chosen:
                    upper[k] += high-minimum(graph, pairs-chosen, low)

        lo, hi = _group(rows, tolerance, depth, subdivisions, None, None, audit=costs)
        total[0] += lo
        total[1] += hi

    def bounds(lo, hi):
        if not 0 <= lo <= hi:
            raise ArithmeticError("inverted cost bounds")
        return [_round(lo, -1), _round(hi)]
    return dict(matched_J=bounds(*total), involved_J=bounds(lower[2], min(upper[2], sum(flagged))),
                flagged_unmatched_J=[bounds(max(Q(), flagged[i]-upper[i]), flagged[i]-lower[i])
                                     for i in (0, 1)])


def study(reference, trial, before, after):
    compare(reference, trial)
    runs = paths(reference, trial, before, after)
    return [dict(tolerance_fm=t, **audit(*runs, Q(t, 10**15), 6, subdivisions=2))
            for t in (1000, 1)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in vars(parser.parse_args()).items()}),
                     allow_nan=False))
