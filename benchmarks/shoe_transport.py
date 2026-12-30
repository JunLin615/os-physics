"""Interpolate simultaneous matched heat flows between common time cuts."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import pairwise
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_partner_common_heat import SHOE_SHARE
from .shoe_partner_contrast import compare
from .shoe_work_locations import locate, paths
from .shoe_work_overlap import _flow
from .shoe_work_rates import minimum
from .shoe_work_shared import _prepare


def _link(i, key):
    return ((i, key), i) if i[0] else (i, (i, key))


def _compact(whole, graph, edges):
    """Pool parallel paths whose slot capacities cannot be shared."""
    degree = Counter(vertex for edge in edges for vertex in edge)
    pooled = Counter()
    result = dict(whole)
    pairs = set()
    for left, right in edges:
        i, j = left[0], right[0]
        path = ((i, left), (left, right), (right, j))
        if degree[left] == degree[right] == 1:
            pooled[i, j] += min(graph[link] for link in path)
        else:
            pairs.add((left, right))
            for link in path:
                result[link] = graph[link]
    for (i, j), amount in pooled.items():
        left, right = (i, (i, j, None)), (j, (i, j, None))
        result[i, left] = result[left, right] = result[right, j] = amount
        pairs.add((left, right))
    return result, pairs


def _group(rows, tolerance, depth, subdivisions, share, witness, *, audit=None, rate_cuts=False):
    whole = {}
    ends = set()
    for i, row in rows.items():
        amount = row["energy"]
        if share:
            amount = min(amount, Q(row["shoe_J"])/share)
        if share is not None and share < 1:
            amount = min(amount, Q(row["platen_J"])/(1-share))
        whole[("source", i) if not i[0] else (i, "sink")] = amount
        for a, b, _, _ in row["rate"]:
            ends.update((a, b))
    spans = []
    for i, left in rows.items():
        for j, right in rows.items():
            if i[0] or not j[0]:
                continue
            for a, b, flag in locate(left, right, tolerance, depth):
                spans.append((i, j, a, b, flag))
                ends.update((a, b))

    if rate_cuts:
        from .shoe_rate_cuts import switches
        for l, r in pairwise(sorted(ends)):
            for n in range(1, subdivisions):
                ends.add(l+(r-l)*n/subdivisions)
            ends.update(switches(rows, spans, l, r))
        subdivisions = 1
    lower, upper = dict(whole), dict(whole)
    rates = {}
    pair_edges = set()
    for l, r in pairwise(sorted(ends)):
        pairs = [(i, j, flag) for i, j, a, b, flag in spans if a <= l and r <= b]
        if not pairs:
            continue
        for n in range(subdivisions):
            x, y = [l+(r-l)*m/subdivisions for m in (n, n+1)]
            slot = (x, y)
            lines = {}
            for i, row in rows.items():
                lines[i] = [z for z in row["rate"] if z[0] <= x and y <= z[1]]
                if not lines[i]:
                    continue
                a, b, u, v = lines[i][0]
                upper[_link(i, slot)] = minimum(lines[i], lines[i], x, y)
                for side, t in enumerate(slot):
                    lower[_link(i, (slot, side))] = (y-x)/2*(u+(v-u)*(t-a)/(b-a))
            for i, j, flag in pairs:
                value = minimum(lines[i], lines[j], x, y)
                if not value:
                    continue
                upper[(i, slot), (j, slot)] = value
                pair_edges.add(((i, slot), (j, slot)))
                if flag == "inside":
                    for side in (0, 1):
                        key = (slot, side)
                        edge = (i, key), (j, key)
                        lower[edge] = min(lower[i, (i, key)], lower[(j, key), j])
                        rates[edge] = (i, j, x, y, side)

    # All costs in the prefix and unmatched audits depend on piece IDs.
    # Keep individual lower edges when recovering a witness in time.
    upper, pair_edges = _compact(whole, upper, pair_edges)
    if witness is None:
        lower, _ = _compact(whole, lower, rates)
    low, residual = _flow(lower)
    high = _flow(upper)[0]
    if low > high:
        raise ArithmeticError("inconsistent interpolated transport")
    if audit is not None:
        audit(upper, pair_edges, low, high)
    if witness is not None:
        table = {}
        for (a, b), (i, j, x, y, side) in rates.items():
            if residual[b][a]:
                values = table.setdefault((i[1], j[1], x, y), [Q(), Q()])
                values[side] = 2*residual[b][a]/(y-x)
        if sum((y-x)*(p+q)/2 for (_, _, x, y), (p, q) in table.items()) != low:
            raise ArithmeticError("interpolated heat mismatch")
        witness.extend(dict(left=i, right=j, fraction=[str(x), str(y)],
                            endpoint_J_per_fraction=[str(p), str(q)])
                       for (i, j, x, y), (p, q) in table.items())
    return low, high


def transport(left, right, tolerance, depth, *, subdivisions=1, share=None, witness=None,
              rate_cuts=False):
    if type(rate_cuts) is not bool:
        raise ValueError("rate_cuts must be boolean")
    if type(subdivisions) is not int or subdivisions <= 0:
        raise ValueError("positive subdivision count required")
    if share is not None:
        if isinstance(share, bool) or not 0 <= share <= 1:
            raise ValueError("shoe fraction must lie in [0,1]")
        share = Q(share)
    groups, totals = _prepare(left, right, tolerance, depth)
    low = high = Q()
    for rows in groups.values():
        a, b = _group(rows, tolerance, depth, subdivisions, share, witness, rate_cuts=rate_cuts)
        low += a
        high += b
    if high > min(totals):
        raise ArithmeticError("matched beyond total work")
    result = dict(matched_J=[_round(low, -1), _round(high)],
                  unresolved_upper_J=_round(high-low),
                  unmatched_lower_J=[_round(t-high, -1) for t in totals])
    if share is not None:
        for key, ratio in (("shoe_J", share), ("platen_J", 1-share)):
            result[key] = [_round(low*ratio, -1), _round(high*ratio)]
    return result


def study(reference, trial, before, after):
    compare(reference, trial)
    runs = paths(reference, trial, before, after)
    return dict(flags=[Counter(row["status"] for row in rows) for rows in runs],
                cases=[dict(tolerance_fm=t, subdivisions=n, share=f,
                            **transport(*runs, Q(t, 10**15), 6, subdivisions=n, share=f))
                       for t in (1000, 1) for n in (1, 2) for f in (None, SHOE_SHARE)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in vars(parser.parse_args()).items()}),
                     allow_nan=False))
