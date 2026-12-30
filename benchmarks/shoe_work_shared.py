"""Share each piece's local rate capacity across simultaneous partners."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import pairwise
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_joint_hull import _rounding
from .shoe_partner_contrast import compare
from .shoe_work_locations import locate, paths
from .shoe_work_overlap import _flow
from .shoe_work_rates import minimum


def disk(row):
    """Classify the stored stress, allowing one final rounding per component and cap."""
    x, y = row["chord"]["initial_Pa"]
    a = row["chord"]["cap_Pa"][0]
    if a < 0:
        raise ValueError("negative friction limit")
    if Q(x)**2+Q(y)**2 <= Q(a)**2:
        return "inside"

    def nearest(t):
        lo, hi = _rounding(t)
        return max(Q(), lo, -hi)

    if nearest(x)**2+nearest(y)**2 > _rounding(a)[1]**2:
        return "excluded"
    return "unresolved"


def _group(rows, tolerance, depth, counts, budget):
    # Piece vertices cap the integrated work over all slots and partners.
    whole = {}
    ends = set()
    for i, row in rows.items():
        whole[("source", i) if i[0] == 0 else (i, "sink")] = row["energy"]
        ends.update(row["fraction"])
        for a, b, _, _ in row["rate"]:
            ends.update((a, b))

    spans = {}
    for i, left in rows.items():
        if i[0]:
            continue
        for j, right in rows.items():
            if not j[0]:
                continue
            for a, b, status in locate(left, right, tolerance, depth):
                counts[status] += 1
                ends.update((a, b))
                spans.setdefault((i, j), []).append((a, b))

    covered = Counter()
    absent = Counter()
    paired = dict(whole)
    shared = dict(whole)
    clean = dict(whole)
    for k, (lo, hi) in enumerate(pairwise(sorted(ends))):
        active = {i for i, r in rows.items() if r["fraction"][0] <= lo and hi <= r["fraction"][1]}
        sides = {i[0] for i in active}
        degree = Counter()
        profiles = {}
        for i in active:
            # Every panel boundary is a cut, so at most one line applies.
            rate = [line for line in rows[i]["rate"] if line[0] <= lo and hi <= line[1]]
            profiles[i] = rate
            cap = minimum(rate, rate, lo, hi)
            if len(sides) == 1:
                absent[i] += cap
                continue
            covered[i] += cap
            edge = ((i, k), i) if i[0] else (i, (i, k))
            shared[edge] = clean[edge] = cap

        for (i, j), windows in spans.items():
            if not any(a <= lo and hi <= b for a, b in windows):
                continue
            value = minimum(profiles[i], profiles[j], lo, hi)
            if not value:
                continue
            degree.update((i, j))
            paired[i, j] = paired.get((i, j), Q())+value
            edge = (i, k), (j, k)
            shared[edge] = value
            if rows[i]["status"] == rows[j]["status"] == "within":
                clean[edge] = value
        counts["competing_slots"] += int(max(degree.values(), default=0) > 1)

    for i, row in rows.items():
        # Test timing alone before enforcing any opposite rate or chart.
        deficit = max(Q(), row["energy"]-covered[i]-absent[i])
        budget[i[0]]["missing_time_capacity_J"] += absent[i]
        budget[i[0]]["rate_deficit_lower_J"] += deficit
        budget[i[0]]["extra_time_deficit_lower_J"] += max(Q(), row["energy"]-covered[i])-deficit
    return tuple(_flow(graph)[0] for graph in (paired, shared, clean))


def _prepare(left, right, tolerance, depth):
    """Exact flow comparisons for rows prepared by shoe_work_locations.paths."""
    if Q(tolerance) < 0 or type(depth) is not int or depth < 0:
        raise ValueError("nonnegative tolerance and depth required")
    groups = defaultdict(dict)
    totals = [Q(), Q()]
    seen = set()
    for side, records in enumerate((left, right)):
        for row in records:
            i = side, row["piece"]
            a, b = map(Q, row["fraction"])
            x, y = Q(row["shoe_J"]), Q(row["platen_J"])
            if i in seen or not 0 <= a < b <= 1 or min(x, y) < 0 or x+y <= 0:
                raise ValueError("unique pieces with positive duration and heat required")
            seen.add(i)
            totals[side] += x+y
            rates = [tuple(map(Q, line)) for line in row["rate"]]
            end = a
            for l, r, u, v in rates:
                if not end <= l < r <= b or min(u, v) < 0:
                    raise ValueError("expected ordered nonnegative rate segments within support")
                end = r
            key = row["source_bin"], tuple(row["shoe_yz_m"])
            groups[key][i] = dict(row, fraction=(a, b), rate=rates, energy=x+y)

    return groups, totals


def capacity(left, right, tolerance, depth):
    """Exact flow comparisons for rows prepared by shoe_work_locations.paths."""
    groups, totals = _prepare(left, right, tolerance, depth)
    budget = [Counter(), Counter()]
    counts = Counter()
    pair = common = clean = Q()
    for rows in groups.values():
        p, c, w = _group(rows, tolerance, depth, counts, budget)
        pair += p
        common += c
        clean += w
    if not clean <= common <= pair <= min(totals):
        raise ArithmeticError("inconsistent capacity bounds")
    return dict(groups=len(groups), counts=counts, pair_upper_J=_round(pair),
                shared_upper_J=_round(common), tightening_lower_J=_round(pair-common, -1),
                within_upper_J=_round(clean), flagged_at_optimum_lower_J=_round(common-clean, -1),
                missing_time_capacity_J=[_round(b["missing_time_capacity_J"]) for b in budget],
                rate_deficit_lower_J=[_round(b["rate_deficit_lower_J"], -1) for b in budget],
                extra_time_deficit_lower_J=[_round(b["extra_time_deficit_lower_J"], -1)
                                            for b in budget],
                unmatched_lower_J=[_round(t-common, -1) for t in totals])


def study(reference, trial, before, after):
    result = compare(reference, trial)
    runs = paths(reference, trial, before, after)
    result["disk"] = []
    for rows in runs:
        flags = dict(excluded=[], unresolved=[])
        for row in rows:
            status = disk(row)
            if status != "inside":
                flags[status].append(row["piece"])
        result["disk"].append(flags)
    result["shared"] = [dict(tolerance_fm=t, depth=6, **capacity(*runs, Q(t, 10**15), 6))
                        for t in (1000, 1)]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in vars(parser.parse_args()).items()}),
                     default=float, allow_nan=False))
