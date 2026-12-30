"""Compare frictional heat measures on common material points and time cuts."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_partner_contrast import compare


def bounds(pieces, weight, *, monotone=False):
    """Extrema of a continuous piecewise affine reading on the common knots.

    Each signed amount may be placed anywhere on its own closed support.
    The caller supplies weights on the full union of endpoints and kinks.
    """
    low = high = Q()
    for _, _, a, b, amount in pieces:
        values = ([amount*weight[a], amount*weight[b]] if monotone else
                  [amount*v for t, v in weight.items() if a <= t <= b])
        low += min(values)
        high += max(values)
    return [_round(low, -1), _round(high)]


def overlay(left, right, legs, bins):
    """Use leg fractions for the geometry and seconds from startup for moments."""
    if type(legs) is not int or legs not in (2, 4) or type(bins) is not int or bins <= 0 or 2*bins % legs:
        raise ValueError("equal source bins in each rocking leg required")
    stride = 2*bins//legs
    groups = defaultdict(list)
    for side, rows in enumerate((left, right)):
        seen = set()
        for row in rows:
            index = row["source_bin"]
            if type(index) is not int or not 0 <= index < 2*bins or row["piece"] in seen:
                raise ValueError("invalid source bin or duplicate piece number")
            seen.add(row["piece"])
            a, b = map(Q, row["fraction"])
            shoe, plate = Q(row["shoe_J"]), Q(row["platen_J"])
            if not 0 <= a <= b <= 1 or min(shoe, plate) < 0 or shoe+plate <= 0:
                raise ValueError("expected positive heat on a closed leg interval")
            key = index, tuple(row["shoe_yz_m"])
            groups[key].append((side, row, a, b, (2*side-1)*(shoe+plate)))

    counts = Counter()
    total = absolute = low = high = Q()
    reports = []
    for (index, yz), pieces in sorted(groups.items()):
        knots = sorted({t for _, _, a, b, _ in pieces for t in (a, b)})
        times = {t: (index//stride+t)*Q(1, 500*legs) for t in knots}
        energy = sum(p[-1] for p in pieces)
        total += energy
        absolute += abs(energy)
        for _, _, a, b, amount in pieces:
            low += amount*times[a if amount > 0 else b]
            high += amount*times[b if amount > 0 else a]

        cells = []
        for i, (a, b) in enumerate(zip(knots, knots[1:])):
            active = [[row for s, row, u, v, _ in pieces if s == side and u <= a and b <= v]
                      for side in (0, 1)]
            x, y = active
            if not x and not y:
                continue
            if max(len(x), len(y)) > 1:
                kind = "multiple"
            elif not x or not y:
                kind = "reference_only" if x else "trial_only"
            elif x[0]["nodes"] != y[0]["nodes"]:
                kind = "changed_nodes"
            else:
                kind = "same_nodes"
            counts[kind] += 1
            cells.append(dict(interval=[i, i+1], kind=kind,
                              pieces=[[r["piece"] for r in rows] for rows in active]))

        # Stop-loss transform at each cut. One piece crossing many cuts
        # still contributes its mass only once to any single reading.
        ramps = [bounds(pieces, {t: max(0, v-c) for t, v in times.items()}, monotone=True)
                 for c in times.values()]
        atoms = [[row["piece"] for s, row, a, b, _ in pieces if s == side and a == b]
                 for side in (0, 1)]
        counts["point_pieces"] += sum(map(len, atoms))
        reports.append(dict(source_bin=index, shoe_yz_m=yz, fraction=list(map(float, knots)),
                            cells=cells, point_pieces=atoms, delta_J=float(energy),
                            moment_J_s=bounds(pieces, times), after_cut_J_s=ramps))
    return dict(counts=dict(counts), delta_J=float(total), sum_abs_group_J=float(absolute),
                moment_J_s=[_round(low, -1), _round(high)], groups=reports)


def study(reference, trial):
    result = compare(reference, trial)
    legs = len(result["legs"])
    for key, rows in (("seed", [r["baseline"] for r in (reference, trial)]),
                      ("final", [r["history"][-1] for r in (reference, trial)])):
        records = [r["capacity_audit"]["records"] for r in rows]
        if any(len(items) != row["pieces"] for items, row in zip(records, rows)):
            raise ValueError("incomplete capacity audit")
        result[key] = overlay(*records, legs, reference["inputs"]["bins"])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("trial", type=Path)
    args = parser.parse_args()
    print(json.dumps(study(*(loads(p.read_text(encoding="utf8"))
                             for p in (args.reference, args.trial))), default=float, allow_nan=False))
