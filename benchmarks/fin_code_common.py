"""Shared additive correction across six simultaneous reads of staggered converters."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from os_physics.refresh_period import _data, _paths
from .fin_code_phase import check, read, records


def compatible(events, step):
    """Intersect all incoming and outgoing arcs, in integer multiples of 1/denominator."""
    unit = step.denominator
    move = step.numerator
    old = None
    for j, target, direction in sorted(events):
        target *= unit
        if old is not None and old[0] == j:
            if old[1] != target:
                return False
            if direction == old[2]:
                continue
            # Opposite directions impose equality at both reads.
            if old[3] != move:
                return False
            old = j, target, 0, 0
            continue
        remaining = move
        if old is not None:
            edge, centre, sign, radius = old
            spread = move*(j-edge-1)
            low = centre+min(0, sign*radius)-spread
            high = centre+max(0, sign*radius)+spread
            residue = (target-low if direction > 0 else high-target) % (25*unit)
            remaining -= max(0, residue-(high-low))
            if remaining < 0:
                return False
        old = j, target, direction, remaining
    return True


def _options(column, p, step):
    optional = [j for j in range(1,len(column)) if abs(column[j]-column[j-1]) <= 1]
    n = len(column)-1
    for lo, hi, missed in _paths(*_data(n, optional), p):
        events = frozenset((j, (32*min(column[j-1:j+1])+16)%25, column[j]-column[j-1])
                           for j in missed or [] if column[j] != column[j-1])
        if compatible(events, step):
            yield lo, hi, missed or [], events


def _choose(options, q, step):
    groups = []
    for channel, entries in enumerate(options):
        available = {}
        for lo, hi, missed, events in entries:
            if lo < q < hi:
                available[frozenset(events)] = missed
        if not available:
            return None
        groups.append((channel, sorted(available.items(), key=lambda pair:len(pair[0]))))
    groups.sort(key=lambda pair:len(pair[1]))
    chosen = [None]*len(groups)

    def visit(i, used):
        if i == len(groups):
            return True
        index, candidates = groups[i]
        for events, missed in candidates:
            union = used | events
            if compatible(union, step):
                chosen[index] = missed
                if visit(i+1, union):
                    return True
        return False
    return chosen if visit(0, frozenset()) else None


def study(runs, rate):
    independent = check(runs, rate)
    step = F(rate)*640
    lower = F(independent["spacing_inf"])
    for p in range(int(lower), max(map(len,runs))):
        options = [[list(_options(column,p,step)) for column in zip(*run)] for run in runs]
        if any(not rows for group in options for rows in group):
            continue
        cuts = sorted({x for group in options for rows in group for row in rows for x in row[:2]})
        for a,b in zip(cuts,cuts[1:]):
            if b <= lower:
                continue
            q = (a+b)/2
            schedules = [_choose(group,q,step) for group in options]
            if all(schedules):
                return dict(rate_K_s=str(F(rate)), spacing_inf=str(a), period_sup_s=float(a/(5*(a-1))),
                            example_spacing=str(q), example_misses=schedules,
                            separate_sup_s=independent["period_sup_s"])
    raise ArithmeticError("no schedule found")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--rate", type=F, required=True)
    args = p.parse_args()
    records(args.first, args.second)
    print(json.dumps(study([read(args.first), read(args.second)], args.rate)))
