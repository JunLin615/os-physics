"""Necessary periodic refresh rates under synchronous sample-and-hold hypotheses."""
import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

from .fin_causal import records


def held(a, b, grid=True):
    """Integer centikelvin codes, two independent common offsets, closed rounding bins."""
    differences = [y-x for x, y in zip(a, b)]
    if not differences or len(a) != len(b):
        raise ValueError("need matched nonempty rows")
    if max(differences)-min(differences) > 2:
        return False
    if not grid:
        return True
    # Units of 1/3200 K. Raw codes spaced by 25, display half-bin 16.
    # At fixed held codes, each offset belongs to an intersection of
    # integer-ended intervals. Reduce the first modulo 25 without loss.
    for delta in range(32*max(differences)-32, 32*min(differences)+33):
        possible = set(range(25))
        for x, y in zip(a, b):
            lo = max(32*x, 32*y-delta)-16
            hi = min(32*x, 32*y-delta)+16
            possible.intersection_update(i % 25 for i in range(lo, hi+1))
            if not possible:
                break
        if possible:
            return True
    return False


def phase_range(edges, misses):
    """Projection of the missed-tick constraints onto fractional slip per tick."""
    # Cumulative missed updates = ceil(j*r+phase), phase in (-1, 0].
    # Each bound is lower < phase <= upper. Store intercept and slope.
    lower = [(-1, 0), (len(misses)-1, -edges)]
    upper = [(0, 0), (len(misses), -edges)]
    for i, j in enumerate(misses):
        lower.append((i, -j))
        upper.append((i, 1-j))
    lo, hi = F(0), F(1)
    for a, b in lower:
        for c, d in upper:
            if b == d:
                if a >= c:
                    return None
            elif b > d:
                hi = min(hi, F(c-a, b-d))
            else:
                lo = max(lo, F(c-a, b-d))
            if hi <= lo:
                return None
    return lo, hi


def limit(edges, optional):
    """Enumerate sparse possible missed-refresh locations, indexed by later sample."""
    allowed = sorted(set(optional))
    if type(edges) is not int or edges < 1 or any(
            type(i) is not int or not 1 <= i <= edges for i in allowed):
        raise ValueError("invalid edge indices")
    cuts = [0, *allowed, edges+1]
    longest = max(b-a-1 for a, b in zip(cuts, cuts[1:]))
    if not longest:
        return dict(optional=allowed, period_sup_s=None)
    best, chosen = F(0), ()
    for n in range(min(len(allowed), (edges-1)//longest+1), -1, -1):
        if F(n+1, edges) <= best:
            break
        for missed in combinations(allowed, n):
            bounds = phase_range(edges, missed)
            if bounds and bounds[1] > best:
                best, chosen = bounds[1], missed
    period = F(1, 5)/(1-best) if best < 1 else None
    return dict(optional=allowed, longest_required=longest, limiting_misses=list(chosen),
                slip_sup=str(best), period_sup_s=float(period) if period else None)


def label_limit(ticks, optional):
    """Shared rate, unknown phase, exact 20 or 21 centisecond label increments."""
    jumps = set(optional)
    if not ticks or ticks[0] != 0 or len(ticks) < 2 or any(type(t) is not int for t in ticks):
        raise ValueError("integer tick labels from zero required")
    for j in range(1, len(ticks)):
        width = ticks[j]-ticks[j-1]
        if width not in (20, 21):
            raise ValueError("expected 20 or 21 centiseconds")
        if width == 21:
            jumps.add(j)
    if any(type(j) is not int or not 1 <= j < len(ticks) for j in jumps):
        raise ValueError("invalid optional edge")
    # On an uninterrupted run of mandatory short edges the cumulative
    # count advances by one each time. Its phase bounds are affine, so
    # enforcing the endpoints suffices.
    knots = sorted({0, len(ticks)-1, *jumps, *(j-1 for j in jumps)})
    best = F(1, 20)
    witness = []

    def search(k, counts, low, high):
        nonlocal best, witness
        if k == len(knots):
            if low < best:
                best = low
                witness = [[j, n] for j, n in zip(knots, counts)]
            return
        i, j = knots[k-1:k+1]
        choices = [j-i]
        if j in jumps:
            choices = range(int(j not in optional), 2+int(ticks[j]-ticks[i] == 21))
        for count in choices:
            total = counts[-1]+count
            lo, hi = low, high
            for h, earlier in zip(knots, counts):
                span = ticks[j]-ticks[h]
                lo = max(lo, F(total-earlier-1, span))
                hi = min(hi, F(total-earlier+1, span))
                if lo >= min(hi, best):
                    break
            else:
                search(k+1, [*counts, total], lo, hi)

    search(1, [0], F(0), best)
    return dict(rate_inf_per_centisecond=str(best), limiting_counts=witness,
                period_sup_s=float(1/(100*best)) if best else None)


def scan(rows, ticks=None):
    results = {}
    for name, grid in (("common", False), ("common_grid", True)):
        allowed = [i for i, (a, b) in enumerate(zip(rows, rows[1:]), 1) if held(a, b, grid)]
        results[name] = limit(len(rows)-1, allowed)
        if ticks is not None:
            if len(ticks) != len(rows):
                raise ValueError("label count mismatch")
            results[name]["printed"] = label_limit(ticks, allowed)
    return results


def read(path):
    with path.open(newline="") as stream:
        source = csv.reader(stream)
        next(source)
        rows = [[100*F(x) for x in row[1:7]] for row in source]
    if any(len(row) != 6 or any(x.denominator != 1 for x in row) for row in rows):
        raise ValueError("expected six centikelvin channels")
    return [[int(x) for x in row] for row in rows]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--printed", action="store_true")
    args = p.parse_args()
    runs = records(args.first, args.second)
    print(json.dumps([scan(read(path), [round(100*t) for t in times] if args.printed else None)
                      for path, (times, _, _) in zip((args.first, args.second), runs)]))
