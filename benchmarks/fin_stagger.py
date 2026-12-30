"""Project missed refreshes for an independent periodic clock at each channel."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from .fin_causal import records
from .fin_updates import read


def _data(edges, optional):
    if type(edges) is not int or edges < 1:
        raise ValueError("positive edge count required")
    allowed = set(optional)
    if any(type(j) is not int or not 1 <= j <= edges for j in allowed):
        raise ValueError("edge outside the sample history")
    return edges, allowed, sum(1 << j for j in allowed)


def _paths(edges, allowed, bits, p):
    if p >= edges or len(allowed) == edges:
        yield F(p), F(p+1), None
        return
    # Misses have spacing q in [p,p+1) before taking integer bins.
    # Screen impossible paths with only the two allowed integer jumps.
    mask = (1 << (p+2))-1
    path = bits & mask
    if not path:
        return
    while path and path.bit_length() <= edges-p:
        path = ((path | (path << 1)) << p) & bits
    if not path:
        return
    stack = [([j], F(p), F(p+1)) for j in range(1, p+2) if j in allowed]
    while stack:
        history, lo, hi = stack.pop()
        n = len(history)
        last = history[-1]
        if last+p+1 > edges:
            # Final miss count n imposes d+nq >= edges.
            end = max(lo, F(edges, n+1),
                      *(F(edges-j, n-i) for i, j in enumerate(history)))
            if end < hi:
                yield end, hi, history
        for j in (last+p, last+p+1):
            if j not in allowed:
                continue
            # j-1 <= d+nq < j. Pair both bounds with all previous
            # bounds on d and with 0 <= d < q.
            lower = max(lo, F(j-1, n+1))
            upper = min(hi, F(j, n))
            for i, k in enumerate(history):
                lower = max(lower, F(j-k-1, n-i))
                upper = min(upper, F(j-k+1, n-i))
                if lower >= upper:
                    break
            else:
                stack.append(([*history, j], lower, upper))


def shared(channels):
    """One common period. Retain a feasible open interval and missed edges for each phase."""
    data = [_data(n, opts) for n, opts in channels]
    if not data:
        raise ValueError("at least one channel required")
    for p in range(1, max(row[0] for row in data)+1):
        bounds = [(F(p), F(p+1))]
        choices = []
        for row in data:
            paths = list(_paths(*row, p))
            choices.append(paths)
            intervals = sorted(set((lo, hi) for lo, hi, _ in paths))
            common = []
            for a, b in bounds:
                for lo, hi in intervals:
                    left, right = max(a, lo), min(b, hi)
                    if left < right:
                        if common and left < common[-1][1]:
                            common[-1] = common[-1][0], max(common[-1][1], right)
                        else:
                            common.append((left, right))
            bounds = common
            if not bounds:
                break
        if bounds:
            lo, hi = bounds[0]
            q = (lo+hi)/2
            misses, phases = [], []
            for (n, _, _), paths in zip(data, choices):
                selected = next(m for a, b, m in paths if a < q < b)
                if selected is None:
                    selected = [] if q > n else [int(k*q)+1 for k in range(int(n/q)+1) if k*q < n]
                lower = max([F(0), n-len(selected)*q]+[j-1-i*q for i,j in enumerate(selected)])
                upper = min([q]+[j-i*q for i,j in enumerate(selected)])
                if lower >= upper:
                    raise ArithmeticError("inconsistent missed-update phase")
                phases.append(str((lower+upper)/2))
                misses.append(selected)
            return dict(period_sup_s=float(lo/(5*(lo-1))) if lo > 1 else None,
                        spacing_inf=str(lo), example_spacing=str(q), example_first=phases,
                        example_misses=misses)
    raise ArithmeticError("no shared interval found")


def slowest(edges, optional):
    edges, allowed, bits = _data(edges, optional)
    if len(allowed) == edges:
        return dict(period_sup_s=None)
    for p in range(1, edges+1):
        path = min(_paths(edges, allowed, bits, p), default=None, key=lambda item: item[0])
        if path is not None:
            best, _, witness = path
            return dict(period_sup_s=float(best/(5*(best-1))) if best > 1 else None,
                        spacing_inf=str(best), limiting_misses=witness or [])


def channels(rows, fixed):
    for column in zip(*rows):
        optional = [i for i, (a, b) in enumerate(zip(column, column[1:]), 1)
                    if abs(a-b) <= (0 if fixed else 1)]
        yield len(column)-1, optional


def scan(rows, fixed=False):
    return [slowest(*row) for row in channels(rows, fixed)]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--fixed", action="store_true")
    p.add_argument("--shared", action="store_true")
    args = p.parse_args()
    records(args.first, args.second)
    runs = [read(path) for path in (args.first, args.second)]
    if args.shared:
        print(json.dumps(shared([row for run in runs for row in channels(run, args.fixed)])))
    else:
        print(json.dumps([scan(run, args.fixed) for run in runs]))
