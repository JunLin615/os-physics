"""Project missed refreshes for an independent periodic clock at each channel."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from .fin_causal import records
from .fin_updates import read


def slowest(edges, optional):
    """Supremum for exact 200 ms sampling and a sparse list of required updates."""
    if type(edges) is not int or edges < 1:
        raise ValueError("positive edge count required")
    allowed = set(optional)
    if any(type(j) is not int or not 1 <= j <= edges for j in allowed):
        raise ValueError("edge outside the sample history")
    if len(allowed) == edges:
        return dict(period_sup_s=None)
    bits = sum(1 << j for j in allowed)
    for p in range(1, edges):
        # Misses have spacing q in [p,p+1) before taking integer bins.
        # Screen impossible paths with only the two allowed integer jumps.
        mask = (1 << (p+2))-1
        path = bits & mask
        if not path:
            continue
        while path and path.bit_length() <= edges-p:
            path = ((path | (path << 1)) << p) & bits
        if not path:
            continue
        best = F(p+1)
        witness = None
        stack = [([j], F(p), F(p+1)) for j in range(1, p+2) if j in allowed]
        while stack:
            history, lo, hi = stack.pop()
            n = len(history)
            last = history[-1]
            if last+p+1 > edges:
                # Final miss count n imposes d+nq >= edges.
                end = max(lo, F(edges, n+1),
                          *(F(edges-j, n-i) for i, j in enumerate(history)))
                if end < min(hi, best):
                    best, witness = end, history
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
                    if lower >= min(upper, best):
                        break
                else:
                    stack.append(([*history, j], lower, upper))
        if witness is not None:
            return dict(period_sup_s=float(best/(5*(best-1))) if best > 1 else None,
                        spacing_inf=str(best), limiting_misses=witness)
    return dict(period_sup_s=float(F(edges, 5*(edges-1))) if edges > 1 else None,
                spacing_inf=str(edges), limiting_misses=[])


def scan(rows, fixed=False):
    result = []
    for column in zip(*rows):
        optional = [i for i, (a, b) in enumerate(zip(column, column[1:]), 1)
                    if abs(a-b) <= (0 if fixed else 1)]
        result.append(slowest(len(column)-1, optional))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--fixed", action="store_true")
    args = p.parse_args()
    records(args.first, args.second)
    print(json.dumps([scan(read(path), args.fixed) for path in (args.first, args.second)]))
