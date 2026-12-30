"""One converter lattice and bounded post-hold correction per scored channel."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from os_physics.refresh_period import shared
from .fin_causal import records
from .fin_stagger import channels
from .fin_updates import read


def schedule(values, misses, step):
    """Reachable correction arcs in 1/3200 K units. Allow both ties at a rounding boundary."""
    if not 0 <= step <= 7:
        raise ValueError("drift per tick in 1/3200 K units must be between zero and seven")
    previous = None
    hits = []
    last = -1
    for j in misses:
        if j <= last+1:
            raise ValueError("need isolated missed refreshes")
        last = j
        a, b = values[j-1:j+1]
        if abs(a-b) > 1:
            return None
        if a == b:
            continue
        target = (32*min(a,b)+16) % 25
        direction = b-a
        needed = F(0)
        if previous is not None:
            edge, low, high = previous
            expansion = (j-1-edge)*step
            low, high = low-expansion, high+expansion
            # Closest approach on the incoming side of any translate.
            residue = (target-low) % 25 if direction > 0 else (high-target) % 25
            needed = max(F(0), residue-(high-low))
            if needed > step:
                return None
        other = target+direction*(step-needed)
        previous = j, min(target,other), max(target,other)
        hits.append(dict(edge=j, residue=target, direction=direction,
                         remaining_units=str(step-needed)))
    return hits


def check(runs, rate):
    step = F(rate)*640
    if not 0 <= step <= 7:
        raise ValueError("give nonnegative slew up to 7/640 K/s")
    columns = [column for run in runs for column in zip(*run)]
    data = [pair for run in runs for pair in channels(run, False)]
    # Two consecutive mandatory refreshes force q>2, hence isolated misses.
    if any(not any(j not in optional and j+1 not in optional for j in range(1,n))
           for n, optional in data):
        raise ValueError("need consecutive forced refreshes for this isolated-miss calculation")

    def accept(index, misses):
        return schedule(columns[index], misses, step) is not None

    result = shared(data, accept=accept)
    result.update(rate_K_s=str(F(rate)), boundary_hits=[
        schedule(column, misses, step)
        for column,misses in zip(columns,result["example_misses"])])
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--rate", type=F, required=True)
    args = p.parse_args()
    records(args.first, args.second)
    print(json.dumps(check([read(args.first), read(args.second)], args.rate)))
