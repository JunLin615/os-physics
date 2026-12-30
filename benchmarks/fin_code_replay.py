"""Replay a proposed common-correction schedule by exact integer code searches."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from .fin_updates import read
from .fin_causal import records


def _phase(n, misses, q):
    low = max([F(0), n-len(misses)*q]+[j-1-i*q for i,j in enumerate(misses)])
    high = min([q]+[j-i*q for i,j in enumerate(misses)])
    if low >= high:
        raise ValueError("misses do not follow the proposed period")
    d = (low+high)/2
    actual = [int(d+i*q)+1 for i in range(int(n/q)+1) if d+i*q < n]
    if actual != misses:
        raise ValueError("misses do not follow the proposed phase")
    return str(d)


def replay(rows, misses, spacing, rate, units=625, margin=0):
    """Search a finite correction grid. A failed search only rejects this witness grid."""
    q = F(spacing)
    if q <= 2 or not rows or len(rows[0]) != len(misses):
        raise ValueError("need isolated misses and matching channels")
    if type(units) is not int or units <= 0 or type(margin) is not int or margin < 0:
        raise ValueError("check grid and inward rounding margin")
    phases = [_phase(len(rows)-1, skip, q) for skip in misses]
    step = int(F(rate)*640*units)
    if F(rate) < 0 or step+2*margin > 7*units:
        raise ValueError("grid drift and margins too large")
    modulus = 25*units
    half = 16*units-margin
    complete = (1 << modulus)-1
    changed = {}
    for k, skip in enumerate(misses):
        for j in skip:
            a,b = rows[j-1][k],rows[j][k]
            if a != b:
                changed.setdefault(j,[]).append((32*units*a,32*units*b))

    def shift(bits, h):
        h %= modulus
        return ((bits << h) & complete) | (bits >> (modulus-h))

    def transition(i, h):
        mask = complete
        for a,b in changed.get(i,()):
            # One code for both reads. Allow correction x before and x+h after.
            lo, hi = max(a,b-h)-half, min(a,b-h)+half
            if lo > hi:
                return 0
            mask &= shift((1 << (hi-lo+1))-1, lo)
        return mask

    reachable = [complete]
    for i in range(1,len(rows)):
        following = 0
        for h in range(-step,step+1):
            following |= shift(reachable[-1] & transition(i,h), h)
        if not following:
            return dict(feasible=False, failed_edge=i)
        reachable.append(following)

    last = reachable[-1]
    x = [(last & -last).bit_length()-1]
    for i in range(len(rows)-1,0,-1):
        for h in sorted(range(-step,step+1), key=abs):
            before = x[-1]-h
            if (reachable[i-1] & transition(i,h)) >> (before%modulus) & 1:
                x.append(before)
                break
        else:
            raise ArithmeticError("missing predecessor")
    x.reverse()
    # Independent check over every single read and every unchanged-code block.
    ties = 0
    for values, skips in zip(zip(*rows), misses):
        stale = set(skips)
        for j,v in enumerate(values):
            centre = 32*units*v-x[j]
            lo,hi = centre-half,centre+half
            if j in stale:
                lo,hi = max(lo,previous[0]), min(hi,previous[1])
            code = (hi//modulus)*modulus
            if code < lo:
                raise ArithmeticError("no raw code in the replay interval")
            if code == lo or code == hi:
                ties += 1
            previous = lo,hi
    return dict(feasible=True, first_miss_ticks=phases, scale_per_K=3200*units,
                margin_units=margin, edge_hits=ties, correction_start=x[0],
                changes=[[i,b-a] for i,(a,b) in enumerate(zip(x,x[1:]),1) if a != b])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("proposal", type=Path)
    p.add_argument("--units", type=int, default=625)
    p.add_argument("--margin", type=int, default=0)
    args = p.parse_args()
    records(args.first, args.second)
    data = json.loads(args.proposal.read_text())
    if len(data["example_misses"]) != 2:
        p.error("need both runs")
    print(json.dumps([replay(read(path), skip, data["example_spacing"], data["rate_K_s"],
                             args.units, args.margin)
                      for path, skip in zip((args.first,args.second), data["example_misses"])]))
