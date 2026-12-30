"""Bound signed local response changes from isolating the insulated mode."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from .shoe_partner_local_history import responses
from .shoe_partner_storage import upward


def _integers(a):
    ratios = [float(x).as_integer_ratio() for x in a.flat]
    scale = max(d for _,d in ratios)
    values = np.array([n*(scale//d) for n,d in ratios],dtype=object)
    return values.reshape(a.shape),scale


def changes(raw,projected):
    """Uniform gain-change bound per output for any node and age in [0,1]."""
    a,u,f = raw
    b,v,g = projected
    if not (b[0] == 0 and np.all(v[:,0] == 1) and np.all(g[4::5,0] == 1)
            and np.all(g[4::5,1:] == 0)):
        raise ValueError("projected storage must be an exact unit mode")
    z = np.r_[a,b]
    order = z.argsort()
    rates,D = _integers(z[order])
    if rates[-1] >= D:
        raise ValueError("expected dimensionless growth below one")
    # Partial summation controls close or repeated rates without pairing
    # eigenvectors. Use a common Lipschitz constant on the full age range.
    growth = Q(D,D-max(0,rates[-1]))
    gaps = np.minimum(np.diff(rates),D)
    surface,S = _integers(np.hstack((-u,v))[:,order])
    output,T = _integers(np.hstack((f,g))[:,order])
    result = []
    for row in output:
        partial = np.cumsum(surface*row,axis=1)
        bound = abs(partial[:,-1])*D + abs(partial[:,:-1]) @ gaps
        result.append(growth*Q(max(bound),D*S*T))
    return result


def audit(rows,grid,work_upper_J):
    work = list(map(Q,work_upper_J))
    if (len(work) != len(rows)-1 or not work or min(work)<0 or len(grid)!=3
            or any(type(v) is not int or v<1 for v in grid)):
        raise ValueError("positive grid counts and nonnegative work per leg required")
    raw = responses(rows,*grid)
    projected = responses(rows,*grid,conserved=True)
    totals = np.full((len(work),5),Q(),dtype=object)
    count = 0
    for i,(left,right) in enumerate(zip(raw,projected,strict=True)):
        peak = np.full_like(totals[i:],Q())
        for a,b in zip(left,right,strict=True):
            delta = np.array(changes(a,b),dtype=object).reshape(peak.shape)
            peak = np.maximum(peak,delta)
            count += len(b[1])*len(peak)
        totals[i:] += work[i]*peak
    return dict(grid=grid,unit_storage_count=count,
                local_change_upper_K=[list(map(upward,row[:4])) for row in totals],
                storage_change_upper_J=list(map(upward,totals[:,4])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    parser.add_argument("history")
    parser.add_argument("--grid",nargs=3,type=int,required=True)
    args = parser.parse_args()
    with open(args.path,encoding="utf8") as f:
        rows = json.load(f)
    with open(args.history,encoding="utf8") as f:
        history = json.load(f)
    if history["pair_flags"] != [row.get("pair_exceeded") for row in rows]:
        parser.error("mismatched pairing flags")
    print(json.dumps(audit(rows,args.grid,[s["work_J"][1] for s in history["history"]]),
                     allow_nan=False))
