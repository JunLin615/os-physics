"""Smallest integer microsecond read radius on a proposed common clock."""
import argparse
import json
from pathlib import Path

from os_physics.refresh_clock import _starts, _arcs, solve
from .fin_causal import records
from .fin_updates import read


def limit(ticks, rows, period, separate=False, fixed=False):
    if type(period) is not int or period <= 0 or len(rows) != len(ticks) or len(rows)<2:
        raise ValueError("positive integer period and matched reads required")
    if any(type(t) is not int for t in ticks) or not rows[0] or any(len(r)!=len(rows[0]) for r in rows):
        raise ValueError("need integer microseconds and rectangular data")
    cap = (min(b-a for a,b in zip(ticks,ticks[1:]))-1)//2
    if cap < 0:
        raise ValueError("expected increasing time")
    columns = list(zip(*rows))
    groups = [[col] for col in columns] if separate else [columns]
    earliest = []
    for group in groups:
        trace = []
        for t,s in zip(ticks,_starts(group,0 if fixed else 1)):
            trace.append(max(t,trace[s-1]+period) if s else t)
        earliest.extend(zip(trace,ticks))

    # All earliest times translate by -radius. The upper endpoints
    # translate by +radius, so the feasible phase set can only grow.
    lo,hi = -1,cap+1
    while hi-lo>1:
        mid = (hi+lo)//2
        if _arcs(period, ((x-mid,b+mid) for x,b in earliest)):
            hi = mid
        else:
            lo = mid
    if hi>cap:
        return dict(excluded_through_us=cap)
    windows = [[(t-hi)/1e6,(t+hi)/1e6] for t in ticks]
    check = solve(source="post-score clock test",period_s=period/1e6,error_K=0 if fixed else .005,
                  groups={str(i):dict(windows_s=windows,channels_K={
                      str(j):[(27315+x)/100 for x in col] for j,col in enumerate(group)})
                          for i,group in enumerate(groups)})
    if not check["feasible"]:
        raise ArithmeticError("failed fractional replay")
    return dict(radius_us=hi, phase_s=check["phase_s"], holds=[
        [i for i in range(1,len(k)) if k[i]==k[i-1]] for k in check["slots"].values()])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", type=Path, nargs=2)
    p.add_argument("--period-us", type=int, nargs="+", default=[200000,200010,200050,200100,200245])
    p.add_argument("--separate",action="store_true")
    p.add_argument("--fixed",action="store_true")
    p.add_argument("--labels",action="store_true")
    a = p.parse_args()
    for path,(times,_,_) in zip(a.files,records(*a.files)):
        ticks = [round(float(t)*1e6) if a.labels else i*200000 for i,t in enumerate(times)]
        rows = read(path)
        print(json.dumps({u:limit(ticks,rows,u,a.separate,a.fixed) for u in a.period_us}))
