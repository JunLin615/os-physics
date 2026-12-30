"""Conditional effect of 0.01 K display rounding on changes of a rod response."""

import argparse
import json
from pathlib import Path

from os_physics import solve
from .fin_footprints import inputs
from .fin_causal import records
from .fin_logger import ideal_timer


def case(run, start, stop):
    data = inputs(run,32,.004)
    for key in ("far_width_m","position_m","compare_point"):
        del data[key]
    n = len(run[0])
    if not 0<=start<stop<n:
        raise ValueError("choose two increasing indices within the recorded history")
    first,second = [0]*n,[0]*n
    first[start],second[stop] = 1,1
    return dict(data,kind="fin_sensor",quantum_K=.01,subtract_initial=True,
                far_bins=[[.0058,.0078,.55,.55],[.0078,.0098,.45,.45]],
                contrasts=[first,second,[b-a for a,b in zip(first,second)]])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files",type=Path,nargs=2)
    p.add_argument("--indices",type=int,nargs=2,default=[100,101])
    p.add_argument("--lags-s",type=float,nargs=2,default=[0.,0.])
    p.add_argument("--lag-radius-s",type=float)
    p.add_argument("--lag-cells",type=int,default=2)
    p.add_argument("--jitter-us",type=float)
    p.add_argument("--swap-baseline",action="store_true")
    p.add_argument("--prefix",action="store_true")
    p.add_argument("--emit",action="store_true")
    args = p.parse_args()
    for run in ideal_timer(records(*args.files)):
        if args.prefix:
            run = tuple(column[:args.indices[1]+1] for column in run)
        data = case(run,*args.indices)
        data.update(near_lag_s=args.lags_s[0],far_lag_s=args.lags_s[1])
        if args.jitter_us is not None:
            data["clock_uncertainty"] = dict(jitter_s=args.jitter_us*1e-6,modes_s=[])
        if args.lag_radius_s is not None:
            h = args.lag_radius_s
            near,far = args.lags_s
            data.update(near_lag_s=[near-h,near+h],far_lag_s=[far-h,far+h],lag_cells=args.lag_cells)
        if args.swap_baseline:
            data["baseline_lags_s"] = [data["far_lag_s"],data["near_lag_s"]]
        print(json.dumps(data if args.emit else solve(data),allow_nan=False))
        if args.emit:
            break
