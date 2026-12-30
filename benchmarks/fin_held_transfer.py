"""Conditional TC2-to-TC3 floors on explicit periodic schedules with common losses."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from .fin_causal import records
from .fin_memory import cover
from .fin_reference import study


def on_ticks(run, tick_us, phase_s, lost_ticks, spacing_us):
    labels, a, b = run
    if (type(tick_us) is not int or not 1 <= tick_us <= 10**9
            or type(spacing_us) is not int or spacing_us < 0
            or any(type(i) is not int for i in lost_ticks)
            or len(set(lost_ticks)) != len(lost_ticks)):
        raise ValueError("check period, serial spacing and unique integer tick losses")
    lost = set(lost_ticks)
    phase = F(phase_s)*10**6
    if not 0 < phase <= tick_us:
        raise ValueError("phase must be in (0, period]")

    def latest(t):
        k = (t-phase)//tick_us
        while k in lost:
            k -= 1
        return k

    times = [F(str(x))*10**6 for x in labels]
    slots = [latest(t+spacing_us) for t in times]
    if any(k != latest(t+2*spacing_us) for k,t in zip(slots,times)):
        raise ValueError("TC2 and TC3 must see the same tick on each row")
    if any(j <= i for i,j in zip(slots, slots[1:])):
        raise ValueError("need distinct increasing update times")
    if slots[-1]-slots[0] > 10**7:
        raise ValueError("too many transfer ticks")
    t = np.array([s-slots[0] for s in slots])*tick_us/1e6
    info = dict(phase_s=str(phase/10**6), lost_ticks=sorted(lost),
                origin_s=str((phase+slots[0]*tick_us)/10**6),
                end_s=float(t[-1]), largest_gap_ticks=max(j-i for i,j in zip(slots,slots[1:])))
    return (t,a,b), info


def compare(runs, rows, tick_us, spacing_us, loss, cells, layer_tents=False, lag_area=False):
    if len(rows) != 2 or any(row["period_us"] != tick_us for row in rows):
        raise ValueError("provide one schedule per run at the selected period")
    moved, info = zip(*(on_ticks(run, tick_us, row["phase_s"], row["lost_ticks"], spacing_us)
                        for run,row in zip(runs, rows, strict=True)))
    result = cover(moved, cells=cells, k_range=(12,18), lag_s=2., mismatch_s=.1, skew_s=.01,
                   loss=loss, far_outliers=2, missing_near=True, averaged_slew=True, slew=1.,
                   kernel_skew=True, recent=True, spike_area=True, centred=True,
                   local_loss=True, tick_us=tick_us, dual=True, layer_tents=layer_tents,
                   lag_area=lag_area)
    result.update(schedules=info, spacing_us=spacing_us, tick_us=tick_us,
                  far_drift_K_s=1e-6)
    result["reference"] = study(result, rate=1e-5, difference_K=.004)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs=2)
    parser.add_argument("schedules", type=Path)
    parser.add_argument("--period-us", type=int, required=True)
    parser.add_argument("--spacing-us", type=int, default=100)
    parser.add_argument("--loss", type=float, nargs=2, default=[.9,1])
    parser.add_argument("--cells", type=int, default=32)
    parser.add_argument("--layer-tents", action="store_true")
    parser.add_argument("--lag-area", action="store_true")
    args = parser.parse_args()
    rows = [json.loads(line) for line in args.schedules.read_text().splitlines()]
    selected = [row for row in rows if row["period_us"] == args.period_us]
    if [row["file"] for row in selected] != [p.name for p in args.files] or not all(
            row["feasible"] for row in selected):
        parser.error("expected one feasible schedule per file in record order")
    data = compare(records(*args.files), selected, args.period_us, args.spacing_us,
                   args.loss, args.cells, args.layer_tents, args.lag_area)
    print(json.dumps(data, allow_nan=False))
