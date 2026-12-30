"""Minimum uniform thermal indication errors over all synchronous update phases."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from os_physics import solve
from .fin_causal import records
from .fin_updates import read


def case(labels, rows, period_us, slew, spacing_us):
    # Translate excesses by one fixed constant. The fitted differences
    # do not depend on it and need no absolute ambient temperature.
    groups = {}
    for i, col in enumerate(zip(*rows)):
        times = [(round(float(t)*1e6)+i*spacing_us)/1e6 for t in labels]
        groups[f"TC{i+1}"] = dict(windows_s=[[t,t] for t in times],
                                  channels_K=dict(indication=[(x+30000)/100 for x in col]))
    return dict(kind="refresh_clock", source="Scored excesses plus 300 K, assumed serial timing",
                groups=groups, period_s=period_us/1e6, slew_K_s=slew, error_K=.005)


def replay(data, result):
    """Independently verify the chosen sequence and every recorded indication."""
    phase, period = F(result["phase_s"]), F(str(data["period_s"]))
    radius, step = F(str(data["error_K"])), period*F(str(data["slew_K_s"]))
    lost, kept = set(), set()
    for key, row in result["history"].items():
        g = data["groups"][key]
        pairs = g["windows_s"]
        slots = row["slots"]
        if len(slots) != len(pairs):
            raise ArithmeticError("missing read")
        for q, (t, _) in zip(slots, pairs):
            k = (F(str(t))-phase)//period
            if not 0 <= k-q <= data["max_missed"]:
                raise ArithmeticError("invalid hold duration")
            kept.add(q)
            lost.update(range(q+1, k+1))
        y = list(map(F, row["indications_K"]["indication"]))
        if len(y) != len(slots) or any(abs(v-F(str(x))) > radius
                    for v, x in zip(y, g["channels_K"]["indication"])):
            raise ArithmeticError("temperature error")
        if any(abs(v-u) > step*(j-i) for u,v,i,j in zip(y,y[1:],slots,slots[1:])):
            raise ArithmeticError("slew exceeded")
    if lost & kept or len(lost) != result["minimum_missed"] or kept == set():
        raise ArithmeticError("inconsistent tick schedule")
    return sorted(lost)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs=2)
    parser.add_argument("--period-us", nargs="+", type=int, default=[82000, 98000])
    parser.add_argument("--slew", type=float, default=1.)
    parser.add_argument("--spacing-us", type=int, default=100)
    parser.add_argument("--max-missed", type=int)
    parser.add_argument("--work-limit", type=int, default=50000000)
    args = parser.parse_args()
    if args.spacing_us < 0 or args.spacing_us*5 >= 200000:
        parser.error("serial scans must not overlap")
    for path, (labels, _, _) in zip(args.files, records(*args.files)):
        rows = read(path)
        for period in args.period_us:
            data = case(labels, rows, period, args.slew, args.spacing_us)
            data.update(max_missed=args.max_missed, work_limit=args.work_limit)
            result = solve(data)
            if args.max_missed is None:
                del result["optimal_history"]
            elif result["feasible"]:
                result["lost_ticks"] = replay(data, result)
                del result["history"]
            print(json.dumps(dict(file=path.name, period_us=period, **result)), flush=True)
