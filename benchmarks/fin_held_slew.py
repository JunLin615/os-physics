"""Minimum uniform thermal indication errors over all synchronous update phases."""

import argparse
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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs=2)
    parser.add_argument("--period-us", nargs="+", type=int, default=[82000, 98000])
    parser.add_argument("--slew", type=float, default=1.)
    parser.add_argument("--spacing-us", type=int, default=100)
    args = parser.parse_args()
    if args.spacing_us < 0 or args.spacing_us*5 >= 200000:
        parser.error("serial scans must not overlap")
    for path, (labels, _, _) in zip(args.files, records(*args.files)):
        rows = read(path)
        for period in args.period_us:
            result = solve(case(labels, rows, period, args.slew, args.spacing_us))
            del result["optimal_history"]
            print(json.dumps(dict(file=path.name, period_us=period, **result)), flush=True)
