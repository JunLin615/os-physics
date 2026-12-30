"""All common refresh phases at fixed serial read times, including lost updates."""

import argparse
import json
from pathlib import Path

from os_physics.refresh_clock import _starts
from .fin_causal import records
from .fin_updates import read


def scan(times, rows, period, step, width=1, work_limit=100000000):
    """Integer time units, continuous phase. Each row time is its first read."""
    if (
        len(times) < 2
        or len(times) != len(rows)
        or not rows[0]
        or any(len(row) != len(rows[0]) for row in rows)
        or any(type(t) is not int for t in [period, step, width, *times])
        or period <= 0
        or min(step, width) < 0
    ):
        raise ValueError("need matched integer read times, spacing, width and period")
    duration = step * (len(rows[0]) - 1)
    if any(b - a <= duration for a, b in zip(times, times[1:])):
        raise ValueError("scans must be separated")
    first, last = times[0], times[-1] + duration
    edges = []
    cuts = {0, period, first % period, last % period}
    for c, column in enumerate(zip(*rows)):
        for j, s in enumerate(_starts([column], width)):
            if s:
                a, b = times[s - 1] + c * step, times[j] + c * step
                edges.append((b, a))
                cuts.update([a % period, b % period])
    # If an interval contains a later-starting interval ending no
    # later, meeting the latter already meets the former.
    tight = []
    for end, start in sorted(edges, key=lambda p: (p[0], -p[1])):
        if not tight or start > tight[-1][1]:
            tight.append((end, start))
    cuts = sorted(cuts)
    if len(cuts) * (len(tight) + 1) > work_limit:
        raise ArithmeticError("too many phase checks")
    bands = []
    for lo, phi in zip(cuts, cuts[1:]):
        # For (lo,phi] every floor((read-phase)/period) is constant.
        initial = chosen = (first - phi) // period
        count = 0
        forced = set()
        for end, start in tight:
            a, b = (start - phi) // period, (end - phi) // period
            if a == b:
                break
            if b == a + 1:
                forced.add(b)
            if chosen <= a:
                chosen = b
                count += 1
        else:
            scheduled = (last - phi) // period - initial
            bands.append(
                dict(
                    phase_open_closed=[lo, phi],
                    scheduled=scheduled,
                    forced=len(forced),
                    minimum_kept=count,
                    maximum_lost=scheduled - count,
                )
            )
    return dict(
        period=period,
        feasible_phase_length=sum(
            b["phase_open_closed"][1] - b["phase_open_closed"][0] for b in bands
        ),
        bands=bands,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", type=Path, nargs=2)
    p.add_argument("--period-us", type=int, nargs="+", default=[82000, 98000])
    p.add_argument("--step-us", type=int, default=100)
    p.add_argument("--labels", action="store_true")
    p.add_argument("--fixed", action="store_true")
    args = p.parse_args()
    for path, (t, _, _) in zip(args.files, records(*args.files)):
        times = [
            round(float(v) * 1e6) if args.labels else 200000 * i
            for i, v in enumerate(t)
        ]
        rows = read(path)
        print(
            json.dumps(
                [
                    scan(times, rows, u, args.step_us, 0 if args.fixed else 1)
                    for u in args.period_us
                ]
            )
        )
