"""Post-score lower period limits for synchronous vector refreshes with variable timing."""

import argparse
import json
from pathlib import Path

from os_physics.refresh_band import _reach, _starts
from .fin_causal import records
from .fin_updates import read


def ceiling(times, rows, upper, width=1):
    """Largest admissible integer minimum interval, in input clock units."""
    if (
        type(width) is not int
        or width < 0
        or type(upper) is not int
        or upper <= 0
        or len(times) < 2
        or len(times) != len(rows)
        or not rows[0]
        or any(len(row) != len(rows[0]) for row in rows)
        or any(type(t) is not int for t in times)
        or times != sorted(set(times))
    ):
        raise ValueError(
            "need increasing integer times, positive maximum and matched rows"
        )
    starts = list(_starts(list(zip(*rows)), width))
    low, high = min(upper, min(b - a for a, b in zip(times, times[1:]))), upper + 1
    while high - low > 1:
        mid = (low + high) // 2
        if _reach(times, starts, mid, upper, 2000000)["feasible"]:
            low = mid
        else:
            high = mid
    result = _reach(times, starts, low, upper, 2000000)
    ticks = list(map(int, result["refresh_s"]))
    result.update(
        minimum=low,
        maximum=upper,
        actual_minimum=min((b - a for a, b in zip(ticks, ticks[1:])), default=None),
    )
    if low < upper:
        result["failed_row_one_higher"] = _reach(
            times, starts, low + 1, upper, 2000000
        )["first_impossible_row"]
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2, type=Path)
    p.add_argument("--upper-us", type=int, default=210000)
    p.add_argument("--labels", action="store_true")
    p.add_argument("--fixed", action="store_true")
    a = p.parse_args()
    for path, (times, _, _) in zip(a.files, records(*a.files)):
        ticks = [
            round(float(t) * 1e6) if a.labels else i * 200000
            for i, t in enumerate(times)
        ]
        data = ceiling(ticks, read(path), a.upper_us, 0 if a.fixed else 1)
        data["refresh_us"] = data.pop("refresh_s")
        data["final_latest_open_closed_us"] = data.pop("final_latest_open_closed_s")
        print(json.dumps(data, allow_nan=False))
