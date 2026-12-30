"""Refit contact redistributions and construct common readings for a timed pulse."""
import argparse
from fractions import Fraction as F
import json

from .panel_clock import TIMES
from .panel_jitter import study as pulse
from .panel_mismatch import compare


def witness(data, hit, timestamp, tolerance):
    """Rebuild actual shared thermometer observations from the three raw steps."""
    rational = hit["rational"]
    readings = []
    for i, rows in enumerate(data["endpoints"]):
        if abs(F(hit["off_s"][i])-F(timestamp)) > F(tolerance):
            raise ValueError("incompatible timestamp")
        row = next(r for r in rows if r["lag_s"] == hit["lag_s"][i]
                   and r["off_s"] == hit["off_s"][i])
        a, b = map(F, rational["gains"][2*i:2*i+2])
        bias = F(rational["bias_K"][i])
        lo, hi = map(F, row["bias_K"])
        if not (lo <= bias <= hi and abs(a-b) <= F(data["cap"])
                and max(abs(a-1), abs(b-1)) <= F(data["relative"])):
            raise ArithmeticError("invalid gain or bias")
        jump = data["jump_s"][i].index(hit["jump_s"][i])
        values = zip(row["step_K"], row["delayed_K"][jump], row["delayed_K"][-1], strict=True)
        readings.append([a*F(x)+(b-a)*F(y)-b*F(z)+bias for x, y, z in values])
    common = []
    for x, y, d, _ in zip(*readings, rational["difference_K"], data["times_s"], strict=True):
        if x-y != F(d) or abs(x-y) > 2*F(data["allowance_K"]):
            raise ArithmeticError("inconsistent readings")
        common.append(str((x+y)/2))
    return common


def study(record, contrasts=(.51, .49), *, q2=None, ny=64, nz=32, cells=256,
          jitter=.000009, clock=.00001):
    if not 0 <= jitter <= .00005 or not 0 <= clock < float("inf"):
        raise ValueError("check cutoff jitter and clock allowance")
    fits = []
    for lag, c in zip((.003, .0031), contrasts, strict=True):
        fits.extend(compare(record["observations_K"], ny=ny, nz=nz, capacities=[.002],
                            lags=[lag], contrasts=[c], allowance=record["allowance_K"],
                            q2=q2, cells=cells))
    result = dict(fits=fits, timestamp_s=.05, clock_s=clock, jitter_s=jitter,
                  observations_K=record["observations_K"], allowance_K=record["allowance_K"])
    if any("unresolved" in r or not r["joint"]["feasible"] for r in fits):
        return dict(result, skipped="check calibration")
    try:
        data = pulse(fits, ["model_0", "model_1"], TIMES, [[.0075, .01]]*2,
                     .05, jitter=jitter, lag=.00001)
    except ArithmeticError as exc:
        return dict(result, unresolved=str(exc))
    for hit in data["endpoint_checks"]:
        hit["clock_compatible"] = all(abs(F(t)-F(.05)) <= F(clock) for t in hit["off_s"])
        if hit["clock_compatible"] and hit.get("overlap_at_cap"):
            hit["common_K"] = witness(data, hit, .05, clock)
    return dict(result, pulse=data)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file")
    p.add_argument("--contrasts", type=float, nargs=2, default=[.51, .49])
    grid = p.add_mutually_exclusive_group()
    grid.add_argument("--q2", type=int, nargs=3)
    grid.add_argument("--modes", type=int, nargs=2, metavar=("Y", "Z"),
                      help="cosine counts with distributed wire (default 64 32)")
    p.add_argument("--wire-cells", type=int, help="P1 wire elements with the Q2 panel (default 256)")
    p.add_argument("--jitter", type=float, default=.000009)
    p.add_argument("--clock", type=float, default=.00001)
    args = p.parse_args(argv)
    if args.wire_cells is not None and (not args.q2 or args.wire_cells < 1):
        p.error("--wire-cells requires a positive count and --q2")
    ny, nz = args.modes or (64, 32)
    if ny < 2 or nz < 1:
        p.error("need at least two y modes and one z mode")
    with open(args.file, encoding="utf8") as stream:
        result = study(json.load(stream), args.contrasts, q2=args.q2,
                       jitter=args.jitter, clock=args.clock, ny=ny, nz=nz, cells=args.wire_cells or 256)
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
