"""Move two bath switches or vary the timing and width of repeated warm pulses."""
import argparse
from itertools import product
import json
from math import fsum

import numpy as np

from .shoe_absolute import absolute
from .shoe_face import study
from .shoe_face_rates import integrate
from .shoe_tolerance import changes, hot_time
from .shoe_tree import FAILURES


def schedule(initial_K, hold_s=.025, offset_s=.001, *, method="DOP853", rtol=1e-9,
             divisions=1, fraction=.5):
    if (not 0 < 3*hold_s < np.inf or not 0 <= offset_s < hold_s/2
            or method not in ("DOP853", "Radau")):
        raise ValueError("need positive holds, offsets below half a hold and a supported method")
    shifts = (0., -offset_s, offset_s) if offset_s else (0.,)
    rows = []
    for first, second in product(shifts, repeat=2):
        times = [0., hold_s+first, 2*hold_s+second, 3*hold_s]
        rows.append(_run(initial_K, times, hold_s/8, method, rtol, divisions, fraction,
                         offsets_s=[first, second]))
    return _contrasts(rows)


def _run(initial_K, times, cap_s, method, rtol, divisions, fraction, *,
         warm_K=320., volumetric_J_m3K=1e6, **labels):
    durations = np.diff(times).tolist()
    holds, dense = [], []
    row = dict(**labels, times_s=times, durations_s=durations, holds=holds)
    baths = (290., warm_K)*((len(times)-2)//2)+(290.,)
    try:
        integrate(initial_K, rtol, method=method, divisions=divisions, baths_K=baths,
                  consistent_fraction=fraction, hold_s=durations, max_step_s=cap_s,
                  observe=dense.append, completed=holds.append, volumetric_J_m3K=volumetric_J_m3K)
    except FAILURES as exc:
        row["unresolved"] = str(exc)
    for h, sol in zip(holds, dense):
        try:
            h["hot"] = hot_time(sol, 7 if method == "DOP853" else 3, 20)
        except FAILURES as exc:
            h["hot_unresolved"] = str(exc)
    if "unresolved" not in row:
        last = row["final"] = holds[-1].copy()
        last.pop("hot", None)
        if all("hot" in h for h in holds):
            last["hot"] = dict(duration_s=[fsum(h["hot"]["duration_s"][k] for h in holds)
                                           for k in (0, 1)])
        else:
            last["hot_unresolved"] = "missing hold exposure"
    return row


def _contrasts(rows):
    for row in rows[1:]:
        if "final" in row and "final" in rows[0]:
            row["minus_nominal"] = changes([row["final"], rows[0]["final"]], [1, -1])
    return rows


def pulses(initial_K, hold_s=.00096, delay_s=.00002, width_change_s=.00004, *,
           cycles=3, method="DOP853", rtol=1e-9, divisions=1, fraction=.5):
    """Repeat warm pulses, varying centre and full width independently."""
    if (type(cycles) is not int or cycles < 1 or not 0 < (2*cycles+1)*hold_s < np.inf
            or not 0 <= width_change_s < hold_s or not 0 <= delay_s < hold_s-width_change_s/2
            or method not in ("DOP853", "Radau")):
        raise ValueError("require ordered pulses, positive cycles and a supported method")

    def shifts(x):
        return (0., -x, x) if x else (0.,)

    rows = []
    for delay, width in product(shifts(delay_s), shifts(width_change_s)):
        times = [0.]
        for i in range(cycles):
            times.extend([(2*i+1)*hold_s+delay-width/2,
                          (2*i+2)*hold_s+delay+width/2])
        times.append((2*cycles+1)*hold_s)
        if not np.all(np.diff(times) > 0):
            raise ValueError("pulse boundaries indistinguishable")
        rows.append(_run(initial_K, times, hold_s/8, method, rtol, divisions, fraction,
                         centre_delay_s=delay, width_change_s=width))
    lookup = {(r["centre_delay_s"], r["width_change_s"]): r for r in rows}
    for (d, w), row in lookup.items():
        if d and w:
            block = [row, lookup[d, 0.], lookup[0., w], rows[0]]
            if all("final" in r for r in block):
                row["interaction"] = changes([r["final"] for r in block], [1, -1, -1, 1])
    return _contrasts(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offset-s", type=float)
    parser.add_argument("--cycles", type=int, help="repeat warm pulses instead of shifting edges")
    parser.add_argument("--delay-s", type=float)
    parser.add_argument("--width-change-s", type=float)
    parser.add_argument("--hold-s", type=float)
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--rtol", type=float, default=1e-9)
    args = parser.parse_args()
    if args.cycles is None:
        if args.delay_s is not None or args.width_change_s is not None:
            parser.error("pulse delay and width require --cycles")
        args.offset_s = .001 if args.offset_s is None else args.offset_s
        args.hold_s = .025 if args.hold_s is None else args.hold_s
        run = schedule
    else:
        if args.offset_s is not None:
            parser.error("use --delay-s and --width-change-s with --cycles")
        args.delay_s = .00002 if args.delay_s is None else args.delay_s
        args.width_change_s = .00004 if args.width_change_s is None else args.width_change_s
        args.hold_s = .00096 if args.hold_s is None else args.hold_s
        run = pulses
    settings = {k: v for k, v in vars(args).items() if v is not None}
    seed = study()["trials"][2]
    result = dict(settings=settings, seed=seed, branches={})
    if "end_K" in seed:
        target = absolute(seed["end_K"], divisions=args.divisions, fraction=args.fraction)["target"]
        result["target"] = target
        for name in ("detached", "lower", "upper"):
            if "end_K" in target[name]:
                result["branches"][name] = run(target[name]["end_K"], **settings)
    print(json.dumps(result, allow_nan=False))
