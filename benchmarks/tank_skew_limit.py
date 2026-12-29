"""Bracket the least relative timing slack allowing a missed calorimeter change."""
import argparse
import json
from math import isfinite

from .tank_windows import paired_clock, scenarios, witness


def bracket(histories, delays, *, resets, jump_W=.01, bias_W=.1, radius_W=.08,
            gap_s=2., resolution_s=1e-6):
    if (len(histories) != 2 or set(histories) != set(delays) or set(histories) != set(resets)
            or len(set(map(len, histories.values()))) != 1):
        raise ValueError("need two matched histories, delay bounds and reset logs")
    if not isfinite(resolution_s) or resolution_s < 1e-9:
        raise ValueError("resolution below witness tolerance or nonfinite")
    logs = {k: list(v) for k, v in resets.items()}
    pair = {k: witness(v, delays[k], bias_W, radius_W, gap_s, resets=logs[k], jump_W=jump_W)
            for k, v in histories.items()}
    failed = [k for k, value in pair.items() if value is None]
    if failed:
        return dict(excluded_by=failed)
    a, b = histories
    # Reverse triangle inequality on infinity norms. Independent optima
    # supply a feasible upper endpoint, even with different sign splits.
    lower = max(0., pair[a]["required_s"]-delays[b], pair[b]["required_s"]-delays[a])

    def distance(rows):
        return max(abs(x-y) for x, y in zip(rows[a]["shifts_s"], rows[b]["shifts_s"]))

    upper = distance(pair)
    steps = 0
    while upper-lower > resolution_s:
        mid = .5*(lower+upper)
        trial = paired_clock(histories, delays, bias_W, radius_W, gap_s,
                             resets=logs, jump_W=jump_W, skew_s=mid)
        steps += 1
        if trial is None:
            lower = mid
        else:
            pair = trial
            upper = distance(pair)
        if steps > 64:
            raise RuntimeError("relative shift bracket stalled")
    if lower > upper+1e-9:
        raise RuntimeError("inconsistent independent and joint limits")
    return dict(lower_s=min(lower, upper), feasible_s=upper, searches=steps, witness=pair)


def study(indices=None, resolution_s=1e-6):
    _, _, records = scenarios(2, indices=indices)
    delays = dict(total=.8, wall=.15)
    resets = dict(total=[1, 5, 6], wall=[1, 5, 6])
    rows = []
    for i, record in zip(range(len(records)) if indices is None else indices, records):
        histories = {key: record[key+"_delta_W"] for key in delays}
        try:
            result = bracket(histories, delays, resets=resets, resolution_s=resolution_s)
        except RuntimeError as exc:
            result = dict(unresolved=str(exc))
        rows.append(dict(index=i, export_delta_J=record["export_delta_J"], **result))
    return dict(delays_s=delays, resets=resets, resolution_s=resolution_s, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indices", type=int, nargs="+")
    parser.add_argument("--resolution-s", type=float, default=1e-6)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
