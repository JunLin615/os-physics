"""Minimize excess period needed to hide a two-meter power history."""
import argparse
import json

from .tank_windows import _joint, scenarios, witness


def minimum(histories, delays_s, *, resets, skew_s, reset_s, gap_s=2.,
            bias_W=.1, radius_W=.08, jump_W=.01):
    """Both meters reset on the same indices but can have separate clocks."""
    if len(histories) != 2 or set(histories) != set(delays_s):
        raise ValueError("need two meters and matching delays")
    if len(set(map(len, histories.values()))) != 1:
        raise ValueError("matching history lengths required")
    if not 0 <= skew_s < float("inf"):
        raise ValueError("need finite nonnegative skew")
    cuts = list(resets)
    logs = {key: cuts for key in histories}
    independent = {key: witness(values, delays_s[key], bias_W, radius_W, gap_s,
                                resets=cuts, jump_W=jump_W, reset_s=reset_s)
                   for key, values in histories.items()}
    failed = [key for key, row in independent.items() if row is None]
    if failed:
        return dict(excluded_by=failed)

    delays = [delays_s[key] for key in histories]
    pair = _joint(histories, delays, bias_W, radius_W, gap_s, logs, jump_W, skew_s,
                  None, reset_s, minimize_period=True)
    if pair is None:
        return dict(excluded_by=["joint"])
    return dict(minimum_period_ppm=next(iter(pair.values()))["minimum_period_ppm"], witness=pair)


def study(indices=(0,), skew_s=.66, reset_s=.001):
    delays = dict(total=.8, wall=.15)
    settings = dict(resets=[1, 5, 6], skew_s=skew_s, reset_s=reset_s)
    indices = list(indices)
    _, _, records = scenarios(2, indices=indices)
    rows = []
    for i, record in zip(indices, records):
        histories = {k: record[k+"_delta_W"] for k in delays}
        try:
            result = minimum(histories, delays, **settings)
        except RuntimeError as exc:
            result = dict(unresolved=str(exc))
        rows.append(dict(index=i, export_delta_J=record["export_delta_J"], **result))
    return dict(**settings, delays_s=delays, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indices", type=int, nargs="+", default=[0])
    parser.add_argument("--skew-s", type=float, default=.66)
    parser.add_argument("--reset-s", type=float, default=.001)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
