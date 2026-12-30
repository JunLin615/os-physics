"""Resolution of separate split measurements at a bounded offset difference."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .panel_many import optimize

CHANNELS = {"solid": (-1, -1), "bead": (1, 0), "rejected": (0, 1)}


def constraints(record, offset, channels, reserve, bias, *, minimize_offset=False, column_errors=None,
                channel_scales=None):
    """Minimize the single-observation radius needed to hide a fraction difference."""
    tables, observed = record["tables_K"], record["observations_K"]
    if len(tables) != 2 or not all(tables) or not observed:
        raise ValueError("two nonempty hypothesis groups and readings required")
    if not channels or not set(channels) <= CHANNELS.keys():
        raise ValueError("specify fraction channels")
    if channel_scales is None:
        channel_scales = [1]*len(channels)
    if (len(channels) != len(channel_scales) or len(set(channels)) != len(channels)
            or not all(0 < v < float("inf") for v in channel_scales)):
        raise ValueError("one positive finite radius scale per distinct fraction channel required")
    radius = F(record["allowance_K"])-F(reserve)
    if min(F(offset), F(bias), F(reserve), radius) < 0:
        raise ValueError("check allowances")
    rows = []
    # Each hypothesis has its own bead and rejected fractions and thermometer offset.
    for i, group in enumerate(tables):
        def add(triple, rhs):
            v = [0]*7
            v[3*i:3*i+3] = triple
            rows.append((v, rhs))

        add([-1, 0, 0], 0)
        add([0, -1, 0], 0)
        add([1, 1, 0], 1)
        for s in (-1, 1):
            add([0, 0, s], F(bias))
            for table in group:
                for key, value in observed.items():
                    a, b, c = map(F, table[key])
                    # The possible reading shift is a convex combination of
                    # three pure-channel errors, with the same unknown split.
                    x, y, z = (0, 0, 0) if column_errors is None else map(F, column_errors[i][key])
                    if min(x, y, z) < 0:
                        raise ValueError("nonnegative column errors required")
                    add([s*(b-a)+x-y, s*(c-a)+x-z, s], radius+x+s*(F(value)-a))
    for s in (-1, 1):
        if minimize_offset:
            rows.append(([0, 0, s, 0, 0, -s, -2], 0))
            continue
        rows.append(([0, 0, s, 0, 0, -s, 0], 2*F(offset)))
        for k, scale in zip(channels, channel_scales, strict=True):
            x, y = CHANNELS[k]
            rows.append(([s*x, s*y, 0, -s*x, -s*y, 0, -2*F(scale)], 0))
    return rows


def compare(record, offset, channels=tuple(CHANNELS), *, reserve=0., bias=.0005):
    rows = constraints(record, offset, channels, reserve, bias)
    result = optimize(rows, 256)
    out = dict(offset_allowance_K=offset, channels=list(channels), reserve_K=reserve)
    if result is None:
        return dict(out, unresolved="no certified optimal basis")
    x, y, b, u, v, c, cost = result
    return dict(out, offsets_K=list(map(str, (b, c))),
                solid_bead_rejected=[list(map(str, r)) for r in ((1-x-y, x, y), (1-u-v, u, v))],
                minimum_fraction_allowance=_range([cost]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", help="panel_common_calibration output")
    p.add_argument("--offset", nargs="+", type=float, default=[0., .00001, .000025, .00005])
    p.add_argument("--reserve", type=float, default=0.)
    p.add_argument("--channels", nargs="+", choices=list(CHANNELS), default=list(CHANNELS))
    args = p.parse_args()
    with open(args.record, encoding="utf8") as f:
        data = json.load(f)
    for offset in args.offset:
        print(json.dumps(compare(data, offset, args.channels, reserve=args.reserve), allow_nan=False))
