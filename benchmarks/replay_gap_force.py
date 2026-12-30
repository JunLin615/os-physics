"""Rebalanced normal force for a shared offset and two clearance gradients."""
import argparse
from fractions import Fraction as Q
import json
from math import inf, isfinite, nextafter

from benchmarks.replay_gap_coupled import at_gap


def force_range(check, radius):
    """Enclose the force over the full shared box only before any switching."""
    if not isfinite(radius) or radius < 0:
        raise ValueError("expected a finite nonnegative tolerance in m")
    if not check["strict_signs"]:
        return dict(unresolved="nominal signs")
    data = check["gap_change"]
    first = data["box"]["lower_m"]
    if first is not None and radius >= first:
        return dict(unresolved="box not strictly inside the verified branch")
    limits = data["sensitivity_N_m"]
    change = Q(radius)*sum(max(abs(Q(x)) for x in pair) for pair in limits)
    low, high = map(Q, data["compression_N"])
    return dict(compression_N=[max(0., nextafter(float(low-change), -inf)),
                               nextafter(float(high+change), inf)])


def study(gap_m, radii_m):
    if not isfinite(gap_m) or gap_m < 0:
        raise ValueError("expected nonnegative gap in m")
    row = at_gap(gap_m)
    result = []
    for radius in radii_m:
        band = force_range(row["check"], radius)
        if 3*Q(radius) > Q(gap_m):
            band = dict(unresolved="negative corner gap possible")
        result.append(dict(radius_m=radius, **band))
    return dict(gap_m=gap_m, native=row["native"], reference=row["reference"],
                check=row["check"], boxes=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap-m", type=float, default=2.3e-6)
    parser.add_argument("--radii-m", type=float, nargs="+", default=[1.e-8, 2.e-8, 5.e-8])
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
