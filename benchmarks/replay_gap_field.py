"""Inspect the stored P2 trace before and after applying the coupon stop."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import ulp

from benchmarks.replay_gap import coupon, reference, solve


def trace(result, gap):
    """Exact Bernstein coefficients from binary displacement components."""
    structure = result["fields"]["structure"]
    face = result["anchors"]["right"]

    def approach(u):
        return (3*Q(u[0])+4*Q(u[1]))/5-Q(gap)

    vertex = {i: approach(structure["displacement_m"][i]) for i in face["nodes"]}
    edge = {tuple(sorted(pair)): approach(u) for pair, u in
            zip(structure["mid_edges"], structure["mid_displacement_m"])
            if all(i in vertex for i in pair)}
    ranges = []
    for tri in face["triangles"]:
        values = [vertex[i] for i in tri]
        for i, j in combinations(sorted(tri), 2):
            values.append(2*edge[i, j]-(vertex[i]+vertex[j])/2)
        ranges.append([min(values), max(values)])
    return dict(triangle_bounds_m=[[float(a), float(b)] for a, b in ranges],
                positive=sum(a > 0 for a, b in ranges),
                nonpositive=sum(b <= 0 for a, b in ranges),
                unresolved=sum(a <= 0 < b for a, b in ranges))


def audit(offset):
    gap = 2.4e-6+offset*ulp(2.4e-6)
    model = coupon()
    right = model["anchors"]["right"]
    right["stop"]["gap_m"] = gap
    loaded = solve(model)
    del right["stop"]
    free = solve(model)
    return dict(gap_hex=gap.hex(), represented=reference(gap, True),
                detached=trace(free, gap), coupled=trace(loaded, gap),
                compression_N=-loaded["anchors"]["right"]["stop_resultant"]["normal_force_N"],
                iterations=loaded["fields"]["structure"]["stop_iterations"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offset", type=int, default=25)
    print(json.dumps(audit(parser.parse_args().offset), allow_nan=False))
