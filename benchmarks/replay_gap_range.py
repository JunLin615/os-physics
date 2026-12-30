"""Synthetic P2 coupon, rational face extrema and independent gap/field budgets."""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import ulp

from benchmarks.replay_gap import coupon, reference, solve
from os_physics.contact_range import contact_range


def audit(offset, node_error_m=0, gap_error_m=0):
    model = coupon()
    gap = 2.4e-6+offset*ulp(2.4e-6)
    right = model["anchors"]["right"]
    right["stop"]["gap_m"] = gap
    row = dict(offset=offset, gap_hex=gap.hex(), reference=reference(gap, True),
               node_error_m=node_error_m, gap_error_m=gap_error_m)
    for key in ("coupled", "detached"):
        if key == "detached":
            del right["stop"]
        try:
            result = solve(model)
        except ValueError as exc:
            if not str(exc).startswith("stop equilibrium did not converge"):
                raise
            row[key] = dict(state="unresolved", reason=str(exc))
            continue
        face = result["anchors"]["right"]
        field = result["fields"]["structure"]

        def project(u):
            return (3*Q(u[0])+4*Q(u[1]))/5

        edge = {tuple(sorted(pair)): project(u) for pair, u in
                zip(field["mid_edges"], field["mid_displacement_m"])}
        ranges = []
        for tri in face["triangles"]:
            values = [project(field["displacement_m"][i]) for i in tri]
            values.extend(edge[pair] for pair in combinations(sorted(tri), 2))
            ranges.append(contact_range(values, gap, node_error_m=node_error_m,
                                        gap_error_m=gap_error_m))
        low, high = min(a for a, b in ranges), max(b for a, b in ranges)
        row[key] = dict(excess_m=[float(low), float(high)],
                        state="compressed" if low > 0 else "open" if high < 0
                        else "mixed" if low < 0 < high and not (node_error_m or gap_error_m)
                        else "unresolved")
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=int, nargs="+", default=[-10000, -10, 16, 23, 25, 10000])
    parser.add_argument("--node-error-m", type=float, default=0.)
    parser.add_argument("--gap-error-m", type=float, default=0.)
    args = parser.parse_args()
    print(json.dumps([audit(i, args.node_error_m, args.gap_error_m)
                      for i in args.offsets], allow_nan=False))
