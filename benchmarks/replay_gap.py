"""Separate changing the synthetic coupon gap from changing numerical libraries."""
import argparse
from fractions import Fraction as Q
import json
from math import ulp
from pathlib import Path

from os_physics import solve


def coupon():
    return json.loads((Path(__file__).parents[1]/"studies/stop_variants.json").read_text())["base"]


def reference(gap, represented):
    """Uniform axial expansion, exact rational compliance, exact 3:4:5 normal."""
    def length(x):
        return Q(float(x)) if represented else Q(x)

    size, width = length(".02"), length(".01")
    free = Q(3, 5)*size*length(".00002")*10
    excess = free-Q(gap)
    stiffness = width**2/(Q(1, 5*10**12)+Q(9, 25)*size/(70*10**9))
    return dict(excess_m=float(excess), state="closed" if excess > 0 else
                "open" if excess < 0 else "touching",
                compression_N=float(stiffness*max(excess, 0)))


def scan(offsets):
    model = coupon()
    center = 2.4e-6
    rows = []
    for step in offsets:
        if type(step) is not int or abs(step) >= 2**50:
            raise ValueError("choose integer offsets in the same binary exponent range")
        gap = center+step*ulp(center)
        model["anchors"]["right"]["stop"]["gap_m"] = gap
        result = solve(model)
        stop = result["anchors"]["right"]["stop_resultant"]
        force = -stop["normal_force_N"]
        stored = reference(gap, True)
        rows.append(dict(offset=step, gap_hex=gap.hex(), gap_m=gap,
                         nominal_material=reference(gap, False), represented=stored,
                         compression_N=force, active_area_m2=stop["active_area_m2"],
                         area_range_m2=stop["active_area_range_m2"],
                         presence_disagrees=(force > 0) != (stored["compression_N"] > 0)))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=int, nargs="+",
                        default=[-10000, 0, 20, 25, 35, 40, 50, 10000])
    print(json.dumps(scan(parser.parse_args().offsets), allow_nan=False))
