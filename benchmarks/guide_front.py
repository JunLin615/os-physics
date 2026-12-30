"""Compare pixel feedback and distributed penalty forces in one Ritz space."""
import argparse
from fractions import Fraction as Q
import json
from math import isqrt

from os_physics.guide_front import evaluate
from .guide_relaxation import study, F, L, W, E, K


def compare(row, depth):
    if not row["verified"]:
        raise ValueError("verified pixel equilibrium required")
    width = row["axial"]+1
    u = row["solution_m"]
    trace = [u[i:i+width] for i in range(0, len(u), width)]
    faces = [evaluate(W, K, row["n"], trace, F*L/(E*W**2), direction=s, depth=depth)
             for s in (1, -1)]
    for side, check in zip(faces, row["reactions"], strict=True):
        if side["pixel_force_N"] != check["force_N"]:
            raise ArithmeticError("independent pixel force differs")
    gap = sum(s["energy_J"][1]-s["pixel_energy_J"] for s in faces)
    if gap < 0:
        raise ArithmeticError("negative Jensen gap")
    # Bregman distance of the penalty controls squared pressure error.
    # Cauchy-Schwarz on one face then bounds the resultant.
    scale = 1 << 120
    square = 2*K*W**2*gap
    root = isqrt(int(square*scale**2))
    radius = Q(root+(root*root < square*scale**2), scale)
    for side in faces:
        a, b = side["force_N"]
        side["rebalanced_N"] = max(Q(), a-radius), b+radius
    return dict(depth=depth, faces=faces, energy_gap_upper_J=gap, force_radius_N=radius)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pixels", nargs="+", type=int, default=[8, 16])
    parser.add_argument("--depth", nargs="+", type=int, default=[0, 3])
    options = parser.parse_args()
    reports = []
    for n in options.pixels:
        for a, b in ((1, 0), (1, 1), (0, 16), (0, -16)):
            row = study(n, a, b, 3, 3)
            if row["verified"]:
                row["front"] = [compare(row, d) for d in options.depth]
            reports.append(row)
    print(json.dumps(reports, default=str, allow_nan=False))
