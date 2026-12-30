"""Separate linear stop field error from projection and clipped-area error."""
import argparse
from fractions import Fraction as Q
import json
from math import ulp

import numpy as np

from benchmarks.replay_gap import coupon, reference, solve


def moments(values):
    """Exact positive area fraction and mean positive part with strictly positive affine value on one triangle."""
    a, b, c = sorted(map(Q, values))
    if c <= 0:
        return Q(0), Q(0)
    if a >= 0:
        return Q(1), (a+b+c)/3
    if b <= 0:
        positive = c*c/((c-a)*(c-b))
        return positive, positive*c/3
    negative = a*a/((b-a)*(c-a))
    return 1-negative, (a+b+c-negative*a)/3


def audit(offset):
    model = coupon()
    model["order"] = 1
    gap = 2.4e-6+offset*ulp(2.4e-6)
    model["anchors"]["right"]["stop"].update(gap_m=gap, clip_P1=True)
    result = solve(model)
    face = result["anchors"]["right"]
    row = face["stop_resultant"]
    field = result["fields"]["structure"]
    projected = {}
    exact = {}
    for i in face["nodes"]:
        x, y, _ = field["displacement_m"][i]
        exact[i] = (3*Q(x)+4*Q(y))/5-Q(gap)
        projected[i] = Q(float(np.float64(x)*.6+np.float64(y)*.8-gap))

    def share(values):
        # Equal-area faces in this specific 4 x 2 x 1 coupon.
        triangles = face["triangles"]
        area, mean = zip(*(moments(values[i] for i in tri) for tri in triangles))
        return dict(fraction=float(sum(area)/len(triangles)),
                    compression_N=float(sum(mean)*Q(.01)**2*Q(5.e12)/len(triangles)))

    return dict(offset=offset, reference=reference(gap, True), gap_hex=gap.hex(),
                exact_normal=share(exact), binary_projection=share(projected),
                reported=row["active_area_m2"]/1.e-4, compression_N=-row["normal_force_N"],
                iterations=field["stop_iterations"], residual_N=field["residual_N"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=int, nargs="+", default=[-10000, -5, 0, 5, 10, 25, 10000])
    print(json.dumps([audit(i) for i in parser.parse_args().offsets], allow_nan=False))
