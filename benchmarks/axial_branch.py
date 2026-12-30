"""Sufficient fixed-point tests for three continuous rods, including bath switches."""
import argparse
import json
import math

from .axial_defect import BETA, FMAX, GAIN, K, TEMP


def check(rate_s=10000.):
    """Use an exponentially weighted sup norm on vector boundary flux."""
    if not 0 < rate_s < math.inf:
        raise ValueError("positive finite norm rate required")
    maximum = 320.1
    physical = maximum*math.exp(BETA*FMAX)
    static = 400*K*321*BETA
    h = 4000+100*FMAX
    # Image kernel Laplace transform, including every reflection.
    root = math.sqrt(rate_s)
    tip = 1/(math.sqrt(1e7)*root*math.tanh(math.sqrt(40)*root))
    mean = 1/(20000*rate_s)
    direct = h*tip
    feedback = (100+h*BETA)*maximum*GAIN*TEMP*mean
    return dict(rate_per_s=rate_s, transformed_max_K=maximum, physical_max_K=physical,
                force_norm_max_N=FMAX, static_factor=static,
                tip_factor=direct, mean_factor=feedback,
                flux_factor=direct+feedback,
                sufficient=bool(physical < 321 and static < 1 and direct+feedback < 1))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rate-s", type=float, default=10000.)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
