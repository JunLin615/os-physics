"""Separate normal resolution and transverse resolution at a fixed thermometer."""
import argparse
import json

import numpy as np

from .panel_strip import compare


def graded(nx, ny, nz, exponent=2.):
    if not 0 < exponent < np.inf:
        raise ValueError("expected positive grading exponent")
    # The local y axis maps to bench z and local z maps to minus bench y.
    knots = 1-np.linspace(1., 0., nx+1)**exponent
    return compare(ny, True, modes=256, shape=[nx, nz, ny], axis_fractions=dict(x=knots.tolist()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--normal", type=int, nargs="+", default=[4, 8])
    parser.add_argument("--transverse", type=int, nargs="+", default=[4, 8])
    parser.add_argument("--depth", type=int, default=2)
    parser.add_argument("--powers", type=float, nargs="+", default=[1., 2.])
    args = parser.parse_args()
    for nx in args.normal:
        for ny in args.transverse:
            for p in args.powers:
                result = graded(nx, ny, args.depth, p)
                print(json.dumps(dict(exponent=p, **result), allow_nan=False), flush=True)
