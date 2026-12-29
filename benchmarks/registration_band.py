"""Vary synthetic pulse duration and gate width at fixed acceleration."""
import argparse
import json

import numpy as np

from .registration_full import RATE, integrate, operators, project, readings, setup


def rescale(mat, rate):
    """Change time unit to one new period, retaining physical output in readings."""
    if not 0 < rate < np.inf:
        raise ValueError("use a positive finite frequency")
    scaled = mat.copy()
    n = (len(mat)-6)//2
    ratio = RATE/rate
    scaled[n:2*n, :n] *= ratio**2
    scaled[n:2*n, n:2*n] *= ratio
    scaled[n:2*n, -6:-4] *= ratio**2
    scaled[-2:, :n] *= ratio**2
    return scaled


def audit(n=2, modes=(6, 24, 48), rates=(1024., 8192., 65536.), steps=(64, 128)):
    if n < 1 or min(modes) < 1:
        raise ValueError("use positive mesh and mode counts")
    model, _ = setup(32, 128)
    ops = operators(model, [n]*3)
    mats = {str(count): project(*ops, count) for count in modes}
    # Change duration at fixed center phase, keeping distinct detector clocks.
    centers = np.array([[.75, .84], [1.5, 1.59]])
    gates = np.vstack([centers[:, :, None]+width*np.array([-.5, .5])
                       for width in (.25, .03125)])
    rows = []
    for rate in rates:
        values = {str(s): integrate(*ops, gates, s, rate) for s in steps}
        ref = values[str(max(steps))]
        error = {}
        for count, mat in mats.items():
            scaled = rescale(mat, rate)
            reduced = np.concatenate([readings(scaled, pair, [0.]) for pair in gates])
            error[count] = (reduced-ref).tolist()
        rows.append(dict(rate_Hz=rate, full_nrad=ref.tolist(),
                         step_minus_finest_nrad={key: (v-ref).tolist() for key, v in values.items()},
                         projected_minus_full_nrad=error))
    return dict(cells=[4*n, n, n], gates_periods=gates.tolist(),
                pulse_order=["translation", "twist"], finest_steps=max(steps), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--modes", type=int, nargs="+", default=[6, 24, 48])
    parser.add_argument("--rates", type=float, nargs="+", default=[1024., 8192., 65536.])
    parser.add_argument("--steps", type=int, nargs="+", default=[64, 128])
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
