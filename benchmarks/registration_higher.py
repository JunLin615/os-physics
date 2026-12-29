"""Resolve a near-cancelling gate with full coordinates at every Q2 corner."""
import argparse
from itertools import combinations
import json

import numpy as np

from .registration_absolute import gates, match
from .registration_axes import contrasts
from .registration_band import integrate, operators, project, readings, rescale, setup


def summarize(corners):
    return dict(corners_nrad={key or "base": value.tolist() for key, value in corners.items()},
                contrasts_nrad=contrasts(corners))


def audit(n=2, modes=(24, 48, 96), steps=(128, 256), rate=8192.,
          center_us=14., width_us=20., lag_us=2., damping="mass"):
    """Form mixed spatial differences separately for each projection and time error."""
    if type(n) is not int or n < 1 or not 0 < rate < np.inf:
        raise ValueError("use positive integer mesh size and positive finite pulse rate")
    if damping not in ("mass", "solid_stiffness"):
        raise ValueError("unknown damping")
    for vector, multiple in ((modes, 1), (steps, 8)):
        if (not len(vector) or len(set(vector)) < len(vector)
                or any(type(v) is not int or v <= 0 or v % multiple for v in vector)):
            raise ValueError("use distinct positive mode counts and step counts divisible by eight")
    windows = gates([center_us], [width_us], lag_us)
    pairs = windows*rate
    model, _ = setup(32, 128)
    reference = operators(model, [2]*3)
    alpha, frequency = match(*reference[:3])
    cells, full = {}, {}
    time = {count: {} for count in steps if count != max(steps)}
    modal = {count: {} for count in modes}
    for size in range(4):
        for axes in combinations("xyz", size):
            key = "".join(axes)
            xyz = [n+int(a in axes) for a in "xyz"]
            cells[key or "base"] = [4*xyz[0], *xyz[1:]]
            m, k, c, load, taps = reference if xyz == [2]*3 else operators(model, xyz)
            ops = m, k, alpha*m if damping == "mass" else c, load, taps
            full[key] = integrate(*ops, pairs, max(steps), rate)
            for count, errors in time.items():
                errors[key] = integrate(*ops, pairs, count, rate)-full[key]
            for count, errors in modal.items():
                matrix = rescale(project(*ops, count), rate)
                errors[key] = readings(matrix, pairs[0], [0.])-full[key]
    return dict(cells=cells, damping=damping, alpha_per_s=alpha, beta_s=model["stiffness_s"],
                matching_mode_Hz=frequency, rate_Hz=rate, gate_s=windows[0].tolist(),
                pulse=["translation", "twist"], finest_steps=max(steps), full=summarize(full),
                step_minus_finest={str(s): summarize(v) for s, v in time.items()},
                projected_minus_finest={str(s): summarize(v) for s, v in modal.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--modes", type=int, nargs="+", default=[24, 48, 96])
    parser.add_argument("--steps", type=int, nargs="+", default=[128, 256])
    parser.add_argument("--rate", type=float, default=8192.)
    parser.add_argument("--center-us", type=float, default=14.)
    parser.add_argument("--width-us", type=float, default=20.)
    parser.add_argument("--lag-us", type=float, default=2.)
    parser.add_argument("--damping", choices=["mass", "solid_stiffness"], default="mass")
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
