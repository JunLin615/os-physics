"""Local robustness of the failed fourth-pulse comparison to both gate errors."""
import argparse
import json

import numpy as np

from .base_probe_reversal import COUNT, LIMIT, patch_modes
from .base_probe_staggered import CROSS, TAU
from .base_sync import _propagate


def primitive(p, count, samples):
    square, read, loads = patch_modes(p, count)
    square, read = square[:count], read[:, :count]
    force = -CROSS.drive @ loads[:, :count]
    if np.any(force[0]):
        raise ValueError("jerk estimate requires a drive starting at zero")
    # Displacement acceleration solves the same oscillator with slope
    # jumps as impulses. Its velocity is the displacement jerk.
    slopes = np.diff(force, axis=0)/np.diff(CROSS.times)[:, None]
    jumps = np.diff(slopes, axis=0, prepend=np.zeros_like(slopes[:1]))
    jerk = abs(read) @ abs(jumps).sum(axis=0)
    areas = np.array([_propagate(square, r, force, CROSS.times, samples,
                                 20+.0001*square, TAU, False, integrate=True) for r in read])
    return areas.T, jerk


def allowance(knots, increments, jerk, radius):
    """Bound the absolute area-margin change on one edge in scaled time."""
    coefficients = np.linalg.solve(np.vander(knots, 4, increasing=True), increments)
    polynomial = abs(coefficients) @ radius**np.arange(4)
    remainder = jerk*np.prod(radius+abs(knots))/24
    return float(polynomial+remainder), float(remainder)


def study(radii_ns=(398., 399.), *, low=5, high=7, count=COUNT, limit=LIMIT):
    radii = np.array(radii_ns, float)/1000
    if not np.all((0 < radii) & (radii <= 1)):
        raise ValueError("choose positive radii up to 1000 ns")
    scale = 1e-6
    a, b = CROSS.windows[-1]
    offsets = np.r_[-1., -.5, 0., 1., -radii]
    samples = np.r_[a+offsets*scale, b+offsets*scale]
    retained, jr = primitive(low, count, samples)
    full, jf = primitive(high, None, samples)
    opening, closing = np.split(retained-full, 2)
    area = closing[2]-opening[2]
    norm = np.linalg.norm(area)
    if norm == 0:
        raise ValueError("zero nominal projection")
    axis = area/norm
    jerk = float(abs(axis) @ (jr+jf))
    margin = norm-limit*(b-a)
    rows = []
    for i, radius in enumerate(radii, start=4):
        loss = error = 0.
        for sign, edge, values, times in zip((-1, 1), (a, b), (opening, closing),
                                             np.split(samples, 2), strict=True):
            t = times[:4]-edge
            increments = sign*((values[:4]-values[2]) @ axis-limit*t)
            total, interpolation = allowance(t/scale, increments, jerk*scale**4, radius)
            loss += total
            error += interpolation
        shifted = np.linalg.norm(closing[i]-opening[i])/(samples[i+len(offsets)]-samples[i])
        rows.append(dict(radius_ns=float(1000*radius), margin_lower_m_s=float(margin-loss),
                         interpolation_m_s=error, robust_failure=bool(margin > loss),
                         both_early_norm_m=float(shifted), both_early_within=bool(shifted <= limit)))
    return dict(nominal_norm_m=float(norm/(b-a)), nominal_margin_m_s=float(margin),
                jerk_bound_m_s3=jerk, limit_m=limit, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radii-ns", nargs="+", type=float, default=[398., 399.])
    args = parser.parse_args()
    print(json.dumps(study(args.radii_ns), allow_nan=False))
