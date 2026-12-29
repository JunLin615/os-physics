"""Full Q2 pulse exposures using uniform rectangular averages and discrete taps."""
import argparse
import json

import numpy as np

from .registration_absolute import gates, match
from .registration_full import hex_system, integrate, patches, setup
from .registration_band import project, readings, rescale


def rule(a, b, edges):
    """Two-point Gauss rule on each intersected interval, normalized by total length."""
    cuts = np.r_[a, edges[(edges > a) & (edges < b)], b]
    half = np.diff(cuts)/2
    nodes = cuts[:-1, None]+half[:, None]*(1+np.array([-1, 1])/np.sqrt(3))
    return nodes.ravel(), np.repeat(half/(b-a), 2)


def rectangle(bounds, n):
    """Top-face xy bounds in metres, on the 4n by n uniform Q2 grid."""
    if type(n) is not int or n < 1:
        raise ValueError("use a positive integer resolution")
    a, b, c, d = bounds
    if not (0 <= a < b <= .12 and 0 <= c < d <= .03):
        raise ValueError("use a nonempty rectangle within the top face")
    x, wx = rule(a, b, np.linspace(0, .12, 4*n+1))
    y, wy = rule(c, d, np.linspace(0, .03, n+1))
    points = np.column_stack([np.repeat(x, len(y)), np.tile(y, len(x)),
                              np.full(len(x)*len(y), .02)])
    return points, np.kron(wx, wy)


def operators(n, points, weights, bounds):
    near, far = [rectangle(box, n) for box in bounds]
    coords = np.vstack((points, near[0], far[0]))
    k, m, bed, load, probe = hex_system(n, coords)
    z = probe[2*len(coords):]
    split = len(points)+len(near[0])
    taps = weights @ z[:len(points)]
    area = np.vstack((near[1] @ z[len(points):split], far[1] @ z[split:]))
    return m, k+bed, k, load, np.stack((taps, area))


def audit(levels=(2, 3), steps=(128, 256), modes=96, rate=8192., center_us=14.,
          width_us=20., lag_us=2., far_mm=(26.3, 25.6, -5.8, 1.45)):
    if not levels or any(type(n) is not int or n < 1 for n in levels) or any(np.diff(levels) <= 0):
        raise ValueError("use strictly increasing positive mesh levels")
    if not steps or len(set(steps)) != len(steps) or any(type(s) is not int or s < 8 or s % 8 for s in steps):
        raise ValueError("use distinct positive step counts divisible by eight")
    if not 0 < rate < np.inf or type(modes) is not int or modes < 1:
        raise ValueError("use a positive finite rate and positive integer mode count")
    model, _ = setup(32, 128)
    windows = gates([center_us], [width_us], lag_us)
    points = patches(model, [far_mm])[0]
    weights = np.asarray(model["exposure"]["footprints"])[:, :18]
    bounds = [[x.min(), x.max(), y.min(), y.max()]
              for x, y, _ in points.reshape(2, 9, 3).transpose(0, 2, 1)]
    reference = operators(2, points, weights, bounds)
    alpha, _ = match(reference[0], reference[1], reference[2]*model["stiffness_s"])
    rows = []
    previous = None
    for n in levels:
        m, k, _, load, sensors = reference if n == 2 else operators(n, points, weights, bounds)
        ops = m, k, m*alpha, load, sensors
        values = {s: integrate(*ops, windows*rate, s, rate) for s in steps}
        full = values[max(steps)]
        reduced = np.array([readings(rescale(mat, rate), windows[0]*rate, [0.])
                            for mat in project(*ops, modes)])
        row = dict(cells=[4*n, n, n], full_nrad=full.tolist(),
                   taps_minus_area_nrad=(full[0]-full[1]).tolist(),
                   projected_minus_full_nrad=(reduced-full).tolist(),
                   step_minus_finest_nrad={str(s): (v-full).tolist() for s, v in values.items()
                                           if s != max(steps)})
        if previous is not None:
            change = full-previous
            row.update(mesh_change_nrad=change.tolist(),
                       mesh_sampling_interaction_nrad=(change[0]-change[1]).tolist())
        rows.append(row)
        previous = full
    return dict(xmin_xmax_ymin_ymax_m=bounds, gate_s=windows[0].tolist(),
                rate_Hz=rate, alpha_per_s=alpha, modes=modes, finest_steps=max(steps),
                sampling=["taps", "area"], drives=["translation", "twist"], rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, nargs="+", default=[2, 3])
    parser.add_argument("--steps", type=int, nargs="+", default=[128, 256])
    parser.add_argument("--modes", type=int, default=96)
    parser.add_argument("--rate", type=float, default=8192.)
    parser.add_argument("--center-us", type=float, default=14.)
    parser.add_argument("--width-us", type=float, default=20.)
    parser.add_argument("--lag-us", type=float, default=2.)
    parser.add_argument("--far-mm", type=float, nargs=4, default=[26.3, 25.6, -5.8, 1.45])
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
