"""Match the graded P2 pulse to Q2 hexahedra at fixed physical footprints."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

if __package__:
    from .footprint_reference import hex_system
    from .pulse_audit import RATE, audit, drive, project, setup, time_errors
else:
    from footprint_reference import hex_system
    from pulse_audit import RATE, audit, drive, project, setup, time_errors


def full_response(mass, stiff, damp, load, taps, t, acceleration):
    """Full Q2 implicit midpoint solve using velocity as the only unknown."""
    h = t[1]-t[0]
    k, c = stiff/RATE**2, damp/RATE
    solve = splu((mass+.5*h*c+.25*h*h*k).tocsc()).solve
    v = np.zeros(mass.shape[0])
    x = np.zeros_like(v)
    q, r = np.zeros(2), np.zeros(2)
    samples = [taps @ x]
    for previous, current in zip(acceleration, acceleration[1:]):
        mid_r = r+.25*h*(previous+current)
        mid_q = q+.5*h*mid_r
        mid_v = solve(mass @ v + .5*h*(load @ mid_q/RATE**2-k @ x))
        q += h*mid_r
        r = 2*mid_r-r
        x += h*mid_v
        v = 2*mid_v-v
        samples.append(taps @ x)
    return np.asarray(samples)/RATE**2


def compare(n=1, samples=32, steps=128, modes=24, grade=.9, far_offset_s=90.e-6):
    if n not in (1, 2):
        raise ValueError("use Q2 grid n=1 or 2 for this small comparison")
    model, _ = setup(samples, steps, grade, far_offset_s)
    points = np.asarray(model["structure"]["nodes_m"])[model["observe"]]
    k, mass, bed, load, probe = hex_system(n, points, grade)
    exposure = model["exposure"]
    weights = np.asarray(exposure["footprints"])
    taps = weights @ probe[2*len(points):]
    centers = weights @ points
    np.testing.assert_allclose(centers, [[.03, .015, .02], [.105, .015, .02]])
    dx = centers[1, 0]-centers[0, 0]
    stiff, damp = k+bed, model["stiffness_s"]*k
    mat = project(mass, stiff, damp, load, taps, modes)
    t, a = drive(samples, steps)
    trace = full_response(mass, stiff, damp, load, taps, t, a)
    # Integrate the linear trace by its segment primitive in physical seconds.
    t = t/RATE
    windows = np.reshape(exposure["windows_s"], (2, 2)).copy()
    windows[1] += far_offset_s
    means = []
    for j, (start, stop) in enumerate(windows):
        a = np.clip(t[:-1], start, stop)
        b = np.clip(t[1:], start, stop)
        means.append((b-a) @ np.interp(.5*(a+b), t, trace[:, j])/(stop-start))
    full = float(np.arctan2(means[0]-means[1], dx))
    q = time_errors(mat, dx, exposure, samples, steps, full)
    p = audit(samples, steps, modes, grade, far_offset_s)
    spatial = p["sine_reference_rad"]-q["sine_reference_rad"]
    return dict(q2_n=n, p2=p, q2=q,
                p2_minus_q2_sine_m=(np.array(p["sine_means_m"])-q["sine_means_m"]).tolist(),
                p2_minus_q2_sine_rad=spatial,
                p2_minus_q2_discrete_rad=p["reading_rad"]-full)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, choices=(1, 2), default=1)
    parser.add_argument("--samples", type=int, default=32)
    parser.add_argument("--steps", type=int, default=128)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--grade", type=float, default=.9)
    parser.add_argument("--far-offset-us", type=float, default=90.)
    args = parser.parse_args()
    print(json.dumps(compare(args.n, args.samples, args.steps, args.modes,
                             args.grade, args.far_offset_us*1.e-6), allow_nan=False))
