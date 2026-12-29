"""Redistribute one axial split to diagnose far-patch motion on the graded bed."""
import argparse
import json

import numpy as np

if __package__:
    from .footprint_reference import hex_system
    from .pulse_audit import RATE, continuous, project, setup, system
else:
    from footprint_reference import hex_system
    from pulse_audit import RATE, continuous, project, setup, system


def grids():
    base = np.array([0., 15., 30., 60., 75., 90., 105., 120.])*.001
    yield "base", base
    for name, x in (("root", .0075), ("middle", .045), ("tip", .1125)):
        yield name, np.sort(np.r_[base, x])


def components(mat, windows, dx):
    times = np.unique(windows)

    def means(amplitudes):
        state = continuous(mat, times, amplitudes=amplitudes)
        return np.array([(state[np.searchsorted(times, b), j-2]-state[np.searchsorted(times, a), j-2])
                         /(b-a)/RATE**2 for j, (a, b) in enumerate(windows)])

    translation = means((1., 0.))
    twist = means((0., 1.))
    total = means((1., 1.))
    np.testing.assert_allclose(total, translation+twist, atol=1.e-16, rtol=1.e-9)
    return dict(translation_m=translation.tolist(), twist_m=twist.tolist(), total_m=total.tolist(),
                reading_rad=float(np.arctan2(total[0]-total[1], dx)))


def compare(grade=.9, modes=24, far_offset_s=90.e-6):
    model, patterns = setup(32, 128, grade, far_offset_s)
    points = np.asarray(model["structure"]["nodes_m"])[model["observe"]]
    exposure = model["exposure"]
    weights = np.asarray(exposure["footprints"])
    windows = np.asarray(exposure["windows_s"]).reshape(2, 2)*RATE
    windows[1] += far_offset_s*RATE
    p, dx = system(model, patterns, modes)
    tet = components(p, windows, dx)
    results = {}
    for name, x in grids():
        k, mass, bed, load, probe = hex_system(2, points, grade, x_m=x)
        taps = weights @ probe[2*len(points):]
        mat = project(mass, k+bed, k*model["stiffness_s"], load, taps, modes)
        row = components(mat, windows, dx)
        row["x_m"] = x.tolist()
        row["p2_minus_q2_m"] = (np.array(tet["total_m"])-row["total_m"]).tolist()
        if name != "base":
            row["change_m"] = (np.array(row["total_m"])-results["base"]["total_m"]).tolist()
        results[name] = row
    return dict(grade=grade, modes=modes, far_offset_s=far_offset_s, p2=tet, q2=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grade", type=float, default=.9)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--far-offset-us", type=float, default=90.)
    args = parser.parse_args()
    print(json.dumps(compare(args.grade, args.modes, args.far_offset_us*1.e-6), allow_nan=False))
