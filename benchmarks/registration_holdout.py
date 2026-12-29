"""Freeze pulse calibration before moving the far array and changing exposures."""
import argparse
import json

import numpy as np

if __package__:
    from .patch_registration import hex_responses, responses, setup
    from .registration_design import fit, readings
else:
    from patch_registration import hex_responses, responses, setup
    from registration_design import fit, readings


TRAIN_MS = (0., -.4, .35)
TEST_MS = (-.22, .47)


def score(p, q2, q3, calibration, tests, shifts, step, noise, marker):
    """Fit one set of shared registration errors and mesh coefficients."""
    slopes = (q3[1:5]-q3[5:9]).T/(2*step)
    design = np.column_stack((slopes, q2-p, q3[0]-q2))
    split = len(calibration)
    out = {}
    for grid, target in tests.items():
        row = fit(design[:split], calibration-p[:split], design[split:],
                  target-p[split:], range(4), shifts, noise, marker)
        row["reference_nrad"] = target.tolist()
        if row["solution"]:
            change = row["solution"]["prediction"]["predicted_change_nrad"]
            row["predicted_nrad"] = (p[split:]+change).tolist()
        out[grid] = row
    return out


def audit(modes=24, step_mm=.1, noise_nrad=.01, marker_mm=.0025):
    if not (0 < step_mm <= .5 and modes > 0 and 0 < noise_nrad < np.inf
            and 0 < marker_mm < np.inf):
        raise ValueError("use positive finite scales, step <= 0.5 mm and positive mode count")
    model, _ = setup(32, 128)
    nominal = np.array([[26., 26., 0., 0.], [26., 26., -6., 1.]])
    shifts = np.array([.3, -.4, .2, .45])
    step = step_mm*np.eye(4)
    specs = np.vstack([np.vstack((base, base+step, base-step)) for base in nominal])
    _, windows, tet, coarse = responses(nominal, modes=modes)
    fine = hex_responses(model, specs, .9, modes, 3)
    train, test = hex_responses(model, nominal+shifts, .9, modes, 4)
    finer, = hex_responses(model, nominal[1:]+shifts, .9, modes, 5)

    def pair(a, b):
        return np.r_[readings(a, windows, TRAIN_MS), readings(b, windows, TEST_MS)]

    q3 = np.array([pair(a, b) for a, b in zip(fine[:9], fine[9:])])
    targets = {str(n): readings(mat, windows, TEST_MS) for n, mat in [(4, test), (5, finer)]}
    cases = score(pair(*tet), pair(*coarse), q3, readings(train, windows, TRAIN_MS),
                  targets, shifts, step_mm, noise_nrad, marker_mm)
    return dict(modes=modes, step_mm=step_mm, nominal_mm=nominal.tolist(),
                shifts_mm=shifts.tolist(), noise_nrad=noise_nrad, marker_mm=marker_mm,
                train_ms=TRAIN_MS, test_ms=TEST_MS, pulse_order=["translation", "twist"],
                train_q2_n=4, test_q2=cases,
                refinement_nrad=(targets["5"]-targets["4"]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--step-mm", type=float, default=.1)
    parser.add_argument("--noise-nrad", type=float, default=.01)
    parser.add_argument("--marker-mm", type=float, default=.0025)
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
