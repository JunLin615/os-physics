"""Can two mesh contrasts predict a pulse pair on an unused Q2 grid?"""
import argparse
import json

import numpy as np

if __package__:
    from .patch_registration import hex_responses, setup
    from .registration_design import fit, readings, samples
else:
    from patch_registration import hex_responses, setup
    from registration_design import fit, readings, samples


def compare(p, q2, q3, truth, shifts, step):
    """Do not use the test grid in any design column, including geometry slopes."""
    def slopes(values):
        return (values[1:5]-values[5:9]).T/(2*step)

    coarse = q2-p[0]
    fine = q3[0]-p[0]
    increment = fine-coarse
    designs = dict(coarse=np.column_stack((slopes(p), coarse)),
                   fine=np.column_stack((slopes(p), fine)),
                   fine_q3_slopes=np.column_stack((slopes(q3), fine)),
                   both=np.column_stack((slopes(p), coarse, increment)),
                   both_q3_slopes=np.column_stack((slopes(q3), coarse, increment)))
    delta = truth-p[0]
    rows = []
    for name, jac in designs.items():
        for sigma, marker in ((.2, .05), (.01, .0025)):
            result = fit(jac[:6], delta[:6], jac[6:], delta[6:], range(4),
                         shifts, sigma, marker)
            rows.append(dict(model=name, noise_nrad=sigma, marker_mm=marker, **result))
    return rows


def audit(modes=24, step_mm=.1):
    if not 0 < step_mm <= 1 or modes < 1:
        raise ValueError("use a step in (0, 1] mm and positive mode count")
    specs, windows, p, q = samples(step_mm, modes)
    model, _ = setup(32, 128)
    q3 = hex_responses(model, specs[:9], .9, modes, 3)
    q4 = hex_responses(model, specs[-1:], .9, modes, 4)
    shifts = specs[-1]-specs[0]
    cases = compare(p[:9], q[0], np.array([readings(mat, windows) for mat in q3]),
                    readings(q4[0], windows), shifts, step_mm)
    return dict(modes=modes, step_mm=step_mm, nominal_mm=specs[0].tolist(), shifts_mm=shifts.tolist(),
                calibration_q2_n=[2, 3], test_q2_n=4, holdout_shift_ms=.55,
                pulse_order=["translation", "twist"], cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--step-mm", type=float, default=.1)
    print(json.dumps(audit(**vars(parser.parse_args())), allow_nan=False))
