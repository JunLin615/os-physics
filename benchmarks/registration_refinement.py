"""Check holdout sensitivity to mode count without refitting the array."""
import argparse
import json

import numpy as np
from scipy.stats import ncx2

if __package__:
    from .patch_registration import hex_responses, setup
    from .pulse_audit import RATE
    from .registration_design import readings
else:
    from patch_registration import hex_responses, setup
    from pulse_audit import RATE
    from registration_design import readings


def compare(record, refined):
    cases = {}
    for grid, target in refined.items():
        row = record["test_q2"][grid]
        shift = target-row["reference_nrad"]
        error = row["predicted_nrad"]-target
        pred = row["solution"]["prediction"]
        distance = float(error @ np.linalg.solve(pred["next_covariance_nrad2"], error))
        cases[grid] = dict(reference_nrad=target.tolist(), modal_shift_nrad=shift.tolist(),
                           error_nrad=error.tolist(), squared_distance=distance,
                           expected_joint_coverage=float(ncx2.cdf(pred["joint_threshold"],
                                                                  len(error), distance)))
    mesh = refined["5"]-refined["4"]
    return dict(cases=cases, grid_shift_nrad=mesh.tolist(),
                interaction_nrad=(mesh-record["refinement_nrad"]).tolist())


def audit(record, modes=48):
    if modes <= record["modes"]:
        raise ValueError("increase the reference mode count")
    if any(row["solution"] is None for row in record["test_q2"].values()):
        raise ValueError("a resolved calibration is required")
    model, _ = setup(32, 128)
    exposure = model["exposure"]
    windows = np.array(exposure["windows_s"]).reshape(2, 2)*RATE
    windows[1] += exposure["far_offset_s"]*RATE
    spec = np.array(record["nominal_mm"][-1])+record["shifts_mm"]
    targets = {}
    for grid in ("4", "5"):
        mat, = hex_responses(model, [spec], .9, modes, int(grid))
        targets[grid] = readings(mat, windows, record["test_ms"])
    return dict(fit_modes=record["modes"], reference_modes=modes, **compare(record, targets))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("holdout", type=argparse.FileType())
    parser.add_argument("--modes", type=int, default=48)
    args = parser.parse_args()
    print(json.dumps(audit(json.load(args.holdout), args.modes), allow_nan=False))
