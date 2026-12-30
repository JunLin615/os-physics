"""Heat feedback on the strip with the same stroke and time partition."""
import json

import numpy as np

from .shoe_strip_balance import stroke


def compare(divisions=1, level=2, steps=1, tolerance_N=1e-11, tolerance_K=1e-15):
    if type(steps) is not int or steps < 1:
        raise ValueError("positive steps per leg required")
    outward = np.linspace(0., .12e-6, steps+1)
    shifts = np.r_[outward, outward[-2::-1]]
    intervals = [.001]+[.001/steps]*(2*steps)
    hot, cold = [stroke(shifts, divisions, level, durations_s=intervals, fraction=share,
                        tolerance_N=tolerance_N, tolerance_K=tolerance_K) for share in (1., 0.)]
    return dict(divisions=divisions, level=level, steps=steps, tolerance_N=tolerance_N,
                tolerance_K=tolerance_K, pair_exceeded=any(r["pair_exceeded"] for r in hot+cold),
                peak_K=max(max(r["rise_K"]) for r in hot), bath_J=sum(r["bath_J"] for r in hot),
                input_J=sum(r["input_J"] for r in hot),
                worst_defect_J=max(abs(r["heat_defect_J"]) for r in hot),
                turn_change_N=np.subtract(hot[steps]["force_N"], cold[steps]["force_N"]).tolist(),
                end_change_N=np.subtract(hot[-1]["force_N"], cold[-1]["force_N"]).tolist())


if __name__ == "__main__":
    for n, level, steps in ((1, 2, 1), (1, 4, 1), (1, 4, 2), (1, 2, 2), (2, 2, 2), (4, 2, 2)):
        print(json.dumps(compare(n, level, steps), allow_nan=False))
