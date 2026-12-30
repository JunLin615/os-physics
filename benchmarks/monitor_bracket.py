"""Synthetic bracketing exposure check, using the installed monitor twice."""

from copy import deepcopy
import json
import math
from pathlib import Path

from os_physics import solve


def reading(near_before, far, near_after, length):
    """Window means in metres. Positive far motion means negative indication."""
    return (0.5 * (near_before + near_after) - far) / length


def study():
    path = Path(__file__).resolve().parents[1] / "examples" / "detector_settling.json"
    case = json.loads(path.read_text())
    delayed = deepcopy(case)
    delayed["detector_windows"]["near"]["delay_s"] = 0.6
    first, last = [solve(x)["continuous"]["detectors"] for x in (case, delayed)]
    if first["common_far_rad"] != last["common_far_rad"]:
        raise ArithmeticError("far window changed")
    original, second = [math.fsum(row["coefficients_rad"]) for row in (first, last)]
    length = case["far_m"][0] - case["near_m"][0]
    h, width = 0.3, 0.1

    def mean(t):
        return 2e-6 * (1 + math.exp(-t) * math.expm1(-width) / width)

    direct = reading(mean(0), mean(h), mean(2 * h), length)
    # Curvature and speed of the common translation. Keep first
    # trigger fixed so no part of its shutter precedes time zero.
    curvature = 2e-6 * h * h / (2 * length)
    timing = 2e-6 * 0.001 / length
    return dict(
        two_window_rad=original,
        three_window_rad=0.5 * (original + second),
        analytic_rad=direct,
        curvature_bound_rad=curvature,
        three_shift_bound_rad=2 * timing,
        fixed_first_shift_bound_rad=1.5 * timing,
        fixed_first_total_rad=curvature + 1.5 * timing,
        nominal_available_s=2 * h + width,
        latest_available_s=2 * h + width + 0.001,
    )


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
