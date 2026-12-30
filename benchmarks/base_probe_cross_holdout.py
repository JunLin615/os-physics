"""Fourth registered synthetic pulse, finite Ritz comparison and continuum enclosures."""
import argparse
import json
import sys

import numpy as np

from .base_probe_staggered import CROSS, study as ritz
from .base_probe_staggered_bound import study as bound
from .base_probe_staggered_clock import study as shift


def study(mode, stress_order=None):
    if mode != "continuum" and stress_order is not None:
        raise ValueError("stress order applies only to continuum")
    if mode == "ritz":
        result = ritz(CROSS)
        result["time_within"] = result["max_time_discrepancy_m"] <= 1e-16
        result["window_within"] = [x <= result["limit_m"] for x in result["norms_m"]]
        return result
    if mode == "continuum":
        return bound(3, 2, 4, average=True, fan_order=4, pulse=CROSS, stress_order=stress_order)
    record = json.load(sys.stdin)
    return [shift(record, e, pulse=CROSS) for e in (0, 50)]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["ritz", "continuum", "clock"])
    parser.add_argument("--stress-order", type=int)
    args = parser.parse_args()
    try:
        report = study(args.mode, args.stress_order)
    except (ArithmeticError, ValueError, np.linalg.LinAlgError) as exc:
        report = dict(unresolved=str(exc))
    print(json.dumps(report, allow_nan=False))
