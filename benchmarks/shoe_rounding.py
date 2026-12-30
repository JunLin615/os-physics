"""Report first-stop sensitivity to one-coordinate binary64 perturbations."""
import argparse
import json
from copy import deepcopy
from pathlib import Path

import numpy as np

from benchmarks.shoe_first_update import trace
from benchmarks.shoe_separatrix import trial
from os_physics.project import loads


def scan(frozen, tolerance=3e-8):
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("positive finite tolerance required")
    local = trace(frozen, swap_bulk=True)
    first = local["solves"][0]
    reference = frozen["solves"][0]
    if any(first[key] != reference[key] for key in ("matrix", "rhs")):
        return dict(unresolved="different constrained system")
    case = deepcopy(local)
    record = case["solves"][0]
    rows = []
    for i, value in enumerate(first["step"]):
        for direction in (-1, 1):
            shifted = float(np.nextafter(value, direction*np.inf))
            record["step"][i] = shifted
            try:
                run = trace(case, 1, swap_bulk=True)
                rows.append(dict(index=i, dof=local["free"][i], direction=direction,
                                 delta_m=shifted-value, mismatch_Pa=run["mismatch_Pa"]))
            finally:
                record["step"][i] = value
    values = [local["mismatch_Pa"], *[r["mismatch_Pa"] for r in rows]]
    return dict(tolerance_Pa=tolerance, baseline_Pa=values[0], accepts=values[0] <= tolerance,
                sampled_min_Pa=min(values), sampled_max_Pa=max(values),
                straddles=min(values) <= tolerance < max(values), perturbations=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bulk", type=Path)
    p.add_argument("--tolerance", type=float, default=3e-8)
    args = p.parse_args()
    result = scan(loads(args.bulk.read_text()) if args.bulk else trace(), args.tolerance)
    result["native_trials"] = [trial(args.tolerance, offset, steps)
                               for offset, steps in [(0., 1), (-.01, 1), (.01, 1), (0., 2)]]
    print(json.dumps(result, allow_nan=False))
