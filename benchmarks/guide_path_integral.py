"""Audit displayed integration endpoints without replaying FE arithmetic."""
from fractions import Fraction as Q
import argparse
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import scipy

from os_physics import solve, stop_guide_path
from os_physics.guide_integral import integrate, attribute_impulse


def check(bits=128,reference=None):
    case = json.loads((Path(__file__).parents[1]/"examples/stop_guide_path.json").read_text())
    snapshots = []
    original = stop_guide_path.snapshot
    def record(*args):
        row = original(*args)
        snapshots.append(row[:4])
        return row
    with patch.object(stop_guide_path,"snapshot",record):
        out = solve(case)
    exact = integrate(case["width_m"],case["stiffness_N_m3"],case["times_s"],case["panels"],
                      snapshots,time_curvature=case["time_curvature"],bits=bits)

    def report(native,brackets):
        return [dict(native=x,delta=[float(Q(x)-hi),float(Q(x)-lo)],
                     reference_width=float(hi-lo)) for x,(lo,hi) in zip(native,brackets,strict=True)]

    result = dict(numpy=np.__version__,scipy=scipy.__version__,bits=bits,
                  sign_crossings=exact["sign_crossings"],
                  impulse_N_s=report(out["impulse_N_s"],exact["impulse_N_s"]))
    for key in ("centered_moment_N_m_s","offset_m"):
        result[key] = [report(x,y) for x,y in zip(out[key],exact[key],strict=True)]
    if reference is not None:
        with np.load(reference,allow_pickle=False) as trace:
            if json.loads(str(trace["case"]))!=case:
                raise ValueError("expected the guide_rounding archive for this same path")
            baseline = [tuple(trace[f"snapshot_{j}_{i}"][()] for i in range(4))
                        for j in range(len(snapshots))]
        first = integrate(case["width_m"],case["stiffness_N_m3"],case["times_s"],case["panels"],
                          baseline,time_curvature=case["time_curvature"],bits=bits)
        attribution = attribute_impulse(first,exact,bits=bits)
        result["center_delta_N_s"] = float(attribution["center_N_s"])
        result["radius_deltas_N_s"] = {key:list(map(float,pair))
                                      for key,pair in attribution["radius_terms_N_s"].items()}
        result["changed_signs"] = sum(int(np.count_nonzero(np.sign(a[0])!=np.sign(b[0])))
                                      for a,b in zip(baseline,snapshots))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare",type=Path)
    parser.add_argument("--bits",type=int,default=128)
    args = parser.parse_args()
    print(json.dumps(check(args.bits,args.compare),allow_nan=False))
