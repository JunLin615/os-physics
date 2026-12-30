"""A thermal expansion reversal creates a narrow load pulse between saved states."""
import argparse
from fractions import Fraction as Q
import json
from math import sqrt

from benchmarks.stop_crossing import model
from os_physics import solve


def setup(substeps):
    case = model()
    mat = case["materials"]["metal"]
    mat["principal_expansion"]["alpha_per_K"] = [17.5e-6, 0., 0.]
    mat["alpha_law"] = dict(slope_per_K2=[-4.e-6, 0., 0.], range_delta_K=[-1, 11])
    # At 1 K/s the exact decimal free normal motion has curvature
    # -48 nm/s² and a maximum at 4.375 s.
    center, half = Q(35, 8), Q(1, 4)
    scale = Q(24, 10**9)
    compliance = Q(1, 500_000_000)+Q(9, 25)/350_000_000
    peak = scale*half**2/compliance
    case["anchors"]["right"]["stop"]["gap_m"] = float(scale*(center**2-half**2))
    case["thermal"].update(times_s=[0, 10], snapshot_indices=[0, 1],
                           fixed_K=dict(left=[300, 310], right=[300, 310]))
    case["thermal"]["stop_crossings"]["readout"].update(
        compression_N=float(peak/2), tolerance_s=1.e-6, substeps=substeps)
    reference = dict(peak_N=float(peak), time_s=float(center),
                     impulse_N_s=float(4*peak*half/3),
                     half_peak_s=[float(center)+sign*float(half)/sqrt(2) for sign in (-1, 1)])
    return case, reference


def study(substeps):
    case, reference = setup(substeps)
    row = solve(case)["fields"]["stop_crossings"]["readout"]
    samples = row["intervals"][0]["compression_N"]
    return dict(substeps=substeps, reference=reference, peak_sample_N=max(samples),
                impulse_N_s=row["trapezoid_N_s"],
                crossings=row["crossings"], missed=len(row["crossings"]) < 2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--substeps", type=int, nargs="+", default=[8, 16, 20, 32, 80])
    parser.add_argument("--emit", type=int)
    args = parser.parse_args()
    if args.emit is not None:
        print(json.dumps(setup(args.emit)[0], allow_nan=False))
    else:
        for n in args.substeps:
            print(json.dumps(study(n), allow_nan=False))
