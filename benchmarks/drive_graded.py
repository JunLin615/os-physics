"""Move the spring centroid without changing the total stiffness."""
import argparse
import json

import numpy as np
from os_physics import solve
if __package__:
    from .drive_holdout import case, probes, angles, LAG, OFFSET
else:
    from drive_holdout import case, probes, angles, LAG, OFFSET


def graded(n, frequencies, grade):
    if not -1 <= grade <= 1:
        raise ValueError("grade must stay in [-1, 1] for nonnegative stiffness")
    setup = case(n, frequencies, 9e7)
    spring = setup["springs"][0]
    ids = np.array(spring["dofs"])//3
    y = np.array(setup["structure"]["nodes_m"])[ids, 1]
    # Integrate linear stiffness against each piecewise linear y hat.
    # The centroid of a boundary hat lies one third of a cell inwards.
    dy = .03/(2*n)
    center = y + (y == y.min())*dy/3 - (y == y.max())*dy/3
    weights = spring["weights"] * (1 + grade*(2*center/.03-1))
    np.testing.assert_allclose(weights @ y, .015 + grade*.005, atol=1e-15, rtol=0)
    spring["weights"] = weights.tolist()
    setup["exposure"]["windows_s"] = [[0, 62.5e-6]*2]
    return setup


def compare(n, frequencies, grade):
    if __package__:
        from .shutter_reference import responses
    else:
        from shutter_reference import responses
    setup = graded(n, frequencies, grade)
    rows = solve(setup)["samples"]
    for row, (spectrum, z) in zip(rows, responses(n, frequencies, 9e7, grade=grade), strict=True):
        f = row["frequency_Hz"]
        ref = z*np.exp(-2j*np.pi*f*LAG)
        window = setup["exposure"]["windows_s"]
        yield dict(n=n, grade=grade, centroid_y_m=.015+grade*.005, frequency_Hz=f,
                   tet_first_Hz=row["audit"]["natural_Hz"][0], hex_first_Hz=float(spectrum[0]),
                   window_s=window[0], far_offset_s=OFFSET, imbalance_W=row["imbalance_W"],
                   probe_error_m=abs(probes(row)-ref).tolist(),
                   tet_rad=row["exposures"][0]["reading_rad"], hex_rad=float(angles(f, ref, window)[0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--grade", type=float, default=.9)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.n < 1 or not -1 <= args.grade <= 1:
        parser.error("require positive n and grade in [-1, 1]")
    hz = [500, 1090, 1200, 4000]
    if args.emit:
        print(json.dumps(graded(args.n, hz, args.grade), allow_nan=False))
    else:
        for grade in [0., args.grade, -args.grade]:
            for result in compare(args.n, hz, grade):
                print(json.dumps(result, allow_nan=False))
