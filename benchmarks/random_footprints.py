"""Compare point and line sensors on a graded moving root."""
import argparse
import json

import numpy as np
from os_physics import solve

if __package__:
    from .random_stress import model
else:
    from random_stress import model


def line(n):
    case = model(n, .9)
    xyz = np.asarray(case["structure"]["nodes_m"])
    near, far = xyz[case["observe"]]
    ids = []
    for probe in (near, far):
        nodes = np.flatnonzero((xyz[:, 0] == probe[0]) & (xyz[:, 2] == probe[2]))
        ids.extend(nodes[np.argsort(xyz[nodes, 1])].tolist())
    row = np.ones(2*n+1)
    row[[0, -1]] = .5
    datum = np.flatnonzero(xyz[:, 0] == 0).tolist()
    case["observe"] = ids + datum
    case["exposure"]["datum_nodes"] = datum
    taps = np.kron(np.eye(2), row/row.sum())
    case["exposure"]["footprints"] = np.pad(taps, ((0, 0), (0, len(datum)))).tolist()
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    case = line(args.n)
    if args.emit:
        print(json.dumps(case))
    else:
        averaged = solve(case)
        point = solve(model(args.n, .9))
        print(json.dumps(dict(n=args.n, point_rad=point["exposures"][0]["linear_rms_rad"],
                              line_rad=averaged["exposures"][0]["linear_rms_rad"],
                              motion=averaged["motion"], datum=averaged["datum"],
                              **averaged["footprints"])))
