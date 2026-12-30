"""Pressure and time beyond the saved pairing limit at fixed shoe points."""
import argparse
import json

import numpy as np

from os_physics.pair_impulse import solve


def study(rows, depth=12):
    first = rows[0]
    faces = first["local_faces"]
    yz = np.array(first["yz_m"])
    results = []
    for face in faces:
        # State explicitly which rounded point coordinates define the paths.
        point = [np.array(r["partner"]["shoe_xyz_m"])[face].mean(axis=0).tolist() for r in rows]
        ref = yz[face].mean(axis=0).tolist()
        spans = []
        for i, (a, b) in enumerate(zip(rows, rows[1:])):
            spans.append(solve(platen_xyz_m=[r["partner"]["platen_xyz_m"] for r in (a, b)],
                               faces=faces, point_xyz_m=point[i:i+2], duration_s=.002/(len(rows)-1),
                               point_reference_yz_m=ref, platen_reference_yz_m=yz,
                               kn_Pa_m=first["partner"]["kn_Pa_m"],
                               pair_limit_m=first["pair_limit_m"], depth=depth))
        results.append(dict(reference_yz_m=ref, spans=spans))
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("history")
    p.add_argument("--depth", type=int, default=12)
    args = p.parse_args()
    with open(args.history) as f:
        print(json.dumps(study(json.load(f), args.depth), allow_nan=False))
