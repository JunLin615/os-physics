"""Compare same-index warnings with pressure-bearing material pairs."""
import argparse
import json
from os_physics.contact_partner import normal


def study(rows, depth=12):
    results = []
    for r in rows:
        p, yz, faces = r["partner"], r["yz_m"], r["local_faces"]
        s = normal(yz, faces, p["shoe_xyz_m"], faces, p["platen_xyz_m"], p["kn_Pa_m"],
                   platen_reference_yz_m=yz, pair_limit_m=r["pair_limit_m"], pair_depth=depth)
        results.append(dict(s, pair_exceeded=r["pair_exceeded"],
                            max_pair_offset_m=r["max_pair_offset_m"]))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history")
    parser.add_argument("--depth", type=int, default=12)
    args = parser.parse_args()
    with open(args.history) as stream:
        print(json.dumps(study(json.load(stream), args.depth), allow_nan=False))
