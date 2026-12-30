"""Split the moving hot shoe while loaded and open, rotating its history basis."""
import argparse
import json

import numpy as np

from os_physics import surface_contact
from .shoe_solid import case


def compare(divisions=1, level=1, n=2):
    data = case(divisions, level, n)
    full = surface_contact.solve(**data)
    axes = [[[0., 1., 0.], [0., 0., -1.]], [[0., .6, .8], [0., .8, -.6]],
            [[0., -1., 0.], [0., 0., 1.]], [[0., .8, -.6], [0., -.6, -.8]]]
    previous = None
    start = 0
    rows = []
    for basis, stop in zip(axes, [n+1, 3*n+1, 4*n+1, len(data["steps"])]):
        thermal = dict(data["thermal"])
        times = np.array(thermal["times_s"][start:stop+1])
        thermal["times_s"] = (times-times[0]).tolist()
        if previous is not None:
            thermal["initial_K"] = previous["temperature_K"]
        patch = dict(data["patches"][0])
        if start in (n+1, 4*n+1):
            patch["faces"] = patch["faces"][::-1]
        check = dict(pair="shoe-pad", axes=basis, previous=previous)
        part = surface_contact.solve(**dict(data, thermal=thermal, patches=[patch],
                                            steps=data["steps"][start:stop], checkpoint=check))
        previous = part["checkpoint"]
        ids = {tuple(x): i for i, x in enumerate(part["sample_m"])}
        order = [ids[tuple(x)] for x in full["sample_m"]]
        for i, r in enumerate(part["history"], start):
            ref = full["history"][i]
            errors = {k: float(np.max(abs(np.array(r[k])[order]-ref[k]))) for k in
                      ("pressure_Pa", "shear_Pa", "anchor_m", "slip_work_J")}
            errors["temperature_K"] = float(np.max(abs(np.array(r["temperature_K"])-ref["temperature_K"])))
            errors["cumulative_J"] = abs(r["resultants"][0]["cumulative_slip_work_J"]
                                         -ref["resultants"][0]["cumulative_slip_work_J"])
            rows.append(dict(step=i, closed_m2=r["resultants"][0]["closed_m2"], errors=errors))
        start = stop
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--level", type=int, default=1)
    parser.add_argument("--n", type=int, default=2)
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
