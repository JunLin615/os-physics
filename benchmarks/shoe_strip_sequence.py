"""Start open, compare tangential travel before and after applying preload."""
import json
import math

import numpy as np

from .shoe_strip_balance import stroke
from .shoe_strip_mobile import _basis, _bath
from .shoe_strip_product import _product
from .shoe_strip_pulse import pulse


def path(slide_first, travel_m, divisions=1):
    if type(slide_first) is not bool or not math.isfinite(travel_m):
        raise ValueError("boolean order and finite preparation travel required")
    # First two segments each take 0.5 ms. At t=1 ms both supports
    # have identical position and orientation but may retain different shear.
    y = [.16e-6+travel_m, .16e-6 if slide_first else .16e-6+travel_m,
         .16e-6, .12e-6, .28e-6]
    rows = stroke(y, divisions, 1, entry=True, ramp=True,
                  lifts_m=[.3e-6, .3e-6 if slide_first else 0., 0., 0., 0.],
                  rock_rad=[-2e-5, -2e-5, -2e-5, 2e-5, -2e-5])
    if rows[0]["shear"]["closed_m2"] or (slide_first and rows[1]["shear"]["closed_m2"]):
        raise RuntimeError("expected open preparation")
    return rows


def compare(slide_first, travel_m=.2e-6, bins=4, level=0, divisions=1):
    if type(bins) is not int or bins < 2 or bins % 2:
        raise ValueError("positive even number of bins per ms required")
    rows = path(slide_first, travel_m, divisions)
    q = np.indices((17, 5)).reshape(2, -1).T*math.pi/.01
    yz, faces = np.array(rows[0]["yz_m"]), np.array(rows[0]["local_faces"])
    p = np.zeros((3*bins+1, len(yz)))
    energy = np.zeros((3*bins, len(q), 4))
    start = 0
    for j, count in enumerate((bins//2, bins//2, bins, bins)):
        p[start:start+count+1] = np.linspace(rows[j]["signed_Pa"], rows[j+1]["signed_Pa"], count+1)

        def sample(point, heat):
            energy[start:start+count, :, max(0, j-1)] += np.outer(heat, _basis(q, point[None])[0])

        pulse(rows[:j+2], count, level, sample=sample)
        start += count
    energy[:, :, 3] = energy[:, :, :3].sum(axis=2)

    def bath(values):
        return _bath(q, yz, faces, values, 16, .01)

    _, results = _product(q, energy*(bins/.001/.01**2), p, bath, .001, 4,
                          duration_s=.003, start=2*bins)
    return dict(slide_first=slide_first, travel_m=travel_m, bins=bins, level=level, divisions=divisions,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                peak_offset_m=max(r["max_pair_offset_m"] for r in rows),
                peak_residual_N=max(r["residual_N"][-1] for r in rows),
                prepared_N=rows[2]["force_N"], final_N=rows[-1]["force_N"],
                stages={k: dict(r, input_J=float(load)) for k, r, load in
                        zip(("preparation", "outward", "return", "all"),
                            results, energy[:, 0].sum(axis=0))})


if __name__ == "__main__":
    for n, k in ((4, 0), (8, 1)):
        for first in (True, False):
            try:
                row = compare(first, bins=n, level=k)
            except RuntimeError as exc:
                row = dict(slide_first=first, bins=n, level=k, unresolved=str(exc))
            print(json.dumps(row, allow_nan=False))
