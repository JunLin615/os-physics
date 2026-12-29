"""Cross mesh and sample spacing using binary contact histories."""
import json
from itertools import combinations
from math import fsum

from os_physics import solve
from .shoe_mismatch import pair
from .shoe_window import request


def contrast(corners):
    """Order: coarse, mesh only, sampling only, both. Same domain and time window."""
    if len(corners) != 4:
        raise ValueError("four histories required")
    a = corners[0]
    window = a["area_history"]["window_s"]
    if any(c["frame"] != a["frame"] or c["area_history"]["window_s"] != window
           for c in corners):
        raise ValueError("match frame and window across all histories")
    signs = (1,-1,-1,1)
    distance, active, terms, estimates = {}, {}, [], []
    for i,j in combinations(range(4),2):
        # Full coverage is mandatory for a common inner product.
        r = solve(pair(corners[i], corners[j]))["area_history"]
        active.setdefault(i, r["active_m2_s"])
        active.setdefault(j, r["b_m2_s"])
        d = r["disagreement_m2_s"]
        distance[f"{i}{j}"] = d
        # For indicators, squared L2 distance equals symmetric difference.
        terms.append(-signs[i]*signs[j]*d)
        estimates.append(r["disagreement_quadrature_estimate_m2_s"])
    return dict(active_m2_s=list(active.values()), disagreement_m2_s=distance,
                signed_interaction_m2_s=fsum(signs[i]*active[i] for i in range(4)),
                squared_interaction_m2_s=fsum(terms),
                summed_quadrature_estimate_m2_s=fsum(estimates))


def study():
    return contrast([request(shape, n) for n in (4, 8)
                     for shape in ((2,2,1), (4,4,2))])


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
