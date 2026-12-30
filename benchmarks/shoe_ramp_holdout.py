"""Cross-check dense event temperatures with common preparation and held-out baths."""
import argparse
import json

import numpy as np

from .shoe_branches import model
from .shoe_face_rates import integrate
from .shoe_heater import load
from .shoe_ramps import follow
from .shoe_recouple import return_map
from .shoe_tree import FAILURES


def contrast(first, second, samples):
    """Only compare completed paths on the common observation grid."""
    if any(r["status"] != "within_source_tolerance" for r in (first, second)):
        return dict(unresolved="missing converged path")
    a, b = (r["iterations"][-1] for r in (first, second))
    diff = np.array(b["samples_K"])-a["samples_K"]
    i, j = np.unravel_index(abs(diff).argmax(), diff.shape)
    return dict(sample=int(i+1), node=int(j), signed_at_max_K=float(diff[i, j]),
                max_abs_endpoint_K=float(abs(diff[samples-1::samples]).max()),
                deposited_change_J=b["deposited_J"]-a["deposited_J"])


def compare(divisions=1, level=2, n=1, samples=32, baths=(295., 330., 300.),
            rtol=1e-10, travel_m=3e-7):
    if (not all(type(v) is int and v > 0 for v in (divisions, n, samples))
            or not baths or not all(0 < b < np.inf for b in baths)
            or not 0 < travel_m < np.inf):
        raise ValueError("positive mesh, pressure and sample counts, travel and baths required")
    base = dict(divisions=divisions, consistent_fraction=.5)
    result = dict(sample_step_s=.00125/(n*samples), baths_K=baths)
    try:
        prep, = integrate(np.full((divisions+1)**3, 300.), heater_W=load(divisions, 2.5),
                          baths_K=(320.,), hold_s=5., rtol=1e-10, **base)
    except FAILURES as exc:
        return dict(result, unresolved=str(exc))
    result["preparation"] = prep
    structure = model(1, 0., divisions=divisions)["structure"]
    evaluate = return_map(structure, level, n, travel_m, 1e7, 1000, ramps=True)
    for method in ("DOP853", "Radau"):
        settings = dict(base, method=method, rtol=rtol)
        pair = [follow(prep["end_K"], baths, evaluate, settings, n, 1e-14, 5,
                       avg, samples) for avg in (True, False)]
        result[method] = dict(runs=pair, timed_minus_mean=contrast(*pair, samples))
    result["radau_minus_dop853"] = [contrast(a, b, samples) for a, b in
                                    zip(result["DOP853"]["runs"], result["Radau"]["runs"])]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--level", type=int, default=2)
    parser.add_argument("--n", type=int, default=1)
    parser.add_argument("--samples", type=int, default=32)
    parser.add_argument("--rtol", type=float, default=1e-10)
    parser.add_argument("--travel-m", type=float, default=3e-7)
    parser.add_argument("--baths", type=float, nargs="+", default=[295., 330., 300.])
    args = vars(parser.parse_args())
    print(json.dumps(dict(settings=args, **compare(**args)), allow_nan=False))
