"""Integrate T d(stress) along a contact history without using its stress tangent."""
import argparse
import json

import numpy as np

from .shoe_face import study
from .shoe_face_mesh import prolong
from .shoe_face_rates import integrate
from .shoe_folds import dense_coupon


def work(temperatures, stresses, volume):
    """Midpoint temperature times stress increments along a polygonal path."""
    mid = (temperatures[:-1]+temperatures[1:])/2
    return float(2e-5*np.sum(mid*np.diff(stresses, axis=0)*volume))


def check(initial_K, divisions, scheme, panels, rtol=1e-8, *, max_step_s=.25, tolerance_N=1e-10):
    if not 0 < max_step_s < np.inf:
        raise ValueError("need positive finite time step cap")
    if type(panels) is not int or panels < 2 or panels % 2:
        raise ValueError("need an even positive panel count per hold")
    start = prolong(initial_K, divisions)
    mechanics, P, volume, _ = dense_coupon(nodal=True, divisions=divisions, tolerance_N=tolerance_N)
    paths = []
    holds = integrate(start, rtol, divisions=divisions, scheme=scheme, observe=paths.append,
                      tolerance_N=tolerance_N, max_step_s=max_step_s)
    cumulative = dict(endpoint=0., coarse=0., fine=0.)
    for path, row in zip(paths, holds, strict=True):
        rise = path(np.linspace(0., .25, panels+1))[:-1].T
        temperature = 300+rise @ P.T
        stress = np.array([mechanics(state)[0] for state in rise])
        for key, stride in (("endpoint", panels), ("coarse", 2), ("fine", 1)):
            cumulative[key] += work(temperature[::stride], stress[::stride], volume)
        sensible = 1e6*volume @ (temperature[-1]-P @ start)
        row.update(cumulative_work_J=cumulative.copy(), sensible_change_J=float(sensible),
                   imbalance_J={k: float(row["cumulative_inward_J"]-sensible-v)
                                for k,v in cumulative.items()})
    return dict(divisions=divisions, scheme=scheme, panels=panels, rtol=rtol, holds=holds,
                tolerance_N=tolerance_N, max_step_s=max_step_s)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--scheme", choices=["lumped","consistent"], default="lumped")
    parser.add_argument("--panels", type=int, default=64)
    parser.add_argument("--rtol", type=float, default=1e-8)
    parser.add_argument("--max-step-s", type=float, default=.25)
    parser.add_argument("--tolerance-N", type=float, default=1e-10)
    args = parser.parse_args()
    trial = study()["trials"][1]
    result = check(trial["end_K"], **vars(args)) if "end_K" in trial else trial
    print(json.dumps(result, allow_nan=False))
