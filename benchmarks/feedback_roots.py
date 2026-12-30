"""Multiple steady states in a synthetic normal-incidence optical heater."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq

from os_physics.feedback import iterate
from .feedback_stack import setup, power


def problem():
    case, beam, law = setup(0., 1)
    beam["rays"] = [dict(beam["rays"][0], power_W=1.)]
    beam["stack"]["layers"] = [dict(n=[3.5, .002], thickness_nm=5000.)]
    law.update(dn_per_K=[.005], dk_per_K=[0.], range_K=[300., 360.])
    return case, beam, law


def residual(t, beam, law):
    # k L/6 = 1/60 W/K. Only the origin receives heat, opposite z end fixed.
    watts = power(beam["rays"][0], beam["stack"], t-300., law["dn_per_K"], law["dk_per_K"])[2]
    return float(60*watts-(t-300))


def brackets(beam, law, intervals):
    if type(intervals) is not int or intervals <= 0:
        raise ValueError("use a positive interval count")
    grid = np.linspace(*law["range_K"], intervals+1)
    values = [residual(t, beam, law) for t in grid]
    for i, (t, y) in enumerate(zip(grid, values)):
        if y == 0.:
            yield float(t), float(t)
        elif i and np.signbit(values[i-1]) != np.signbit(y) and values[i-1] != 0.:
            yield float(grid[i-1]), float(t)


def study(optical, intervals=120, seeds=(300., 311., 320.), iterations=80):
    case, beam, law = problem()

    def attempt(t):
        try:
            out = iterate(case, beam, optical, **law, relaxation=.5, max_iterations=iterations,
                          initial_temperature_K=t, tolerance_K=1.e-9)
            actual = out["surface"]["temperature_K"][0]
            return dict(seed_K=t, final_K=actual, iterations=len(out["trace"]),
                        matrix_residual_K=residual(actual, beam, law))
        except (RuntimeError, ValueError) as exc:
            return dict(seed_K=t, unresolved=str(exc))

    roots = []
    for a, b in brackets(beam, law, intervals):
        t = brentq(residual, a, b, args=(beam, law), xtol=1e-12)
        h = 1e-5
        slope = (residual(t+h, beam, law)-residual(t-h, beam, law))/(2*h)
        roots.append(dict(bracket_K=[a, b], root_K=t, iteration_slope=1+.5*slope,
                          live=attempt(t)))
    return dict(intervals=intervals, roots=roots, starts=[attempt(t) for t in seeds])


if __name__ == "__main__":
    from os_photonics import session
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--intervals", type=int, default=120)
    parser.add_argument("--seeds", type=float, nargs="+", default=[300., 311., 320.])
    parser.add_argument("--iterations", type=int, default=80)
    with session() as optical:
        print(json.dumps(study(optical, **vars(parser.parse_args())), allow_nan=False))
