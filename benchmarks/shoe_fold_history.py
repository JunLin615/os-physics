"""Follow a false near-fold acceptance into a second implicit interval."""
import argparse
from fractions import Fraction as F
import json
import math

from os_physics import solve
from os_physics._stop_feedback import IterationLimit
from .shoe_failure_trace import case
from .shoe_residual_bands import BETA, study as bands


def request(tolerance=.000847766, relaxation=1., limit=80, seed=True):
    spec = case()
    model = spec["model"]
    model["times_s"].append(2*model["times_s"][1])
    model["stop_feedback"].update(initial_Pa=spec["initial_Pa"][0] if seed else 0.,
                                  relaxation=relaxation, tolerance_Pa=tolerance,
                                  max_iterations=limit)
    return model


def continuation(first_K, dt):
    """Conditional compressed second root for an already warm first interval."""
    if not 305 < first_K <= 320 or not 0 < dt < math.inf:
        raise ValueError("need warm start and positive duration")
    q = 2e6/dt
    center = (15*float(BETA)-q)/2
    p = center+math.sqrt(center**2+float(BETA)*q*(first_K-305))
    return dict(temperature_K=305+p/float(BETA), pressure_Pa=p,
                derivative=float(BETA)*q*(320-first_K)/(q+p)**2)


def study(**options):
    model = request(**options)
    dt = model["times_s"][1]
    spec = model["stop_feedback"]
    proof = bands(F(dt), F(spec["tolerance_Pa"]))
    out = dict(warm_roots=proof["warm_roots"], dt_s=dt, exact_cold_history_K=[300.]*3)
    try:
        result = solve(model)
    except IterationLimit as exc:
        return dict(out, unresolved=str(exc), failed_interval=exc.interval,
                    failed_trace_Pa=exc.history["trace_Pa"])
    history = [r[0] for r in result["history_K"]]
    trace = [r["stop_feedback"]["trace_Pa"] for r in result["intervals"]]
    out.update(history_K=history, trace_Pa=trace, counts=list(map(len, trace)))
    if history[1] > 305:
        conditional = continuation(history[1], dt)
        out.update(conditional=conditional,
                   conditional_error_K=history[2]-conditional["temperature_K"])
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tolerance", type=float, default=.000847766)
    parser.add_argument("--relaxation", type=float, default=1.)
    parser.add_argument("--limit", type=int, default=80)
    parser.add_argument("--cold", dest="seed", action="store_false")
    parser.add_argument("--emit", action="store_true")
    args = vars(parser.parse_args())
    print(json.dumps((request if args.pop("emit") else study)(**args), allow_nan=False))
