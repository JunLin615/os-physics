"""Separate existence of a warm implicit root from transient accessibility."""
import argparse
from fractions import Fraction as F
import json
import math

from os_physics import solve
from os_physics._stop_feedback import IterationLimit
from .shoe_fold_history import request
from .shoe_fold_refine import BETA, defect


def classify(dt, initial):
    if not 295 <= initial < 305:
        raise ValueError("this check requires a detached initial state")
    c = F(dt)*BETA/10**6
    critical = F(300)+F(defect(dt, 300)["minimum_compressed_J"])/2
    offset = F(initial)-critical
    count = 0 if offset < 0 else 1 if offset == 0 else 2
    roots = []
    if count:
        center = 305+float((15*c-2)/(2*c))
        radius = math.sqrt(float(2*offset/c))
        roots = [center-radius, center+radius] if count == 2 else [center]
    return dict(critical_K=str(critical), critical_rise_nK=float((critical-300)*10**9),
                warm_count=count, warm_K=roots, transient_K=float(initial))


def study(rise_nK=0., parts=1, tolerance=.000847766, seed=True, relaxation=1.):
    if type(parts) is not int or parts < 1:
        raise ValueError("positive integer parts required")
    initial = 300.+rise_nK*1e-9
    model = request(tolerance=tolerance, seed=seed, relaxation=relaxation)
    end = model["times_s"][1]
    model.update(times_s=[i*end/parts for i in range(parts+1)],
                 initial_K=[initial]*len(model["initial_K"]))
    dt = model["times_s"][1]
    out = dict(classify(dt, initial), actual_rise_nK=(initial-300)*1e9, parts=parts)
    try:
        result = solve(model)
    except IterationLimit as exc:
        return dict(out, failed_interval=exc.interval, unresolved=str(exc),
                    failed_trace_Pa=exc.history["trace_Pa"])
    first = result["history_K"][1][0]
    last = result["history_K"][-1][0]
    residual = F(defect(dt, first)["residual_J"])-2*(F(initial)-300)
    return dict(out, first_K=first, final_K=last, transient_error_K=last-initial,
                first_residual_J=float(residual), first_warm=first > 305,
                first_root_distance_K=min(abs(first-t) for t in [initial, *out["warm_K"]]),
                counts=[len(r["stop_feedback"]["trace_Pa"]) for r in result["intervals"]])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rise-nK", type=float, nargs="+", default=[0., 2., 2.1, 4.])
    p.add_argument("--parts", type=int, nargs="+", default=[1, 2])
    p.add_argument("--cold", dest="seed", action="store_false")
    p.add_argument("--tolerance", type=float, default=.000847766)
    p.add_argument("--relaxation", type=float, default=1.)
    args = vars(p.parse_args())
    parts = args.pop("parts")
    for x in args.pop("rise_nK"):
        for n in parts:
            print(json.dumps(study(x, n, **args), allow_nan=False))
