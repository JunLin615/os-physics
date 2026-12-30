"""Compare native time refinement to an exact first-step energy defect."""
import argparse
from fractions import Fraction as F
import json

from os_physics import solve
from os_physics._stop_feedback import IterationLimit
from .shoe_fold_history import request
from .shoe_residual_bands import BETA, FOLD


def defect(dt, temperature):
    """Exact decimal-design balance at a reported binary temperature."""
    rise = F(temperature)-305
    c = F(dt)*BETA/10**6
    if not 0 < dt <= 1:
        raise ValueError("duration outside the coupon study")
    vertex = max(F(0), min(F(15), (15*c-2)/(2*c)))
    def balance(x):
        return 2*(x+5)-c*max(x, 0)*(15-x)
    minimum = balance(vertex)
    return dict(residual_J=str(balance(rise)), residual_float_J=float(balance(rise)),
                minimum_compressed_J=str(minimum), minimum_float_J=float(minimum),
                warm_excluded=minimum > 0, accepted_warm=rise > 0)


def study(parts=2, dt=float(FOLD-F(1, 10**10)), **options):
    if type(parts) is not int or parts < 1:
        raise ValueError("need a positive integer subdivision")
    model = request(**options)
    times = [i*dt/parts for i in range(parts+1)]+[2*dt]
    model["times_s"] = times
    out = dict(first_parts=parts, times_s=times)
    try:
        result = solve(model)
    except IterationLimit as exc:
        return dict(out, unresolved=str(exc), failed_interval=exc.interval,
                    failed_trace_Pa=exc.history["trace_Pa"])
    values = [step[0] for step in result["history_K"]]
    audit = defect(times[1], values[1])
    return dict(out, history_K=values, aligned_K=[values[parts], values[-1]],
                first=audit, false_acceptance=audit["accepted_warm"] and audit["warm_excluded"],
                counts=[len(i["stop_feedback"]["trace_Pa"]) for i in result["intervals"]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parts", type=int, nargs="+", default=[1, 2, 4])
    parser.add_argument("--tolerance", type=float, default=.000847766)
    parser.add_argument("--relaxation", type=float, default=1.)
    parser.add_argument("--cold", dest="seed", action="store_false")
    args = vars(parser.parse_args())
    for count in args.pop("parts"):
        print(json.dumps(study(count, **args), allow_nan=False))
