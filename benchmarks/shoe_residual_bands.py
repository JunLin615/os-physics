"""Enclose accepted scalar pressure iterates near the warm coupon fold."""
import argparse
from fractions import Fraction as F
import json
from math import isqrt

from os_physics.panel_partition import _range

BETA = F(14_000_000, 17)
FOLD = F(17, 35)


def roots(q, level):
    """Bracket the two roots of updated pressure minus pressure = level."""
    center = (15*BETA-q-level)/2
    rad = center**2-q*(5*BETA+level)
    if rad < 0 or center <= q/3:
        return None
    scale = 1 << 128
    n = isqrt(rad.numerator*scale**2//rad.denominator)
    lo = F(n, scale)
    hi = lo if lo*lo == rad else F(n+1, scale)
    return [(center-hi, center-lo), (center+lo, center+hi)]


def study(dt=FOLD, tolerance=F(1, 100)):
    dt, tol = F(dt), F(tolerance)
    if not F(1, 4) <= dt <= 2 or not 0 <= tol < 100000:
        raise ValueError("use 0.25 to 2 seconds and a nonnegative tolerance below 100 kPa")
    q = 2_000_000/dt
    exact = roots(q, F(0))
    count = 0 if exact is None else 1 if exact[0] == exact[1] else 2
    out = dict(step_s=str(dt), tolerance_Pa=float(tol), warm_roots=count,
               detached_Pa=_range([-10_000_000-tol, -10_000_000+tol]), accepted=[])
    outer = roots(q, -tol)
    if outer is None:
        return out
    inner = roots(q, tol)
    if inner is None or inner[0] == inner[1]:
        spans = [(outer[0], outer[1])]
    else:
        spans = [(outer[0], inner[0]), (inner[1], outer[1])]
    for left, right in spans:
        a, b = left[0], right[1]
        if not q/3 < a <= b:
            raise ArithmeticError("warm interval not isolated")
        temperatures = [300+20*p/(q+p) for p in (a, b)]
        out["accepted"].append(dict(pressure_Pa=_range([a, b]),
                                    width_Pa=_range([b-a]),
                                    temperature_K=_range(temperatures),
                                    width_K=_range([temperatures[1]-temperatures[0]])))
    return out


def native(dt, tolerance):
    from .shoe_separatrix import request
    from os_physics import solve
    case = request(float(tolerance))
    case["times_s"] = [0., float(dt)]
    case["stop_feedback"]["initial_Pa"] = float(5*BETA)
    try:
        result = solve(case)
    except (ValueError, RuntimeError, ArithmeticError) as exc:
        return dict(unresolved=str(exc))
    values = result["intervals"][0]["stop_feedback"]["trace_Pa"]
    return dict(iterations=len(values), mismatch_Pa=values[-1],
                temperature_K=result["temperature_K"][0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dt", type=F, nargs="+", default=[F(1), FOLD, FOLD-F(1, 10**10)])
    parser.add_argument("--tolerance", type=F, default=F(1, 100))
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    for step in args.dt:
        result = study(step, args.tolerance)
        if args.native:
            result["native"] = native(step, args.tolerance)
        print(json.dumps(result, allow_nan=False))
