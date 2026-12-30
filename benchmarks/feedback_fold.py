"""Bracket turning points in required incident power on the single-film heater."""
import argparse
import json

from mpmath.ctx_iv import MPIntervalContext
from scipy.optimize import brentq

from .feedback_isolate import components
from .feedback_roots import problem, residual


def derivative(iv, temperature):
    """Return numerator of dP/dT, its derivative and P in watts."""
    (d, dd, d2), (a, da, a2) = components(iv, temperature)
    if not (d.a > 0 and a.a > 0):
        return None
    x = temperature-300
    return ((d+x*dd)*a-x*d*da, (2*dd+x*d2)*a-x*d*a2, x*d/(60*a))


def folds(depth=24):
    if type(depth) is not int or not 0 <= depth <= 45:
        raise ValueError("use depth 0..45")
    iv = MPIntervalContext()
    iv.dps = 35
    results, unresolved = [], []
    stack = [(300., 360., 0)]
    while stack:
        lo, hi, level = stack.pop()
        data = derivative(iv, iv.mpf([lo, hi]))
        if data is not None:
            h, slope, watts = data
            if h.a > 0 or h.b < 0 or watts.a > 1:
                continue
            if slope.a > 0 or slope.b < 0:
                left, right = [derivative(iv, iv.mpf(t))[0] for t in (lo, hi)]
                if (left*right).a > 0:
                    continue
                if (left*right).b < 0 and level == depth and watts.b <= 1:
                    # Use a mean-value power bound to limit dependency inflation.
                    mid = iv.mpf((lo+hi)/2)
                    center = derivative(iv, mid)[2]
                    a = components(iv, iv.mpf([lo, hi]))[1][0]
                    bound = center+h/(60*a**2)*(iv.mpf([lo, hi])-mid)
                    results.append(dict(bracket_K=[lo, hi], kind="min" if slope.a > 0 else "max",
                                        power_W=str(bound)))
                    continue
        if level == depth:
            unresolved.append([lo, hi])
        else:
            mid = (lo+hi)/2
            stack.extend([(mid, hi, level+1), (lo, mid, level+1)])
    return dict(depth=depth, folds=results, unresolved=unresolved)


def check(watts, center_K, radius_K):
    """Independent 45-digit matrix feedback at the neighboring power."""
    _, beam, law = problem()
    beam["rays"][0]["power_W"] = watts
    points = [center_K-radius_K, center_K, center_K+radius_K]
    if not 300 <= points[0] < points[1] < points[2] <= 360 or not 0 < watts <= 1:
        raise ValueError("check power and temperature window")
    f = [residual(t, beam, law) for t in points]
    return [brentq(residual, a, b, args=(beam, law), xtol=1e-12)
            for i, (a, b) in enumerate(zip(points, points[1:])) if f[i]*f[i+1] < 0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=24)
    args = parser.parse_args()
    print(json.dumps(dict(**folds(args.depth), nearby_K=check(.870107, 312.44555, .01)),
                     allow_nan=False))
