"""Test local contraction around surviving two-site turning-point boxes."""
import argparse
import json
import math

from mpmath.ctx_iv import MPIntervalContext

from .feedback_isolate import components
from .feedback_pair_boxes import scan


def power(iv, t):
    """Temperature rise at 1 W and two derivatives via incident flux balance."""
    (d, dd, d2), (a, da, a2) = components(iv, t)
    if not d.a > 0:
        raise ArithmeticError("denominator not separated from zero")
    p = 60*a/d
    dp = (60*da-p*dd)/d
    return p, dp, (60*a2-2*dp*dd-p*d2)/d


def system(iv, t, f):
    p, dp, d2 = power(iv, t)
    u = t-f*p
    if u.a < 300 or u.b > 360:
        raise ArithmeticError("origin may leave temperature law")
    r, dr, r2 = power(iv, u)
    g = 1-f
    ut = 1-f*dp
    value = u-300-f*p-g*r
    dt = ut*(1-g*dr)-f*dp
    df = r-2*p+g*dr*p
    dtt = -(2-g*dr)*f*d2-g*r2*ut**2
    dtf = -(2-g*dr)*dp+(dr+g*r2*p)*ut
    return (value, dt), ((dt, df), (dtt, dtf))


def local(group):
    """Enlarge each hull by one width on both sides, then test a fixed inverse."""
    iv = MPIntervalContext()
    iv.dps = 35
    box = []
    for key, lo, hi in (("t_K", 300, 360), ("share", 0, 1)):
        a, b = group[key]
        if not lo <= a < b <= hi:
            raise ValueError("invalid group bounds")
        width = b-a
        box.append([max(lo, a-width), min(hi, b+width)])
    t, f = [iv.mpf(pair) for pair in box]
    center = [v.mid for v in (t, f)]
    radius = [(v.b-v.a)/2 for v in (t, f)]
    row = dict(box=box, contracted=False)
    try:
        values, ((a, b), (c, d)) = system(iv, *center)
        _, jac = system(iv, t, f)
        det = a*d-b*c
        if not (det.a > 0 or det.b < 0):
            raise ArithmeticError("singular center Jacobian possible")
        inverse = [[(v/det).mid for v in line] for line in ((d, -b), (-c, a))]
        if not abs(inverse[0][0]*inverse[1][1]-inverse[0][1]*inverse[1][0]).a > 0:
            raise ArithmeticError("inverse not resolved")
        image, norms = [], []
        # Bound G(X) for G(z)=z-C F(z) in the scaled max norm.
        for i, line in enumerate(inverse):
            correction = sum(v*w for v, w in zip(line, values))
            residual = [int(i == j)-sum(line[k]*jac[k][j] for k in range(2))
                        for j in range(2)]
            spread = sum(abs(v)*r for v, r in zip(residual, radius))
            norms.append((spread/radius[i]).b)
            image.append(center[i]-correction+iv.mpf([-spread.b, spread.b]))
        inside = all(x.a > v.a and x.b < v.b for x, v in zip(image, (t, f)))
        row.update(contracted=bool(inside and max(norms) < 1),
                   norm_upper=math.nextafter(float(max(norms)), math.inf),
                   image=[[math.nextafter(float(x.a), -math.inf),
                           math.nextafter(float(x.b), math.inf)] for x in image],
                   simple=bool(abs(jac[0][1]).a > 0 and abs(jac[1][0]).a > 0))
    except ArithmeticError as exc:
        row["unresolved"] = str(exc)
    return row


def study(levels, budget):
    result = scan(levels, budget)
    for group in result["clusters"]:
        group["local"] = local(group)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--levels", type=int, default=24)
    p.add_argument("--budget", type=int, default=10000)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
