"""Subdivide the two-temperature steady balance at a fixed decimal split."""
import argparse
from functools import lru_cache
import json

from mpmath.ctx_iv import MPIntervalContext

def film(iv):
    """Return absorption and slope via the net flux inside the film."""
    k, dn = iv.mpf(".002"), iv.mpf(".005")
    phase = 2*iv.pi*5000/532
    rho = iv.exp(-2*phase*k)
    exit_n = iv.mpf("1.5")

    def law(t):
        x = iv.mpf("3.5")+dn*(t-300)
        n = iv.mpc(x, k)
        z2 = rho*iv.exp(2*iv.j*phase*x)
        dz2 = 2*iv.j*phase*dn*z2
        a = (1+n)*(n+exit_n)
        b = (1-n)*(n-exit_n)
        den = a+b*z2
        dden = dn*(1+2*n+exit_n+(1-2*n+exit_n)*z2)+b*dz2
        d = den.real**2+den.imag**2
        if not d.a > 0:
            return None
        dd = 2*(den.real*dden.real+den.imag*dden.imag)
        # Real entrance admittance times the squared forward field,
        # less the flux transmitted to the substrate. Cancel the
        # reflected phase terms analytically before interval evaluation.
        square = x**2+k**2
        diff = (x+exit_n)**2+k**2-rho**2*((x-exit_n)**2+k**2)
        ddiff = 2*dn*(x+exit_n-rho**2*(x-exit_n))
        cross = iv.mpc(square-exit_n**2, 2*k*exit_n)
        p = x*diff+2*k*(cross*z2).imag-4*exit_n*square*rho
        dp = (dn*diff+x*ddiff+2*k*(2*x*dn*z2+cross*dz2).imag
              -8*exit_n*x*dn*rho)
        value = 4*p/d
        return value, (4*dp-value*dd)/d
    return law


def isolate(share, depth=20, budget=5000):
    iv = MPIntervalContext()
    iv.dps = 32
    f = iv.mpf(str(share))
    if not (0 < f.a and f.b < 1 and type(depth) is int and 0 <= depth <= 44
            and type(budget) is int and budget > 0):
        raise ValueError("use an interior split, depth 0..44 and positive box budget")

    law = film(iv)

    def heating(t, gain):
        data = law(t)
        if data is not None:
            return tuple(60*gain*v for v in data)

    def evaluate(a, b):
        t = iv.mpf([a, b])
        first = heating(t, f)
        if first is None:
            return None
        q, slope = first
        u = t-q
        if u.b < 300 or u.a > 360:
            return "outside"
        inside = u.a >= 300 and u.b <= 360
        other = heating(iv.mpf([max(u.a, 300), min(u.b, 360)]), 1-f)
        if other is None:
            return None
        r, rate = other
        value = u-300-q-r
        derivative = (1-slope)*(1-rate)-slope
        return value, derivative, inside

    @lru_cache(None)
    def point(t):
        return evaluate(t, t)

    def sign(t):
        row = point(t)
        if not isinstance(row, tuple) or not row[2]:
            return 0
        return 1 if row[0].a > 0 else -1 if row[0].b < 0 else 0

    stack = [(300., 360., 0)]
    roots, unresolved = [], []
    checked = outside = excluded = 0
    while stack and checked < budget:
        a, b, level = stack.pop()
        checked += 1
        row = evaluate(a, b)
        if row == "outside":
            outside += 1
            continue
        if row is not None:
            value, derivative, inside = row
            if value.a > 0 or value.b < 0:
                excluded += 1
                continue
            if inside and (derivative.a > 0 or derivative.b < 0):
                product = sign(a)*sign(b)
                if product > 0:
                    excluded += 1
                    continue
                if product < 0 and level == depth:
                    roots.append(dict(bracket_K=[a, b], rising=bool(derivative.a > 0)))
                    continue
            elif inside:
                # A wide natural interval can hide a nearly tangent pair.
                # Bound the change from the midpoint using the whole-box slope.
                mid = (a+b)/2
                center = point(mid)
                if isinstance(center, tuple):
                    enclosure = center[0]+derivative*iv.mpf([a-mid, b-mid])
                    if enclosure.a > 0 or enclosure.b < 0:
                        excluded += 1
                        continue
        if level == depth:
            unresolved.append([a, b])
        else:
            mid = (a+b)/2
            stack.extend([(mid, b, level+1), (a, mid, level+1)])
    return dict(share=str(share), depth=depth, budget=budget, checked=checked,
                outside=outside, excluded=excluded, roots=roots, unresolved=unresolved,
                unvisited_K=[[a, b] for a, b, _ in stack])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--share", nargs="+", default=[".26672579", ".26672599"])
    parser.add_argument("--depth", type=int, default=20)
    parser.add_argument("--budget", type=int, default=5000)
    args = parser.parse_args()
    for f in args.share:
        print(json.dumps(isolate(f, args.depth, args.budget), allow_nan=False), flush=True)
