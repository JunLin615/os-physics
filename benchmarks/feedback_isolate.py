"""Check sign-scan omissions using interval Fresnel amplitudes on one film."""
import argparse
import json

from mpmath.ctx_iv import MPIntervalContext


def components(iv, temperature):
    """Absorption numerator and optical denominator through second derivatives."""
    rise = temperature-300
    dn = iv.mpf(".005")
    n = iv.mpc(iv.mpf("3.5")+rise*dn, iv.mpf(".002"))
    exit_n = iv.mpf("1.5")
    phase = 2*iv.pi*iv.j*5000/532
    z = iv.exp(phase*n)
    dz = phase*dn*z
    ddz = phase*dn*dz

    # Sum repeated internal reflections. Keep the common denominator
    # to avoid interval division through a spurious zero.
    def term(sign, side):
        return (1+sign*n)*(n+side), dn*(sign*(n+side)+(1+sign*n))

    def pair(sign):
        a, da = term(sign, exit_n)
        b, db = term(-sign, -exit_n)
        dda = 2*sign*dn**2
        return norm(a+b*z*z, da+db*z*z+2*b*z*dz,
                    dda*(1-z*z)+4*db*z*dz+2*b*(dz*dz+z*ddz))

    def norm(a, da, dda):
        return (a.real**2+a.imag**2, 2*(a.real*da.real+a.imag*da.imag),
                2*(da.real**2+da.imag**2+a.real*dda.real+a.imag*dda.imag))

    den, reflected = pair(1), pair(-1)
    transmitted = norm(4*n*z, 4*(dn*z+n*dz), 4*(2*dn*dz+n*ddz))
    return den, tuple(d-r-exit_n*t for d, r, t in zip(den, reflected, transmitted))


def equation(iv, temperature, watts):
    """Return denominator-cleared balance and its temperature derivative."""
    (d, dd, _), (a, da, _) = components(iv, temperature)
    rise = temperature-300
    value = 60*watts*a-rise*d
    derivative = 60*watts*da-d-rise*dd
    return value, derivative, d


def isolate(watts="1", depth=24):
    """Bisect the 300–360 K law domain. Never discard ambiguous leaves."""
    iv = MPIntervalContext()
    iv.dps = 35
    p = iv.mpf(watts)
    if not (0 < p.a and p.b <= 1) or type(depth) is not int or not 0 <= depth <= 45:
        raise ValueError("use 0 < watts <= 1 and depth 0..45")
    stack = [(300., 360., 0)]
    roots, unresolved = [], []
    excluded = 0
    while stack:
        a, b, level = stack.pop()
        value, slope, denom = equation(iv, iv.mpf([a, b]), p)
        # Test singleton endpoints. Ordering an overlapping interval can raise
        # on mpmath 1.4. Keep every undecidable sign for subdivision.
        if denom.a > 0:
            if value.a > 0 or value.b < 0:
                excluded += 1
                continue
            if slope.a > 0 or slope.b < 0:
                left, right = [equation(iv, iv.mpf(t), p)[0] for t in (a, b)]
                if (left.a > 0 and right.a > 0) or (left.b < 0 and right.b < 0):
                    excluded += 1
                    continue
                if (left*right).b < 0 and level == depth:
                    roots.append(dict(bracket_K=[a, b], rising=bool(slope.a > 0)))
                    continue
        if level == depth:
            unresolved.append([a, b])
        else:
            mid = (a+b)/2
            stack.extend([(mid, b, level+1), (a, mid, level+1)])
    return dict(watts=str(watts), depth=depth, excluded=excluded, roots=roots, unresolved=unresolved)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--watts", nargs="+", default=["0.9", "1"])
    parser.add_argument("--depth", type=int, default=24)
    args = parser.parse_args()
    for watts in args.watts:
        print(json.dumps(isolate(watts, args.depth), allow_nan=False), flush=True)
