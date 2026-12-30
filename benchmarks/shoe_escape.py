"""Count uniform warm pressure updates below the fold without early stopping."""
import argparse
from fractions import Fraction as F
import json
import math

from mpmath.ctx_iv import MPIntervalContext

from .shoe_residual_bands import BETA, FOLD, native


def escape(dt, digits=50):
    """First n with p_n <= q/3, starting at the exact fold pressure."""
    dt = F(dt)
    if not F(1, 4) <= dt < FOLD or not isinstance(digits, int) or digits < 15:
        raise ValueError("use 0.25 s through just below fold and at least 15 digits")
    q = 2_000_000/dt
    center = (15*BETA-q)/2
    y2 = 5*BETA*q-center**2
    iv = MPIntervalContext()
    iv.dps = digits

    def number(x):
        return iv.mpf(x.numerator)/x.denominator

    y = iv.sqrt(number(y2))
    start = iv.atan2(number(5*BETA-center), y)
    end = iv.atan2(number(q/3-center), y)
    step = iv.atan2(y, number(q+center))
    ratio = (start-end)/step
    result = dict(step_s=str(dt), digits=digits, angular_count=str(ratio))
    if not math.isfinite(float(ratio.a)):
        return dict(result, unresolved="count beyond binary64 presentation")
    n = math.ceil(float(ratio.a))
    if not (n-1 < ratio.a and ratio.b <= n):
        return dict(result, unresolved="integer crossing not isolated")
    # Verify the original pressure inequalities on the two adjacent states.
    def pressure(i):
        return number(center)+y*iv.tan(start-i*step)
    before, after = pressure(n-1), pressure(n)
    cutoff = number(q/3)
    if not (before.a > cutoff.b and after.b <= cutoff.a):
        return dict(result, unresolved="pressure crossing not isolated")
    return dict(result, warm_updates=n, before_Pa=str(before), after_Pa=str(after),
                cutoff_Pa=str(cutoff))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--shorter-s", type=F, nargs="+", default=list(map(F, ("1e-4", "1e-6", "1e-8", "1e-10"))))
    p.add_argument("--digits", type=int, default=50)
    p.add_argument("--native", type=float)
    args = p.parse_args()
    for delta in args.shorter_s:
        t = FOLD-delta
        row = escape(t, args.digits)
        if args.native is not None:
            row["native"] = native(t, args.native)
        print(json.dumps(row, allow_nan=False))
