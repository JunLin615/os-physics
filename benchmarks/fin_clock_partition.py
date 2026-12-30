"""Partition a material hull by the product weight of the (-,+,-) corner."""
from fractions import Fraction as Q

from benchmarks.fin_clock_lp import _round


CORNER = 2


def variance(low):
    """Relative to the full-box variance, for product weight at least low."""
    p = Q(low)
    if not 0 <= p <= 1:
        raise ValueError("require a corner probability")
    return Q(1) if p <= Q(1, 2) else 4*p*(1-p)


def restrict(weights, bounds):
    """Repair a primal simplex proposal while preserving a prescribed weight band."""
    lo, hi = map(Q, bounds)
    if len(weights) != 8 or not 0 <= lo <= hi <= 1:
        raise ValueError("require an ordered weight band on the eight material vertices")
    old = weights[CORNER]
    w = max(lo, min(hi, old))
    other = [(1-w)*x/(1-old) if old != 1 else (1-w)/7 for x in weights]
    other[CORNER] = w
    return other


def minimum(normal, bounds):
    """Minimize the exact linear dual expression over the restricted simplex."""
    rest = min(x for j, x in enumerate(normal) if j != CORNER)
    return min(w*normal[CORNER]+(1-w)*rest for w in map(Q, bounds))


def summarize(parts):
    """Bound the minimum of the component LP optima. Require full weight coverage."""
    end = Q()
    for part in parts:
        a, b = map(Q, part["weight"])
        if not end == a < b <= 1 or Q(part["variance"]) < variance(a):
            raise ValueError("invalid corner partition or variance bound")
        if not 0 <= Q(part["lower_uK"]) <= Q(part["upper_uK"]):
            raise ValueError("invalid component LP bracket")
        end = b
    if end != 1:
        raise ValueError("incomplete corner partition")
    return {key: min(p[key] for p in parts) for key in ("lower_uK", "upper_uK")}


def bands():
    # Dyadic cuts near the chosen synthetic trial corner.
    for lo, hi in ((0., .875), (.875, .984375), (.984375, 1.)):
        yield dict(weight=[lo, hi], variance=_round(variance(lo), 1))
