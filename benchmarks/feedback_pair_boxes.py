"""Retain possible simultaneous zeros of the two-site balance and its t slope."""
import argparse
from functools import lru_cache
import json

from mpmath.ctx_iv import MPIntervalContext

from .feedback_pair_isolate import film


def clusters(boxes):
    """Group equal-resolution leaves touching at an edge or a corner."""
    remaining = {tuple(row) for row in boxes}
    result = []
    corners = {}
    for a, b, c, d in remaining:
        for x in (a, b):
            for y in (c, d):
                corners.setdefault((x, y), []).append((a, b, c, d))
    while remaining:
        pending = [remaining.pop()]
        group = []
        while pending:
            a, b, c, d = pending.pop()
            group.append((a, b, c, d))
            for x in (a, b):
                for y in (c, d):
                    for other in corners[x, y]:
                        if other in remaining:
                            remaining.remove(other)
                            pending.append(other)
        left, right, low, high = zip(*group)
        result.append(dict(count=len(group), t_K=[min(left), max(right)],
                           share=[min(low), max(high)]))
    return sorted(result, key=lambda row: (row["t_K"], row["share"]))


def scan(levels=10, budget=10000):
    if (type(levels) is not int or not 0 <= levels <= 44
            or type(budget) is not int or budget < 1):
        raise ValueError("use 0..44 bisections per axis and a positive box budget")
    iv = MPIntervalContext()
    iv.dps = 32
    law = film(iv)

    @lru_cache(maxsize=4096)
    def power(a, b):
        row = law(iv.mpf([a, b]))
        if row is not None:
            return tuple(60*v for v in row)

    def excludes_zero(value):
        return value.a > 0 or value.b < 0

    def classify(a, b, c, d):
        # u=t-f P(t). F=t-300-2f P(t)-(1-f)P(u).
        at_t = power(a, b)
        if at_t is None:
            return None
        p, dp = at_t
        t, f = iv.mpf([a, b]), iv.mpf([c, d])
        u = t-f*p
        if u.b < 300 or u.a > 360:
            return "outside"
        at_u = law(iv.mpf([max(300, u.a), min(360, u.b)]))
        if at_u is None:
            return None
        r, dr = (60*v for v in at_u)
        if excludes_zero(u-300-f*p-(1-f)*r):
            return "balance"
        dt = (1-f*dp)*(1-(1-f)*dr)-f*dp
        if excludes_zero(dt):
            return "slope"
        # The entire box must be in the law before following a path
        # from the center to a putative root.
        if u.a >= 300 and u.b <= 360:
            df = r-2*p+(1-f)*dr*p
            x, y = (a+b)/2, (c+d)/2
            mid = power(x, x)
            if mid is not None:
                q = y*mid[0]
                other = law(x-q)
                if other is not None:
                    center = x-300-2*q-60*(1-y)*other[0]
                    change = dt*iv.mpf([a-x, b-x])+df*iv.mpf([c-y, d-y])
                    if excludes_zero(center+change):
                        return "centered"
        return None

    stack = [(300., 360., 0., 1., 0)]
    retained = []
    counts = dict(outside=0, balance=0, slope=0, centered=0)
    checked = 0
    while stack and checked < budget:
        a, b, c, d, depth = stack.pop()
        checked += 1
        kind = classify(a, b, c, d)
        if kind:
            counts[kind] += 1
        elif depth == levels:
            retained.append([a, b, c, d])
        else:
            x, y = (a+b)/2, (c+d)/2
            stack.extend((lo, hi, start, end, depth+1)
                         for lo, hi in ((x, b), (a, x)) for start, end in ((y, d), (c, y)))
    return dict(levels=levels, budget=budget, checked=checked, excluded=counts,
                retained=retained, clusters=clusters(retained),
                unvisited=[list(row[:4]) for row in stack])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, default=10)
    parser.add_argument("--budget", type=int, default=10000)
    print(json.dumps(scan(**vars(parser.parse_args())), allow_nan=False))
