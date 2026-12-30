"""Check thermal-law boundaries and sample the gaps between candidate folds."""
import argparse
import json
import math

from mpmath.ctx_iv import MPIntervalContext

from .feedback_pair_isolate import film, isolate
from .feedback_pair_local import study


def boundary(levels=4):
    """Bound both temperatures at any admissible equilibrium, including f=0,1."""
    if type(levels) is not int or not 0 <= levels <= 12:
        raise ValueError("use 0..12 boundary subdivision levels")
    iv = MPIntervalContext()
    iv.dps = 32
    law = film(iv)
    n = 2**levels
    values, unresolved = [], []
    for i in range(n):
        interval = [300+60*i/n, 300+60*(i+1)/n]
        pair = law(iv.mpf(interval))
        if pair is None:
            unresolved.append(interval)
        else:
            values.append(60*pair[0])
    result = dict(levels=levels, unresolved=unresolved, interior=False)
    if not unresolved:
        low, high = min(v.a for v in values), max(v.b for v in values)
        # u-300 is a convex combination of the two responses.
        # t-u adds at most one more response when both are positive.
        def bounds(x, y):
            return [math.nextafter(float(x.a), -math.inf), math.nextafter(float(y.b), math.inf)]
        result["rise_K"] = bounds(low, high)
        if low > 0:
            result.update(u_K=bounds(300+low, 300+high), t_K=bounds(300+low, 300+2*high),
                          interior=bool((300+2*high).b < 360))
    return result


def gaps(regions):
    """Open intervals in share outside the retained hulls, with [0,1] as limits."""
    start = 0.
    for lo, hi in sorted(group["share"] for group in regions):
        if start < lo:
            yield start, lo
        start = max(start, hi)
    if start < 1.:
        yield start, 1.


def compare(levels=24, budget=10000, depth=20, boundary_levels=4):
    report = study(levels, budget)
    report["boundary"] = boundary(boundary_levels)
    report["gaps"] = []
    # A partial scan cannot support an inference even across an apparently empty gap.
    if report["unvisited"] or not report["boundary"]["interior"]:
        return report
    for a, b in gaps(report["clusters"]):
        row = isolate(str((a+b)/2), depth, budget)
        settled = not (row["unresolved"] or row["unvisited_K"])
        report["gaps"].append(dict(share_limits=[a, b], sample=row,
                                   count=len(row["roots"]) if settled else None))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--levels", type=int, default=24)
    p.add_argument("--budget", type=int, default=10000)
    p.add_argument("--depth", type=int, default=20)
    p.add_argument("--boundary-levels", type=int, default=4)
    print(json.dumps(compare(**vars(p.parse_args())), allow_nan=False))
