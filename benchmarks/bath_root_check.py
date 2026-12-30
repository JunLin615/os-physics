"""Bracket fixed-mask feedback roots on the P2 coupon using rational sign tests."""
import argparse
from fractions import Fraction as Q
import json
from math import nextafter, inf

from benchmarks.replay_bath_balance_exact import system, branch, thermal_load
from benchmarks.stop_bath import case, heating
from os_physics import solve


def roots(a, b, c, upper, width):
    """Distinct roots on [0,upper], splitting at a possible stationary point."""
    if width <= 0 or upper <= 0 or not (a or b):
        raise ValueError("need nonconstant polynomial and positive range and width")
    def value(x):
        return (a*x+b)*x+c
    cuts = [Q(0), upper]
    if a and 0 < -b/(2*a) < upper:
        cuts.insert(1, -b/(2*a))
    result = [(x, x) for x in cuts if not value(x)]
    for lo, hi in zip(cuts, cuts[1:]):
        left = value(lo)
        if left*value(hi) >= 0:
            continue
        while hi-lo > width:
            mid = (lo+hi)/2
            here = value(mid)
            if not here:
                lo = hi = mid
            elif left*here < 0:
                hi = mid
            else:
                lo = mid
        result.append((lo, hi))
    return sorted(result)


def outward(x, direction):
    v = float(x)
    return nextafter(v, direction*inf) if direction*(Q(v)-x) < 0 else v


def partial(free, full, k, slope, spring, upper):
    """Exclude intermediate masks by uniqueness or a bound on total compression."""
    # Excess = (a*F+b)/(k+slope*F), with a positive denominator.
    cuts = {Q(0), Q(upper)}
    for a, b in free+full:
        if a and 0 < -b/a < upper:
            cuts.add(-b/a)
    cuts = sorted(cuts)
    pending = []
    bounds = []

    def check(lo, hi):
        mid = (lo+hi)/2
        if all(a*mid+b <= 0 for a, b in free) or all(a*mid+b > 0 for a, b in full):
            return
        # Free = d + H D positive(d), with H positive semidefinite.
        # Hence ||positive(d)||_D <= ||positive(free)||_D.
        peak = max([Q(0)]+[(a*x+b)/(k+slope*x) for a, b in free for x in (lo, hi)])
        limit = spring*peak
        row = dict(trial_N=[outward(lo, -1), outward(hi, 1)],
                   compression_upper_N=outward(limit, 1))
        (pending if limit >= lo else bounds).append(row)

    # Point tests retain ties, even when the open intervals on both sides
    # satisfy one of the two extreme masks.
    for x in cuts:
        check(x, x)
    for lo, hi in zip(cuts, cuts[1:]):
        check(lo, hi)
    return dict(unresolved=pending, excluded_by_force=bounds, cuts=len(cuts))


def study(hot=False, upper=1000, width=1.e-14, check_partial=False):
    spec = heating([0, upper]) if hot else case()
    # Assemble once with both ends prescribed. No nonlinear root solver.
    part = spec["model"]
    part["thermal"]["fixed_K"]["right"] = 310
    result = solve(part)
    model, ids, bulk, _, _, samples, _, _ = system(result)
    alpha = [Q(.00002)]+[Q(0)]*5
    bath = Q(spec["bath_K"])
    g = Q(10)/Q(.02)
    background, slope = Q(spec["background_W_m2K"]), Q(spec["slope_W_m2K_N"])

    def load(end):
        delta = [10+(end-310)*Q(node[0])/Q(.02) for node in model["nodes"]]
        forces = thermal_load(model, delta, alpha)
        return [forces[i] for i in ids]

    cold, warm = load(bath), load(Q(310))
    if bulk != list(map(list, zip(*bulk))):
        raise ValueError("requires symmetric integrated stiffness")
    # The detached exact elimination checks every leading pivot.
    candidates, masks = [], []
    for active in ([], list(range(len(samples)))):
        # End = bath + (310-bath) * g/(g+h). Signed excess
        # equals a + b*g/(g+h) on this fixed branch.
        a = branch(bulk, cold, samples, active)
        b = [z-x for z, x in zip(branch(bulk, warm, samples, active), a)]
        f = sum((samples[i][1]*a[i] for i in active), Q(0))
        r = sum((samples[i][1]*b[i] for i in active), Q(0))
        k = g+background
        masks.append([(slope*x, k*x+g*y) for x, y in zip(a, b)])
        for lo, hi in roots(slope, k-slope*f, -k*f-g*r, Q(upper), Q(width)):
            def excess(force):
                return [x+y*g/(k+slope*force) for x, y in zip(a, b)]
            limits = list(zip(excess(lo), excess(hi)))
            if active:
                valid = all(min(pair) > 0 for pair in limits)
                wrong = any(max(pair) <= 0 for pair in limits)
            else:
                valid = all(max(pair) <= 0 for pair in limits)
                wrong = any(min(pair) > 0 for pair in limits)
            candidates.append(dict(active=len(active), force_N=[outward(lo, -1), outward(hi, 1)],
                                   status="consistent" if valid else "excluded" if wrong else "unresolved"))
    if not check_partial:
        return dict(hot=hot, upper_N=upper, partial_masks_checked=False, candidates=candidates)
    coverage = partial(*masks, k, slope, sum(s[1] for s in samples), upper)
    return dict(hot=hot, upper_N=upper, partial_masks_checked=True, partial=coverage,
                candidates=candidates)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hot", action="store_true")
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    print(json.dumps(study(args.hot, check_partial=args.partial), allow_nan=False))
