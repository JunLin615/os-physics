"""Continue every resolved scalar implicit root of the uniform warm coupon."""
import json
import math

import numpy as np

from .shoe_branches import model
from .shoe_tree import _advance, FAILURES


def force(rise):
    return .4e-6*max(0., rise-5)/(1/5e8+1/3.5e8)


def successors(previous, dt):
    """Temperatures in K above 300 K, restricted to the heating interval."""
    if not 0 <= previous <= 20 or not 0 < dt <= 1:
        raise ValueError("require rise in [0,20] K and step in (0,1] s")
    if previous == 20:
        return [20.]
    # Expand in excess x over closure, so F = k*x in the contacting regime.
    k = force(6.)
    mid = 300.+(5.+previous)/2
    initial = force(previous)
    a = k*(.01*dt-2e-7)
    b = 2.-.15*dt*k-4e-7*mid*k+2e-7*initial
    c = 2.*(5.-previous)+4e-7*mid*initial
    roots = [previous] if previous <= 5 else []
    disc = b*b-4*a*c
    if abs(disc) <= 1e-12*(b*b+abs(4*a*c)):
        raise ArithmeticError("near multiple root, discriminant unresolved")
    if disc > 0:
        q = -.5*(b+math.copysign(math.sqrt(disc), b))
        candidates = [c/q] if a == 0 else [q/a, c/q]
        roots.extend(5+x for x in candidates if 0 < x <= 15 and 5+x >= previous)
    if not roots:
        raise ArithmeticError("no resolved heating root")
    return sorted(roots)


def paths(durations=(.5, .5)):
    """Use exact branch states as independent starts in the P1 solve."""
    if not durations or len(durations) > 8:
        raise ValueError("supply one to eight durations")
    coupon = model(1, 0.)
    frontier = [([], 0.)]
    for dt in durations:
        children = []
        for prefix, start in frontier:
            for end in successors(start, dt):
                row = dict(dt_s=dt, start_K=300+start, end_K=300+end, compression_N=force(end))
                try:
                    state, _ = _advance(coupon, [300+start]*len(coupon["initial_K"]),
                                        dt, 320., force(end)/1e-4)
                    row.update(solved_K=state["temperature_K"][0], solved_N=state["compression_N"])
                    row.update(error_K=float(np.max(abs(np.array(state["temperature_K"])-(300+end)))),
                               error_N=state["compression_N"]-force(end))
                except FAILURES as exc:
                    row["unresolved"] = str(exc)
                children.append((prefix+[row], end))
        frontier = children
    return [prefix for prefix, _ in frontier]


if __name__ == "__main__":
    for durations in ((.5,.5), (.25,)*4):
        print(json.dumps(paths(durations), allow_nan=False))
