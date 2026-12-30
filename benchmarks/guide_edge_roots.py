"""Root-split contact integration on a piecewise quadratic axial trace."""
from math import copysign, sqrt

import numpy as np


def _roots(a, b, c):
    """Real roots of a*r**2 + b*r + c in the open reference edge."""
    if not a:
        return [-c/b] if b and abs(c) < abs(b) else []
    discriminant = b*b-4*a*c
    if discriminant < 0:
        return []
    if not discriminant:
        return [-b/(2*a)] if abs(b) < 2*abs(a) else []
    q = -.5*(b+copysign(sqrt(discriminant), b))
    return [x for x in (q/a, c/q) if -1 < x < 1]


def contact(u, gap, spring):
    """Integrate push, tangent and both opposed reactions at a fixed trace."""
    count = (len(u)-1)//2
    if len(u) != 2*count+1 or not count or gap < 0 or spring <= 0:
        raise ValueError("expected quadratic edge nodes, nonnegative gap and positive stiffness")
    force = np.zeros(len(u))
    tangent = np.zeros((len(u), len(u)))
    reactions = np.zeros(2)
    fractions = np.zeros(2)
    points = np.array([-sqrt(.6), 0., sqrt(.6)])
    weights = np.array([5., 8., 5.])/9
    for i in range(count):
        loc = slice(2*i, 2*i+3)
        l, c, r = u[loc]
        a, b = ((l-c)+(r-c))/2, (r-l)/2
        cuts = sorted({-1., 1., *_roots(a, b, c-gap), *_roots(a, b, c+gap)})
        for left, right in zip(cuts, cuts[1:]):
            mid, half = (left+right)/2, (right-left)/2
            value = (a*mid+b)*mid+c
            if abs(value) <= gap:
                continue
            sign = copysign(1., value)
            face = int(value < 0)
            x = mid+half*points
            basis = np.column_stack((x*(x-1)/2, 1-x*x, x*(x+1)/2))
            measure = spring*half/(2*count)*weights
            # Subtract the constant gap before interpolating small excesses.
            push = measure*(basis @ (u[loc]-sign*gap))
            force[loc] += basis.T @ push
            tangent[loc, loc] += basis.T @ (measure[:, None]*basis)
            reactions[face] += sign*push.sum()
            fractions[face] += half/count
    return force, tangent, reactions, fractions


def rebalance(h, load, u, gap, spring):
    """Track the split residual, including the original unsplit candidate."""
    history = []
    for step in range(13):
        force, tangent, reactions, fractions = contact(u, gap, spring)
        defect = h @ u+force-load
        error = float(max(abs(defect)))
        history.append(dict(residual_N=error, force_N=reactions.tolist(),
                            loaded_fraction=fractions.tolist()))
        if error <= 1e-13 or step == 12:
            break
        u = u-np.linalg.solve(h+tangent, defect)
    return dict(history=history, target_N=1e-13, within_target=error <= 1e-13)
