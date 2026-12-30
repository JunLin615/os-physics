"""Primal-dual guide reaction enclosures for the uniform zero-Poisson solid."""
import argparse
from fractions import Fraction as Q
import json
from math import comb, isqrt

import numpy as np

from .guide_order import basis, response, stiffness
from .guide_pixel_feedback import F, E, K, L, W


def operators(p):
    """Shifted Legendre derivative and anchored integral. Leave two spare degrees."""
    n = p+3
    derivative = np.full((n, n), Q())
    integral = derivative.copy()
    integral[:2, 0] = Q(1, 2)
    for j in range(1, n):
        for i in range(j-1, -1, -2):
            derivative[i, j] = Q(2*(2*i+1))
        if j+1 < n:
            integral[j+1, j] = Q(1, 2*(2*j+1))
            integral[j-1, j] = -integral[j+1, j]
    return derivative, integral


def strains(trial):
    """Impose displacement supports on the represented polynomial exactly."""
    p = len(trial)-1
    d = operators(p)[0][:p+1, :p+1]
    u, v = np.vectorize(Q, otypes=[object])(trial).transpose(2, 0, 1)
    u[0] = -sum((-1)**i*u[i] for i in range(1, p+1))
    v[0] = -v[1:].sum(axis=0)
    return (d @ u, 2*v @ d.T, u @ d.T+(d @ v)/2), u.sum(axis=0)


def stress(p, constants, bubbles):
    """xx, yy, xy stress coefficients, with zero shear at X=0."""
    _, a = operators(p)
    n = p+1
    c = np.full((n+2, n+2), Q())
    c[0, :n] = constants
    b = np.full_like(c, Q())
    b[:n-2, 2:n] = bubbles
    return c+a @ a @ b, b @ a.T @ a.T/4, -(a @ b @ a.T)/2


def controls_of(coefficients):
    p = len(coefficients)-1
    # Shifted P_j has degree-j Bernstein coefficients (-1)^(j-k) C(j,k).
    return [sum(c*sum((-1)**(j-k)*comb(j, k)**2*comb(p-j, i-k)
                          for k in range(min(i, j)+1))/comb(p, i)
                    for j, c in enumerate(coefficients)) for i in range(p+1)]


def bisect(row):
    left, right = [], []
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(x+y)/2 for x, y in zip(row, row[1:])]
    return left, right[::-1]


def positive(coefficients, depth, *, underestimate=False):
    """Enclose mean positive part and bound its mean square on the selected side."""
    p = len(coefficients)-1
    controls = controls_of(coefficients)
    gram = [[Q(comb(p, i)*comb(p, j), (2*p+1)*comb(2*p, i+j))
             for j in range(p+1)] for i in range(p+1)]

    def split(row, levels):
        if max(row) <= 0:
            return Q(), Q(), Q()
        mean = sum(row)/(p+1)
        if min(row) >= 0:
            return mean, mean, sum(x*y*g for x, line in zip(row, gram)
                                   for y, g in zip(row, line))
        if levels == 0:
            parts = [max(Q(), x) for x in row]
            square = max(Q(), mean)**2 if underestimate else sum(x*x for x in parts)/(p+1)
            return max(Q(), mean), sum(parts)/(p+1), square
        left, right = bisect(row)
        return tuple((x+y)/2 for x, y in zip(split(left, levels-1), split(right, levels-1)))

    return split(controls, depth)


def support(row, depth, other=None):
    """Upper bound on the fraction with strictly either polynomial positive."""
    if other is None:
        other = row
    if max(row) <= 0 and max(other) <= 0:
        return Q()
    if min(row) >= 0 or min(other) >= 0 or not depth:
        return Q(1)
    return sum(support(a, depth-1, b) for a, b in zip(bisect(row), bisect(other)))/2


def localize_panels(panels, gap, symmetric, depth):
    """Use the contact Bregman remainder to charge new active points."""
    if gap < 0:
        raise ArithmeticError("negative optimized gap")
    # A dyadic trial multiplier near sqrt(12 D). Its accuracy only affects width.
    scale = 1 << 100
    h = Q(max(1, isqrt(int(12*gap*scale**2))), scale)
    rows = np.full((2, 4), Q())
    for width, end, total, pairs in panels:
        for k, (sign, (lo, hi)) in enumerate(zip((1, -1), pairs)):
            e, t = sign*end, sign*total
            e[0] -= 1
            t[0] -= 1
            a, b, _ = positive(e, depth)
            lower = support(controls_of(e), depth, controls_of(t))
            e[0] += h/2
            upper = support(controls_of(e), depth)
            rows[k] += width*np.array([(2*a+lo)/3, (2*b+hi)/3, lower, upper])

    def interval(row, divisor):
        lo, hi, lower, upper = row
        def penalty(area):
            return gap/h + h*min(Q(1), area)/12 if gap else Q()
        return [F*max(Q(), lo-penalty(lower))/divisor, F*(hi+penalty(upper))/divisor]

    if symmetric:
        # Apply the scalar estimate to |q|, then split the exact resultant.
        return [interval(list(map(sum, zip(*rows))), 2)]*2
    return [interval(row, 1) for row in rows]


def face_pair(ratio):
    """Return the positive and negative stop stiffnesses in units of K."""
    if isinstance(ratio, (tuple, list)):
        plus, minus = map(Q, ratio)
    else:
        plus = minus = Q(ratio)
    if min(plus, minus) <= 0:
        raise ValueError("positive stiffness ratio required")
    return plus, minus


def contributions(strain, end, dual, bias, slope, depth, *, ratio=Q(1)):
    """Evaluate a rational upper bound on twice the dimensionless duality gap."""
    pair = face_pair(ratio)
    p = len(end)-1
    bulk = Q()
    for e, t, weight in zip(strain, dual, (1, 1, 2), strict=True):
        difference = t.copy()
        difference[:p+1, :p+1] -= e
        bulk += weight*sum(x*x/((2*i+1)*(2*j+1)) for (i, j), x in np.ndenumerate(difference))
    pressure = -dual[0].sum(axis=0)[:p+1]
    pressure[0] += bias
    pressure[1] += slope
    spring = sum(q*(q/max(pair)-2*x)/(2*j+1) for j, (q, x) in enumerate(zip(pressure, end)))
    # Vary the X-independent part of xx stress freely, preserving the
    # total of the X-mean stress and signed contact pressure at every Y.
    mean = dual[0][0, :p+1]
    total = pressure+mean
    optimized = bulk+sum(((s-u)**2-(t-u)**2)/(2*j+1)
                         for j, (s, t, u) in enumerate(zip(total, mean, end)))
    new_sides = []
    sides = []
    for sign, ratio in zip((1, -1), pair):
        factor = ratio/(1+ratio)
        excess = sign*end
        excess[0] -= 1
        low, high, square = positive(sign*pressure, depth)
        # The common compliance used above is the smaller one. The
        # remaining coefficient is nonnegative, so take an upper bound.
        spring += (1/ratio-1/max(pair))*square
        sides.append((low, high))
        primal = positive(excess, depth)[2]
        spring += 2*high+ratio*primal
        threshold = sign*total
        threshold[0] -= 1
        a, b, lower_square = positive(threshold, depth, underestimate=True)
        new_sides.append((factor*a, factor*b))
        optimized += ratio*primal-factor*lower_square
    if min(bulk, spring) < 0:
        raise ArithmeticError("negative energy gap")
    return bulk, spring, sides, optimized, total, new_sides


def certify(strain, end, dual, bias, slope, depth):
    bulk, spring, sides, optimized, total, new_sides = contributions(
        strain, end, dual, bias, slope, depth)

    def enclose(square, pairs):
        scale = 1 << 100
        square *= scale**2
        root = isqrt(int(square))
        radius = Q(root+(root**2 < square), scale)
        return dict(radius_N=F*radius,
                    reactions_N=[[F*max(0, low-radius), F*(high+radius)] for low, high in pairs])

    original = enclose(bulk+spring, sides)
    improved = enclose(optimized, new_sides)
    intersection = []
    for a, b in zip(original["reactions_N"], improved["reactions_N"]):
        low, high = max(a[0], b[0]), min(a[1], b[1])
        if low > high:
            raise ArithmeticError("disjoint dual reaction enclosures")
        intersection.append([low, high])
    local = localize_panels([(Q(1), end, total, new_sides)], optimized, bias == 0, depth)
    combined = [[max(a, c), min(b, d)] for (a, b), (c, d) in zip(intersection, local)]
    if any(a > b for a, b in combined):
        raise ArithmeticError("disjoint local reaction enclosures")
    return dict(local_N=local, combined_N=combined, bulk_J=bulk*F**2/(2*K*W**2), contact_J=spring*F**2/(2*K*W**2),
                **original, optimized=improved, intersection_N=intersection)


def displacement(data, trace):
    """Recover interior displacements by independent energy minimization."""
    _, coefficients, _, weights, a, d = data
    n = len(trace)
    dx = np.kron(d, a)*2
    dy = np.kron(a, d)*4
    zero = np.zeros_like(dx)
    g = np.sqrt(np.kron(weights, weights))[:, None]
    design = np.block([[g*dx, zero], [zero, g*dy], [g*dy/np.sqrt(2), g*dx/np.sqrt(2)]])
    x, y = np.arange(2*n*n).reshape(2, n, n)
    free = np.r_[x[1:-1].ravel(), y[:-1].ravel()]
    u = np.zeros(2*n*n)
    u[x[-1]] = trace/float(F*L/(E*W**2))
    u[free] = np.linalg.lstsq(design[:, free], -design @ u, rcond=None)[0]
    return np.stack([coefficients @ field @ coefficients.T
                     for field in u.reshape(2, n, n)], axis=2)


def fit(p, data, traction):
    """Choose an Airy extension minimizing complementary bulk energy."""
    n = p+1
    # Project end stress from nodal forces on the Lobatto trace.
    target = np.linalg.solve(data[1].T, traction/float(F))*(2*np.arange(n)+1)
    a = np.asarray(operators(p)[1], float)
    eye = np.eye(n+2)
    x = eye[:, :p-1]
    y = eye[:, 2:n]
    integrated = a @ a @ x
    # Each correction has zero xx traction at X=1.
    anchored = integrated.copy()
    anchored[0] -= integrated.sum(axis=0)
    scale = 1/np.sqrt(2*np.arange(n+2)+1)
    mass = np.outer(scale, scale).ravel()
    matrix = np.vstack([mass[:, None]*block for block in (
        np.kron(anchored, y), np.kron(x, a @ a @ y)/4,
        np.kron(a @ x, a @ y)/np.sqrt(2))])
    reference = np.zeros(matrix.shape[0])
    reference[:n] = target*scale[:n]
    bubbles = np.linalg.lstsq(matrix, -reference, rcond=None)[0].reshape(p-1, p-1)
    constants = target.copy()
    constants[2:] -= integrated.sum(axis=0) @ bubbles
    return stress(p, list(map(Q, constants)), np.vectorize(Q, otypes=[object])(bubbles))


def study(p, depth=10):
    if K*L != E or L != 2*W or p < 2 or type(depth) is not int or depth < 0:
        raise ValueError("fixed aspect ratio and stiffness, order >=2 and nonnegative depth required")
    data = basis(p)
    h = stiffness(p, data)
    cases = []
    for bias, slope in ((1, 0), (1, 1), (0, 16), (0, -16)):
        result = response(data, h, bias, slope)
        trace = np.array(result["trace_m"])
        strain, end = strains(displacement(data, trace))
        dual = fit(p, data, h @ trace)
        report = certify(strain, end, dual, bias, slope, depth)
        cases.append(dict(bias=bias, slope=slope, candidate_converged=result["within_target"],
                          **report))
    return dict(order=p, depth=depth, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+", default=[2, 4, 8, 12, 16])
    parser.add_argument("--depth", type=int, default=10)
    args = parser.parse_args()
    print(json.dumps([study(p, args.depth) for p in args.orders], default=str, allow_nan=False))
