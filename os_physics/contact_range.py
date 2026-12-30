"""Exact contact sign tests on a straight six-node triangular face."""
from fractions import Fraction as Q
from itertools import combinations


def _range(values):
    """Quadratic extrema on x,y >= 0, x+y <= 1, including singular Hessians."""
    a, b, c, ab, ac, bc = values
    candidates = [a, b, c]
    for u, v, mid in ((a, b, ab), (a, c, ac), (b, c, bc)):
        curvature = 2*(u+v-2*mid)
        slope = v-u-curvature
        if curvature:
            t = -slope/(2*curvature)
            if 0 < t < 1:
                candidates.append(u+slope*t/2)
    # f = a + p*x + q*y + r*x*x + s*y*y + h*x*y.
    r, s = 2*(a+b-2*ab), 2*(a+c-2*ac)
    p, q = b-a-r, c-a-s
    h = 4*(bc-(b+c)/2)+r+s
    det = 4*r*s-h*h
    if det:  # A stationary line also meets the boundary.
        x, y = (h*q-2*s*p)/det, (h*p-2*r*q)/det
        if x > 0 and y > 0 and x+y < 1:
            candidates.append(a+(p*x+q*y)/2)
    return min(candidates), max(candidates)


def contact_range(approach_m, gap_m, *, node_error_m=0, gap_error_m=0):
    """Return rational excess extrema for independent bounded nodal errors.

    Supply normal displacements and optionally six absolute error radii in
    vertex A,B,C then midpoint AB,AC,BC order. The gap is spatially constant.
    Positive excess denotes compression. No equilibrium is solved here.
    """
    values = tuple(map(Q, approach_m))
    if isinstance(node_error_m, (int, float, Q)):
        node_error_m = [node_error_m]*6
    errors = tuple(map(Q, node_error_m))
    gap, tolerance = Q(gap_m), Q(gap_error_m)
    if len(values) != 6 or len(errors) != 6 or min(*errors, tolerance) < 0:
        raise ValueError("need six values and nonnegative error radii")
    if not any(errors):
        low, high = _range(values)
    else:
        # Vertex shapes change sign at barycentric coordinate 1/2.
        # On each subtriangle both envelopes are quadratic.
        points = ((4, 0, 0), (0, 4, 0), (0, 0, 4),
                  (2, 2, 0), (2, 0, 2), (0, 2, 2))

        def envelope(point, sign):
            shape = [i*(i-2) for i in point]
            shape.extend(2*i*j for i, j in combinations(point, 2))
            return sum(w*v+sign*abs(w)*e for w, v, e in zip(shape, values, errors))/8

        bounds = []
        for ids in ((0, 3, 4), (1, 3, 5), (2, 4, 5), (3, 4, 5)):
            corners = [points[i] for i in ids]
            mids = [tuple((x+y)//2 for x, y in zip(a, b))
                    for a, b in combinations(corners, 2)]
            for sign in (-1, 1):
                bounds.append(_range([envelope(t, sign) for t in corners+mids]))
        low, high = min(a for a, b in bounds), max(b for a, b in bounds)
    return low-gap-tolerance, high-gap+tolerance
