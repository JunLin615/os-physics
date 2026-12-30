"""Exact contact sign tests on a straight six-node triangular face."""
from fractions import Fraction as Q
from itertools import combinations, product
from numbers import Integral, Number


def _ratio(value):
    # Fraction(np.int64(...)) may retain fixed-width arithmetic internally.
    if isinstance(value, Integral):
        return Q(int(value))
    if hasattr(value, "as_integer_ratio"):
        numerator, denominator = value.as_integer_ratio()
        return Q(int(numerator), int(denominator))
    return Q(value)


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
    pairs = _envelopes(approach_m, gap_m, node_error_m, gap_error_m)
    bounds = [(_range(low)[0], _range(high)[1]) for low, high in pairs]
    return min(a for a, b in bounds), max(b for a, b in bounds)


_PIECES = ((0, 3, 4), (1, 3, 5), (2, 4, 5), (3, 4, 5))


def _envelopes(approach_m, gap_m, node_error_m, gap_error_m):
    values = tuple(map(_ratio, approach_m))
    if isinstance(node_error_m, Number):
        node_error_m = [node_error_m]*6
    errors = tuple(map(_ratio, node_error_m))
    gap, tolerance = _ratio(gap_m), _ratio(gap_error_m)
    if len(values) != 6 or len(errors) != 6 or min(*errors, tolerance) < 0:
        raise ValueError("need six values and nonnegative error radii")
    if not any(errors):
        yield ([v-gap-tolerance for v in values], [v-gap+tolerance for v in values])
        return
    # Vertex shapes change sign at barycentric coordinate 1/2.
    # On each subtriangle both envelopes are quadratic.
    points = ((4, 0, 0), (0, 4, 0), (0, 0, 4),
              (2, 2, 0), (2, 0, 2), (0, 2, 2))

    def envelope(point, sign):
        shape = [i*(i-2) for i in point]
        shape.extend(2*i*j for i, j in combinations(point, 2))
        return sum(w*v+sign*abs(w)*e for w, v, e in zip(shape, values, errors))/8

    for ids in _PIECES:
        corners = [points[i] for i in ids]
        mids = [tuple((x+y)//2 for x, y in zip(a, b))
                for a, b in combinations(corners, 2)]
        yield ([envelope(t, -1)-gap-tolerance for t in corners+mids],
               [envelope(t, 1)-gap+tolerance for t in corners+mids])


def contact_envelope(approach_m, gap_m, *, depth, node_error_m=0, gap_error_m=0):
    """Enclose P2 contact fraction and mean compression under bounded errors.

    Same six-node order and radii as contact_range. Integrate pointwise
    envelopes on equal sign regions. Individual extrema at different points
    need not share a single perturbation. No equilibrium is recomputed.
    """
    values = tuple(map(_ratio, approach_m))
    if isinstance(node_error_m, Number):
        node_error_m = [node_error_m]*6
    errors = tuple(map(_ratio, node_error_m))
    pairs = list(_envelopes(values, gap_m, errors, gap_error_m))
    rows = []
    for low, high in pairs:
        lower = contact_moments(low, 0, depth=depth)
        upper = lower if low == high else contact_moments(high, 0, depth=depth)
        rows.append((lower, upper))

    def band(key):
        return tuple(sum(row[i][key][i] for row in rows)/len(rows) for i in (0, 1))

    lo, hi = band("mean_m")
    if any(errors[:3]):
        # The signed mean only depends on edge nodes. The positive part
        # dominates it. For the upper end use convexity in the three
        # vertices and monotonicity in the three edge values.
        gap = _ratio(gap_m)
        dg = _ratio(gap_error_m)
        lo = max(lo, sum(x-e for x, e in zip(values[3:], errors[3:]))/3-gap-dg)
        vertices = [{v-e, v+e} for v, e in zip(values[:3], errors[:3])]
        edges = tuple(x+e for x, e in zip(values[3:], errors[3:]))
        hi = min(hi, max(contact_moments(corner+edges, gap-dg, depth=depth+1)["mean_m"][1]
                         for corner in product(*vertices)))
    return dict(fraction=band("fraction"), mean_m=(lo, hi))


def _children(coefficients):
    """Four midpoint partitions, Bernstein controls scaled by four."""
    a, b, c, d, e, f = coefficients
    ab, ac, bc = a+b+2*d, a+c+2*e, b+c+2*f
    # Polar form evaluated on pairs of midpoints.
    u, v, w = a+d+e+f, b+d+e+f, c+d+e+f
    yield (4*a, ab, ac, 2*(a+d), 2*(a+e), u)
    yield (4*b, ab, bc, 2*(b+d), 2*(b+f), v)
    yield (4*c, ac, bc, 2*(c+e), 2*(c+f), w)
    yield (ab, ac, bc, u, v, w)


def contact_moments(approach_m, gap_m, *, depth):
    """Enclose positive area fraction and mean compression on a fixed P2 trace.

    Same six-node order as contact_range. A scalar gap can be subtracted
    here or a nonuniform quadratic gap subtracted at the nodes beforehand.
    Mean is over the full face. Results are exact rational endpoints.
    """
    from math import lcm

    if type(depth) is not int or depth < 0:
        raise ValueError("choose a nonnegative integer depth")
    gap = _ratio(gap_m)
    values = [_ratio(v)-gap for v in approach_m]
    if len(values) != 6:
        raise ValueError("expected six triangle values")
    controls = values[:3]+[2*m-(a+b)/2 for m, (a, b) in
                           zip(values[3:], combinations(values[:3], 2))]
    scale = lcm(*(v.denominator for v in controls))
    pending = [tuple(int(x*scale) for x in controls)]
    area = mean = Q(0)
    for level in range(depth+1):
        positive = integral = lower = upper = mixed = 0
        children = []
        for row in pending:
            if max(row) <= 0:
                continue
            if min(row) >= 0:
                positive += 1
                integral += sum(row)
            elif level < depth:
                children.extend(_children(row))
            else:
                # Mean of each Bernstein basis function is 1/6.
                mixed += 1
                lower += max(sum(row), 0)
                upper += sum(max(v, 0) for v in row)
        count = 4**level
        denominator = 6*scale*count**2
        area += Q(positive, count)
        mean += Q(integral, denominator)
        if not children:
            return dict(fraction=(area, area+Q(mixed, count)),
                        mean_m=(mean+Q(lower, denominator), mean+Q(upper, denominator)))
        pending = children


def contact_matrix(excess_m, *, depth):
    """Estimate the P2 consistent mass over positive excess, per unit area.

    Uses floating sign tests. The resulting matrix times nodal excess gives
    integrated compression weights. Multiply by area and stiffness per area
    for force. No interval guarantee is implied for this matrix.
    """
    import numpy as np
    from ._stops import _rule

    d = np.asarray(excess_m, float)
    if d.shape != (6,) or not np.isfinite(d).all() or type(depth) is not int or depth < 0:
        raise ValueError("need six finite excesses and nonnegative integer depth")
    a, b, c, ab, ac, bc = d
    form = np.array([[a, 2*ab-(a+b)/2, 2*ac-(a+c)/2],
                     [2*ab-(a+b)/2, b, 2*bc-(b+c)/2],
                     [2*ac-(a+c)/2, 2*bc-(b+c)/2, c]])
    rule, weights = map(np.array, zip(*_rule()))
    cells = np.eye(3)[None, :, :]
    mass = np.zeros((6, 6))
    for level in range(depth+1):
        controls = cells @ form @ cells.transpose(0, 2, 1)
        positive = controls.max(axis=(1, 2)) > 0
        split = positive & (controls.min(axis=(1, 2)) < 0) & (level < depth)
        leaves = cells[positive & ~split]
        if len(leaves):
            l = (rule @ leaves).reshape(-1, 3)
            shape = np.column_stack((l*(2*l-1), 4*l[:, [0, 0, 1]]*l[:, [1, 2, 2]]))
            # Degree four on wholly positive cells. At terminal mixed
            # cells use the actual sign at each quadrature point.
            w = np.tile(weights, len(leaves))*(shape @ d > 0)
            mass += shape.T @ (shape*w[:, None])/4**level
        if not split.any():
            break
        x, y, z = cells[split].transpose(1, 0, 2)
        xy, xz, yz = (x+y)/2, (x+z)/2, (y+z)/2
        cells = np.concatenate([np.stack(tri, axis=1) for tri in (
            (x, xy, xz), (xy, y, yz), (xz, yz, z), (xy, yz, xz))])
    return mass


def contact_weights(excess_m, *, depth):
    """Bound six signed means of P2 shape times positive excess, in metres."""
    from math import lcm

    if type(depth) is not int or depth < 0:
        raise ValueError("choose a nonnegative integer depth")
    values = list(map(_ratio, excess_m))
    if len(values) != 6:
        raise ValueError("expected six triangle values")
    controls = values[:3]+[2*m-(a+b)/2 for m, (a, b) in
                           zip(values[3:], combinations(values[:3], 2))]
    scale = lcm(*(v.denominator for v in controls))
    # Twice the Bernstein controls of each original Lagrange basis function.
    shapes = ((2, 0, 0, -1, -1, 0), (0, 2, 0, -1, 0, -1), (0, 0, 2, 0, -1, -1),
              (0, 0, 0, 4, 0, 0), (0, 0, 0, 0, 4, 0), (0, 0, 0, 0, 0, 4))
    # 180 times the averages of pairwise products of Bernstein functions.
    gram = ((12, 2, 2, 6, 6, 2), (2, 12, 2, 6, 2, 6), (2, 2, 12, 2, 6, 6),
            (6, 6, 2, 8, 4, 4), (6, 2, 6, 4, 8, 4), (2, 6, 6, 4, 4, 8))
    pending = [(tuple(int(x*scale) for x in controls), *shapes)]
    low, high = [0]*6, [0]*6
    for level in range(depth+1):
        # Area and both polynomial control scales each change by four.
        low = [64*v for v in low]
        high = [64*v for v in high]
        children = []
        for row, *basis in pending:
            if max(row) <= 0:
                continue
            if min(row) >= 0:
                dual = [sum(a*b for a, b in zip(line, row)) for line in gram]
                for i, shape in enumerate(basis):
                    value = sum(a*b for a, b in zip(shape, dual))
                    low[i] += value
                    high[i] += value
            elif level < depth:
                children.extend(zip(_children(row), *map(_children, basis)))
            else:
                # Signed shape bounds multiplied by nonnegative mean bounds.
                lo = 30*max(0, sum(row))
                hi = 30*sum(max(0, v) for v in row)
                for i, shape in enumerate(basis):
                    a, b = min(shape), max(shape)
                    low[i] += a*(lo if a >= 0 else hi)
                    high[i] += b*(hi if b >= 0 else lo)
        if not children:
            denominator = 360*scale*64**level
            return [(Q(a, denominator), Q(b, denominator)) for a, b in zip(low, high)]
        pending = children


def contact_centroid(vertices_m, approach_m, gap_m, *, depth, node_error_m=0, gap_error_m=0):
    """Enclose the pressure centroid of a straight triangle at fixed displacement.

    Give three Cartesian vertices in one frame and six normal approaches
    in contact_range order. Requires a spatially constant positive spring
    density. Returns rational intervals or None when load can vanish or
    its lower bound is zero. Geometry and normal are fixed.
    """
    points = [tuple(map(_ratio, p)) for p in vertices_m]
    if len(points) != 3 or any(len(p) != 3 for p in points):
        raise ValueError("expected three Cartesian vertices")
    u, v = [tuple(x-y for x, y in zip(p, points[0])) for p in points[1:]]
    if not any(u[i]*v[j] != u[j]*v[i] for i, j in combinations(range(3), 2)):
        raise ValueError("collinear triangle")
    values = tuple(map(_ratio, approach_m))
    if not isinstance(node_error_m, Number):
        node_error_m = tuple(node_error_m)
    options = dict(node_error_m=node_error_m, gap_error_m=gap_error_m)
    report = contact_envelope(values, gap_m, depth=depth, **options)
    minimum, maximum = report["mean_m"]
    if minimum <= 0:
        return dict(report, centroid_m=None)

    def nodes(vertices):
        return list(vertices)+[tuple((a+b)/2 for a, b in zip(x, y))
                               for x, y in combinations(vertices, 2)]

    pairs = list(_envelopes(values, gap_m, node_error_m, gap_error_m))
    faces = [(0, 1, 2)] if len(pairs) == 1 else _PIECES
    points = nodes(points)
    # For each axis use the distance from either end of its range.
    # Both distances are nonnegative, so we can integrate the same
    # lower and upper pressure envelopes even for signed coordinates.
    moments = []
    for (low, high), ids in zip(pairs, faces):
        lower = contact_weights(low, depth=depth)
        upper = lower if low == high else contact_weights(high, depth=depth)
        coords = nodes([points[i] for i in ids])
        moments.extend(zip(coords, lower, upper))

    def interval(axis):
        a, b = min(p[axis] for p in points), max(p[axis] for p in points)

        def distance(origin):
            lo = sum(abs(p[axis]-origin)*l[0] for p, l, h in moments)
            hi = sum(abs(p[axis]-origin)*h[1] for p, l, h in moments)
            return lo/(len(faces)*maximum), hi/(len(faces)*minimum)

        left, right = distance(a), distance(b)
        return max(a, a+left[0], b-right[1]), min(b, a+left[1], b-right[0])

    return dict(report, centroid_m=[interval(i) for i in range(3)])


def contact_resultant(patches, *, depth):
    """Combine parallel compressive loads across triangles in the same frame.

    Each mapping supplies contact_centroid arguments except depth and adds
    spring_N_m (triangle area times uniform spring stiffness per area).
    Assume each triangle occurs once and all pressure directions agree.
    """
    rows = []
    for patch in patches:
        data = dict(patch)
        spring = _ratio(data.pop("spring_N_m"))
        if spring <= 0:
            raise ValueError("expected positive integrated stiffness in N/m")
        points = list(data["vertices_m"])
        data["vertices_m"] = [tuple(map(_ratio, p)) for p in points]
        row = contact_centroid(**data, depth=depth)
        force = tuple(spring*v for v in row["mean_m"])
        # A vanishing local lower force cannot justify dropping a patch
        # with nonzero upper force. Use its entire coordinate range.
        center = row["centroid_m"] or [(min(c), max(c)) for c in zip(*data["vertices_m"])]
        if force[1]:
            rows.append((force, center))
    if not rows:
        return dict(compression_N=(Q(0), Q(0)), centroid_m=None)
    total = tuple(sum(f[i] for f, _ in rows) for i in range(2))
    if not total[0]:
        return dict(compression_N=total, centroid_m=None)

    def endpoint(axis, side):
        # A positive weighted mean of fixed endpoint coordinates is
        # minimized by using upper weights below its value, lower above.
        # Visit each possible split in sorted order, reversing for max.
        pairs = sorted(((c[axis][side], f) for f, c in rows), reverse=bool(side))
        moment = sum(x*f[0] for x, f in pairs)
        weight = total[0]
        best = moment/weight
        for x, (lo, hi) in pairs:
            moment += x*(hi-lo)
            weight += hi-lo
            best = (max if side else min)(best, moment/weight)
        return best

    return dict(compression_N=total,
                centroid_m=[(endpoint(i, 0), endpoint(i, 1)) for i in range(3)])
