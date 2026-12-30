"""Exact rational diagnostics for unilateral readout on a given P2 trace."""
from fractions import Fraction as Q

from .elastic_roundoff import _dot, _number


def _vector(values, n):
    row = tuple(map(_number, values))
    if len(row) != n:
        raise ValueError(f"expected {n} entries")
    return row


def project(displacement_m, normal, gap_m):
    """Signed penetration at vertices then edges 01,12,20. No normal rescaling."""
    direction = _vector(normal, 3)
    if _dot(direction, direction) != 1:
        raise ValueError("supply an exactly unit normal")
    gaps = _vector(gap_m, 6)
    return tuple(_dot(_vector(v, 3), direction)-g
                 for v, g in zip(displacement_m, gaps, strict=True))


_PAIRS = ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0))
_CHILDREN = ((0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5))


def _parts(b, arms):
    # Restrict the symmetric bilinear form to vertices and edge midpoints.
    matrix = [[None]*3 for _ in range(3)]
    for (i, j), value in zip(_PAIRS, b):
        matrix[i][j] = matrix[j][i] = value
    points = [(arms[i]+arms[j])/2 for i, j in _PAIRS]
    for indices in _CHILDREN:
        def value(i, j):
            a, c = _PAIRS[indices[i]]
            d, e = _PAIRS[indices[j]]
            return (matrix[a][d]+matrix[c][d]+matrix[a][e]+matrix[c][e])/4
        yield tuple(value(i, j) for i, j in _PAIRS), tuple(points[i] for i in indices)


def readout(area_m2, penetration_m, stiffness_N_m3, arm_m=(0, 0, 0), *, depth=4):
    """Bound active area, compression and an affine signed pressure moment.

    Return pairs of Fractions. Supply one lever arm at each vertex in the
    chosen sign convention. A zero patch exerts no force and is inactive.
    """
    p = _vector(penetration_m, 6)
    area, k = map(_number, (area_m2, stiffness_N_m3))
    if area <= 0 or k <= 0 or type(depth) is not int or depth < 0:
        raise ValueError("positive area and stiffness, nonnegative integer depth required")
    controls = p[:3]+tuple(2*x-(p[i]+p[j])/2 for x, (i,j) in zip(p[3:], _PAIRS[3:]))
    size, force, moment = [[Q(), Q()] for _ in range(3)]
    cells = [(controls, _vector(arm_m, 3), area, depth)]
    while cells:
        b, arms, a, remaining = cells.pop()
        if max(b) <= 0:
            continue
        full = min(b) >= 0
        if not full and remaining:
            cells.extend((child, h, a/4, remaining-1) for child, h in _parts(b, arms))
            continue
        # Each quadratic Bernstein basis has mean 1/6. Multiplication
        # by barycentric coordinate j weights it by (1+exponent_j)/5.
        signed = a*k*sum(b)/6
        upper = a*k*sum(max(x, 0) for x in b)/6
        lower = max(Q(), signed)
        size[0] += a if full else 0
        size[1] += a
        force[0] += lower
        force[1] += upper
        raw = a*k*sum(x*(sum(arms)+arms[i]+arms[j])
                      for x, (i,j) in zip(b, _PAIRS))/30
        # max(p,0) = p + max(-p,0). The added nonnegative weight
        # has total mass between lower-signed and upper-signed.
        extra = [r*d for r in (min(arms), max(arms)) for d in (lower-signed, upper-signed)]
        moment[0] += raw+min(extra)
        moment[1] += raw+max(extra)
    return dict(active_area_m2=tuple(size), compression_N=tuple(force), moment_Nm=tuple(moment))
