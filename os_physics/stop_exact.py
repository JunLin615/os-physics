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
    result = _integrate((_controls(p),), _vector(arm_m, 3), area, k, depth, 0, (Q(1), Q(1)))
    return dict(zip(("active_area_m2", "compression_N", "moment_Nm"), result))


def _controls(p):
    return p[:3]+tuple(2*x-(p[i]+p[j])/2 for x, (i,j) in zip(p[3:], _PAIRS[3:]))


def _bisect(rows):
    """Half-time restriction by de Casteljau on each spatial control."""
    left, right = [], []
    while rows:
        left.append(rows[0])
        right.append(rows[-1])
        rows = [tuple((a+b)/2 for a,b in zip(x,y)) for x,y in zip(rows,rows[1:])]
    return tuple(left), tuple(reversed(right))


def _integrate(rows, arms, measure, k, spatial, temporal, gains):
    size, force, moment = [[Q(), Q()] for _ in range(3)]
    cells = [(rows, arms, measure, spatial, temporal, gains)]
    while cells:
        rows, arms, a, ds, dt, (g0,g1) = cells.pop()
        if max(map(max,rows)) <= 0:
            continue
        full = min(map(min,rows)) >= 0
        if not full and (ds or dt):
            dv = max(max(col)-min(col) for col in zip(*rows)) if dt else 0
            dx = max(max(row)-min(row) for row in rows) if ds else 0
            if dv > dx:
                first, second = _bisect(rows)
                middle = (g0+g1)/2
                cells.append((first,arms,a/2,ds,dt-1,(g0,middle)))
                cells.append((second,arms,a/2,ds,dt-1,(middle,g1)))
                continue
            if dx:
                for parts in zip(*(_parts(row,arms) for row in rows)):
                    cells.append((tuple(row for row,_ in parts),parts[0][1],a/4,ds-1,dt,(g0,g1)))
                continue
        # A time Bernstein basis integrates to 1/n; its centroid is (i+1)/(n+1).
        n = len(rows)
        weights = [((n-i)*g0+(i+1)*g1)/(n*(n+1)) for i in range(n)]
        b = tuple(_dot(weights,col) for col in zip(*rows))
        signed = a*k*sum(b)/6
        upper = a*k*sum(w*sum(max(x,0) for x in row) for w,row in zip(weights,rows))/6
        lower = max(Q(), signed)
        size[0] += a if full else 0
        size[1] += a
        force[0] += lower
        force[1] += upper
        # Spatial Bernstein centroid weights are (1+exponent_j)/5.
        raw = a*k*sum(x*(sum(arms)+arms[i]+arms[j])
                      for x, (i,j) in zip(b, _PAIRS))/30
        extra = [r*d for r in (min(arms), max(arms)) for d in (lower-signed, upper-signed)]
        moment[0] += raw+min(extra)
        moment[1] += raw+max(extra)
    return tuple(size), tuple(force), tuple(moment)


def exposure(area_m2, duration_s, start_m, end_m, stiffness_N_m3, arm_m=(0,0,0), *,
             velocities_m_s=None, gain=(1,1), depth=3, time_depth=5):
    """One prescribed P2 face over a linear or cubic Hermite time interval.

    Supply two rows of six endpoint velocities for a cubic. Linear gain
    weights the impulse and moment, leaving active area-time unweighted.
    """
    area, h, k = map(_number, (area_m2,duration_s,stiffness_N_m3))
    if min(area,h,k) <= 0 or any(type(d) is not int or d < 0 for d in (depth,time_depth)):
        raise ValueError("positive area, duration and stiffness, nonnegative integer depths required")
    weights = _vector(gain,2)
    if min(weights) < 0:
        raise ValueError("exposure gain must be nonnegative")
    start, end = _vector(start_m,6), _vector(end_m,6)
    rows = [start,end]
    if velocities_m_s is not None:
        u,v = (_vector(row,6) for row in velocities_m_s)
        rows = [start, tuple(x+h*y/3 for x,y in zip(start,u)),
                tuple(x-h*y/3 for x,y in zip(end,v)), end]
    result = _integrate(tuple(map(_controls,rows)), _vector(arm_m,3), area*h, k, depth,time_depth,weights)
    return dict(zip(("active_area_time_m2_s","weighted_impulse_N_s","weighted_moment_N_m_s"),result))
