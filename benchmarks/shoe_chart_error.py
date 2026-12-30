"""Separate shoe interpolation and moving face determinant roundoff on saved paths."""
from fractions import Fraction as Q

import numpy as np

from os_physics.monitor_bracket import _round
from .shoe_partner_common_heat import stripes
from .shoe_work_locations import controls, product


def barycentrics(vertices, points):
    """Exact projected area polynomials for a triangle and a point moving affinely in 2D."""
    if np.shape(vertices) != (2, 3, 2) or np.shape(points) != (2, 2):
        raise ValueError("two triangle and point positions in the same plane required")
    relative = [[[Q(x)-Q(y) for x, y in zip(v, p)] for v in face]
                for face, p in zip(vertices, points)]

    def cross(a, b):
        return a[0]*b[1]-a[1]*b[0]

    # Degree-two Bernstein controls on the full leg, converted to powers.
    result = []
    for j, k in ((1, 2), (2, 0), (0, 1)):
        a, b = (row[j] for row in relative)
        c, d = (row[k] for row in relative)
        u, v, w = cross(a, c), cross(a, d)+cross(b, c), cross(b, d)
        result.append([u, v-2*u, w-v+u])
    return result


def difference(first, second, interval):
    """Signed second minus first material position in metres over the entire common interval."""
    l, r = map(Q, interval)
    if not 0 <= l < r <= 1:
        raise ValueError("positive subinterval of one leg required")
    a, b, d = controls(first, l, r)
    u, v, e = controls(second, l, r)
    den = product(d, e)
    result = []
    for x, y in ((a, u), (b, v)):
        # Divide corresponding coefficients, never independent bounds
        # on the two positions. This retains exact cancellation.
        ratios = [(m-n)/z for m, n, z in zip(product(y, d), product(x, e), den)]
        result.append([_round(min(ratios), -1), _round(max(ratios))])
    return result


def inside(bary, interval):
    """Exact nonnegative-shape test on a closed interval, including interior minima."""
    l, r = map(Q, interval)
    for c, b, a in bary:
        times = [l, r]
        if a > 0 and l < -b/(2*a) < r:
            times.append(-b/(2*a))
        if min(c+t*(b+t*a) for t in times) < 0:
            return False
    return True


def rebuild(rows, motion):
    """Hold saved face, support, work and rates fixed. Rebuild only the coordinate map."""
    yz = np.asarray(motion[0]["yz_m"])
    shoe, plate = [np.array([r["partner"][key] for r in motion])
                   for key in ("shoe_xyz_m", "platen_xyz_m")]
    samples = {}
    for face, weights, _ in stripes(motion[0], 2, (1e-5, 2e-5, 3e-5)):
        key = tuple(weights @ yz[face])
        if key in samples:
            raise ValueError("ambiguous material point")
        selected = shoe[:, face]
        # Retain the production multiplication order in the intermediate path.
        rounded = (weights @ selected)[:, 1:]
        exact = [[sum(Q(w)*Q(x) for w, x in zip(weights, axis))
                  for axis in frame[:, 1:].T] for frame in selected]
        samples[key] = rounded, exact

    paths, ledger = [], []
    for row in rows:
        j, indices = row["source_bin"], row["nodes"]
        rounded, exact = samples[tuple(row["shoe_yz_m"])]
        vertices = plate[j:j+2, indices, 1:]
        mid, end = [dict(row, bary=barycentrics(vertices, points[j:j+2]))
                    for points in (rounded, exact)]
        interval = row["fraction"]
        ledger.append(dict(piece=row["piece"], inside_exact_face=inside(end["bary"], interval),
                           determinant_yz_m=difference(row, mid, interval),
                           interpolation_yz_m=difference(mid, end, interval),
                           total_yz_m=difference(row, end, interval)))
        paths.append(end)
    return paths, ledger
