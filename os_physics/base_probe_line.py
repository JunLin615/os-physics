"""Uniform line observations of piecewise-linear exterior motion."""
import numpy as np

from .frame import _array


def _panels(points, normal, tolerance, nodes, faces):
    """Clip orthogonal triangle projections against a line in the probe plane."""
    distances = (nodes-points[0]) @ normal
    selected = np.abs(distances) <= tolerance
    for index, face in enumerate(faces):
        if not selected[list(face)].all():
            continue
        a, b, c = nodes[list(face)]
        area = np.cross(b-a, c-a) @ normal
        if not area:
            continue
        start, stop = 0., 1.
        sides = []
        for i in range(3):
            j, k = face[i-2], face[i-1]
            # Order each edge identically on both adjacent triangles, so
            # they use the same clipping knot even with rounded coordinates.
            p, q = nodes[sorted((j, k))]
            side = np.cross(q-p, points-p) @ normal
            if (j < k) != (area > 0):
                side = -side
            left, right = side
            if max(left, right) < 0:
                break
            if left < 0:
                start = max(start, left/(left-right))
            if right < 0:
                stop = min(stop, left/(left-right))
            sides.append(side)
        else:
            if start < stop:
                yield start, stop, index, np.asarray(face), np.array(sides)


def line_probe(line_m, normal, tolerance_m, nodes_m, faces):
    """Return one nodal functional only if every open panel has unique coverage."""
    points = _array(line_m, (2, 3), "line_m")
    normal = _array(normal, (3,), "normal")
    tolerance = float(_array(tolerance_m, (), "tolerance_m"))
    if tolerance < 0 or not np.isclose(np.linalg.norm(normal), 1., rtol=0., atol=1.e-12):
        raise ValueError("line probe needs nonnegative tolerance and unit plane normal")
    delta = points[1]-points[0]
    length = np.linalg.norm(delta)
    if not 0 < length < np.inf or abs(delta @ normal) > length*1.e-12:
        raise ValueError("line probe needs distinct endpoints in the probe plane")
    nodes = np.asarray(nodes_m, float)
    panels = list(_panels(points, normal, tolerance, nodes, faces))
    cuts = sorted({0., 1.}.union(*(row[:2] for row in panels)))
    weights = np.zeros(len(nodes))
    missing, ambiguous, pieces = [], [], []
    for a, b in zip(cuts[:-1], cuts[1:], strict=True):
        options = []
        for left, right, index, face, sides in panels:
            if left > a or right < b:
                continue
            # The midpoint gives the exact integral of a linear trace.
            mid = (a+b)/2
            bary = np.maximum(sides @ [1-mid, mid], 0.)
            if not 0 < bary.sum() < np.inf:
                raise ArithmeticError("ill-conditioned line projection")
            bary /= bary.sum()
            options.append((index, face, bary))
        if not options:
            missing.append([a, b])
            continue
        _, ids, local = options[0]
        support = set(ids[local > 0])
        if any(set(face[w > 0]) != support for _, face, w in options[1:]):
            ambiguous.append([a, b])
            continue
        weights[ids] += (b-a)*local
        pieces.append(dict(interval=[a, b], triangles=[index for index, _, _ in options]))
    coverage = dict(length_m=float(length), missing=missing, ambiguous=ambiguous, pieces=pieces)
    candidates = []
    if not missing and not ambiguous:
        ids, = np.nonzero(weights)
        candidates.append(dict(vertices=ids.tolist(), weights=weights[ids].tolist()))
    return dict(line_m=points.tolist(), normal=normal.tolist(), coverage=coverage,
                candidates=candidates)
