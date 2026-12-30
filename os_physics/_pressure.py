"""Postprocess a named unilateral stop on the final, undeformed reference mesh."""
from fractions import Fraction as Q
from itertools import combinations
from math import inf, isfinite, nextafter

import numpy as np

from .contact_range import contact_resultant


def check(stop, coordinates, motion, settings):
    if ("gap_m" not in stop or not isinstance(settings, dict)
            or set(settings)-{"depth", "node_error_m", "gap_error_m"} or "depth" not in settings):
        raise ValueError("pressure check needs a unilateral stop and subdivision depth")
    depth = settings["depth"]
    radii = {name: settings.get(name, 0.) for name in ("node_error_m", "gap_error_m")}
    if (type(depth) is not int or depth < 0 or
            any(type(x) not in (int, float) or not isfinite(x) or x < 0 for x in radii.values())):
        raise ValueError("provide nonnegative depth and finite nonnegative pressure check radii")
    n = np.asarray(stop["normal"], float)
    normal = (n/np.linalg.norm(n)).tolist()

    def project(u):
        return sum(Q(v)*Q(w) for v, w in zip(normal, u))

    mid = {tuple(sorted(edge)): project(u) for edge, u in
           zip(motion.get("mid_edges", ()), motion.get("mid_displacement_m", ()))}

    def patch(face):
        ids = sorted(face)
        points = coordinates[ids]
        a, b, c = points
        area = float(np.linalg.norm(np.cross(b-a, c-a))/2)
        values = [project(motion["displacement_m"][i]) for i in ids]
        if mid:
            edges = [mid[pair] for pair in combinations(ids, 2)]
        else:
            edges = [(x+y)/2 for x, y in combinations(values, 2)]
        return dict(vertices_m=points.tolist(), approach_m=values+edges, gap_m=stop["gap_m"],
                    spring_N_m=Q(area)*Q(stop["stiffness_N_m3"]), **radii)

    result = contact_resultant(map(patch, stop["faces"]), depth=depth)
    def outward(pair):
        return [nextafter(float(v), direction) if v else 0.
                for v, direction in zip(pair, (-inf, inf))]

    center = result["centroid_m"]
    return dict(depth=depth, normal=normal, **radii,
                compression_N=outward(result["compression_N"]),
                centroid_m=None if center is None else [outward(pair) for pair in center])
