"""Postprocess a named unilateral stop on the final, undeformed reference mesh."""
from fractions import Fraction as Q
from itertools import combinations
from math import inf, isfinite, nextafter

import numpy as np

from .contact_range import contact_envelope, contact_resultant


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

    result = contact_resultant(_patches(stop, coordinates, motion, normal, radii), depth=depth)
    center = result["centroid_m"]
    return dict(depth=depth, normal=normal, **radii,
                compression_N=outward(result["compression_N"]),
                centroid_m=None if center is None else [outward(pair) for pair in center])


def outward(pair):
    return [nextafter(float(v), direction) if v else 0.
            for v, direction in zip(pair, (-inf, inf))]


def _patches(stop, coordinates, motion, normal, radii):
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

    return list(map(patch, stop["faces"]))


def _average(first, last, panels, depth):
    """Convex positive-part bounds for linear interpolation of a P2 trace."""
    def value(index):
        t = Q(index, 2*panels)
        trace = [(1-t)*x+t*y for x, y in zip(first["approach_m"], last["approach_m"])]
        return contact_envelope(trace, first["gap_m"], depth=depth,
                                node_error_m=first["node_error_m"],
                                gap_error_m=first["gap_error_m"])["mean_m"]

    low = Q(0)
    high = value(0)[1]/2
    for j in range(1, panels+1):
        low += value(2*j-1)[0]
        high += value(2*j)[1]*(Q(1, 2) if j == panels else 1)
    return [first["spring_N_m"]*x/panels for x in (low, high)]


def impulse(stop, coordinates, fields, final, panels, center=False):
    """Do not bridge missing thermal snapshots or infer unrecorded mechanics."""
    if type(panels) is not int or panels < 1 or "snapshots" not in fields:
        raise ValueError("use positive integer time_panels and request thermal snapshots")
    if type(center) is not bool:
        raise ValueError("impulse_center must be boolean")
    if center:
        from ._impulse_center import average_weights, centroid

        def display(weights, force):
            point = centroid(weights, force)
            return None if point is None else [outward(pair) for pair in point]

        weights = {}
    radii = {k: final[k] for k in ("node_error_m", "gap_error_m")}
    times = fields["times_s"]
    saved = {row["index"]: row["structure"] for row in fields["snapshots"]}
    missing, rows = [], []
    total = [Q(0), Q(0)]
    previous = None
    for i, time in enumerate(times):
        current = (_patches(stop, coordinates, saved[i], final["normal"], radii)
                   if i in saved else None)
        if i and current is not None and previous is not None:
            dt = Q(time)-Q(times[i-1])
            forces = [_average(a, b, panels, final["depth"]) for a, b in zip(previous, current)]
            bounds = [sum(column)*dt for column in zip(*forces)]
            total = [a+b for a, b in zip(total, bounds)]
            rows.append(dict(indices=[i-1, i], window_s=[times[i-1], time], impulse_N_s=outward(bounds)))
            if center:
                local = {}
                for a, b in zip(previous, current, strict=True):
                    pairs = average_weights(a, b, panels, final["depth"])
                    for xyz, pair in zip(a["vertices_m"], pairs, strict=True):
                        for table in (local, weights):
                            target = table.setdefault(tuple(xyz), [Q(0), Q(0)])
                            for side in range(2):
                                target[side] += dt*pair[side]
                rows[-1]["impulse_center_m"] = display(local, bounds)
        elif i:
            missing.append([i-1, i])
        previous = current
    result = dict(time_panels=panels, intervals=rows, missing_indices=missing,
                  impulse_N_s=None if missing else outward(total))
    if center:
        result["impulse_center_m"] = None if missing else display(weights, total)
    return result
