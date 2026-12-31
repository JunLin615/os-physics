"""Trace through both clear polygons on reference and displaced facets."""
from collections import Counter
from itertools import combinations

import numpy as np


def _first(triangles, origin, direction, epsilon):
    a, b, c = triangles.transpose(1, 0, 2)
    u, v = b-a, c-a
    normal = np.cross(u, v)
    area = np.linalg.norm(normal, axis=1)
    if min(area) <= 0:
        raise ValueError("collapsed optical facet")
    normal /= area[:, None]
    cosine = normal @ direction
    distance = np.divide(np.sum(normal*(a-origin), axis=1), cosine,
                         out=np.zeros_like(area), where=abs(cosine)>1e-14)
    rel = origin+distance[:, None]*direction-a
    s = np.sum(np.cross(rel, v)*normal, axis=1)/area
    t = np.sum(np.cross(u, rel)*normal, axis=1)/area
    valid = (distance>epsilon) & (s>=-1e-11) & (t>=-1e-11) & (s+t<=1+1e-11)
    if not valid.any():
        return None
    i = int(np.argmin(np.where(valid, distance, np.inf)))
    ties = np.flatnonzero(valid & (abs(distance-distance[i])<=epsilon))
    return i, ties, origin+distance[i]*direction, normal[i], normal[ties]


def _bend(direction, normal, ratio):
    tangent = ratio*(direction-(direction @ normal)*normal)
    square = 1-tangent @ tangent
    if square <= 0:
        return None
    return tangent+np.copysign(np.sqrt(square), direction @ normal)*normal


def evaluate(case, motion, surfaces, *, source, origins_m, directions, index, ambient_index=1.):
    origins = np.asarray(origins_m, float)
    rays = np.asarray(directions, float)
    if (not isinstance(source, str) or not source.strip() or not 0 < index < np.inf
            or not 0 < ambient_index < np.inf or origins.ndim != 2 or not len(origins)
            or origins.shape[1] != 3 or origins.shape != rays.shape
            or not np.isfinite(origins).all() or not np.isfinite(rays).all()
            or min(rays[:, 2]) <= 0):
        raise ValueError("provide source, positive indices and paired xyz origins and +z directions")
    rays = rays/np.linalg.norm(rays, axis=1)[:, None]
    counts = Counter(tuple(sorted(f)) for cell in case["tetrahedra"] for f in combinations(cell, 3))
    clear = {tuple(sorted(f)): name for name, row in surfaces.items() for f in row["triangles"]}
    x = np.asarray(case["nodes_m"])
    d = np.asarray(motion["displacement_m"])
    mids = {tuple(sorted(e)): len(x)+i for i,e in enumerate(motion.get("mid_edges", []))}
    if mids:
        x = np.vstack((x, x[motion["mid_edges"]].mean(axis=1)))
        d = np.vstack((d, motion["mid_displacement_m"]))
    faces, labels = [], []
    for face, count in counts.items():
        if count != 1:
            continue
        if mids:
            a,b,c = face
            ab,ac,bc = [mids[e] for e in combinations(face,2)]
            faces.extend([(a,ab,ac),(b,ab,bc),(c,ac,bc),(ab,ac,bc)])
        else:
            faces.append(face)
        labels.extend([clear.get(face, "opaque")]*(4 if mids else 1))
    epsilon = np.linalg.norm(np.ptp(x,axis=0))*1e-11

    def trace(nodes):
        triangles = nodes[np.asarray(faces)]
        if max(origins[:,2]) >= min(nodes[:,2]):
            raise ValueError("launch upstream below the entire lens")
        results = []
        for origin, ray in zip(origins, rays):
            hits = []
            result = dict(hits=hits, status="transmitted")
            for side, ratio in (("back",ambient_index/index), ("front",index/ambient_index)):
                hit = _first(triangles, origin, ray, epsilon)
                if hit is None:
                    result["status"] = "miss" if not hits else "unresolved"
                    break
                i, ties, origin, normal, normals = hit
                hits.append(dict(point_m=origin.tolist(), patch=labels[i], facet=faces[i],
                                 normal=normal.tolist()))
                if any(labels[j] != side for j in ties):
                    result["status"] = "blocked_"+side
                    break
                if np.max(np.linalg.norm(np.cross(normals, normal), axis=1)) > 1e-9:
                    result["status"] = "edge_"+side
                    break
                ray = _bend(ray, normal, ratio)
                if ray is None:
                    result["status"] = "critical_or_reflected_"+side
                    break
                hits[-1]["direction"] = ray.tolist()
            if len(hits) == 2:
                result["internal_path_m"] = float(np.linalg.norm(
                    np.subtract(hits[1]["point_m"], hits[0]["point_m"])))
            results.append(result)
        return results

    return dict(source=source, frame=case["frame"], index=index, ambient_index=ambient_index,
                origins_m=origins.tolist(), directions=rays.tolist(), facets=len(faces),
                reference=trace(x), displaced=trace(x+d))
