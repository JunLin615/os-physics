"""Consistent P1 thermal loads from Photonics voxelheat cubes."""
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.spatial import ConvexHull, QhullError

_CUBE = np.column_stack((np.vstack((np.eye(3), -np.eye(3))), np.full(6, .5)))


@lru_cache(None)
def _triples(n):
    return np.array(list(combinations(range(n), 3)))


def _integrate(planes, *, quadratic=False):
    """Half spaces A x + b >= 0 in cell coordinates. Return volume and moment."""
    planes = np.vstack((_CUBE, *planes))
    a, b = planes[:, :3], planes[:, 3]
    scale = np.linalg.norm(a, axis=1)
    a, b = a / scale[:, None], b / scale
    triples = _triples(len(a))
    ids = triples[abs(np.linalg.det(a[triples])) > 1e-13]
    vertices = np.linalg.solve(a[ids], -b[ids, None])[..., 0]
    vertices = vertices[(vertices @ a.T + b >= -2e-12).all(axis=1)]
    if len(vertices) < 4 or np.linalg.matrix_rank(vertices - vertices[0], tol=1e-11) < 3:
        return (0., np.zeros(3), None) if quadratic else (0., np.zeros(3))
    try:
        faces = ConvexHull(vertices).simplices
    except QhullError as exc:
        raise ValueError("unresolved voxel intersection, check geometry scale") from exc
    center = vertices.mean(axis=0)
    triangles = vertices[faces]
    weights = abs(np.linalg.det(triangles - center))/6
    moment = weights @ ((triangles.sum(axis=1) + center)/4)
    if quadratic:
        # Homogeneous second moment on each center-to-face tetrahedron.
        points = np.ones((len(weights), 4, 4))
        points[:, :3, :3] = triangles
        points[:, 3, :3] = center
        gram = points.transpose(0, 2, 1) @ ((np.eye(4)+1)/20) @ points
        return weights.sum(), moment, np.einsum("i,ijk->jk", weights, gram)
    return weights.sum(), moment


def _optical(spec, result):
    """Reconstruct the sender ledger, cross-checking W against nm²."""
    optical = result["optical"]
    solver = spec["device"].get("task", "voxel")
    if (solver not in ("voxel", "voxeliter") or optical["solver"] != solver
            or (solver == "voxeliter" and optical["status"] != "converged")):
        raise ValueError("check optical solver and iterative convergence")
    info = result["diagnostics"]
    tolerance = spec.get("balance_rtol", 1e-8)
    absorption = result["volume"]["total_W"]
    extinction, scattering = result["extinction_W"], result["scattering_W"]
    intensity = spec["irradiance_W_m2"]
    if (min(extinction, scattering, absorption, tolerance, intensity) < 0
            or tolerance != info["balance_rtol"] or (intensity == 0 and extinction != 0)):
        raise ValueError("check irradiance, optical powers and balance_rtol")
    error = extinction - scattering - absorption
    scale = max(extinction, scattering + absorption)
    rounding = 32*np.finfo(float).eps*scale
    if (abs(error) > tolerance*scale + rounding
            or abs(error-result["balance_error_W"]) > rounding
            or abs(error-intensity*1e-18*info["balance_error_nm2"]) > rounding
            or max(abs(result["mapping_error_W"]), abs(result["density_error_W"]))
            > 1e-10*absorption):
        raise ValueError("check extinction, scattering and absorption balance")
    return dict(solver=solver, balance_error_W=error, balance_rtol=tolerance,
                irradiance_W_m2=intensity, status=result["status"])


def _source(calculation, frame):
    result = calculation["result"]
    if calculation["input"]["task"] != "voxelheat" or result["status"] not in (
            "volume_only", "projected"):
        raise ValueError("need resolved Photonics voxelheat calculation")
    v = result["volume"]
    spec = calculation["input"]
    device = spec["device"]
    if (frame != "bench" or v["frame"] != frame or not isinstance(v["source"], str)
            or not v["source"].strip() or v["source"] != spec["source"]):
        raise ValueError("require shared bench frame and voxel provenance")
    p, edge, w, density = (np.asarray(v[k], float) for k in
                           ("points_m", "edges_m", "power_W", "density_W_m3"))
    ijk = np.asarray(v["ijk"])
    volume = float(v["cell_volume_m3"])
    if not 0 < volume < np.inf or edge.shape != (3, 3):
        raise ValueError("need three full edges_m and positive cell_volume_m3")
    pitch = np.cbrt(volume)
    if np.linalg.det(edge/pitch) <= 0 or not np.allclose(
            (edge/pitch) @ (edge/pitch).T, np.eye(3), atol=1e-11, rtol=1e-11):
        raise ValueError("edges_m must form right-handed cubes of cell_volume_m3")
    if (p.ndim != 2 or not len(p) or p.shape != (len(p), 3) or ijk.shape != p.shape
            or ijk.dtype.kind not in "iu" or len(np.unique(ijk, axis=0)) != len(p)
            or np.max(abs(p-p[0] - (ijk.astype(float)-ijk[0]) @ edge)) > pitch*1e-8):
        raise ValueError("check voxel lattice, distinct ijk and points_m or recenter origin")
    pitch_m = device["pitch_nm"]*1e-9
    axes = np.asarray(spec["axes_bench"], float)
    origin = np.asarray(spec["origin_m"], float)
    local = np.asarray(device.get("origin_nm", [0, 0, 0]), float)
    if (pitch_m <= 0 or axes.shape != (3, 3) or origin.shape != (3,) or local.shape != (3,)
            or not np.array_equal(ijk, [cell["ijk"] for cell in device["cells"]])
            or np.max(abs(edge - pitch_m*axes)) > pitch*1e-10
            or np.max(abs(p-origin-(local*1e-9 + ijk*pitch_m) @ axes)) > pitch*1e-8):
        raise ValueError("voxel input and output geometry disagree")
    if (w.shape != (len(p),) or density.shape != w.shape or np.any(w < 0)
            or np.any(density < 0) or not np.allclose(w, density*volume, rtol=1e-10, atol=0)
            or not np.isclose(w.sum(), v["total_W"], rtol=1e-10, atol=0)):
        raise ValueError("check voxel power_W, density_W_m3 and total_W")
    centroid = v["centroid_m"]
    if w.sum() > 0:
        if np.shape(centroid) != (3,) or np.max(abs(
                (np.array(centroid)-p[0]) - (w/w.sum()) @ (p-p[0]))) > pitch*1e-8:
            raise ValueError("inconsistent voxel centroid_m")
    elif centroid is not None:
        raise ValueError("zero power requires null centroid_m")
    return v, p, edge, w, _optical(spec, result)


def solve(calculation, mesh_frame, nodes_m, tetrahedra):
    v, points, edge, watts, audit = _source(calculation, mesh_frame)
    x, cells = np.asarray(nodes_m, float), np.asarray(tetrahedra)
    if (x.ndim != 2 or x.shape[1] != 3 or not len(cells) or cells.shape != (len(cells), 4)
            or cells.dtype.kind not in "iu" or cells.min() < 0 or cells.max() >= len(x)):
        raise ValueError("need xyz nodes_m and four valid indices per tetrahedron")
    inv = np.linalg.inv(edge)
    corners = (x[cells]-points[0]) @ inv
    low, high = corners.min(axis=1), corners.max(axis=1)
    basis = corners[:, 1:] - corners[:, :1]
    if np.any(np.linalg.cond(basis) > 1e10):
        raise ValueError("degenerate or ill-conditioned receiver tetrahedron")
    gradients = np.linalg.inv(basis)
    loads = np.zeros(len(x))
    coverage = np.zeros(len(points))
    moment = np.zeros(3)
    for i, (center, power) in enumerate(zip(points, watts)):
        r = (center-points[0]) @ inv
        active = []
        candidates = np.flatnonzero(((low < r+.5) & (high > r-.5)).all(axis=1))
        for j in candidates:
            # Each barycentric coordinate is affine and must be nonnegative.
            g = gradients[j]
            rest = np.column_stack((g.T, (r-corners[j, 0]) @ g))
            shape = np.vstack(([0, 0, 0, 1]-rest.sum(axis=0), rest))
            fraction, first = _integrate([shape])
            if not fraction:
                continue
            for k, previous in active:
                if np.any(np.minimum(high[k], high[j]) <= np.maximum(low[k], low[j])):
                    continue
                if _integrate([previous, shape])[0] > 1e-10:
                    raise ValueError(f"overlapping receiver tetrahedra {k}, {j} in voxel {i}")
            active.append((j, shape))
            coverage[i] += fraction
            moment += power * ((center-points[0])*fraction + first @ edge)
            loads[cells[j]] += power * (shape @ np.r_[first, fraction])
    if np.any(coverage > 1+1e-9) or np.any(loads < -1e-10*watts.sum()):
        raise ValueError("unresolved intersection, check mesh and coordinate precision")
    covered = float(watts @ coverage)
    total = float(watts.sum())
    mapped = float(loads.sum())
    origin = points[0]
    source = watts @ (points-origin)
    nodal = loads @ (x-origin)
    return dict(optical_audit=audit, frame=mesh_frame, source=v["source"], coverage=coverage.tolist(),
                uncovered_indices=np.flatnonzero(coverage < 1-1e-9).tolist(),
                total_W=total, covered_W=covered, unmapped_W=total-covered,
                nodal_power_W=loads.tolist(), mapped_W=mapped, power_error_W=mapped-covered,
                source_moment_W_m=(source+origin*total).tolist(),
                covered_moment_W_m=(moment+origin*covered).tolist(),
                moment_error_W_m=(nodal-moment+origin*(mapped-covered)).tolist(),
                mapped_centroid_m=(origin+nodal/mapped).tolist() if mapped else None)
