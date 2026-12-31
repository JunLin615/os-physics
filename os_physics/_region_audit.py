"""Bidirectional P1 material coverage in the registered frame."""
import numpy as np

from .voxel import _integrate


def _common(left, right):
    # Clip in the reference tetrahedron's unit bounding cube.
    lower, upper = right.min(axis=1), right.max(axis=1)
    volume = 0.
    for a in left:
        candidates = ((lower < a.max(axis=0)) & (upper > a.min(axis=0))).all(axis=1)
        size = np.ptp(a, axis=0)
        center = a.min(axis=0)+size/2

        def planes(tet):
            vertices = np.column_stack(((tet-center)/size, np.ones(4)))
            return np.linalg.inv(vertices).T

        first = planes(a)
        for b in right[candidates]:
            volume += _integrate([first, planes(b)])[0]*np.prod(size)
    return float(volume)


def audit(meshes, cases, tolerance, body=None):
    groups = {}
    for side, mesh in meshes.items():
        points = np.asarray(mesh["nodes_m"])[mesh["tetrahedra"]]
        names = np.asarray(mesh["cell_regions"])
        for name in sorted(set(names.tolist())):
            groups.setdefault(name, {})[side] = points[names == name]
    rows = {}
    for name, sides in groups.items():
        row = rows[name] = dict(within=False)
        for side, cells in sides.items():
            case = cases[side]
            g = np.asarray(case.get("gravity_m_s2", [0, 0, 0]), float)
            material = case["materials"].get(name)
            rho = (material or {}).get("rho_kg_m3")
            dv = abs(np.linalg.det(cells[:, 1:]-cells[:, :1]))/6
            volume = float(dv.sum())
            mass = None if rho is None else volume*rho
            row[side] = dict(volume_m3=volume, centroid_m=(dv @ cells.mean(axis=1)/volume).tolist(),
                             material=material, mass_kg=mass, gravity_m_s2=g.tolist(),
                             weight_N=None if mass is None else (mass*g).tolist())
        if len(sides) != 2:
            row["reason"] = "missing region"
            continue
        left, right = sides["reference"], sides["rebuilt"]
        a, b = row["reference"], row["rebuilt"]
        common = a["volume_m3"] if np.array_equal(left, right) else _common(left, right)
        errors = [abs(common/item["volume_m3"]-1) for item in (a, b)]
        row.update(common_m3=common, relative_errors=errors,
                   within=max(errors) <= tolerance and all(
                       x["material"] is not None and (x["mass_kg"] is not None or not any(x["gravity_m_s2"]))
                       for x in (a, b)))
        if body is None:
            row["within"] &= a["material"] == b["material"] and a["gravity_m_s2"] == b["gravity_m_s2"]
    return rows
