"""Conservative history on a non-overlapping material chart of a faceted surface."""
import numpy as np

from . import overlap
from ._embedding import intersections
from .contact_history import _seams


def _geometry(chart_m, xyz_m, pairs):
    n = len(pairs)
    if not n or isinstance(pairs, str) or any(not isinstance(p, str) or not p.strip() for p in pairs):
        raise ValueError("one material partner ID per facet required")
    uv = overlap._array(chart_m, (n, 3, 2), "chart_m")
    xyz = overlap._array(xyz_m, (n, 3, 3), "xyz_m")
    _, inv, area = overlap._surface(uv.reshape(-1, 2), np.arange(n*3).reshape(n, 3), 1)
    grad = inv @ (xyz[:, 1:]-xyz[:, :1])
    if np.any(np.linalg.cond(grad) > 1e8):
        raise ValueError("singular surface embedding")
    _seams(uv, xyz, 1e-12, "surface")
    if intersections(uv, xyz, 1e-12):
        raise ValueError("surface self-intersection")
    # Thin polar factor removes stretch while retaining material spin.
    u, _, v = np.linalg.svd(grad, full_matrices=False)
    axes = u @ v
    return uv, xyz, grad, area, axes, np.cross(axes[:, 0], axes[:, 1])


def _subtract(poly, clip):
    """Emit each outside strip once, passing only the inside to the next edge."""
    for j, end in enumerate(clip):
        start = clip[j-1]
        d = overlap._cross(end-start, poly-start)
        inside, outside = [], []
        for k, s in enumerate(d):
            if d[k-1]*s < 0:
                t = d[k-1]/(d[k-1]-s)
                cut = poly[k-1]+t*(poly[k]-poly[k-1])
                inside.append(cut)
                outside.append(cut)
            if s >= 0:
                inside.append(poly[k])
            if s <= 0:
                outside.append(poly[k])
        if len(outside) >= 3 and min(d) < 0:
            yield np.array(outside)
        if len(inside) < 3 or max(d) <= 0:
            return
        poly = np.array(inside)


def _remaining(tri, cutters):
    polys = [tri]
    for cutter in cutters:
        polys = [part for poly in polys for part in _subtract(poly, cutter)]
    for poly in polys:
        for k in range(2, len(poly)):
            cell = poly[[0, k-1, k]]
            a = overlap._cross(cell[1]-cell[0], cell[2]-cell[0])/2
            if a > 0:
                yield a, cell


def _validate(state, n):
    for name in ("anchor_m", "shear_Pa"):
        overlap._array(state[name], (n, 2), name)
    for name in ("pressure_Pa", "dissipated_J_m2", "enthalpy_J_m2", "slip_m"):
        data = overlap._array(state[name], (n,), name)
        if name != "enthalpy_J_m2" and min(data) < 0:
            raise ValueError("negative contact pressure, work or slip")
    if len(state["open"]) != n or any(type(flag) is not bool for flag in state["open"]):
        raise ValueError("give boolean open history")
    for i, flag in enumerate(state["open"]):
        if flag and (state["pressure_Pa"][i] or any(state["shear_Pa"][i])):
            raise ValueError("open facets must have zero traction")


def solve(reference, rebuilt, state, added_enthalpy_J_m2=None):
    """Intersect material triangles, retaining intensive data per chart area."""
    old, new = _geometry(**reference), _geometry(**rebuilt)
    a, b = old[0], new[0]
    _validate(state, len(a))
    if added_enthalpy_J_m2 is not None:
        added_enthalpy_J_m2 = overlap._array(added_enthalpy_J_m2, (len(b),), "added_enthalpy_J_m2")
    cuts = [[[] for _ in mesh] for mesh in (a, b)]
    coverage = [np.zeros(len(mesh)) for mesh in (a, b)]
    pieces = []
    for i, j in overlap._pairs(a, b.view()):
        for area, tri in overlap._clip(a[i], b[j]):
            pieces.append((i, j, area, tri))
            coverage[0][i] += area
            coverage[1][j] += area
        cuts[0][i].append(b[j])
        cuts[1][j].append(a[i])
    for side, mesh in enumerate((old, new)):
        overlap._coverage(mesh[3], coverage[side], 1e-10)
        for k, tri in enumerate(mesh[0]):
            for area, cell in _remaining(tri, cuts[side][k]):
                if area > mesh[3][k]*1e-14:
                    pieces.append((None, k, area, cell) if side else (k, None, area, cell))
                    coverage[side][k] += area
        if not np.allclose(coverage[side], mesh[3], atol=0, rtol=1e-10):
            raise ValueError("unresolved chart partition")

    ledger = {}
    archive = []
    surface = dict(chart_m=[], xyz_m=[], pairs=[])
    history = {key: [] for key in ("anchor_m", "shear_Pa", "pressure_Pa", "slip_m",
                                   "dissipated_J_m2", "enthalpy_J_m2", "open")}
    provenance = []

    def record(name, mesh, k, tri, area, row):
        uv, xyz, grad, _, axes, normals = mesh
        points = xyz[k, 0]+(tri-uv[k, 0]) @ grad[k]
        force = area*(row["pressure_Pa"]*normals[k]+row["shear_Pa"] @ axes[k])
        entry = ledger.setdefault(name, np.zeros(10))
        entry += np.r_[area, area*row["enthalpy_J_m2"], area*row["dissipated_J_m2"],
                       area*row["open"], force, np.cross(points.mean(axis=0), force)]
        return points

    for i, j, area, tri in pieces:
        kind = ("added" if i is None else "removed" if j is None else
                "common" if reference["pairs"][i] == rebuilt["pairs"][j] else "changed")
        if i is not None:
            row = {key: np.asarray(state[key][i]).tolist() for key in history}
            points = record(kind+"_old", old, i, tri, area, row)
            if kind != "common":
                archive.append(dict(source=i, pair=reference["pairs"][i], kind=kind,
                                    chart_m=tri.tolist(), xyz_m=points.tolist(), state=row))
        if j is None:
            continue
        if kind != "common":
            if i is None and added_enthalpy_J_m2 is None:
                raise ValueError("supply added_enthalpy_J_m2 for newly covered material")
            heat = float(added_enthalpy_J_m2[j]) if i is None else row["enthalpy_J_m2"]
            row = dict(anchor_m=[0., 0.], shear_Pa=[0., 0.], pressure_Pa=0.,
                       slip_m=0., dissipated_J_m2=0., enthalpy_J_m2=heat, open=True)
        points = record(kind+"_new", new, j, tri, area, row)
        surface["chart_m"].append(tri.tolist())
        surface["xyz_m"].append(points.tolist())
        surface["pairs"].append(rebuilt["pairs"][j])
        provenance.append(dict(source=i, target=j, kind=kind))
        for key in history:
            history[key].append(row[key])
    totals = {key: dict(area_m2=float(r[0]), enthalpy_J=float(r[1]), dissipated_J=float(r[2]),
                        open_m2=float(r[3]), force_N=r[4:7].tolist(), moment_Nm=r[7:].tolist())
              for key, r in ledger.items()}
    return dict(reference=surface, state=history, provenance=provenance, archive=archive,
                ledger=totals)
