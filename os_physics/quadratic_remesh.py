"""Continue a planar P2 contact assembly on a new affine tetrahedral mesh."""
from copy import deepcopy
from itertools import combinations

import numpy as np


def _mesh(solid):
    x = np.asarray(solid["nodes_m"], float)
    cells = np.asarray(solid["tetrahedra"])
    edges = sorted({tuple(sorted(e)) for c in cells for e in combinations(c, 2)})
    edge_id = {edge:i for i,edge in enumerate(edges, len(x))}
    dofs = np.array([[*c, *(edge_id[tuple(sorted(e))] for e in combinations(c, 2))] for c in cells])
    xyz = np.vstack((x, x[np.asarray(edges)].mean(axis=1)))
    volume = np.linalg.det(x[cells[:,1:]]-x[cells[:,:1]])/6
    if min(volume) <= 0 or len(np.unique(dofs)) != len(xyz):
        raise ValueError("need positive cells and no unused nodes")
    groups = {}
    seen = set()
    for material in set(solid["material_ids"]):
        mask = np.asarray(solid["material_ids"]) == material
        ids = dofs[mask]
        if seen.intersection(ids.ravel()):
            raise ValueError("use separate material IDs and nodes for separate bodies")
        seen.update(ids.ravel())
        groups[material] = ids, volume[mask]
    return xyz, groups, np.asarray(edges).tolist()


def _sample(x, cells, values, points):
    # Search in material coordinates, so coincident interfaces never mix.
    pending = np.ones(len(points), bool)
    out = np.empty(len(points))
    for cell in cells:
        vertices = x[cell[:4]]
        ids = np.flatnonzero(pending)
        if not len(ids):
            break
        b = (points[ids]-vertices[0]) @ np.linalg.inv(vertices[1:]-vertices[0])
        basis = np.column_stack((1-b.sum(axis=1),b))
        inside = basis.min(axis=1) >= -1e-10
        a = basis[inside]
        weights = np.column_stack((a*(2*a-1), *(4*a[:,i]*a[:,j] for i,j in combinations(range(4),2))))
        out[ids[inside]] = weights @ values[cell]
        pending[ids[inside]] = False
    if pending.any():
        raise ValueError("uncovered P2 material points")
    return out


def _energy(cells, volume, delta):
    vals = delta[cells]
    return volume @ (vals[:,4:].sum(axis=1)/5-vals[:,:4].sum(axis=1)/20)


def transfer(previous, result, rebuilt):
    """Return a restart case and per-material sensible heat ledger for a local clock."""
    old, new = previous["structure"], rebuilt["structure"]
    before, after = previous["thermal"], rebuilt["thermal"]

    def laws(case):
        return [{k:v for k,v in p.items() if k not in ("faces","other","nonmatching","interior_level")}
                for p in case["patches"]]

    if (old.get("order") != 2 or new.get("order") != 2 or old["frame"] != new["frame"]
            or old["materials"] != new["materials"] or laws(previous) != laws(rebuilt)
            or before["reference_K"] != after["reference_K"]
            or before["capacity_J_m3K"] != after["capacity_J_m3K"]
            or "contact_state" in rebuilt or rebuilt.get("slip_rule","endpoint") != "endpoint"):
        raise ValueError("use unchanged frame, materials and ordered P2 endpoint pair laws")
    x, groups, edges = _mesh(old)
    y, target, _ = _mesh(new)
    if (result["frame"] != old["frame"] or result["mid_edges"] != edges
            or groups.keys() != target.keys() or result["times_s"] != before["times_s"]):
        raise ValueError("check source mesh, material labels and clock")
    from ._quadratic_contact import interfaces
    index, area, normal, _, _, _, points, *_ = interfaces(
        x[:len(old["nodes_m"])], old["tetrahedra"], list(map(tuple, edges)),
        previous["patches"], old["frame"])
    for key, actual in zip(("patch_index","weight_m2","normal","sample_m"), (index,area,normal,points)):
        if not np.array_equal(result[key], actual):
            raise ValueError("source contact samples changed")
    row = result["history"][-1]
    ref = before["reference_K"]
    values = np.r_[row["temperature_K"], row["mid_temperature_K"]]-ref
    delta = np.empty(len(y))
    ledger = []
    for mat, (cells, vol) in groups.items():
        dst, volume = target[mat]
        if not np.isclose(vol.sum(), volume.sum(), rtol=1e-10, atol=0):
            raise ValueError("material volume changed")
        ids = np.unique(dst)
        delta[ids] = _sample(x, cells, values, y[ids])
        total = _energy(cells, vol, values)
        shift = (total-_energy(dst, volume, delta))/volume.sum()
        delta[ids] += shift
        cap = before["capacity_J_m3K"][mat]
        ledger.append(dict(material=int(mat), correction_K=float(shift), before_J=float(cap*total),
                           after_J=float(cap*_energy(dst,volume,delta))))
    temp = ref+delta
    if not np.isfinite(temp).all() or min(temp) <= 0:
        raise ValueError("invalid transferred temperature")
    case = deepcopy(rebuilt)
    split = len(new["nodes_m"])
    case["thermal"].update(initial_K=temp[:split].tolist(), initial_mid_K=temp[split:].tolist())
    state = {k:result[k] for k in ("frame","normal","patch_index","sample_m","weight_m2")}
    state.update({k:row[k] for k in ("anchor_m","pressure_Pa","shear_Pa")})
    state["cumulative_J"] = [p["cumulative_slip_work_J"] for p in row["resultants"]]
    case["contact_state"] = state
    return dict(case=case, materials=ledger, previous_end_s=row["time_s"])
