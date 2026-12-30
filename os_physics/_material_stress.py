"""One-sided thermal stress at fixed, undeformed material coordinates."""
from fractions import Fraction as Q
from itertools import combinations

import numpy as np

from . import solid
from ._thermal_extrema import _invariants, _isotropic_vm


def _bary(nodes, point):
    """Cramer's rule with the represented coordinates as exact rationals."""
    base, *vertices = [tuple(map(Q, p)) for p in nodes]
    a, b, c, d = [tuple(x-y for x, y in zip(row, base)) for row in (*vertices, point)]

    def det(x, y, z):
        return sum(x[i]*(y[i-2]*z[i-1]-y[i-1]*z[i-2]) for i in range(3))

    volume = det(a, b, c)
    if not volume:
        raise ValueError("degenerate material cell")
    rest = det(d, b, c)/volume, det(a, d, c)/volume, det(a, b, d)/volume
    return (1-sum(rest), *rest)


def _evaluate(nodes, ids, options, j, u, mids, weights, temperature):
    material = dict(options["materials"][options["material_ids"][j]])
    alpha, _ = solid._expansion(material)
    _, B, D, _, _ = solid._element(nodes, **material)
    disp = u[ids]
    if mids:
        grad = B[:3].reshape(3, 4, 3).diagonal(axis1=0, axis2=2)
        B = solid._quadratic_B(grad, np.asarray(weights, float))
        disp = np.vstack((disp, [mids[tuple(sorted(pair))] for pair in combinations(ids, 2)]))
    strain = B @ disp.ravel()
    stress = D @ (strain-temperature*alpha)
    return stress, strain, D, alpha, material


def sample(source, target, rise, options, fields, specs):
    if not isinstance(specs, dict) or not specs:
        raise ValueError("expected named stress points")
    sc = np.asarray(source["tetrahedra"])
    sx = np.asarray(source["nodes_m"])[sc]
    lo, hi = sx.min(axis=1), sx.max(axis=1)
    xyz = np.asarray(target["nodes_m"])
    cells = target["tetrahedra"]
    u = np.asarray(fields["displacement_m"])
    mids = {tuple(edge): v for edge, v in
            zip(fields.get("mid_edges", []), fields.get("mid_displacement_m", []), strict=True)}
    result = {}
    for name, spec in specs.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(spec, dict)
                or set(spec) != {"cell", "point_m"}):
            raise ValueError("each stress point needs a cell and point_m")
        j = spec["cell"]
        point = np.asarray(spec["point_m"])
        if (type(j) is not int or not 0 <= j < len(cells) or point.shape != (3,)
                or point.dtype.kind not in "iuf" or not np.isfinite(point).all()):
            raise ValueError("expected target cell index and finite three-vector")
        p = tuple(map(Q, point.tolist()))
        ids = list(cells[j])
        nodes = xyz[ids]
        weights = _bary(nodes, p)
        if min(weights) < 0:
            raise ValueError("point outside requested mechanical cell")
        values = {}
        for i in np.flatnonzero(((lo <= point) & (point <= hi)).all(axis=1)):
            local = _bary(sx[i], p)
            if min(local) >= 0:
                values[int(i)] = sum(w*Q(x) for w, x in zip(local, rise[sc[i]].tolist()))
        if len(set(values.values())) != 1:
            raise ArithmeticError("missing or inconsistent source temperature at material point")
        temperature = float(next(iter(values.values())))
        stress, strain, D, alpha, material = _evaluate(
            nodes, ids, options, j, u, mids, weights, temperature)
        minimum, maximum, tensor = _invariants(stress[None, :])
        vm = tensor
        if material.get("elasticity") is None:
            vm = _isotropic_vm(np.ones((1, 1)), strain[None, :], np.array([temperature]),
                               alpha, D[3, 3])
        result[name] = dict(cell=j, point_m=point.tolist(), source_cells=list(values),
                            rise_K=temperature, stress_Pa=stress.tolist(),
                            principal_min_Pa=float(minimum[0]), principal_max_Pa=float(maximum[0]),
                            von_mises_Pa=float(vm[0]), tensor_von_mises_Pa=float(tensor[0]))
    return result


def traces(source, target, rise, options, fields, specs):
    """Bind each reference-frame point to every incident mechanical cell."""
    if not isinstance(specs, dict) or not specs:
        raise ValueError("expected named stress traces")
    xyz = np.asarray(target["nodes_m"])[np.asarray(target["tetrahedra"])]
    lo, hi = xyz.min(axis=1), xyz.max(axis=1)
    requests = {}
    groups = {}
    for name, spec in specs.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(spec, dict)
                or set(spec) != {"frame", "point_m"} or spec["frame"] != target["frame"]):
            raise ValueError("each stress trace needs point_m and the target frame")
        point = np.asarray(spec["point_m"])
        if point.shape != (3,) or point.dtype.kind not in "iuf" or not np.isfinite(point).all():
            raise ValueError(f"{name}: expected finite three-vector")
        p = tuple(map(Q, point.tolist()))
        keys = []
        for i in np.flatnonzero(((lo <= point) & (point <= hi)).all(axis=1)):
            if min(_bary(xyz[i], p)) >= 0:
                key = str(len(requests))
                requests[key] = dict(cell=int(i), point_m=point.tolist())
                keys.append(key)
        if not keys:
            raise ValueError(f"{name}: point outside target mesh")
        groups[name] = keys
    readings = sample(source, target, rise, options, fields, requests)
    result = {}
    for name, keys in groups.items():
        sides = []
        for key in keys:
            row = readings[key]
            material = int(options["material_ids"][row["cell"]])
            sides.append(dict(row, material_id=material))
        result[name] = dict(frame=target["frame"], sides=sides)
    return result
