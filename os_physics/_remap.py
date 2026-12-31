"""Conservative transfer of vertex-lumped enthalpy on P1 fields between audited bodies."""
from copy import deepcopy

import numpy as np

from . import import_contact
from .voxel import _integrate


def _cells(mesh):
    ids = np.asarray(mesh["tetrahedra"])
    points = np.asarray(mesh["nodes_m"])[ids]
    volume = abs(np.linalg.det(points[:, 1:]-points[:, :1]))/6
    return ids, points, volume


def _bearing(mesh, face):
    ids = np.asarray(mesh["faces"][face])
    a, b, c = np.asarray(mesh["nodes_m"])[ids].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    return np.bincount(ids.ravel(), np.repeat(area/(3*area.sum()), 3),
                       minlength=len(mesh["nodes_m"]))


def _invert(linear, quadratic, energy):
    # Positive capacity branch of H = linear*dT + quadratic*dT**2.
    disc = linear**2+4*quadratic*energy
    if np.any(disc <= 0):
        raise ValueError("projected enthalpy outside positive capacity branch")
    return 2*energy/(linear+np.sqrt(disc))


def project(old, new, initial, capacity, reference, tolerance, law=None, bearings=(), *, displacement=None):
    src, left, dv = _cells(old)
    dst, right, volume = _cells(new)
    n = len(new["nodes_m"])
    values = np.asarray(initial, float)
    if values.ndim == 0:
        values = np.full(len(old["nodes_m"]), values)
    c = np.array([capacity[k] for k in old["cell_regions"]], float)
    if (values.shape != (len(old["nodes_m"]),) or not np.isfinite(values).all()
            or min(values) <= 0 or not np.isfinite(c).all() or min(c) <= 0):
        raise ValueError("need positive local temperatures and capacities")
    from ._capacity import Law
    regions = list(capacity)
    linear = dict(capacity)
    quadratic = dict.fromkeys(regions, 0.)
    if law is not None:
        def storage(mesh, cells):
            return Law(np.asarray(mesh["nodes_m"]), cells,
                       np.array([regions.index(k) for k in mesh["cell_regions"]]),
                       list(capacity.values()), **{key: [law[k][key] for k in regions]
                                                 for key in ("reference_K", "slope_J_m3K2", "range_K")})
        storage(old, src).check(values)
        for k in regions:
            spec = law[k]
            lo, hi = spec["range_K"]
            if not lo <= reference <= hi:
                raise ValueError("use a common enthalpy reference inside capacity range_K")
            quadratic[k] = spec["slope_J_m3K2"]/2
            linear[k] += 2*quadratic[k]*(reference-spec["reference_K"])
    dt = values-reference
    fields = {k: dt*(linear[k]+quadratic[k]*dt) for k in regions}
    limits = {}
    for k, field in fields.items():
        local = field[src[np.asarray(old["cell_regions"]) == k]]
        if local.size:
            limits[k] = (local.min(), local.max())
    before = sum(v*fields[k][ids].mean() for v, k, ids in zip(dv, old["cell_regions"], src))
    energy, mass, slope = np.zeros((3, n))
    ledger = []
    if displacement is not None:
        used = np.zeros_like(dv)
        mapped = np.full((n, 3), np.nan)
    for ids, tet, region, size in zip(dst, right, new["cell_regions"], volume):
        temp = fields[region]
        center = (tet.min(axis=0)+tet.max(axis=0))/2
        span = np.ptp(tet, axis=0)

        def planes(x):
            return np.linalg.inv(np.column_stack(((x-center)/span, np.ones(4)))).T

        target = planes(tet)
        candidates = ((left.max(axis=1) >= tet.min(axis=0))
                      & (left.min(axis=1) <= tet.max(axis=0))).all(axis=1)
        total = covered = 0.
        guess = np.full(4, np.nan)
        for i in np.flatnonzero(candidates & (np.asarray(old["cell_regions"]) == region)):
            basis = planes(left[i])
            v, moment = _integrate([target, basis])
            covered += v*np.prod(span)
            if displacement is not None:
                used[i] += v*np.prod(span)
            total += temp[src[i]] @ basis @ np.r_[moment, v]*np.prod(span)
            w = np.column_stack(((tet-center)/span, np.ones(4))) @ basis.T
            hit = w.min(axis=1) >= -1e-10
            guess[hit] = w[hit] @ temp[src[i]]
            if displacement is not None:
                mapped[ids[hit]] = w[hit] @ displacement[src[i]]
        if abs(covered/size-1) > tolerance or not np.isfinite(guess).all():
            raise ValueError("incomplete local P1 coverage")
        # Shift the interpolant to the exact cell mean. Limit deviations to
        # the source range before capacity-weighted assembly at shared vertices.
        mean = total/size
        delta = guess-guess.mean()
        scale = 1.
        for d in delta:
            if d:
                scale = min(scale, (limits[region][int(d > 0)]-mean)/d)
        adjusted = mean+max(0., scale)*delta
        energy[ids] += size/4*adjusted
        mass[ids] += size/4*linear[region]
        slope[ids] += size/4*quadratic[region]
        ledger.append(float(total))
    if min(mass) <= 0:
        raise ValueError("unconnected thermal node")
    bulk = _invert(mass, slope, energy)
    tie_mass = np.zeros(n)
    tie_before = 0.
    for face, cap in bearings:
        mean = _bearing(old, face) @ dt
        weights = _bearing(new, face)
        tie_mass += cap*weights
        tie_before += cap*mean
        # Keep the new bulk gradient while matching the old bearing mean.
        energy += cap*weights*(bulk+mean-weights @ bulk)
    mass += tie_mass
    before = float(before+tie_before)
    result = reference+_invert(mass, slope, energy)
    if not np.isfinite(result).all() or min(result) <= 0:
        raise ValueError("invalid projected temperature")
    if law is not None:
        storage(new, dst).check(result)
    change = result-reference
    after = float((mass+slope*change) @ change)
    assembled = [float(v*np.mean(change[ids]*(linear[k]+quadratic[k]*change[ids])))
                 for v, ids, k in zip(volume, dst, new["cell_regions"])]
    if abs(after-before) > max(tolerance, 1e-12)*float(mass.sum())*max(1., max(abs(values))):
        raise ValueError("transfer failed energy check")
    extra = {}
    if displacement is not None:
        error = np.max(abs(used/dv-1))
        if not error <= tolerance or not np.isfinite(mapped).all():
            raise ValueError("incomplete source P1 coverage")
        extra = dict(displacement_m=mapped.tolist(), source_max_relative_error=float(error),
                     source_volume_m3=float(dv.sum()), target_volume_m3=float(volume.sum()))
    return dict(**extra, initial_K=result.tolist(), before_J=before, after_J=after,
                difference_J=after-before, intersection_J=ledger,
                assembled_J=assembled, tie_before_J=float(tie_before),
                tie_after_J=float(tie_mass @ change))


def transfer(cases, meshes, mode, result, solve_fields, tolerance):
    old, new = cases["reference"], deepcopy(cases["rebuilt"])
    thermal = old["thermal"]
    if (any(thermal[k] != new["thermal"][k] for k in ("capacity_J_m3K", "reference_K"))
            or thermal.get("capacity_law") != new["thermal"].get("capacity_law")
            or old.get("ties") != new.get("ties")
            or any(b.get("fixed_K") for a in (old, new) for b in a["bodies"].values())):
        raise ValueError("transfer requires common capacities and ties without fixed_K")
    bearings = {name: [] for name in old["bodies"]}
    for tie in old.get("ties", []):
        if "capacity_J_K" in tie and "core_initial_K" not in tie:
            cap = tie["capacity_J_K"]
            if type(cap) not in (int, float) or not 0 < cap < np.inf:
                raise ValueError("use positive finite tie capacity_J_K")
            for side in ("a", "b"):
                body, face = tie[side]
                bearings[body].append((face, cap/2))
    values = thermal["initial_K"]
    source = None
    if mode in ("continue", "transport", "projection", "coulomb"):
        if old["pairs"] != new["pairs"]:
            raise ValueError("retain ordered pair laws for contact continuation")
        source = import_contact.solve(**old)
        data = source["result"]
        last = data["history"][-1]
        values = {}
        for name, body in source["case"]["metadata"]["bodies"].items():
            start = body["node_offset"]
            values[name] = last["temperature_K"][start:start+len(body["node_tags"])]
        new["contact_state"] = dict(frame=data["frame"], sample_m=data["sample_m"],
                                    patch_index=data["patch_index"], normal=data["normal"],
                                    anchor_m=last["anchor_m"],
                                    cumulative_J=[p["cumulative_slip_work_J"] for p in last["resultants"]])
        if mode in ("transport", "projection", "coulomb"):
            new["contact_state"].update(weight_m2=data["weight_m2"], pressure_Pa=last["pressure_Pa"],
                                        shear_Pa=last["shear_Pa"])
        if mode in ("projection", "coulomb"):
            new["contact_state"]["projection_mu"] = [pair["mu"] for pair in old["pairs"]]
        if mode == "coulomb":
            new["contact_state"]["projection_kt_Pa_m"] = [pair["kt_Pa_m"] for pair in old["pairs"]]
        for state in last.get("tie_cores", []):
            new["ties"][state["tie"]]["core_initial_K"] = state["core_K"]
        result["previous_end_s"] = last["time_s"]
    ledger = {name: project(meshes["reference"][name], mesh, values[name],
                            thermal["capacity_J_m3K"], thermal["reference_K"], tolerance,
                            thermal.get("capacity_law"), bearings[name])
              for name, mesh in meshes["rebuilt"].items()}
    new["thermal"]["initial_K"] = {name: row["initial_K"] for name, row in ledger.items()}
    result.update(transfer=ledger, transferred_case=new)
    if solve_fields:
        result.update(solved=True, fields=dict(reference=source or import_contact.solve(**old),
                                               rebuilt=import_contact.solve(**new)))


def restore(state, frame, positions, index, normals, area):
    from scipy.spatial import cKDTree
    points = np.asarray(state["sample_m"], float)
    labels = np.asarray(state["patch_index"])
    anchors = np.asarray(state["anchor_m"], float)
    work = np.asarray(state["cumulative_J"], float)
    directions = np.asarray(state["normal"], float)
    if (state["frame"] != frame or points.shape != (len(labels), 3)
            or directions.shape != points.shape or anchors.shape != points.shape
            or work.shape != (index.max()+1,) or set(labels) != set(index)
            or not np.isfinite([points, anchors, directions]).all()
            or not np.isfinite(work).all() or min(work) < 0):
        raise ValueError("check contact sample frame, arrays and accumulated work")
    if "weight_m2" in state:
        mapped, report = _transport(state, labels, points, anchors, directions,
                                    positions, index, normals, area)
        return mapped, work.copy(), report
    distance = np.empty(len(index))
    selected = np.empty(len(index), int)
    for i in range(len(work)):
        old = np.flatnonzero(labels == i)
        mask = index == i
        distance[mask], ids = cKDTree(points[old]).query(positions[mask])
        selected[mask] = old[ids]
    if not np.allclose(normals, directions[selected], atol=1e-9, rtol=0):
        raise ValueError("contact normal changed on remesh")
    return anchors[selected], work.copy(), dict(distance_m=distance.tolist(), source=selected.tolist())


def _transport(state, labels, points, anchors, directions, positions, index, normals, area):
    """Spend each source quadrature area once. Keep planar pair resultants."""
    weights = np.asarray(state["weight_m2"], float)
    pressure = np.asarray(state["pressure_Pa"], float)
    shear = np.asarray(state["shear_Pa"], float)
    if (weights.shape != labels.shape or pressure.shape != labels.shape
            or shear.shape != points.shape or not np.isfinite(shear).all()
            or not np.isfinite([pressure, weights]).all() or min(weights) <= 0 or min(pressure) < 0):
        raise ValueError("need positive source area and finite contact tractions")
    fields = np.column_stack((anchors, pressure, shear))
    mapped = np.zeros((len(area), fields.shape[1]))
    pairs = []
    for i in range(index.max()+1):
        old = np.flatnonzero(labels == i)
        new = np.flatnonzero(index == i)
        normal = normals[new[0]]
        if not np.allclose(np.vstack((directions[old], normals[new])), normal, atol=1e-10, rtol=0):
            raise ValueError("traction transport requires parallel normals within each pair")
        source = weights[old]
        target = area[new]
        if not np.isclose(source.sum(), target.sum(), atol=0, rtol=1e-10):
            raise ValueError("traction transport requires equal pair area")
        if "projection_mu" in state:
            from ._face_projection import project
            mu = state["projection_mu"][i]
            local, report = project(points[old], source, positions[new], target,
                                    normal, fields[old], mu)
            if "projection_kt_Pa_m" in state:
                from ._face_projection import constrain
                kt = state["projection_kt_Pa_m"][i]
                correction = constrain(positions[new], target, normal, local, mu, kt)
                correction.update(shear_before_J=float(source @ (shear[old]**2).sum(axis=1)/(2*kt)),
                                  shear_after_J=float(target @ (local[:, 4:]**2).sum(axis=1)/(2*kt)))
                report["coulomb"] = correction
            mapped[new] = local
        else:
            remaining = source*(target.sum()/source.sum())
            maximum = 0.
            for j in new:
                need = area[j]
                distance = np.linalg.norm(points[old]-positions[j], axis=1)
                for k in np.argsort(distance, kind="stable"):
                    if remaining[k] <= 0:
                        continue
                    take = min(remaining[k], need)
                    mapped[j] += take*fields[old[k]]
                    maximum = max(maximum, distance[k])
                    remaining[k] -= take
                    need -= take
                    if need <= 0:
                        break
                if need > 1e-9*area[j]:
                    raise ValueError("unfilled contact quadrature area")
                mapped[j] /= area[j]-need
            report = dict(max_distance_m=float(maximum))
        before = source[:, None]*(pressure[old, None]*directions[old]+shear[old])
        after = target[:, None]*(mapped[new, 3:4]*normals[new]+mapped[new, 4:])
        pairs.append(dict(**report, before_N=before.sum(axis=0).tolist(),
                          after_N=after.sum(axis=0).tolist(),
                          before_Nm=np.cross(points[old], before).sum(axis=0).tolist(),
                          after_Nm=np.cross(positions[new], after).sum(axis=0).tolist()))
    return mapped[:, :3], dict(pairs=pairs, pressure_Pa=mapped[:, 3].tolist(),
                              shear_Pa=mapped[:, 4:].tolist(), anchor_m=mapped[:, :3].tolist())
