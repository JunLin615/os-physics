"""Rebalance the tilted shoe under clipped normal and tangential loads."""
import json
import math

import numpy as np

from scipy.sparse import diags

from os_physics import _sparse, assembly, mesh, solid
from os_physics.surface_contact import _expansion
from os_physics.contact_front import integrate
from os_physics.contact_heat import operator, interval
from .shoe_solid import case


def compare(divisions=1, level=1, fixed=False, tolerance_N=1e-10, iterations=80,
            relaxation=.5, pair_limit_m=3.05e-6, mu=.2):
    """One endpoint step from zero anchors, with the x+ face against a rigid stop."""
    return stroke([0.], divisions, level, fixed, tolerance_N, iterations,
                  relaxation, pair_limit_m, mu)[0]


def stroke(shifts_m, divisions=1, level=1, fixed=False, tolerance_N=1e-10, iterations=80,
           relaxation=.5, pair_limit_m=3.05e-6, mu=.2, *, durations_s=None,
           fraction=1., slope_W_KN=.01, tolerance_K=1e-14,
           shape=None, axis_fractions=None, lifts_m=None, entry=False, ramp=False, exchange_order=None):
    """Extra y-shift of the platen at each endpoint, starting from zero anchors."""
    if not len(shifts_m) or not np.isfinite(shifts_m).all() or np.ndim(shifts_m) != 1:
        raise ValueError("supply one finite scalar shift per endpoint")
    if (type(iterations) is not int or iterations < 1 or not 0 < relaxation <= 1
            or not 0 < tolerance_N < math.inf or not 0 < pair_limit_m < math.inf):
        raise ValueError("positive iteration budget, tolerance, limit and relaxation <=1 required")
    if exchange_order is not None and (durations_s is None or type(exchange_order) is not int
                                       or exchange_order < 1):
        raise ValueError("interval exchange requires durations and positive integer order")
    if lifts_m is None:
        lifts_m = np.zeros(len(shifts_m))
    if np.shape(lifts_m) != np.shape(shifts_m) or not np.isfinite(lifts_m).all():
        raise ValueError("supply one finite x lift per endpoint")
    if shape is None:
        shape = [divisions]*3
    elif divisions != 1:
        raise ValueError("specify shape or divisions")
    data = case(1, 0, 1, mu)
    patch, = data["patches"]
    body = data["structure"]
    grid = mesh.solve(shape, [.02, .01, .01], body["frame"], axis_fractions=axis_fractions)
    body.update(nodes_m=grid["nodes_m"], tetrahedra=grid["tetrahedra"],
                fixed=[3*i+j for i in grid["node_sets"]["x-"] for j in range(3)],
                material_ids=[0]*len(grid["tetrahedra"]),
                loads_N=[[0., 0., 0.] for _ in grid["nodes_m"]])
    patch["faces"] = grid["faces"]["x+"]
    body["alpha_laws"] = [solid._expansion(m) for m in body["materials"]]
    if fixed:
        body["fixed"] = list(range(3*len(body["nodes_m"])))
    x, K, base, free, records, _ = solid._assemble(**body)
    faces = np.array(patch["faces"])
    nodes = np.unique(faces)
    local = np.searchsorted(nodes, faces)
    yz = x[nodes, 1:]
    # Ensure counterclockwise in (y,z).
    for f in local:
        if np.linalg.det(yz[f[1:]]-yz[f[0]]) < 0:
            f[1], f[2] = f[2], f[1]
    support = np.cross([1e-4, 0., -1e-4], x[nodes])+[-2.1e-6, 0., 0.]
    solve = _sparse.factor(K[free][:, free], "fix the base") if len(free) else None
    u = np.zeros_like(base)
    history, rows = [], []
    if durations_s is not None:
        if (np.shape(durations_s) != np.shape(shifts_m) or not np.isfinite(durations_s).all()
                or np.min(durations_s) <= 0 or not 0 <= fraction <= 1
                or not 0 <= slope_W_KN < math.inf or not 0 < tolerance_K < math.inf):
            raise ValueError("positive durations and tolerance, valid heat share and slope required")
        H, _, cap = assembly._conduction(x, np.array(body["tetrahedra"]), body["material_ids"],
                                         np.array([10.]), [0., 1.], [1e6])
        expand = _expansion(body, records, len(base))
        rise = np.zeros(len(x))
    for index, shift in enumerate(shifts_m):
        if durations_s is not None:
            dt = durations_s[index]
            previous = rise.copy()
        field_records = records
        heat_error = 0.
        errors = []
        for step in range(iterations+1):
            relative = u.reshape(-1, 3)[nodes]-support-[lifts_m[index], shift, 0.]
            pressure = patch["kn_Pa_m"]*(relative[:, 0]-patch["gap_m"])
            tangent = relative[:, 1:]
            trial = -patch["kt_Pa_m"]*tangent
            shear = integrate(yz, local, pressure, trial, mu, patch["kt_Pa_m"], level,
                              history=history, entry=entry, ramp=ramp,
                              work=not ramp or durations_s is not None,
                              release=ramp and durations_s is not None and bool(history))
            normal = operator(x[nodes], local, pressure, 1.) @ np.ones(len(nodes))
            forces = np.zeros_like(x)
            forces[nodes, 0] = -normal
            forces[nodes, 1:] = shear["nodal_N"]
            residual = K @ u-base-forces.ravel()
            if durations_s is not None:
                # Constant 300 K reference and bath. Solve in increments
                # so that the small return heat survives subtraction.
                thermal, strains = expand(rise)
                residual -= thermal
                signed = np.zeros(len(x))
                signed[nodes] = pressure
                prior_W = np.zeros(len(x))
                if history and exchange_order is not None:
                    start = np.zeros(len(x))
                    start[nodes] = history[-1][0]
                    earlier, exchange = interval(x, faces, start, signed, slope_W_KN,
                                                 order=exchange_order)
                    prior_W = earlier @ previous
                else:
                    exchange = operator(x, faces, signed, slope_W_KN)
                deposited = np.zeros(len(x))
                deposited[nodes] = fraction*np.array(shear["nodal_loss_J"])
                if ramp and history:
                    deposited[nodes] += fraction*np.array(shear["nodal_opening_loss_J"])
                A = diags(cap)+dt*(H+exchange)
                target = _sparse.factor(A, "check thermal storage")(cap*previous+deposited-dt*prior_W)
                heat_error = float(np.max(abs(target-rise)))
            error = float(np.max(abs(residual[free]), initial=0.))
            errors.append(error)
            if error <= tolerance_N and heat_error <= tolerance_K:
                break
            if step == iterations:
                raise RuntimeError(f"strip balance unresolved, residual {error} N")
            if len(free):
                u[free] -= relaxation*solve(residual[free])
            if durations_s is not None:
                rise += relaxation*(target-rise)
        if ramp and durations_s is None:
            shear = integrate(yz, local, pressure, trial, mu, patch["kt_Pa_m"], level,
                              history=history, entry=entry, ramp=True, release=bool(history))
        if durations_s is not None:
            field_records = [(ids, B, D, e, V) for (ids, B, D, _, V), e in zip(records, strains)]
        offset = float(np.linalg.norm(tangent, axis=1).max())
        row = dict(divisions=shape[0] if len(set(shape)) == 1 else None, shape=list(shape),
                   level=level, fixed=fixed, mu=mu, iterations=step,
                    residual_N=errors, max_pair_offset_m=offset, pair_limit_m=pair_limit_m,
                    pair_exceeded=offset > pair_limit_m, force_N=forces.sum(axis=0).tolist(),
                    cap_margin_N=float(mu*normal.sum()-np.linalg.norm(shear["force_N"])),
                    nodes=nodes.tolist(), shear=shear,
                    offset_m=tangent.tolist(), yz_m=yz.tolist(), local_faces=local.tolist(),
                    signed_Pa=pressure.tolist(), trial_Pa=trial.tolist(),
                    structure=solid._fields(body["frame"], x, K, free, field_records, u, residual))
        if durations_s is not None:
            stored = float(cap @ (rise-previous))
            outgoing = float(dt*(prior_W+exchange @ rise).sum())
            row.update(rise_K=rise.tolist(), heat_error_K=heat_error,
                       input_J=float(deposited.sum()), storage_J=stored, bath_J=outgoing,
                       heat_defect_J=float(deposited.sum()-stored-outgoing))
        history.append((pressure, trial))
        rows.append(row)
    return rows


if __name__ == "__main__":
    for n, level, fixed in ((1, 0, True), (1, 3, True), (1, 0, False), (1, 3, False),
                            (2, 2, False), (4, 2, False)):
        row = compare(n, level, fixed)
        print(json.dumps({k: v for k, v in row.items() if k not in
                          ("structure", "nodes", "shear", "residual_N")} |
                         dict(error_N=row["residual_N"][-1], loss_J=row["shear"]["loss_J"]),
                         allow_nan=False))
