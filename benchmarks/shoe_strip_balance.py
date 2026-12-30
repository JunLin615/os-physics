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
           shape=None, axis_fractions=None, lifts_m=None, entry=False, ramp=False, exchange_order=None,
           rock_rad=None, restart=None, final_rise_K=None, path_rise_K=None,
           force_fronts=None, sample_normal=False, platen=None, sheet_path_K=None, repartner=False, clip_partner=False,
           resident_level=None, reentry=None, trace_steps=1, initial_motion=None, cell_path_K=None, free_residuals=None):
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
    if rock_rad is None:
        rock_rad = np.zeros(len(shifts_m))
    if np.shape(rock_rad) != np.shape(shifts_m) or not np.isfinite(rock_rad).all():
        raise ValueError("one finite y rotation per endpoint required")
    if restart is not None:
        from os_physics.contact_replay import remesh
        if (not restart or not ramp or not entry or len(shifts_m) != 1
                or any(not r.get("ramp") or r["restarted"]
                       or ("rise_K" in r) != (durations_s is not None)
                       or r["mu"] != mu or r["pair_limit_m"] != pair_limit_m
                       or r["yz_m"] != restart[0]["yz_m"]
                       or r["local_faces"] != restart[0]["local_faces"] for r in restart)):
            raise ValueError("restart one matching ramp from one strip mesh and law")
        source = restart[0]
        prior = [(r["signed_Pa"], r["trial_Pa"]) for r in restart]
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
    if platen is not None:
        from .shoe_strip_compliance import Platen
        if restart is not None or durations_s is not None:
            raise ValueError("elastic platen requires a mechanical path")
        plate = Platen(yz, local, shape[1:], **platen)
    if cell_path_K is not None:
        if (platen is None or not plate.sheet or sheet_path_K is not None or path_rise_K is not None
                or final_rise_K is not None or durations_s is not None or restart is not None):
            raise ValueError("paired cell means require only a mechanical path with an expanding platen")
        means = np.asarray(cell_path_K)
        if (means.shape != (len(shifts_m), len(records)+len(plate.sheet.records))
                or not np.isfinite(means).all()):
            raise ValueError("one finite temperature per shoe and platen tetrahedron and step required")
        strains = np.array([body["alpha_laws"][i][0] for i in body["material_ids"]])
    elif sheet_path_K is not None or (platen is not None and plate.sheet):
        if (platen is None or not plate.sheet or sheet_path_K is None
                or len(sheet_path_K) != len(shifts_m)):
            raise ValueError("provide one sheet field per step for an expanding platen")
    if resident_level is not None and (not clip_partner or type(resident_level) is not int
                                       or resident_level < 0 or mu <= 0.):
        raise ValueError("resident shear needs clipped partners, positive friction and a valid level")
    if reentry is not None and (resident_level is None or reentry not in ("reset", "carried")
                                or type(trace_steps) is not int or trace_steps <= 0):
        raise ValueError("reentry requires a resident level, reset or carried and positive steps")
    if clip_partner and not repartner:
        raise ValueError("current overlap requires moving partners")
    if repartner and (not sample_normal or platen is None):
        raise ValueError("re-pairing requires sampled normals and an elastic platen")
    if sample_normal and force_fronts is None:
        raise ValueError("normal sampling requires fixed material points")
    if force_fronts is not None:
        from .shoe_strip_traction import Traction
        if not ramp or not entry or durations_s is not None or restart is not None:
            raise ValueError("fixed force points require a mechanical entry ramp")
        traction = Traction(yz, local, force_fronts, level, mu, patch["kt_Pa_m"])
    if repartner:
        def clipped_load():
            from os_physics.contact_partner import normal as integrate_normal
            shoe_xyz = u.reshape(-1, 3)[nodes].copy()
            shoe_xyz[:, 1:] += yz
            platen_xyz = moving.copy()
            platen_xyz[:, 1:] += yz
            platen_xyz[:, 0] += patch["gap_m"]
            partner["shoe_xyz_m"] = shoe_xyz
            partner["platen_xyz_m"] = platen_xyz
            return integrate_normal(yz, local, shoe_xyz, local, platen_xyz, patch["kn_Pa_m"])
    if final_rise_K is not None or path_rise_K is not None:
        if (durations_s is not None or restart is not None
                or (final_rise_K is not None and path_rise_K is not None)):
            raise ValueError("prescribe final or path rises only on a mechanical path")
        field = np.asarray(final_rise_K if path_rise_K is None else path_rise_K)
        expected = (len(x),) if path_rise_K is None else (len(shifts_m), len(x))
        if field.shape != expected or not np.isfinite(field).all():
            raise ValueError("one finite temperature rise per shoe node required")
        expand = _expansion(body, records, len(base))
    if durations_s is not None:
        if (np.shape(durations_s) != np.shape(shifts_m) or not np.isfinite(durations_s).all()
                or np.min(durations_s) <= 0 or not 0 <= fraction <= 1
                or not 0 <= slope_W_KN < math.inf or not 0 < tolerance_K < math.inf):
            raise ValueError("positive durations and tolerance, valid heat share and slope required")
        H, _, cap = assembly._conduction(x, np.array(body["tetrahedra"]), body["material_ids"],
                                         np.array([10.]), [0., 1.], [1e6])
        expand = _expansion(body, records, len(base))
        rise = np.zeros(len(x))
        if restart is not None:
            saved = restart[-1]
            old_shape = saved["shape"]
            factor = shape[0]//old_shape[0]
            if (axis_fractions is not None or not saved.get("uniform")
                    or [n*factor for n in old_shape] != list(shape)):
                raise ValueError("thermal restart requires uniform nested refinement")
            P = mesh.refinement(old_shape, factor)
            rise = P @ saved["rise_K"]
            remap_error = float(cap @ rise-saved["energy_J"])
            # The old trace is P1 on the nested refined contact faces.
            old_p = np.zeros(P.shape[1])
            old_p[saved["nodes"]] = saved["signed_Pa"]
            mapped_p = P @ old_p
    if initial_motion is not None:
        if (platen is None or plate.layers != 1 or len(initial_motion) != len(shifts_m)
                or any(r["shape"] != list(shape) or r["yz_m"] != yz.tolist()
                       or r["platen"]["layers"] != 1 for r in initial_motion)):
            raise ValueError("displacement seeds require the same layout and a one-layer platen")
    for index, shift in enumerate(shifts_m):
        if initial_motion is not None:
            # Seed free displacements only. Rebuild all friction states
            # from the current iteration's separately equilibrated saves.
            seed = initial_motion[index]
            shoe_guess = np.asarray(seed["structure"]["displacement_m"])
            plate_guess = np.asarray(seed["platen"]["face_m"])
            if (shoe_guess.shape != x.shape or plate_guess.shape != (len(yz), 3)
                    or not np.isfinite(shoe_guess).all() or not np.isfinite(plate_guess).all()):
                raise ValueError("one finite displacement per node on each side required")
            u[free] = shoe_guess.ravel()[free]
            plate.u[plate.nodes] = plate_guess
        if durations_s is not None:
            dt = durations_s[index]
            previous = rise.copy()
        if sheet_path_K is not None:
            plate.thermal = plate.sheet.loads(sheet_path_K[index], plate.u)
        field_records = records
        applied = base
        if path_rise_K is not None or (final_rise_K is not None and index == len(shifts_m)-1):
            load, imposed = expand(field if path_rise_K is None else field[index])
            applied = base+load
            field_records = [(ids, B, D, e, V) for (ids, B, D, _, V), e in zip(records, imposed)]
        if cell_path_K is not None:
            # Constant strain-displacement matrices need only cell means.
            # Retain cell-average stress in the shoe report.
            applied = base.copy()
            field_records = []
            for (ids, B, D, _, V), strain in zip(records, strains*means[index, :len(records), None], strict=True):
                applied[ids] += V*(B.T @ D @ strain)
                field_records.append((ids, B, D, strain, V))
            plate.thermal = plate.sheet.cell_loads(means[index, len(records):], plate.u)
        heat_error = 0.
        errors = []
        for step in range(iterations+1):
            relative = u.reshape(-1, 3)[nodes]-support-[lifts_m[index], shift, 0.]
            # Rotate about the y line through the contact face centre.
            relative[:, 0] -= rock_rad[index]*(yz[:, 1]-.005)
            if platen is not None:
                relative -= plate.u[plate.nodes]
            pressure = patch["kn_Pa_m"]*(relative[:, 0]-patch["gap_m"])
            tangent = relative[:, 1:]
            trial = -patch["kt_Pa_m"]*tangent
            if repartner:
                from os_physics.contact_partner import locate
                # Project along x in the current chart. The tangential
                # spring measures travel in reference material coordinates.
                moving = support+[lifts_m[index], shift, 0.]+plate.u[plate.nodes]
                moving[:, 0] += rock_rad[index]*(yz[:, 1]-.005)
                N = traction.N
                M, owner = locate(yz, local, yz+moving[:, 1:], N @ (yz+u.reshape(-1, 3)[nodes, 1:]))
                partner = dict(shape=M, face=owner, material_yz_m=M @ yz)
                pp = N @ pressure+patch["kn_Pa_m"]*((N-M) @ moving[:, 0])
                tt = -patch["kt_Pa_m"]*(N @ tangent+(N-M) @ moving[:, 1:])
                sampled, shear = traction.sample(pp, tt, partner=partner)
            elif force_fronts is not None:
                sampled, shear = traction.evaluate(pressure, trial)
            elif restart is not None:
                shear = remesh(source["yz_m"], source["local_faces"],
                               ["shoe"]*len(source["local_faces"]), prior, yz, local,
                               ["shoe"]*len(local), pressure, trial, mu, patch["kt_Pa_m"], level)
                if "unresolved" in shear:
                    raise RuntimeError(shear["unresolved"])
            else:
                shear = integrate(yz, local, pressure, trial, mu, patch["kt_Pa_m"], level,
                                  history=history, entry=entry, ramp=ramp,
                                  work=not ramp or durations_s is not None,
                                  release=ramp and durations_s is not None and bool(history))
            normal = operator(x[nodes], local, pressure, 1.) @ np.ones(len(nodes))
            if sample_normal:
                normal = sampled
            if repartner:
                sample_reaction = partner["reaction_N"][:, 0].copy()
                if clip_partner:
                    check = clipped_load()
                    normal = np.asarray(check["shoe_N"])
                    partner["reaction_N"][:, 0] = check["platen_N"]
            if resident_level is not None:
                from .shoe_partner_resident import loads
                args = ([r["partner"] for r in rows]+[partner], yz, local, patch["kn_Pa_m"],
                        patch["kt_Pa_m"], mu, resident_level, check["compression_N"])
                details = {}
                if reentry is None or not rows:
                    left, right, count, omitted = loads(*args)
                else:
                    from .shoe_partner_full import loads as full_loads
                    left, right, count, details = full_loads(*args, reentry, trace_steps)
                    omitted = 0.
                shear.update(nodal_N=left.tolist(), force_N=left.sum(axis=0).tolist(),
                             closed_m2=check["active_m2"])
                partner["reaction_N"][:, 1:] = right
            forces = np.zeros_like(x)
            forces[nodes, 0] = -normal
            forces[nodes, 1:] = shear["nodal_N"]
            residual = K @ u-applied-forces.ravel()
            if durations_s is not None:
                # Constant 300 K reference and bath. Solve in increments
                # so that the small return heat survives subtraction.
                thermal, strains = expand(rise)
                residual -= thermal
                signed = np.zeros(len(x))
                signed[nodes] = pressure
                prior_W = np.zeros(len(x))
                if (history or restart is not None) and exchange_order is not None:
                    start = np.zeros(len(x))
                    start[nodes] = mapped_p[nodes] if restart is not None else history[-1][0]
                    earlier, exchange = interval(x, faces, start, signed, slope_W_KN,
                                                 order=exchange_order)
                    prior_W = earlier @ previous
                else:
                    exchange = operator(x, faces, signed, slope_W_KN)
                deposited = np.zeros(len(x))
                deposited[nodes] = fraction*np.array(shear["nodal_loss_J"])
                if ramp and (history or restart is not None):
                    deposited[nodes] += fraction*np.array(shear["nodal_opening_loss_J"])
                A = diags(cap)+dt*(H+exchange)
                target = _sparse.factor(A, "check thermal storage")(cap*previous+deposited-dt*prior_W)
                heat_error = float(np.max(abs(target-rise)))
            error = float(np.max(abs(residual[free]), initial=0.))
            if platen is not None:
                shoe_force = -partner["reaction_N"] if repartner else forces[nodes]
                reaction = plate.residual(shoe_force)
                error = max(error, float(np.max(abs(reaction.ravel()[plate.free]))))
            errors.append(error)
            if error <= tolerance_N and heat_error <= tolerance_K:
                break
            if step == iterations:
                raise RuntimeError(f"strip balance unresolved, residual {error} N")
            if platen is not None:
                plate.correct(reaction, relaxation)
            if len(free):
                u[free] -= relaxation*solve(residual[free])
            if durations_s is not None:
                rise += relaxation*(target-rise)
        if repartner:
            traction.sample(pp, tt, commit=True)
        elif force_fronts is not None:
            traction.evaluate(pressure, trial, commit=True)
        elif restart is None and ramp and durations_s is None:
            shear = integrate(yz, local, pressure, trial, mu, patch["kt_Pa_m"], level,
                              history=history, entry=entry, ramp=True, release=bool(history))
        if durations_s is not None:
            field_records = [(ids, B, D, e, V) for (ids, B, D, _, V), e in zip(records, strains)]
        offset = float(np.linalg.norm(tangent, axis=1).max())
        row = dict(divisions=shape[0] if len(set(shape)) == 1 else None, shape=list(shape),
                   level=level, fixed=fixed, mu=mu, iterations=step,
                   ramp=ramp, restarted=restart is not None, rock_rad=float(rock_rad[index]),
                    residual_N=errors, max_pair_offset_m=offset, pair_limit_m=pair_limit_m,
                    pair_exceeded=offset > pair_limit_m, force_N=forces.sum(axis=0).tolist(),
                    cap_margin_N=float(mu*normal.sum()-np.linalg.norm(shear["force_N"])),
                    nodes=nodes.tolist(), shear=shear,
                    offset_m=tangent.tolist(), yz_m=yz.tolist(), local_faces=local.tolist(),
                    signed_Pa=pressure.tolist(), trial_Pa=trial.tolist(),
                    structure=solid._fields(body["frame"], x, K, free, field_records, u, residual))
        if platen is not None:
            row["platen"] = plate.report(shoe_force)
            if cell_path_K is not None:
                row["cell_means_K"] = means[index].tolist()
                # The missing within-cell temperature variance would
                # contribute to energy even though it cancels in forces.
                row["platen"]["mean_field_energy_J"] = row["platen"].pop("energy_J")
        if repartner:
            if not clip_partner:
                check = clipped_load()
            row["partner"] = {name: v.tolist() for name, v in partner.items()}
            row["partner"]["area_m2"] = traction.weight.tolist()
            row["partner"]["shoe_shape"] = traction.N.tolist()
            row["partner"]["kn_Pa_m"] = patch["kn_Pa_m"]
            row["partner"]["kt_Pa_m"] = patch["kt_Pa_m"]
            check.update(sample_error_N=float(sampled.sum()-check["compression_N"]),
                         shoe_L1_N=float(abs(sampled-check["shoe_N"]).sum()),
                         platen_L1_N=float(abs(sample_reaction-check["platen_N"]).sum()))
            row["partner"]["clip_partner"] = clip_partner
            row["partner"]["clipped"] = check
            if resident_level is not None:
                row["partner"]["resident"] = dict(level=resident_level, points=count,
                                                  omitted_cap_N=omitted, **details)
        if force_fronts is not None:
            exact = operator(x[nodes], local, pressure, 1.) @ np.ones(len(nodes))
            row.update(sample_normal=sample_normal, samples=len(traction.weight),
                       normal_error_N=float(sampled.sum()-exact.sum()),
                       normal_nodal_L1_N=float(abs(sampled-exact).sum()))
        if restart is not None:
            row["pair_exceeded"] |= any(r["pair_exceeded"] for r in restart)
        if durations_s is not None:
            stored = float(cap @ (rise-previous))
            outgoing = float(dt*(prior_W+exchange @ rise).sum())
            if restart is not None:
                row["remap_defect_J"] = remap_error
            row.update(uniform=axis_fractions is None, energy_J=float(cap @ rise),
                       rise_K=rise.tolist(), heat_error_K=heat_error,
                       input_J=float(deposited.sum()), storage_J=stored, bath_J=outgoing,
                       heat_defect_J=float(deposited.sum()-stored-outgoing))
        history.append((pressure, trial))
        if free_residuals is not None:
            vector = residual[free].copy()
            if platen is not None:
                vector = np.r_[vector, reaction.ravel()[plate.free]]
            free_residuals.append(vector)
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
