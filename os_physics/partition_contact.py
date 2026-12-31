"""Exterior current-surface contact on thermally split, mechanically bonded tetrahedra."""
from itertools import combinations

import numpy as np
from scipy import sparse

from . import _partition_skin, _sparse, follower_contact, follower_solid, solid
from .overlap import _array
from ._partition_spin import frames, world, local, matrix


def registration(mesh, *, fixed, skins, loads_N=None, cell_power_W=None, identities=None, history_axes=None, load_changes=None):
    """Record locations and incident material labels before accepting an indexed load case."""
    x = np.asarray(mesh["nodes_m"], float)
    cells = np.asarray(mesh["tetrahedra"])
    labels = list(zip(mesh["cell_bodies"], mesh["cell_regions"], strict=True))
    selected = {d//3 for d in fixed}
    loaded = []
    if loads_N is not None:
        loaded = np.flatnonzero(_array(loads_N, x.shape, "loads_N").any(axis=1)).tolist()
        selected.update(loaded)
    powered = []
    if cell_power_W is not None:
        for i in np.flatnonzero(_array(cell_power_W, (len(cells),), "cell_power_W")):
            powered.append([int(i), list(labels[i]), cells[i].tolist()])
            selected.update(cells[i])
    if load_changes is not None:
        from ._partition_clock import events
        by_cell = {v[0]:v for v in powered}
        by_node = set(loaded)
        for _,change in events(load_changes,np.inf):
            if "loads_N" in change:
                force = _array(change["loads_N"],x.shape,"loads_N")
                by_node.update(np.flatnonzero(force.any(axis=1)).tolist())
            if "cell_power_W" in change:
                power = _array(change["cell_power_W"],(len(cells),),"cell_power_W")
                for i in np.flatnonzero(power):
                    by_cell[int(i)] = [int(i),list(labels[i]),cells[i].tolist()]
                    selected.update(cells[i])
        loaded = sorted(by_node)
        powered = [by_cell[i] for i in sorted(by_cell)]
        selected.update(loaded)
    patches = {}
    for body, patch in skins.items():
        faces = mesh["faces"][patch]
        patches[body] = [patch, np.asarray(faces).tolist()]
        selected.update(np.ravel(faces))
    owners = {i:set() for i in selected}
    for cell, label in zip(cells, labels):
        for i in cell:
            if i in owners:
                owners[i].add(label)
    result = dict(frame=mesh["frame"], fixed=sorted(fixed), loaded=loaded, powered=powered, patches=patches,
                nodes=[[int(i), x[i].tolist(), list(map(list, sorted(owners[i])))]
                       for i in sorted(selected)])
    if identities is not None:
        if not isinstance(identities,dict) or identities.keys()-skins.keys():
            raise ValueError("name registered skins for local identities")
        for name,values in identities.items():
            if (not isinstance(values,list) or len(values)!=len(patches[name][1]) or
                    any(not isinstance(v,str) or not v.strip() for v in values)):
                raise ValueError("one nonempty identity per skin face")
        if identities:
            result["identities"] = {name:values.copy() for name,values in identities.items()}
    if history_axes is not None:
        if not history_axes or history_axes.keys()-skins.keys():
            raise ValueError("name registered skins for history axes")
        result["history_axes"] = {}
        for name,axis in history_axes.items():
            if isinstance(axis,dict):
                if not axis or set(axis)!=set((identities or {}).get(name,[])):
                    raise ValueError("give one history axis per registered identity")
                result["history_axes"][name] = {
                    key:_array(v,(3,),"history axis").tolist() for key,v in axis.items()}
            else:
                result["history_axes"][name] = _array(axis,(3,),"history axis").tolist()
    return result


def _patches(mesh, skins, lookup, cells, x):
    owners = {}
    for i, cell in enumerate(cells):
        for face in combinations(sorted(cell), 3):
            owners.setdefault(face, []).append(i)
    rows, labels = {}, {}
    for body, patch in skins.items():
        triangles = []
        labels[body] = []
        for face in mesh["faces"][patch]:
            i, = owners[tuple(sorted(face))]
            if mesh["cell_bodies"][i] != body:
                raise ValueError("exterior skin body mismatch")
            tip, = set(cells[i])-set(face)
            a, b, c = x[face]
            if np.cross(b-a, c-a) @ (x[tip]-a) > 0:
                face = face[::-1]
            labels[body].append(mesh["cell_regions"][i])
            triangles.append([lookup[i][node] for node in face])
        rows[body] = np.array(triangles)
    return rows,labels


def _run(mesh, trace, lookup, C, L, F, initial, datum, material, fixed, loads_N,
         cell_power_W, dt, count, groups, fields, duration, *, skins, pairs, expected, translations_m=None,
         rotations=None, start_rotations=None, previous_rotations=None, rotation_dt_s=None,
         friction_tables=None, load_changes=None, supports=None, identities=None, history_axes=None, split=False, relaxation_laws=None, carry=False, skin_history=None, start_m=None, start_velocity_m_s=None,
         _sweep=None, _cuts=None, _windows=None, front=False, slip_sides=None, front_levels=None, front_seed=None, joint=None, release_heat=False, max_iterations=40, tolerance_N=1e-7, tolerance_W=1e-9, relaxation=1.):
    if slip_sides is not None and (
            type(slip_sides) is not int or slip_sides<4 or slip_sides%2
            or split is not True or not front or friction_tables is not None
            or any("area_fraction" in pair for pair in pairs)):
        raise ValueError("slip_sides requires even integer >=4, split, front and constant single-lane friction")
    if type(front) is not bool:
        raise ValueError("front must be boolean")
    if front_levels is not None:
        if type(front_levels) is not int or front_levels<0 or split is not True or not front:
            raise ValueError("front_levels requires a nonnegative integer, front and split")
        if carry and skin_history is not None:
            raise ValueError("seed front_levels only on a fresh history")
    if carry and skin_history is not None:
        if front_seed is not None:
            raise ValueError("set front_seed only on a fresh history")
        front_seed = skin_history.get("front_seed")
    if front_seed is not None and (
            split is not True or not isinstance(front_seed,dict)
            or set(front_seed)!={"edge_m","budget"}
            or type(front_seed["edge_m"]) not in (float,int)
            or not 0<front_seed["edge_m"]<np.inf
            or type(front_seed["budget"]) is not int or front_seed["budget"]<1):
        raise ValueError("front_seed requires split, positive edge_m and positive integer budget")
    inherited_levels = (skin_history.get("front_levels",0)
                        if carry and skin_history is not None else 0)
    if type(inherited_levels) is not int or inherited_levels<0 or (inherited_levels and not split):
        raise ValueError("invalid carried front_levels")
    if type(release_heat) is not bool:
        raise ValueError("release_heat must be boolean")
    if joint is not None:
        from . import _partition_joint
        if (not isinstance(joint,dict) or set(joint)-{"step_m","step_K","report"}
                or type(joint.get("report",False)) is not bool
                or any(type(joint.get(key)) not in (int,float) or not 0<joint[key]<np.inf
                       for key in ("step_m","step_K"))):
            raise ValueError("joint needs positive step_m and step_K, optional boolean report")
    actual = registration(mesh, fixed=fixed, skins=skins, loads_N=loads_N,
                          cell_power_W=cell_power_W,identities=identities,history_axes=history_axes,load_changes=load_changes)
    if history_axes and not (carry and skin_history):
        raise ValueError("history axes require an incoming carried skin")
    if actual != expected:
        raise ValueError("check rebuilt load, support and contact registration")
    if (not pairs or not 0 < relaxation <= 1 or type(max_iterations) != int or max_iterations < 1
            or not 0 < tolerance_N < np.inf or not 0 < tolerance_W < np.inf):
        raise ValueError("give contact pairs and valid iteration controls")
    if carry and skin_history is not None and split != ("panels" in skin_history["state"]):
        raise ValueError("retain split setting across skin history")
    if type(carry) is not bool:
        raise ValueError("use boolean carry")
    if carry and skin_history is not None:
        if any(value is not None for value in (start_m,start_velocity_m_s,start_rotations,
                                                 previous_rotations,rotation_dt_s)):
            raise ValueError("continued skin already defines start placement and velocity")
        start_m = skin_history["translations_m"]
        start_velocity_m_s = skin_history["base_velocity_m_s"]
        start_rotations = skin_history.get("rotations",{} if rotations is not None else None)
        previous_rotations = skin_history.get("previous_rotations")
        rotation_dt_s = skin_history.get("rotation_dt_s")
    spin = rotations is not None or start_rotations is not None
    if rotations is None:
        rotations = [start_rotations or {}]*count
    if len(rotations)!=count:
        raise ValueError("one set of rotations per substep")
    if previous_rotations is not None or rotation_dt_s is not None:
        if (previous_rotations is None or not spin or rotation_dt_s is None
                or not 0<rotation_dt_s<np.inf):
            raise ValueError("supply previous rotations and positive rotation interval")
    if translations_m is None:
        translations_m = [start_m or {}]*count
    if len(translations_m) != count:
        raise ValueError("one set of absolute translations per substep")
    scheduled = bool(load_changes) or _cuts is not None
    if scheduled:
        from ._partition_clock import align
        translations_m,rotations,schedule = align(duration,load_changes or [],translations_m,rotations,
            translations_m[0] if start_m is None else start_m,
            rotations[0] if start_rotations is None else start_rotations,_cuts or {})
        count = len(schedule)
        dt = schedule[0][1]
    search = follower_contact._search(skins, pairs, allow_friction=True)
    if friction_tables is not None:
        from . import _partition_friction
        _partition_friction.install(search,friction_tables)
    names = mesh["cell_regions"]
    cells = np.asarray(mesh["tetrahedra"])
    def assemble(dt,loads_N):
        materials = [material[m] for m in names]
        law = None
        if relaxation_laws is not None:
            from ._partition_relax import Relaxation
            law = Relaxation(relaxation_laws,names,groups,fields,dt)
            materials = [law.tangent(i,m) for i,m in enumerate(materials)]
        return law,solid._assemble(
            mesh["nodes_m"], cells, materials, list(range(len(names))),
            fixed, mesh["frame"], loads_N=loads_N)
    law,(x,K,f,free,records,_) = assemble(dt,loads_N)
    applied = f.copy()
    dynamic = any("memory" in row for row in fields.values())
    if supports is not None:
        if (not dynamic or not isinstance(supports,dict)
                or any(not isinstance(k,str) or not k.strip() or not d or any(type(i)!=int for i in d)
                       for k,d in supports.items())
                or sorted(i for d in supports.values() for i in d)!=sorted(fixed)):
            raise ValueError("partition all fixed dynamic DOFs among named supports")
    if free.size and not dynamic:
        _sparse.factor(K[free][:, free], "restrain every disconnected part")
    rows,labels = _patches(mesh, skins, lookup, cells, x)
    tracked = {n:_partition_skin.tracked(v,identities or {},n) for n,v in labels.items()}
    # Duplicate bonded displacements onto thermal traces for skin evaluation.
    ids = np.empty(len(C), dtype=int)
    ids[trace] = cells
    P = sparse.kron(sparse.csr_matrix((np.ones(len(ids)), (np.arange(len(ids)), ids)),
                                      shape=(len(ids), len(x))), sparse.eye(3), format="csr")
    alpha = np.array([material[m].get("alpha_per_K", 0.) for m in names])[:,None]*[1,1,1,0,0,0]
    def thermal(records):
        blocks = [v/4*B.T @ D @ a for (_, B, D, _, v), a in zip(records, alpha)]
        return sparse.coo_matrix((np.repeat(blocks, 4),
            (np.repeat([r[0] for r in records], 4), np.tile(trace,(1,12)).ravel())),
            shape=(x.size,len(C))).tocsr()
    H = thermal(records)
    parts = {name:dict(R=np.eye(3), start=0) for name in rows}
    A = L+sparse.diags(C/dt)
    state = dict(anchors=[], cumulative_slip_J=0., time_s=0.)
    if (front_levels or front_seed) and not (carry and skin_history is not None):
        from ._partition_front import seed
        reference = {name:x[ids[rows[name]]] for name in search} if front_seed else None
        state["panels"] = seed(rows,search,front_levels or 0,reference,front_seed)
    T = initial.copy()
    U = np.zeros_like(x)
    eigenstrain = np.zeros_like(alpha)
    if dynamic:
        from ._partition_memory import inertia
        mass,U,velocity,eigenstrain,preload = inertia(mesh,groups,fields,material,fixed,records)
        inertia_K = sparse.kron(mass,sparse.eye(3),format="csr")/dt**2
        K = K+inertia_K
        f = f+preload
    original = x[cells]
    signed = np.linalg.det(original[:,1:]-original[:,:1])
    poses = translations_m[0] if start_m is None else start_m
    prior = _partition_skin.translate(mesh,poses)
    speed = start_velocity_m_s or {}
    base_velocity = _partition_skin.translate(mesh,speed)
    orientation = rotations[0] if start_rotations is None else start_rotations
    basis = frames(mesh,orientation) if spin else None
    transfer = {}
    if carry and skin_history is not None:
        if not dynamic:
            U = _partition_skin.bonded(groups,fields,x,fixed)
        position = world(basis,x+U)+prior if spin else x+prior+U
        incoming = _partition_skin.snapshot(rows,labels,ids,x,position,pairs,poses,speed,None,identities)
        if skin_history.get("replace_cells"):
            renewed = {face for i in skin_history["replace_cells"]
                       for face in combinations(sorted(cells[i]),3)}
            incoming["renewed_faces"] = {
                body:[i for i,face in enumerate(mesh["faces"][patch])
                      if tuple(sorted(face)) in renewed]
                for body,patch in skins.items()}
        # Transient chart IDs apply to this single remap. Do not persist
        # them as material labels in the following contact state.
        prior_skin = dict(skin_history,columns={})
        if skin_history.get("columns") and history_axes is None and not identities:
            history_axes = {}
            prior_skin = dict(skin_history,identities={})
            incoming["identities"] = {}
            for body,chart in skin_history["columns"].items():
                if skins.get(body)!=chart["patch"]:
                    raise ValueError("keep tracked wear patch for automatic history")
                if "origin_m" in chart:
                    continue
                history_axes[body] = chart["axes"]
                prior_skin["identities"][body] = chart["before"]
                incoming["identities"][body] = chart["after"]
        state,transfer = _partition_skin.carry(prior_skin,incoming,history_axes)
    if carry:
        state.setdefault("heat",[])
    def strain():
        return [B @ U.ravel()[dofs]-a*(T[t].mean()-datum)-e
                for (dofs,B,D,_,_),a,t,e in zip(records,alpha,trace,eigenstrain)]

    if dynamic and spin:
        previous_basis = frames(mesh,previous_rotations) if previous_rotations is not None else basis
        absolute = (base_velocity+world(previous_basis,velocity)
                    +world(basis-previous_basis,x+U)/(rotation_dt_s or dt))
    initial_u = U if dynamic else _partition_skin.bonded(groups,fields,x,fixed)
    initial_position = world(basis,x+initial_u)+prior if spin else x+prior+initial_u
    initial_base = world(basis,x)+prior-x if spin else prior
    previous_position = initial_position
    start_time = state["time_s"]
    for k, command in enumerate(translations_m):
        elapsed = (k+1)*dt
        if scheduled:
            elapsed,dt,change = schedule[k]
            if "cell_power_W" in change:
                F = np.bincount(trace.ravel(),np.repeat(np.asarray(change["cell_power_W"],float)/4,4),
                                minlength=len(C))
            if k:
                loads_N = change.get("loads_N",loads_N)
                previous = law
                law,(x,K,f,free,records,_) = assemble(dt,loads_N)
                if law:
                    law.z = previous.z
                applied = f.copy()
                H = thermal(records)
                A = L+sparse.diags(C/dt)
                if dynamic:
                    inertia_K = sparse.kron(mass,sparse.eye(3),format="csr")/dt**2
                    K = K+inertia_K
                    for e,(dofs,B,D,_,vol) in zip(eigenstrain,records):
                        f[dofs] += vol*B.T @ D @ e
        conducting = (_cuts or {}).get(elapsed,())
        # The branch-local Jacobian cannot be differenced through a root.
        coupled = joint if not conducting else None
        offset = _partition_skin.translate(mesh,command)
        if spin:
            old_orientation,orientation = orientation,rotations[k]
            old_basis,basis = basis,frames(mesh,orientation)
            for name in parts:
                parts[name]["R"] = matrix(orientation,name)
        placed = x+offset
        speed = {name:((np.asarray(command.get(name,[0.]*3))-poses.get(name,[0.]*3))/dt).tolist()
                 for name in sorted(set(mesh["cell_bodies"]))}
        poses = command
        new_base = (offset-prior)/dt
        prior = offset
        old = T.copy()
        rhs = f
        if dynamic:
            last = U.copy()
            if spin:
                incoming = absolute
                sweep = world(basis-old_basis,x+last)/dt+new_base
                predictor = last+dt*local(basis,incoming-sweep)
            else:
                incoming = velocity+base_velocity
                predictor = last+dt*(incoming-new_base)
            rhs = f+inertia_K @ predictor.ravel()
        if law:
            previous_strain = strain()
            rhs = rhs+law.preload(records,x.size)
        opening_areas = None
        if release_heat:
            opening_areas = {a:follower_contact._skin(tri,previous_position[ids],old)["area"]
                             for a,tri in rows.items()}

        def evaluate(u,t):
            current = world(basis,x+u)+offset if spin else placed+u
            corners = current[cells]
            if np.any(signed*np.linalg.det(corners[:,1:]-corners[:,:1]) <= 0):
                raise ValueError("inverted cell during follower iteration")
            surfaces = {a:follower_contact._skin(tri,current[ids],t) for a,tri in rows.items()}
            if carry or split or identities or release_heat:
                for name, surface in surfaces.items():
                    surface["material"] = tracked[name]
            trial = {}
            contact, _ = follower_contact._step(surfaces, search, {}, friction=(state,dt,trial),
                                                split=split,slip_sides=slip_sides,opening_areas=opening_areas,conducting=conducting,
                                                projection=(_windows[elapsed],previous_position[ids])
                                                if _windows is not None else None)
            power = sum(s["power"] for s in surfaces.values())
            force = P.T @ sum(s["forces"] for s in surfaces.values()).ravel()
            if spin:
                force = local(basis,force.reshape(-1,3)).ravel()
            return current,surfaces,contact,trial,power,force

        replay = _sweep is not None and _sweep.replay
        if replay:
            U,T = _sweep.start(actual,ids,elapsed)
        for iteration in range(1, 3 if replay else max_iterations+1):
            current,surfaces,contact,trial,power,force = evaluate(U,T)
            R = K @ U.ravel()-H @ (T-datum)-rhs-force
            Q = C*(T-old)/dt+L @ T-F-power
            if law:
                response = law.trial(records,strain(),previous_strain)
                heat = np.asarray([row["dissipated_J"] for row in response])
                np.add.at(Q,trace,-heat[:,None]/(4*dt))
            err = float(np.max(abs(R[free]), initial=0.))
            flux = float(max(abs(Q)))
            done = err <= tolerance_N and flux <= tolerance_W
            if replay:
                _sweep.check(contact)
                if iteration==1:
                    dU,dT = _sweep.increment(R,Q,free)
                    U += dU.reshape(-1,3)
                    T += dT
                    continue
                break
            if coupled and (not done or joint.get("report") or _sweep is not None):
                tangent = _partition_joint.matrix(K,H,A,law,records,strain() if law else None,
                    alpha,trace,dt,U,T,rows,ids,evaluate,contact,joint)
            if done:
                break
            if coupled:
                dU,dT = _partition_joint.correct(tangent,R,Q,free)
            else:
                J, G = follower_solid._tangents(contact["samples"],parts,surfaces,search,len(C))
                if friction_tables:
                    G -= _partition_friction.tangent(contact["samples"],surfaces,search,dt,len(C))
                dT = _sparse.factor(A+G, "thermal correction")(-Q)
                dU = follower_solid._correction(K+P.T @ J @ P,H @ dT-R,free)
            T += relaxation*dT
            U += relaxation*dU.reshape(-1,3)
        else:
            raise ValueError(f"unresolved partition contact after {iteration} searches: {err} N, {flux} W")
        state = dict(trial,time_s=start_time+elapsed)
        previous_position = current
        base_velocity = new_base
        if law:
            stress = [row["stress_Pa"] for row in response]
            law.z = np.asarray([row["viscous_strain"] for row in response])
        else:
            stress = [rec[2] @ e for rec,e in zip(records,strain())]
        if _sweep is not None and not replay:
            _sweep.save(actual,ids,elapsed,contact,U,T,R,Q,tangent)
        R[free] = 0.
        structure = dict(displacement_m=U.tolist(), current_m=current.tolist(),
                         stress_Pa=np.asarray(stress).tolist(), reaction_N=R.reshape(-1,3).tolist())
        if spin:
            structure.update(rotations=orientation,previous_rotations=old_orientation,rotation_dt_s=dt,
                             base_displacement_m=(world(basis,x)+offset-x).tolist(),
                             world_reaction_N=world(basis,R.reshape(-1,3)).tolist())
        if dynamic:
            velocity = (U-last)/dt
            absolute = sweep+world(basis,velocity) if spin else velocity+new_base
            def kinetic(speed):
                return float(.5*np.sum(speed*(mass @ speed)))
            dx = dt*(local(basis,absolute) if spin else absolute).ravel()
            du = (U-last).ravel()
            work = dict(applied_J=float(applied @ dx),constraint_J=float(R @ dx),
                        contact_J=float(force @ dx),
                        internal_J=float(sum(vol*(sigma @ (B @ du[dofs]))
                            for sigma,(dofs,B,_,_,vol) in zip(stress,records))),
                        kinetic_change_J=kinetic(absolute)-kinetic(incoming),
                        backward_euler_J=kinetic(absolute-incoming))
            if supports is not None:
                work["supports"] = {name:dict(dofs=dofs,reaction_N=R[dofs].tolist(),
                    travel_m=dx[dofs].tolist(),constraint_J=float(R[dofs] @ dx[dofs]))
                    for name,dofs in supports.items()}
            if spin:
                swept = local(basis,world(basis-old_basis,x+last)).ravel()
                work["rotation_J"] = float(sum(vol*(sigma @ (B @ swept[dofs]))
                    for sigma,(dofs,B,_,_,vol) in zip(stress,records)))
            work["imbalance_J"] = (work["applied_J"]+work["constraint_J"]+work["contact_J"]
                -work["internal_J"]-work["kinetic_change_J"]-work["backward_euler_J"]-work.get("rotation_J",0.))
            structure.update(work=work,velocity_m_s=velocity.tolist(),absolute_velocity_m_s=absolute.tolist(),
                             kinetic_J=kinetic(absolute),
                             momentum_Ns=(mass @ absolute).sum(axis=0).tolist())
        if supports is not None:
            ledger = {}
            for sample in contact["samples"]:
                if "slip_work_J" not in sample:
                    continue
                a,b = sample["source"],sample["target"]
                share = sample.get("heat_to_source",search[a][b]["friction"]["heat_to_source"])
                row = ledger.setdefault(a,{}).setdefault(b,
                    dict(slip_J=0.,source_J=0.,target_J=0.,wear_m3=0.))
                value = sample["slip_work_J"]
                row["slip_J"] += value
                row["source_J"] += value*share
                row["target_J"] += value*(1-share)
                row["wear_m3"] += sample.get("wear_m3",0.)
            contact["pairs"] = ledger
        if front:
            from ._partition_front import report,integrate
            contact["front"] = report(surfaces,search)
            if split:
                contact["front"]["integrals"] = integrate(contact)
        record = dict(
            elapsed_s=elapsed, iterations=iteration, residual_N=err, residual_W=flux,
            contact=contact, state=state, trace_nodes=ids.tolist(), temperature_K=T.tolist(),
            structure=structure, registration=actual)

        if coupled and coupled.get("report") and not replay:
            record["jacobian"] = _partition_joint.pack(tangent,U.size)
        if scheduled:
            record.update(dt_s=dt,input_J=float(dt*F.sum()),changed=sorted(set(change)-{"time_s"}))
        if k==0:
            record["initial"] = dict(current_m=initial_position.tolist(),
                base_displacement_m=initial_base.tolist(),temperature_K=initial.tolist())
            if _cuts is not None:
                first = {a:follower_contact._skin(tri,initial_position[ids],initial)
                         for a,tri in rows.items()}
                record["initial"]["samples"] = follower_contact._step(first,search,{},split=split)[0]["samples"]
        if law:
            record["constitutive"] = response
        if transfer and k==0:
            record["skin_transfer"] = transfer
        if carry and k==count-1:
            record["skin_history"] = _partition_skin.snapshot(
                rows,labels,ids,x,current,pairs,poses,speed,state,identities)
            if _windows is not None:
                record["skin_history"]["last_windows"] = [
                    [list(site),window] for site,window in _windows[elapsed].items()]
            if front_seed:
                record["skin_history"]["front_seed"] = dict(front_seed)
            if inherited_levels or front_levels:
                record["skin_history"]["front_levels"] = inherited_levels or front_levels
            if spin:
                record["skin_history"].update(rotations=orientation,previous_rotations=old_orientation,
                                              rotation_dt_s=dt)
        yield T.copy(), dt*power, structure, record, F


def linear_response(record, *, loads_N=None, trace_W=None, prescribed_m=None):
    """One accepted endpoint's incremental solve at fixed prior history and poses."""
    from ._partition_joint import correct

    jac = record.get("jacobian")
    if not jac:
        raise ValueError("request joint report on this contact step")
    n = jac["mechanical_dofs"]
    m = len(record["temperature_K"])
    if n!=3*len(record["structure"]["displacement_m"]) or jac["shape"]!=[n+m]*2:
        raise ValueError("inconsistent step and joint dimensions")
    tangent = sparse.csr_matrix((jac["data"],jac["indices"],jac["indptr"]),shape=(n+m,n+m))
    tangent.check_format(full_check=True)
    if not np.all(np.isfinite(tangent.data)):
        raise ValueError("nonfinite Jacobian")
    fixed = record["registration"]["fixed"]
    free = np.setdiff1d(np.arange(n),fixed)
    def vector(values,shape,key):
        return np.zeros(shape) if values is None else _array(values,shape,key)
    force = vector(loads_N,(n//3,3),"loads_N").ravel()
    power = vector(trace_W,(m,),"trace_W")
    base = vector(prescribed_m,(n//3,3),"prescribed_m").ravel()
    if np.any(base[free]):
        raise ValueError("prescribe increments on fixed axes only")
    rhs = np.r_[force,power]
    initial = tangent[:,:n] @ base-rhs
    u,t = correct(tangent,initial[:n],initial[n:],free)
    u += base
    residual = tangent @ np.r_[u,t]-rhs
    reaction = np.zeros(n)
    reaction[fixed] = residual[fixed]
    return dict(displacement_m=u.reshape(-1,3).tolist(),temperature_K=t.tolist(),
                reaction_N=reaction.reshape(-1,3).tolist(),
                residual_N=float(np.max(abs(residual[free]),initial=0.)),
                residual_W=float(max(abs(residual[n:]))))
