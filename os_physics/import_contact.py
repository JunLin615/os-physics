"""Resolve separately placed MSH bodies without welding coincident nodes."""
import numpy as np

from . import mesh_project, solve as model


def _assemble(frame, bodies, materials, pairs, thermal=None, stages=None, ties=(),
              beams=None, gravity_m_s2=None, baths=(), relaxation=None,
              joints=(), contact_state=None, cavities=()):
    """Build a replayable staged contact case from named boundary groups."""
    if not isinstance(bodies, dict) or len(bodies) < 2 or not materials or not pairs:
        raise ValueError("provide bodies, named materials and contact pairs")
    nodes, cells, labels, fixed, patches = [], [], [], [], []
    reports, surfaces, temperatures = {}, {}, {}
    restraints, springs = {}, []
    mid = {name:i for i,name in enumerate(materials)}

    def body(name, mesh, fixed_axes, fixed_K=None, foundations=None):
        data = mesh_project.read_mesh(dict(mesh, frame=frame))
        if mesh.get("frame", frame) != frame:
            raise ValueError("inconsistent assembly frame")
        offset = len(nodes)
        reports[name] = dict(node_offset=offset, cell_offset=len(cells),
                             **{k:v for k,v in data.items() if k not in ("nodes_m","tetrahedra")})
        nodes.extend(data["nodes_m"])
        cells.extend([[offset+i for i in tet] for tet in data["tetrahedra"]])
        labels.extend(mid[region] for region in data["cell_regions"])
        for group, faces in data["faces"].items():
            surfaces[name, group] = [[offset+i for i in tri] for tri in faces]
        for group, axes in fixed_axes.items():
            if any(type(a) is not int or a not in (0,1,2) for a in axes):
                raise ValueError("use fixed axes 0, 1, 2 in the target frame")
            restraints[name, group] = [3*(offset+i)+a for i in data["node_sets"][group]
                                       for a in axes]
            fixed.extend(restraints[name, group])
        if foundations is not None:
            for group, spec in foundations.items():
                springs.append(dict(faces=surfaces[name, group], **spec))
        if fixed_K is not None and thermal is None:
            raise ValueError("fixed_K requires thermal inputs")
        for group, value in (fixed_K or {}).items():
            for i in data["node_sets"][group]:
                if temperatures.setdefault(str(offset+i), value) != value:
                    raise ValueError(f"conflicting fixed_K on {name} at {group}")

    def pair(a, b, **law):
        if len(a) != 2 or len(b) != 2 or a[0] == b[0]:
            raise ValueError("pair [body, group] on two distinct bodies")
        patches.append(dict(faces=surfaces[tuple(a)], other=surfaces[tuple(b)],
                            nonmatching=True, **law))

    for name, spec in bodies.items():
        body(name, **spec)
    for spec in pairs:
        pair(**spec)
    structure = dict(frame=frame, nodes_m=nodes, tetrahedra=cells, material_ids=labels,
                     materials=list(materials.values()), fixed=sorted(set(fixed)))
    if gravity_m_s2 is not None:
        structure["gravity_m_s2"] = _vector(gravity_m_s2)
    case = dict(kind="surface_contact", structure=structure, patches=patches, steps=[{}],
                metadata=dict(material_names=list(materials), bodies=reports))
    if contact_state is not None:
        case["contact_state"] = contact_state
    if relaxation is not None:
        case["relaxation"] = relaxation
    if thermal is not None:
        k = thermal["conductivity_W_mK"]
        static = {"conductivity_W_mK", "reference_K"}
        transient = {"times_s", "initial_K", "capacity_J_m3K"}
        fields = set(thermal) - {"conductivity_law", "capacity_law", "coolant_streams"}
        if set(k) != set(materials) or fields not in (static, static | transient):
            raise ValueError("give thermal reference_K and conductivity_W_mK per material")
        case["thermal"] = dict(conductivity_W_mK=[k[name] for name in materials],
                               fixed_K=temperatures, reference_K=thermal["reference_K"],
                               nodal_power_W=[0.]*len(nodes))
        if "coolant_streams" in thermal:
            from ._wall_coolant import resolve
            case["thermal"]["coolant_streams"] = resolve(thermal["coolant_streams"], surfaces)
        for law, slope in (("conductivity_law", "slope_W_mK2"), ("capacity_law", "slope_J_m3K2")):
            if law in thermal:
                specs = thermal[law]
                keys = (slope, "reference_K", "range_K")
                if set(specs) != set(materials) or any(set(s) != set(keys) for s in specs.values()):
                    raise ValueError(f"give {law} per material with {keys}")
                case["thermal"][law] = {key: [specs[name][key] for name in materials] for key in keys}
        if "times_s" in thermal:
            initial = thermal["initial_K"]
            cap = thermal["capacity_J_m3K"]
            if (not isinstance(initial, dict) or set(initial) != set(bodies)
                    or not isinstance(cap, dict) or set(cap) != set(materials)
                    or not isinstance(thermal["times_s"], list)):
                raise ValueError("give times_s, initial_K by body and capacity_J_m3K by material")
            values = []
            for name, report in reports.items():
                n = len(report["node_tags"])
                start = initial[name]
                if type(start) in (int, float):
                    start = [start]*n
                if not isinstance(start, list) or len(start) != n:
                    raise ValueError(f"give uniform initial_K or one per local node on {name}")
                values.extend(start)
            case["thermal"].update(times_s=thermal["times_s"], initial_K=values,
                                   capacity_J_m3K=[cap[name] for name in materials])
    if cavities:
        if thermal is None:
            raise ValueError("cavities require thermal inputs")
        case["thermal"]["cavities"] = []
        for spec in cavities:
            wall = dict(spec)
            groups = wall.pop("groups", None)
            if "faces" in wall or not groups:
                raise ValueError("use named groups for each cavity")
            if any(not isinstance(g, (list, tuple)) or len(g) != 2
                   or tuple(g) not in surfaces for g in groups):
                raise ValueError("select an existing body and surface group per cavity wall")
            counts = [len(surfaces[tuple(g)]) for g in groups]
            exchange = wall.pop("group_exchange", False)
            if type(exchange) is not bool or "group_sizes" in wall:
                raise ValueError("use boolean group_exchange for named cavity groups")
            if exchange:
                wall["group_sizes"] = counts
            for key in ("escape_fractions", "emissivity_law"):
                if "group_"+key in wall:
                    rows = wall.pop("group_"+key)
                    if key in wall or not isinstance(rows, list) or len(rows) != len(groups):
                        raise ValueError(f"give only group_{key} per cavity group")
                    wall[key] = [row for row, count in zip(rows, counts) for _ in range(count)]
            if "group_emissivity" in wall:
                eps = wall.pop("group_emissivity")
                if ("emissivity" in wall or not isinstance(eps, list) or len(eps) != len(groups)
                        or any(type(v) not in (int, float) or not 0 < v <= 1 for v in eps)):
                    raise ValueError("give only group_emissivity in (0,1] per cavity group")
                wall["emissivity"] = np.repeat(eps, counts).tolist()
            wall["faces"] = [face for group in groups for face in surfaces[tuple(group)]]
            case["thermal"]["cavities"].append(wall)
        case["metadata"]["cavities"] = cavities
    if baths:
        if thermal is None:
            raise ValueError("baths require thermal inputs")
        case["thermal"]["baths"] = []
        for bath in baths:
            if set(bath) != {"face", "temperature_K", "conductance_W_m2K"}:
                raise ValueError("give bath face, temperature_K and conductance_W_m2K")
            case["thermal"]["baths"].append(dict(
                faces=surfaces[tuple(bath["face"])], temperature_K=bath["temperature_K"],
                conductance_W_m2K=bath["conductance_W_m2K"]))
    if joints:
        if thermal is None:
            raise ValueError("bonded joints require thermal inputs")
        case["joints"] = [dict(j, a=surfaces[tuple(j["a"])], b=surfaces[tuple(j["b"])])
                          for j in joints]
        case["metadata"]["joints"] = joints
    if springs:
        case["foundations"] = springs
    if ties:
        case["ties"] = [dict(tie, a=surfaces[tuple(tie["a"])], b=surfaces[tuple(tie["b"])])
                        for tie in ties]
        case["metadata"]["ties"] = ties
    xyz = np.asarray(nodes)
    def volumes(step, volume_loads=(), windows=None, **stage):
        result = _step(xyz, restraints, surfaces, **stage)
        if windows is not None:
            if thermal is None or not isinstance(windows, dict) or not windows:
                raise ValueError("provide named windows and thermal inputs")
            result["windows"] = {}
            for name, window in windows.items():
                if set(window)-{"sweep_intervals"} != {"face", "ray_direction", "lower_m", "upper_m", "irradiance_W_m2"}:
                    raise ValueError("give face, ray_direction, lower_m, upper_m and irradiance_W_m2")
                spec = dict(window)
                face = tuple(spec.pop("face"))
                if face not in surfaces:
                    raise ValueError("unknown window face")
                result["windows"][name] = dict(spec, faces=surfaces[face])
            case["metadata"].setdefault("windows", {})[str(step)] = windows
        if not volume_loads:
            return result
        force = np.asarray(result["loads_N"])
        power = np.asarray(result.get("extra_power_W", np.zeros(len(nodes))))
        ledger = []
        for load in volume_loads:
            if (set(load)-{"body", "region", "force_N_m3", "power_W_m3"}
                    or not {"force_N_m3", "power_W_m3"} & load.keys()):
                raise ValueError("give volume force_N_m3 or power_W_m3")
            report = reports[load["body"]]
            region = load["region"]
            if region not in report["cell_regions"]:
                raise ValueError("unknown volume load region")
            ids = np.flatnonzero(np.asarray(report["cell_regions"]) == region)
            indices = np.asarray(cells)[report["cell_offset"]+ids]
            vertices = xyz[indices]
            dv = abs(np.linalg.det(vertices[:, 1:]-vertices[:, :1]))/6
            f = np.array(_vector(load.get("force_N_m3", [0, 0, 0])), float)
            q = load.get("power_W_m3", 0)
            if (type(q) not in (int, float) or not np.isfinite(q)
                    or ("power_W_m3" in load and thermal is None)):
                raise ValueError("volume power needs finite power_W_m3 and thermal data")
            weights = np.repeat(dv/4, 4)
            np.add.at(force, indices.ravel(), weights[:, None]*f)
            np.add.at(power, indices.ravel(), weights*q)
            ledger.append(dict(**load, volume_m3=float(dv.sum()), force_N=(dv.sum()*f).tolist(),
                               power_W=float(dv.sum()*q)))
        result["loads_N"] = force.tolist()
        if thermal is not None:
            result["extra_power_W"] = power.tolist()
        case["metadata"].setdefault("volume_loads", {})[str(step)] = ledger
        return result

    if stages is not None:
        if not isinstance(stages, list) or not stages:
            raise ValueError("supply nonempty stages")
        case["steps"] = [volumes(i, **stage) for i, stage in enumerate(stages)]
    case["metadata"].update(pairs=[dict(a=p["a"], b=p["b"]) for p in pairs],
                            fixed_axes={name:b["fixed_axes"] for name,b in bodies.items()})
    background = None
    if beams is not None:
        if (thermal is None or not isinstance(beams, dict) or not beams
                or any(not isinstance(k, str) or not k.strip() or "/" in k for k in beams)):
            raise ValueError("use named beams with thermal inputs")
        background = [step.get("extra_power_W", [0.]*len(nodes)) for step in case["steps"]]
        case["metadata"]["beams"] = {
            name: _beam(case, surfaces, **job) for name, job in beams.items()}
    return case, surfaces, restraints, background


def compile_case(*, observations=None, vibration=None, retrace=None, instrument=None, **job):
    """Resolve named inputs for a prescribed contact path, without solving it."""
    if any(v is not None for v in (vibration, retrace, instrument)):
        raise ValueError("use solve for vibration, retrace or instrument coupling")
    case, surfaces, _, _ = _assemble(**job)
    if observations is not None:
        from ._tag_pose import observe
        observe(np.asarray(case["structure"]["nodes_m"]), surfaces,
                dict(frame=case["structure"]["frame"], history=[]), observations)
        case["metadata"]["observations"] = observations
    return case


def solve(frame, bodies, materials, pairs, thermal=None, stages=None, ties=(), observations=None,
          beams=None, vibration=None, retrace=None, gravity_m_s2=None, baths=(), relaxation=None,
          joints=(), instrument=None, contact_state=None, cavities=(), pulse_export=None):
    """Solve the named assembly and evaluate requested downstream analyses."""
    case, surfaces, restraints, background = _assemble(
        frame, bodies, materials, pairs, thermal, stages, ties, beams, gravity_m_s2,
        baths, relaxation, joints, contact_state, cavities)
    if instrument is not None:
        if retrace is not None:
            raise ValueError("choose either registered instrument or beam retrace")
        from .instrument import couple
        result, audit = couple(case, surfaces, observations, **instrument)
        case["metadata"]["instrument"] = audit
    elif retrace is None:
        result = model(case)
    else:
        if beams is None:
            raise ValueError("retrace requires registered beams")
        from . import _retrace
        result, tracking = _retrace.solve(case, surfaces, background, **retrace)
        case["metadata"]["retrace"] = dict(settings=retrace, **tracking)
    output = _report(case, result, surfaces, restraints, observations, vibration)
    if pulse_export is not None:
        output["pulse"] = _export_pulse(output, surfaces, observations, **pulse_export)
    return output


def _export_pulse(mount, surfaces, observations, *, stage, segments, materials=None):
    from .solid_pulse import from_mount
    pulse = from_mount(mount, stage)
    names = mount["case"]["metadata"]["material_names"]
    for name, updates in (materials or {}).items():
        if name not in names or set(updates)-{"E_Pa","viscous_s"}:
            raise ValueError("supply dynamic E_Pa or viscous_s for named materials")
        pulse["structure"]["materials"][names.index(name)].update(updates)
    if observations:
        labels = sorted({tuple(label) for spec in observations.values() for label in spec.values()})
        pulse["readout"] = dict(observations=observations,
                                surfaces=[[list(label),surfaces[label]] for label in labels])
    return dict(pulse,segments=segments)


def _report(case, result, surfaces, restraints, observations, vibration, *, fitted=None):
    """Resolve reactions and optional dynamics on an already accepted path."""
    xyz = np.asarray(case["structure"]["nodes_m"])
    frame = case["structure"]["frame"]
    reports = case["metadata"]["bodies"]
    springs = case.get("foundations")
    support_dofs = {name: sorted({i for (part, _), ids in restraints.items()
                                  if part == name for i in ids}) for name in reports}
    reactions = []
    for row in result["history"]:
        support = {}
        r = np.asarray(row["structure"]["reaction_N"]).ravel()
        foundation = np.asarray(row["structure"].get("foundation_loads_N", []))
        for name, dofs in support_dofs.items():
            indices, axes = np.divmod(np.asarray(dofs, dtype=int), 3)
            forces = np.eye(3)[axes]*r[dofs, None]
            support[name] = dict(force_N=forces.sum(axis=0).tolist(),
                                 moment_Nm=np.cross(xyz[indices], forces).sum(axis=0).tolist())
            if springs:
                start = reports[name]["node_offset"]
                section = slice(start, start+len(reports[name]["node_tags"]))
                f = foundation[section]
                support[name].update(foundation_force_N=f.sum(axis=0).tolist(),
                                     foundation_moment_Nm=np.cross(xyz[section], f).sum(axis=0).tolist())
        reactions.append(support)
    output = dict(case=case, result=result, reactions=reactions)
    if case["metadata"].get("cavities"):
        output["cavities"] = []
        for i, spec in enumerate(case["metadata"]["cavities"]):
            groups = spec["groups"]
            starts = np.cumsum([0]+[len(surfaces[tuple(g)]) for g in groups[:-1]])
            history = [np.add.reduceat(row["cavity_out_W"][i], starts).tolist()
                       for row in result["history"]]
            report = dict(groups=groups, outward_W=history)
            if spec.get("surroundings_K") is not None:
                report.update(surroundings_K=spec["surroundings_K"],
                              surroundings_out_W=[row["cavity_surroundings_W"][str(i)]
                                                  for row in result["history"]])
            if spec.get("group_exchange"):
                report["net_to_W"] = [row["cavity_pairs_W"][str(i)] for row in result["history"]]
                if np.atleast_1d(spec.get("surroundings_K", [])).shape[-1] > 1:
                    report["port_net_W"] = [np.sum(matrix, axis=0)[len(groups):].tolist()
                                            for matrix in report["net_to_W"]]
            output["cavities"].append(report)
    if observations is not None:
        from ._tag_pose import observe
        output["observations"] = (observe(xyz, surfaces, result, observations)
                                  if fitted is None else fitted)
    if vibration is not None:
        from . import _mount_modes
        vibration = dict(vibration)
        for drive in ("harmonic", "transient"):
            settings = vibration.get(drive)
            if settings is not None:
                inertial = dict(settings).get("inertial_observations", False)
                if type(inertial) is not bool or (inertial and observations is None):
                    raise ValueError("boolean inertial_observations requires named observations")
        cooling = vibration.pop("damping_loop", None)
        track = vibration.pop("body_heat", False)
        if type(track) is not bool:
            raise ValueError("body_heat must be boolean")
        output["vibration"] = _mount_modes.solve(case, result, surfaces, restraints, **vibration)
        response = output["vibration"]
        if cooling is not None:
            from . import damping_loop
            if "pulse_heat" not in response:
                raise ValueError("damping_loop requires a thermal transient")
            response["damping_loop"] = damping_loop.solve(case, response["transient"], **cooling)
        if track:
            if "pulse_heat" in response:
                response["body_heat"] = body_heat(case, response["transient"])
            initial = result["history"][response["stage"]]
            for drive in response.get("harmonic", {}).get("responses", []):
                heat = drive.get("heat")
                if heat and heat["history"]:
                    start = dict(time_s=0., temperature_K=initial["temperature_K"])
                    heat["body_heat"] = body_heat(case, [start, *heat["history"]])
            if "pulse_heat" not in response and "heat" not in (vibration.get("harmonic") or {}):
                raise ValueError("body_heat requires thermal transient or harmonic drive")
        if observations is not None and "harmonic" in response:
            from ._tag_pose import harmonic
            state = result["history"][response["stage"]]["structure"]
            harmonic(xyz, surfaces, np.asarray(state["displacement_m"]), observations,
                     response["harmonic"]["responses"])
            for drive in response["harmonic"]["responses"]:
                preload = state
                states = []
                for step in drive.get("heat", {}).get("history", []):
                    if "equilibrium" in step:
                        harmonic(xyz, surfaces, np.asarray(preload["displacement_m"]),
                                 observations, [step["response"]])
                        states.append(step["equilibrium"])
                        preload = states[-1]["structure"]
                if states:
                    drive["heat"]["observations"] = observe(
                        xyz, surfaces, dict(frame=frame, history=states), observations)
        if observations is not None and "transient" in response:
            initial = result["history"][response["stage"]]
            offset = np.asarray(initial["structure"]["displacement_m"])
            states = []
            for sample in response["transient"]:
                motion = offset + np.asarray(sample["relative_m"])
                fields = dict(time_s=sample["time_s"], structure=dict(displacement_m=motion))
                if "temperature_K" in initial:
                    fields["temperature_K"] = sample.get("temperature_K", initial["temperature_K"])
                states.append(fields)

            def observed_history():
                poses = observe(xyz, surfaces, dict(frame=frame, history=states), observations)
                for face in poses.values():
                    for obs, sample in zip(face["history"], response["transient"]):
                        obs["thermal_time_s"] = sample["thermal_time_s"]
                return poses

            response["observations"] = observed_history()
            if vibration["transient"].get("inertial_observations"):
                from ._mount_drive import inertial_positions
                for fields, sample in zip(states, response["transient"]):
                    moved = xyz + fields["structure"]["displacement_m"]
                    fields["structure"]["displacement_m"] = inertial_positions(
                        moved, sample["base_pose"]) - xyz
                response["inertial_observations"] = observed_history()
    return output


def _step(xyz, restraints, surfaces, moves=(), loads=(), shortening_m=None, heaters=()):
    prescribed = {}
    forces = np.zeros_like(xyz)
    for move in moves:
        key = tuple(move["face"])
        if set(move) != {"face", "translation_m"} or key not in restraints:
            raise ValueError("move a fixed face using translation_m")
        vector = _vector(move["translation_m"])
        ids = restraints[key]
        if any(value and j not in {i % 3 for i in ids} for j, value in enumerate(vector)):
            raise ValueError("translation_m must use fixed axes")
        for i in ids:
            value = vector[i % 3]
            if prescribed.setdefault(i, value) != value:
                raise ValueError("conflicting support motions")
    for load in loads:
        key = tuple(load["face"])
        if set(load)-{"face_weights"} != {"face", "force_N"} or key not in surfaces:
            raise ValueError("apply force_N to a named face")
        ids, weights = _distribution(xyz, surfaces[key], load)
        np.add.at(forces, ids, weights[:, None]*_vector(load["force_N"]))
    step = dict(prescribed_m=[[i, v] for i, v in sorted(prescribed.items())],
                loads_N=forces.tolist())
    if shortening_m is not None:
        step["shortening_m"] = shortening_m
    if heaters:
        power = np.zeros(len(xyz))
        for heater in heaters:
            key = tuple(heater["face"])
            value = heater["power_W"]
            if (set(heater)-{"face_weights"} != {"face", "power_W"} or key not in surfaces
                    or type(value) not in (int, float) or not np.isfinite(value)):
                raise ValueError("apply finite power_W to a named face")
            ids, weights = _distribution(xyz, surfaces[key], heater)
            np.add.at(power, ids, weights*value)
        step["extra_power_W"] = power.tolist()
    return step


def _distribution(xyz, faces, spec):
    if "face_weights" not in spec:
        return _weights(xyz,faces)
    ids = np.unique(faces)
    weights = np.asarray(spec["face_weights"],float)
    if (weights.shape != ids.shape or not np.all(np.isfinite(weights))
            or np.any(weights < 0) or abs(weights.sum()-1)>1e-12):
        raise ValueError("give nonnegative face_weights summing to one in ascending node order")
    return ids,weights


def _weights(xyz, faces):
    triangles = np.asarray(faces)
    a, b, c = xyz[triangles].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    return triangles.ravel(), np.repeat(area/(3*area.sum()), 3)


def _vector(values):
    if (len(values) != 3 or any(type(v) not in (int, float) or not np.isfinite(v)
                                for v in values)):
        raise ValueError("give finite xyz components")
    return values


def _beam(case, surfaces, *, face, calculations, schedule, placement=None,
          tolerance_m=1e-9, tolerance_W=1e-10):
    """Add a checked point distribution to the existing per-stage heat loads."""
    from .photonics import _checked_beam
    from .transfer import solve, transform

    steps = case["steps"]
    if (not isinstance(calculations, dict) or not calculations
            or any(not isinstance(k, str) or not k.strip() for k in calculations)
            or not isinstance(schedule, list) or len(schedule) != len(steps)
            or any(k is not None and k not in calculations for k in schedule)):
        raise ValueError("schedule needs one calculation name or null per contact stage")
    if tuple(face) not in surfaces:
        raise ValueError("select a named beam receiver face")
    structure = case["structure"]
    frame = structure["frame"]
    maps = {}
    for key, calc in calculations.items():
        heat, audit = _checked_beam(calc, tolerance_W, tolerance_m)
        source = heat.get("source", key)
        points = heat["points_m"]
        if placement is not None:
            if heat["frame"] != placement["frame"] or placement["target_frame"] != frame:
                raise ValueError("check beam placement frames")
            points = transform(**placement, source=source, points_m=points)["points_m"]
        elif heat["frame"] != frame:
            raise ValueError("register the beam in the contact frame first")
        mapping = solve(operation="power", frame=frame, source=source, points_m=points,
                        power_W=heat["power_W"], total_W=heat["total_W"], mesh_frame=frame,
                        nodes_m=structure["nodes_m"], triangles=surfaces[tuple(face)],
                        tolerance_m=tolerance_m)
        if mapping["uncovered_indices"] or abs(mapping["mapped_W"]-heat["total_W"]) > tolerance_W:
            raise ValueError(f"check beam {key} coverage at indices {mapping['uncovered_indices']}")
        maps[key] = dict(mapping=mapping, optical=audit, points_m=points, power_W=heat["power_W"])
    power = []
    for step, key in zip(steps, schedule):
        if key is None:
            power.append(0.)
            continue
        mapping = maps[key]["mapping"]
        power.append(mapping["mapped_W"])
        step["extra_power_W"] = (np.asarray(mapping["nodal_power_W"])+step.get("extra_power_W", 0.)).tolist()
    report = dict(face=face, placement=placement, calculations=maps, schedule=schedule, absorbed_W=power)
    if "times_s" in case["thermal"]:
        report["absorbed_J"] = (np.diff(case["thermal"]["times_s"])*power).tolist()
    return report


def body_heat(case, history):
    """Summarize solid storage and sampled extrema from a common mesh and clock.

    Include the initial state first. The storage of ties and circulating
    fluid remains outside the solid ledger. Each peak is a nodal sample.
    """
    from .surface_contact import _array

    thermal = case.get("thermal", {})
    if not history or "capacity_J_m3K" not in thermal:
        raise ValueError("provide transient capacity and history with an initial state")
    mesh = case["structure"]
    x = np.asarray(mesh["nodes_m"])
    cells = np.asarray(mesh["tetrahedra"])
    ids = np.asarray(mesh["material_ids"])
    volumes = np.abs(np.linalg.det(x[cells[:, 1:]]-x[cells[:, :1]]))/6
    def lump(values):
        return np.bincount(cells.ravel(), weights=np.repeat(values/4, 4), minlength=len(x))

    weights = lump(volumes)
    capacity = lump(volumes*np.asarray(thermal["capacity_J_m3K"])[ids])
    law = thermal.get("capacity_law")
    if law:
        from ._capacity import Law
        check = Law(x, cells, ids, thermal["capacity_J_m3K"], **law)
    times = _array([row["time_s"] for row in history], (len(history),), "time_s")
    if np.any(np.diff(times) <= 0):
        raise ValueError("increase time_s across thermal history")
    bodies = case["metadata"]["bodies"]
    result = {name: dict(history=[]) for name in bodies}
    previous = None
    for row, t in zip(history, times, strict=True):
        temp = _array(row["temperature_K"], (len(x),), "temperature_K")
        if np.any(temp <= 0):
            raise ValueError("require positive temperature_K")
        if law:
            check.check(temp)
        if previous is None:
            previous = temp
        c = check.at((temp+previous)/2) if law else capacity
        energy = c*(temp-previous)
        for name, body in bodies.items():
            start = body["node_offset"]
            group = slice(start, start+len(body["node_tags"]))
            nodes = temp[group]
            peak = int(nodes.argmax())
            entry = dict(time_s=float(t), stored_J=float(energy[group].sum()),
                         volume_mean_K=float(np.average(nodes, weights=weights[group])),
                         peak_K=float(nodes[peak]), peak_node_tag=body["node_tags"][peak])
            result[name]["history"].append(entry)
        previous = temp
    from math import fsum
    for report in result.values():
        rows = report["history"]
        peak = max(rows, key=lambda r: r["peak_K"])
        report.update(stored_J=fsum(r["stored_J"] for r in rows), peak_K=peak["peak_K"],
                      peak_time_s=peak["time_s"], peak_node_tag=peak["peak_node_tag"])
    return result
