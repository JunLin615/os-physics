"""Resolve separately placed MSH bodies without welding coincident nodes."""
import numpy as np

from . import gmsh, solve as model


def solve(frame, bodies, materials, pairs, thermal=None, stages=None, ties=(), observations=None):
    """Build a replayable staged contact case from named boundary groups."""
    if not isinstance(bodies, dict) or len(bodies) < 2 or not materials or not pairs:
        raise ValueError("provide bodies, named materials and contact pairs")
    nodes, cells, labels, fixed, patches = [], [], [], [], []
    reports, surfaces, temperatures = {}, {}, {}
    restraints, springs = {}, []
    mid = {name:i for i,name in enumerate(materials)}

    def body(name, mesh, fixed_axes, fixed_K=None, foundations=None):
        data = gmsh.read(frame=frame, **mesh)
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
    case = dict(kind="surface_contact", structure=structure, patches=patches, steps=[{}],
                metadata=dict(material_names=list(materials), bodies=reports))
    if thermal is not None:
        k = thermal["conductivity_W_mK"]
        static = {"conductivity_W_mK", "reference_K"}
        transient = {"times_s", "initial_K", "capacity_J_m3K"}
        if set(k) != set(materials) or set(thermal) not in (static, static | transient):
            raise ValueError("give thermal reference_K and conductivity_W_mK per material")
        case["thermal"] = dict(conductivity_W_mK=[k[name] for name in materials],
                               fixed_K=temperatures, reference_K=thermal["reference_K"],
                               nodal_power_W=[0.]*len(nodes))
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
    if springs:
        case["foundations"] = springs
    if ties:
        case["ties"] = [dict(tie, a=surfaces[tuple(tie["a"])], b=surfaces[tuple(tie["b"])])
                        for tie in ties]
        case["metadata"]["ties"] = ties
    xyz = np.asarray(nodes)
    if stages is not None:
        if not isinstance(stages, list) or not stages:
            raise ValueError("supply nonempty stages")
        case["steps"] = [_step(xyz, restraints, surfaces, **stage) for stage in stages]
    case["metadata"].update(pairs=[dict(a=p["a"], b=p["b"]) for p in pairs],
                            fixed_axes={name:b["fixed_axes"] for name,b in bodies.items()})
    result = model(case)
    support_dofs = {name: sorted({i for (part, _), ids in restraints.items()
                                  if part == name for i in ids}) for name in bodies}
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
    if observations is not None:
        from ._tag_pose import observe
        output["observations"] = observe(xyz, surfaces, result, observations)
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
        if set(load) != {"face", "force_N"} or key not in surfaces:
            raise ValueError("apply force_N to a named face")
        ids, weights = _weights(xyz, surfaces[key])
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
            if (set(heater) != {"face", "power_W"} or key not in surfaces
                    or type(value) not in (int, float) or not np.isfinite(value)):
                raise ValueError("apply finite power_W to a named face")
            ids, weights = _weights(xyz, surfaces[key])
            np.add.at(power, ids, weights*value)
        step["extra_power_W"] = power.tolist()
    return step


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
