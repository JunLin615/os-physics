"""Build a bonded tetrahedral thermoelastic assembly from named brick regions."""
import numpy as np

from . import assembly, mesh, _bonded
from ._thermal_switches import Switches


def _law(regions, key, slope):
    if not any(key in r for r in regions.values()):
        return None
    if any(key not in r or set(r[key]) != {slope, "reference_K", "range_K"}
           for r in regions.values()):
        raise ValueError(f"supply {key} with {slope}, reference_K and range_K in every region")
    return {field: [r[key][field] for r in regions.values()]
            for field in (slope, "reference_K", "range_K")}


def _clock(times, fluxes, cooling, fixed, snapshots):
    # Reuse the interval-hold union and energy reduction of the cell grid.
    logs = {}
    for face, spec in fluxes.items():
        if "power_scale" in spec:
            logs["flux/"+face] = {"power_scale": spec["power_scale"]}
    for name, spec in cooling.items():
        if "h_W_m2K" in spec and (isinstance(spec["h_W_m2K"], list) or
                                   isinstance(spec["h_W_m2K"], dict) and "times_s" in spec["h_W_m2K"]):
            logs["fan/"+name] = {"h_W_m2K": spec["h_W_m2K"]}
        if "bath_K" in spec:
            logs["bath/"+name] = {"ambient_K": spec["bath_K"]}
        if "surroundings_K" in spec:
            logs["radiation/"+name] = {"surroundings_K": spec["surroundings_K"]}
    clock = Switches(times, dict(faces=logs), None)

    def expand(key, value):
        if isinstance(value, dict):
            return next(iter(clock.grid["faces"][key].values())).tolist()
        if value is None or np.ndim(value) == 0:
            return value
        return clock.repeat(value).tolist()

    for label, value in fixed.items():
        if isinstance(value, list):
            if len(value) != len(times):
                raise ValueError("fixed_K needs a temperature at each requested time")
            fixed[label] = np.interp(clock.times, times, value).tolist()
    if snapshots is not None:
        if any(type(i) is not int or not 0 <= i < len(times) for i in snapshots):
            raise ValueError("snapshot_indices must select requested times")
        snapshots = [int(clock.indices[i]) for i in snapshots]
    return clock, expand, snapshots


def solve(grid, regions, clamp, observe, fixed_K, fluxes, reference_K,
          times_s=None, initial_K=None, snapshot_indices=None, flux_jump_count=0,
          interfaces=(), cooling=None):
    """Map x-fastest brick IDs to full tensors, loads and mechanical materials."""
    block = mesh.solve(**grid)
    cooling = {} if cooling is None else cooling
    if not isinstance(cooling, dict) or not all(isinstance(s, dict) for s in cooling.values()):
        raise ValueError("provide named cooling patches")
    roots, contacts, owners = _bonded.split(block, interfaces) if interfaces or cooling else (None, [], {})
    faces = block["faces"]
    if (clamp not in faces or observe not in faces or not isinstance(fixed_K, dict)
            or not isinstance(fluxes, dict) or (fixed_K.keys() | fluxes.keys()) - faces.keys()
            or fixed_K.keys() & fluxes.keys()):
        raise ValueError("use named block faces and separate flux and prescribed temperature faces")
    if not isinstance(regions, dict) or not regions:
        raise ValueError("name each bonded material region")
    count = len(block["tetrahedra"])//6
    owner = [None]*count
    materials, conductivity, capacity = [], [], []
    for index, (name, spec) in enumerate(regions.items()):
        keys = {"bricks", "conductivity_W_mK", "elastic"}
        if times_s is not None:
            keys.add("capacity_J_m3K")
        if (not isinstance(name, str) or not name.strip() or not isinstance(spec, dict)
                or set(spec) - {"conductivity_law", "capacity_law"} != keys
                or not isinstance(spec["bricks"], list) or not spec["bricks"]):
            raise ValueError(f"use named regions with nonempty bricks and fields {sorted(keys)}")
        for i in spec["bricks"]:
            if type(i) is not int or not 0 <= i < count or owner[i] is not None:
                raise ValueError("each brick needs one region")
            owner[i] = index
        materials.append(spec["elastic"])
        conductivity.append(spec["conductivity_W_mK"])
        if times_s is not None:
            capacity.append(spec["capacity_J_m3K"])
    if None in owner:
        raise ValueError("unassigned brick")
    nodes = block["node_sets"]
    structure = dict(frame=block["frame"], nodes_m=block["nodes_m"], tetrahedra=block["tetrahedra"],
                     materials=materials, material_ids=[i for i in owner for _ in range(6)],
                     fixed=[3*i+j for i in nodes[clamp] for j in range(3)])
    thermostat = {}
    for face, temperature in fixed_K.items():
        for i in nodes[face]:
            if thermostat.setdefault(str(i), temperature) != temperature:
                raise ValueError("conflicting face temperatures on shared edge")

    def expand(key, value):
        if isinstance(value, dict):
            raise ValueError("scheduled controls require times_s")
        return value

    clock = None
    if times_s is not None:
        clock, expand, snapshot_indices = _clock(times_s, fluxes, cooling, thermostat, snapshot_indices)
        times_s = clock.times.tolist()
    baths, radiators = {}, {}
    for name, spec in cooling.items():
        if not isinstance(name, str) or not name.strip() or spec.get("face") not in faces:
            raise ValueError("name a cooling patch and its exterior face")
        patch = faces[spec["face"]]
        if "bricks" in spec:
            ids = spec["bricks"]
            if not ids or any(type(i) is not int for i in ids) or len(set(ids)) != len(ids):
                raise ValueError("select distinct exterior bricks")
            selected = set(ids)
            patch = [tri for tri in patch if owners[tuple(tri)] in selected]
            if {owners[tuple(tri)] for tri in patch} != selected:
                raise ValueError("each cooling brick must touch its face")
        keys = set(spec) - {"face", "bricks"}
        convection, emission = {"h_W_m2K", "bath_K"}, {"emissivity", "surroundings_K"}
        if keys not in (convection, emission, convection | emission):
            raise ValueError("cooling needs convection and/or radiation parameters")
        if "bath_K" in spec:
            h = spec["h_W_m2K"]
            if isinstance(h, list) or isinstance(h, dict) and "times_s" in h:
                h = expand("fan/"+name, h)
            baths[name] = dict(faces=patch, h_W_m2K=h,
                               bath_K=expand("bath/"+name, spec["bath_K"]))
        if "surroundings_K" in spec:
            radiators[name] = dict(faces=patch, emissivity=spec["emissivity"],
                                   surroundings_K=expand("radiation/"+name, spec["surroundings_K"]))
    sources = {}
    for face, spec in fluxes.items():
        flux = dict(spec)
        scale = flux.pop("power_scale", None)
        if "faces" in flux:
            raise ValueError("use face labels to locate fluxes")
        sources[face] = dict(surface_flux=dict(flux, faces=faces[face]), power_scale=expand("flux/"+face, scale))
    if type(initial_K) in (float, int):
        initial_K = [initial_K]*len(block["nodes_m"])
    case = dict(kind="assembly", report_cost=True, structure=structure, absorption=None, triangles=[],
                conductivity_W_mK=conductivity, fixed_K=thermostat, reference_K=reference_K,
                observe=nodes[observe], additional_sources=sources, times_s=times_s,
                initial_K=initial_K, capacity_J_m3K=capacity or None,
                snapshot_indices=snapshot_indices, flux_jump_count=flux_jump_count)
    if contacts:
        case.update(bonded_nodes=roots, thermal_interfaces=contacts)
        case["observe"] = sorted({roots[i] for i in nodes[observe]})
    if cooling:
        case.update(thermal_baths=list(baths.values()), radiation=list(radiators.values()))
    for key, slope in (("conductivity_law", "slope_W_mK2"), ("capacity_law", "slope_J_m3K2")):
        law = _law(regions, key, slope)
        if law:
            case[key] = law
    fields = assembly.solve(**{k: v for k, v in case.items() if k != "kind"})
    rows = fields.get("intervals", [fields])
    state = fields["structure"]
    cost = dict(**fields["operator_cost"], thermal_nodes=len(block["nodes_m"]), free_temperatures=len(block["nodes_m"])-len(thermostat),
                tetrahedra=6*count, thermal_steps=len(rows),
                newton_iterations=sum(row.get("newton_iterations", 0) for row in rows),
                mechanical_dofs=state["dofs"], stiffness_nnz=state["stiffness_nnz"],
                mechanical_solves=1+sum(i != len(rows) for i in (snapshot_indices or [])))
    result = dict(region_names=list(regions), mesh=block, case=case, fields=fields, cost=cost,
                  bath_names=list(baths), radiation_names=list(radiators))
    if clock:
        report = clock.summary(fields)
        report["controls"] = {key: next(iter(row.values())) for key, row in report.pop("cooling").items()}
        result["requested"] = report
    return result
