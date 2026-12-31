"""Build a bonded tetrahedral thermoelastic assembly from named brick regions."""
from . import assembly, mesh


def solve(grid, regions, clamp, observe, fixed_K, fluxes, reference_K,
          times_s=None, initial_K=None, snapshot_indices=None, flux_jump_count=0):
    """Map x-fastest brick IDs to full tensors, loads and mechanical materials."""
    block = mesh.solve(**grid)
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
                or set(spec) != keys or not isinstance(spec["bricks"], list) or not spec["bricks"]):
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
    sources = {}
    for face, spec in fluxes.items():
        flux = dict(spec)
        scale = flux.pop("power_scale", None)
        if "faces" in flux:
            raise ValueError("use face labels to locate fluxes")
        sources[face] = dict(surface_flux=dict(flux, faces=faces[face]), power_scale=scale)
    if type(initial_K) in (float, int):
        initial_K = [initial_K]*len(block["nodes_m"])
    case = dict(kind="assembly", structure=structure, absorption=None, triangles=[],
                conductivity_W_mK=conductivity, fixed_K=thermostat, reference_K=reference_K,
                observe=nodes[observe], additional_sources=sources, times_s=times_s,
                initial_K=initial_K, capacity_J_m3K=capacity or None,
                snapshot_indices=snapshot_indices, flux_jump_count=flux_jump_count)
    return dict(region_names=list(regions), mesh=block, case=case,
                fields=assembly.solve(**{k: v for k, v in case.items() if k != "kind"}))
