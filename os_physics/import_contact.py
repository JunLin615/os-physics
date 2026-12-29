"""Resolve separately placed MSH bodies without welding coincident nodes."""
from . import gmsh, solve as model


def solve(frame, bodies, materials, pairs, thermal=None):
    """Build a replayable one-step contact case from named boundary groups."""
    if not isinstance(bodies, dict) or len(bodies) < 2 or not materials or not pairs:
        raise ValueError("provide bodies, named materials and contact pairs")
    nodes, cells, labels, fixed, patches = [], [], [], [], []
    reports, surfaces, temperatures = {}, {}, {}
    mid = {name:i for i,name in enumerate(materials)}

    def body(name, mesh, fixed_axes, fixed_K=None):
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
            fixed.extend(3*(offset+i)+a for i in data["node_sets"][group] for a in axes)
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
        if set(k) != set(materials) or set(thermal) != {"conductivity_W_mK", "reference_K"}:
            raise ValueError("give thermal reference_K and conductivity_W_mK per material")
        case["thermal"] = dict(conductivity_W_mK=[k[name] for name in materials],
                               fixed_K=temperatures, reference_K=thermal["reference_K"],
                               nodal_power_W=[0.]*len(nodes))
    return dict(case=case, result=model(case))
