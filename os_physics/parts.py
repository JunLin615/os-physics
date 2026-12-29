"""Compile named, perfectly bonded cuboids into an auditable solid case."""
import numpy as np
from scipy.spatial import cKDTree
from . import mesh, solid


def solve(parts, materials, bonds, anchors, frame, tolerance_m, source,
          gravity_m_s2=(0,0,0), order=1):
    """Resolve named faces and point anchors after each rebuild."""
    if not parts or not source or tolerance_m < 0:
        raise ValueError("specify parts, source and a nonnegative tolerance_m")
    grids, offsets = {}, {}
    nodes, cells, labels, owners = [], [], [], []
    for name, spec in parts.items():
        if not name or set(spec) != {"shape","size_m","origin_m","material"}:
            raise ValueError("named parts need shape, size_m, origin_m and material")
        grid = mesh.solve(spec["shape"], spec["size_m"], frame, spec["origin_m"])
        material = spec["material"]
        if material not in materials:
            raise ValueError(f"unknown material on {name}")
        lo = np.array(spec["origin_m"])
        hi = lo + spec["size_m"]
        for other, old in grids.items():
            start = np.asarray(old["origin_m"])
            if np.all(np.minimum(hi, start+old["size_m"])-np.maximum(lo,start) > tolerance_m):
                raise ValueError(f"overlap between {other} and {name}")
        offsets[name] = len(nodes)
        grids[name] = grid
        cells.extend(np.asarray(grid["tetrahedra"])+len(nodes))
        labels.extend([list(materials).index(material)]*len(grid["tetrahedra"]))
        owners.extend([name]*len(grid["tetrahedra"]))
        nodes.extend(grid["nodes_m"])
    points = np.array(nodes)
    parent = list(range(len(nodes)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def face_ids(part, side):
        return np.array(grids[part]["node_sets"][side])+offsets[part]

    used = set()
    for a,fa,b,fb in bonds:
        if (a == b or fa[0] != fb[0] or fa == fb or (a,fa) in used or (b,fb) in used):
            raise ValueError("bond distinct parts once on opposing faces")
        left, right = face_ids(a,fa), face_ids(b,fb)
        matches = cKDTree(points[right]).query_ball_point(points[left], tolerance_m)
        if (len(left) != len(right) or any(len(ids)!=1 for ids in matches)
                or len({ids[0] for ids in matches}) != len(right)):
            raise ValueError(f"nonconforming bond {a}/{fa} to {b}/{fb}, check mesh and tolerance")
        for i, match in zip(left,matches):
            j = right[match[0]]
            parent[root(i)] = root(j)
        used.update([(a,fa),(b,fb)])
    roots, index = np.unique([root(i) for i in range(len(nodes))], return_inverse=True)
    coordinates = points[roots]
    shift = np.linalg.norm(coordinates[index]-points, axis=1)
    if shift.max() > tolerance_m:
        raise ValueError("chained bonds exceed tolerance")
    fixed, resolved, tractions = set(), {}, []
    force = np.zeros_like(coordinates)
    for name,entry in anchors.items():
        part = entry["part"]
        if set(entry)-{"part","face","point_m","traction_Pa","load_N","fixed_axes"}:
            raise ValueError(f"unknown anchor setting on {name}")
        if ("point_m" in entry) == ("face" in entry):
            raise ValueError(f"provide a point or face for {name}")
        if "face" in entry:
            face = entry["face"]
            ids = index[face_ids(part,face)]
            if (part,face) in used or "load_N" in entry:
                raise ValueError(f"use an exterior face and traction_Pa for {name}")
            if "traction_Pa" in entry:
                faces = index[np.array(grids[part]["faces"][face])+offsets[part]]
                tractions.extend([[tri,entry["traction_Pa"]] for tri in faces.tolist()])
        else:
            target = np.asarray(entry["point_m"])
            if "traction_Pa" in entry or target.shape != (3,):
                raise ValueError(f"use xyz point and load_N for {name}")
            candidates = index[offsets[part]:offsets[part]+len(grids[part]["nodes_m"])]
            ids = candidates[np.linalg.norm(coordinates[candidates]-target,axis=1)<=tolerance_m]
            if len(ids)!=1:
                raise ValueError(f"{name} matches {len(ids)} nodes on {part}")
            if "load_N" in entry:
                if np.shape(entry["load_N"]) != (3,):
                    raise ValueError("provide xyz load_N")
                force[ids] += entry["load_N"]
        for axis in entry.get("fixed_axes",[]):
            if type(axis) is not int or not 0<=axis<3:
                raise ValueError("fixed_axes uses 0,1,2")
            fixed.update(3*int(i)+axis for i in ids)
        resolved[name] = dict(part=part, nodes=ids.tolist(), points_m=coordinates[ids].tolist())
    structure = dict(nodes_m=coordinates.tolist(), tetrahedra=index[cells].tolist(),
                     material_ids=labels, materials=list(materials.values()), fixed=sorted(fixed),
                     loads_N=force.tolist(), gravity_m_s2=gravity_m_s2, tractions=tractions,
                     frame=frame, order=order)
    fields = solid.solve(**structure)
    for anchor in resolved.values():
        anchor["mean_displacement_m"] = np.mean(np.array(fields["displacement_m"])[anchor["nodes"]],axis=0).tolist()
    return dict(source=source, anchors=resolved, max_snap_m=float(shift.max()), cell_parts=owners,
                case=dict(kind="solid", metadata=dict(source=source), **structure), fields=fields)
