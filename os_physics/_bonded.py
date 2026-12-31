"""Coincident thermal traces with a single bonded displacement field."""
from itertools import combinations
import numpy as np

from . import solid


def mechanical_solver(structure, x, cells, bonded_nodes):
    allowed = {"frame", "nodes_m", "tetrahedra", "materials", "material_ids", "fixed", "gravity_m_s2"}
    if set(structure) - allowed:
        raise ValueError("bonded_nodes requires P1 mechanics with fixed DOFs and optional gravity")
    ids = np.asarray(bonded_nodes)
    if (ids.shape != (len(x),) or ids.dtype.kind not in "iu" or ids.min() < 0
            or ids.max() >= len(x) or not np.array_equal(ids[ids], ids)
            or not np.array_equal(x[ids], x)):
        raise ValueError("bonded_nodes must map every node to a coincident representative")
    roots, inverse = np.unique(ids, return_inverse=True)
    inverse = inverse.ravel()
    fixed = structure["fixed"]
    if any(type(i) is not int or not 0 <= i < 3*len(x) for i in fixed):
        raise ValueError("invalid fixed DOF on split mesh")
    model = dict(structure, nodes_m=x[roots].tolist(), tetrahedra=inverse[cells].tolist(),
                 fixed=sorted({3*int(inverse[i//3])+i%3 for i in fixed}))

    def solve(delta):
        # P1 has constant strain, so cell means integrate linear thermal loads exactly.
        state = solid.solve(**model, cell_mean_K=delta[cells].mean(axis=1))
        for key in ("displacement_m", "deformed_m"):
            state[key] = np.asarray(state[key])[inverse].tolist()
        reaction = np.zeros_like(x)
        reaction[roots] = state["reaction_N"]
        state["reaction_N"] = reaction.tolist()
        return state
    return solve


def split(block, interfaces):
    """Cut entire brick planes. Retain the first copy of each node at its original ID."""
    shape = np.asarray(block["shape"])
    cuts = {}
    for spec in interfaces:
        if set(spec) != {"axis", "index", "h_W_m2K"} or spec["axis"] not in ("x", "y", "z"):
            raise ValueError("each interface needs axis, index and h_W_m2K")
        axis = "xyz".index(spec["axis"])
        i = spec["index"]
        if type(i) is not int or not 0 < i < shape[axis] or (axis, i) in cuts:
            raise ValueError("choose distinct interior brick planes")
        cuts[axis, i] = dict(a=[], b=[], h_W_m2K=spec["h_W_m2K"])
    nodes = block["nodes_m"]
    roots = list(range(len(nodes)))
    lattice = np.array(np.unravel_index(roots, shape+1, order="F")).T
    copies = {}
    exterior = {}
    for key, faces in block["faces"].items():
        for i, face in enumerate(faces):
            exterior[tuple(sorted(face))] = (key, i)
    by_face = {}
    for j, cell in enumerate(block["tetrahedra"]):
        brick = j//6
        index = np.unravel_index(brick, shape, order="F")
        side = tuple(index[a] >= i for a, i in cuts)
        def trace(v):
            table = copies.setdefault(v, {})
            if not table:
                table[side] = v
            elif side not in table:
                table[side] = len(nodes)
                nodes.append(nodes[v])
                roots.append(v)
            return table[side]

        mapped = {v: trace(v) for v in cell}
        block["tetrahedra"][j] = list(mapped.values())
        for face in combinations(cell, 3):
            key = tuple(sorted(face))
            if key in exterior:
                name, k = exterior[key]
                faces = block["faces"][name]
                faces[k] = [mapped[v] for v in faces[k]]
                by_face[tuple(faces[k])] = brick
            if cuts:
                # A nondegenerate triangle can occupy at most one cut plane.
                a, b, c = face
                for (axis, i), spec in cuts.items():
                    if lattice[a, axis] == lattice[b, axis] == lattice[c, axis] == i:
                        left = index[axis] < i
                        u, v = (axis+1)%3, (axis+2)%3
                        p, q = lattice[b]-lattice[a], lattice[c]-lattice[a]
                        if (p[u]*q[v]-p[v]*q[u] > 0) != left:
                            b, c = c, b
                        spec["a" if left else "b"].append([mapped[a], mapped[b], mapped[c]])
                        break
    for name, faces in block["faces"].items():
        block["node_sets"][name] = sorted({v for tri in faces for v in tri})
    return roots, list(cuts.values()), by_face
