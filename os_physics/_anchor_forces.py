"""Account once for each Cartesian reaction even when anchors intersect."""
from collections import defaultdict

import numpy as np


def _owners(anchors, resolved):
    owners = defaultdict(set)
    for name,spec in anchors.items():
        axes = set(spec.get("fixed_axes",()))
        axes.update(i for i,v in enumerate(spec.get("displacement_m",())) if v is not None)
        for node in resolved[name]["nodes"]:
            for axis in axes:
                owners[node,axis].add(name)
    return owners


def named_axes(anchors, resolved, cells):
    from itertools import combinations
    owners = _owners(anchors,resolved)
    edges = sorted({tuple(sorted(pair)) for cell in cells for pair in combinations(cell,2)})
    return [[a,b,j] for a,b in edges for j in range(3)
            if owners.get((a,j),set()) & owners.get((b,j),set())]


def groups(anchors, resolved, coordinates, state, named):
    owners = _owners(anchors,resolved)
    # For quadratic solids a constrained vertex pair also fixes the midpoint,
    # even when no individual named support contains both endpoints.
    edges = state.get("mid_edges",[])
    for node,(a,b) in enumerate(edges,len(coordinates)):
        for axis in range(3):
            left,right = owners.get((a,axis)),owners.get((b,axis))
            if left and right and (not named or left & right):
                owners[node,axis] = left & right
    positions = coordinates
    if edges:
        positions = np.vstack([coordinates,coordinates[edges].mean(axis=1)])
    blocks = defaultdict(list)
    for dof,names in owners.items():
        blocks[tuple(sorted(names))].append(dof)
    return positions,blocks


def reactions(layout, state):
    positions,blocks = layout
    key = "cartesian_reaction_N" if "cartesian_reaction_N" in state else "reaction_N"
    forces = np.asarray(state[key]+state.get("mid_"+key,[]))
    groups = []
    total = np.zeros((2,3))
    for names,entries in blocks.items():
        nodes,axes = np.array(entries).T
        vectors = forces[nodes,axes,None]*np.eye(3)[axes]
        force = vectors.sum(axis=0)
        moment = np.cross(positions[nodes],vectors).sum(axis=0)
        total += [force,moment]
        group = dict(anchors=list(names),dofs=len(entries),force_N=force.tolist(),moment_Nm=moment.tolist())
        if not names:
            group["implicit_edge_axes"] = [[state["mid_edges"][i-len(state[key])],axis]
                                            for i,axis in entries]
        groups.append(group)
    return dict(groups=groups,force_N=total[0].tolist(),moment_Nm=total[1].tolist())
