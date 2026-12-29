"""Eliminate bilateral nodal constraints in the remaining Cartesian space."""
from collections import defaultdict

import numpy as np
from scipy.sparse import coo_matrix


def project(groups, count, edges, free, offset):
    """Set an affine lift in offset and return a sparse orthonormal tangent basis."""
    rows = defaultdict(list)
    for index,group in enumerate(groups):
        if not isinstance(group,dict) or set(group) - {"vertices","normal","travel_m"}:
            raise ValueError("invalid roller")
        vertices = group.get("vertices")
        normal = np.array(group.get("normal"),float)
        travel = group.get("travel_m",0.)
        if (not isinstance(vertices,list) or not vertices
                or any(type(i) is not int or not 0 <= i < count for i in vertices)
                or len(set(vertices)) != len(vertices) or normal.shape != (3,)
                or not 0 < np.linalg.norm(normal) < np.inf
                or type(travel) not in (float,int) or not np.isfinite(travel)):
            raise ValueError("check roller vertices, normal and travel_m")
        normal /= np.linalg.norm(normal)
        selected = set(vertices)
        for i,(a,b) in enumerate(edges or (),count):
            if a in selected and b in selected:
                selected.add(i)
        for node in selected:
            rows[node].append((normal,travel,index))

    available = np.zeros(offset.size,bool)
    available[free] = True
    untouched = free[~np.isin(free//3,list(rows))]
    rr = untouched.tolist()
    cc = list(range(len(rr)))
    data = [1.]*len(rr)
    width = len(rr)
    recovery = []
    for node,constraints in sorted(rows.items()):
        normal,travel,indices = map(np.array,zip(*constraints))
        xyz = np.arange(3*node,3*node+3)
        active = available[xyz]
        matrix = normal[:,active]
        if len(matrix) > active.sum():
            raise ValueError(f"dependent roller constraints at node {node}")
        left,s,right = np.linalg.svd(matrix)
        if s[-1] < 1e-10:
            raise ValueError(f"dependent roller constraints at node {node}")
        local = xyz[active]
        rank = len(s)
        offset[local] = right[:rank].T @ ((left.T @ (travel-normal@offset[xyz]))/s)
        # Reaction on remaining Cartesian components is matrix.T @ multipliers.
        recovery.append((node,indices,normal,local,(left/s) @ right[:rank]))
        for tangent in right[rank:]:
            rr.extend(local)
            cc.extend([width]*len(local))
            data.extend(tangent)
            width += 1
    basis = coo_matrix((data,(rr,cc)),shape=(offset.size,width)).tocsr()
    basis.eliminate_zeros()
    return basis,recovery


def resultants(groups, recovery, coords, reaction):
    force = np.zeros((len(groups),3))
    moment = np.zeros_like(force)
    axial = np.zeros(len(groups))
    cartesian = reaction.copy().reshape(-1,3)
    for node,indices,normal,local,inverse in recovery:
        strength = inverse @ reaction[local]
        vector = strength[:,None]*normal
        cartesian[node] -= vector.sum(axis=0)
        force[indices] += vector
        moment[indices] += np.cross(coords[node],vector)
        axial[indices] += strength
    return [dict(normal_force_N=float(a),force_N=f.tolist(),moment_Nm=m.tolist())
            for a,f,m in zip(axial,force,moment)],cartesian
