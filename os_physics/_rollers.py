"""Eliminate bilateral nodal constraints in the remaining Cartesian space."""
from collections import defaultdict

import numpy as np
from scipy.sparse import coo_matrix


def project(groups, count, edges, free, offset):
    """Set an affine lift in offset and return a sparse orthonormal tangent basis."""
    rows = defaultdict(list)
    for group in groups:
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
            rows[node].append((normal,travel))

    available = np.zeros(offset.size,bool)
    available[free] = True
    untouched = free[~np.isin(free//3,list(rows))]
    rr = untouched.tolist()
    cc = list(range(len(rr)))
    data = [1.]*len(rr)
    width = len(rr)
    for node,constraints in sorted(rows.items()):
        normal,travel = map(np.array,zip(*constraints))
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
        for tangent in right[rank:]:
            rr.extend(local)
            cc.extend([width]*len(local))
            data.extend(tangent)
            width += 1
    basis = coo_matrix((data,(rr,cc)),shape=(offset.size,width)).tocsr()
    basis.eliminate_zeros()
    return basis
