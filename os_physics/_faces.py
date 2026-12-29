"""Oriented face pairs on conforming tetrahedral meshes."""
import numpy as np


def interior(x,cells):
    from itertools import combinations
    neighbors = {}
    for i, cell in enumerate(cells):
        for face in combinations(cell, 3):
            indices = neighbors.setdefault(tuple(sorted(face)), [])
            indices.append(i)
            if len(indices) > 2:
                raise ValueError("face jumps require at most two tetrahedra per face")
    pairs = [(key, ids) for key, ids in neighbors.items() if len(ids) == 2]
    if not pairs:
        return None
    faces, adj = map(np.asarray, zip(*pairs))
    a,b,c = x[faces].transpose(1,0,2)
    normal = np.cross(b-a,c-a)
    twice = np.linalg.norm(normal,axis=1)
    normal /= twice[:,None]
    centers = x[cells].mean(axis=1)
    side = np.einsum("ijk,ik->ij", centers[adj]-a[:,None,:], normal)
    if np.any(side[:,0]*side[:,1] >= 0):
        raise ValueError("face jumps require cells on opposite sides of shared faces")
    normal *= np.sign(side[:,1,None])
    return faces, adj, normal, twice


def traction(x, cells, records, u, material_ids, laws, delta_K, limit):
    """Compare the vector traction traces, including quadratic thermal strain."""
    from ._radiation import _SHAPE, _WEIGHTS
    from .solid import _quadratic_B

    geometry = interior(x,cells)
    if geometry is None:
        return dict(count=0,area_m2=0.,rms_Pa=None,largest=[])
    faces, adj, normal, twice = geometry
    delta = np.zeros(len(x)) if delta_K is None else np.asarray(delta_K)
    # Mechanical strain is at most linear, so its four vertex values suffice.
    strains = np.empty((len(cells),4,6))
    for i,(dofs,B,_,_,_) in enumerate(records):
        if len(dofs) == 12:
            strains[i] = B @ u[dofs]
        else:
            inv = np.linalg.inv(x[cells[i,1:]]-x[cells[i,0]]).T
            grad = np.vstack((-inv.sum(axis=0),inv))
            strains[i] = [_quadratic_B(grad,q) @ u[dofs] for q in np.eye(4)]

    square = np.empty(len(faces))
    force = np.empty((len(faces),3))
    for i,(nodes,pair,n) in enumerate(zip(faces,adj,normal)):
        d = (_SHAPE @ delta[nodes])[:,None]
        stress = np.zeros((len(d),6))
        for cell,sign in zip(pair,(1,-1)):
            ids = np.argmax(nodes[:,None] == cells[cell],axis=1)
            alpha,law = laws[material_ids[cell]]
            free = d*alpha
            if law is not None:
                free += .5*d**2*law[0]
            stress += sign*(_SHAPE @ strains[cell,ids]-free) @ records[cell][2].T
        jump = stress[:,[[0,3,5],[3,1,4],[5,4,2]]] @ n
        force[i] = (_WEIGHTS @ jump)*(twice[i]/2)
        square[i] = _WEIGHTS @ (jump**2).sum(axis=1)
    largest = [dict(nodes=faces[i].tolist(),cells=adj[i].tolist(),normal=normal[i].tolist(),
                    centroid_m=x[faces[i]].mean(axis=0).tolist(),area_m2=float(twice[i]/2),
                    jump_N=force[i].tolist(),rms_Pa=float(np.sqrt(square[i])))
               for i in np.argsort(-square,kind="stable")[:limit]]
    return dict(count=len(faces),area_m2=float(twice.sum()/2),
                rms_Pa=float(np.sqrt(np.average(square,weights=twice))),largest=largest)
