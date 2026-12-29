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


def _trace_stress(mechanical, d, expansion, D, stiffness, mean):
    alpha, law = expansion
    free = d*alpha
    if law is not None:
        free += .5*d**2*law[0]
    stress = (mechanical-free) @ D.T
    if stiffness is not None:
        # D in the cell record is evaluated at the centroid.
        stress += (d-mean)*((mechanical-free) @ stiffness[0].T)
    return stress


def traction(x, cells, records, u, material_ids, laws, delta_K, limit, stiffness_laws):
    """Compare the vector traction traces, including quadratic thermal strain."""
    from ._radiation import _SHAPE, _WEIGHTS

    if any(stiffness_laws):
        # Cubic thermal stress, so squared jumps reach degree six.
        a, w = np.polynomial.legendre.leggauss(4)
        p, q = np.meshgrid((1+a)/2, (1+a)/2)
        _SHAPE = np.stack((p, (1-p)*q, (1-p)*(1-q)), axis=-1).reshape(-1, 3)
        _WEIGHTS = (np.outer(w, w)*(1-p)/2).ravel()
    geometry = interior(x,cells)
    if geometry is None:
        return dict(count=0,area_m2=0.,rms_Pa=None,largest=[])
    faces, adj, normal, twice = geometry
    delta = np.zeros(len(x)) if delta_K is None else np.asarray(delta_K)
    strains = _vertex_strains(x,cells,records,u)
    square = np.empty(len(faces))
    force = np.empty((len(faces),3))
    for i,(nodes,pair,n) in enumerate(zip(faces,adj,normal)):
        d = (_SHAPE @ delta[nodes])[:,None]
        stress = np.zeros((len(d),6))
        for cell,sign in zip(pair,(1,-1)):
            ids = np.argmax(nodes[:,None] == cells[cell],axis=1)
            mid = material_ids[cell]
            stress += sign*_trace_stress(_SHAPE @ strains[cell,ids], d, laws[mid], records[cell][2],
                                         stiffness_laws[mid], delta[cells[cell]].mean())
        jump = stress[:,[[0,3,5],[3,1,4],[5,4,2]]] @ n
        force[i] = (_WEIGHTS @ jump)*(twice[i]/2)
        square[i] = _WEIGHTS @ (jump**2).sum(axis=1)
    largest = [dict(nodes=faces[i].tolist(),cells=adj[i].tolist(),normal=normal[i].tolist(),
                    centroid_m=x[faces[i]].mean(axis=0).tolist(),area_m2=float(twice[i]/2),
                    jump_N=force[i].tolist(),rms_Pa=float(np.sqrt(square[i])))
               for i in np.argsort(-square,kind="stable")[:limit]]
    return dict(count=len(faces),area_m2=float(twice.sum()/2),
                rms_Pa=float(np.sqrt(np.average(square,weights=twice))),largest=largest)


def _vertex_strains(x,cells,records,u):
    from .solid import _quadratic_B
    # Mechanical strain is at most linear, so its four vertex values suffice.
    strains = np.empty((len(cells),4,6))
    for i,(dofs,B,_,_,_) in enumerate(records):
        if len(dofs) == 12:
            strains[i] = B @ u[dofs]
        else:
            inv = np.linalg.inv(x[cells[i,1:]]-x[cells[i,0]]).T
            grad = np.vstack((-inv.sum(axis=0),inv))
            strains[i] = [_quadratic_B(grad,q) @ u[dofs] for q in np.eye(4)]

    return strains


def sections(x,cells,records,u,material_ids,laws,delta_K,planes,coords,internal,stiffness_laws):
    """Integrate global traction and its first moment about each plane origin."""
    from ._heat_section import PlaneCut
    from ._radiation import _SHAPE, _WEIGHTS

    if not isinstance(planes,dict):
        raise ValueError("force_sections requires named planes")
    strains = _vertex_strains(x,cells,records,u)
    delta = np.zeros(len(x)) if delta_K is None else np.asarray(delta_K)
    result = {}
    for name,spec in planes.items():
        if not isinstance(name,str) or not name or "/" in name:
            raise ValueError("choose a force section name without slash")
        cut = PlaneCut(x,cells,**spec)
        origin = np.asarray(spec["origin_m"],float)
        force = np.zeros(3)
        moment = np.zeros(3)
        for cell,triangle,area in zip(cut.ids,cut.weights,cut.areas):
            shape = _SHAPE @ triangle
            d = (shape @ delta[cells[cell]])[:,None]
            mid = material_ids[cell]
            stress = _trace_stress(shape @ strains[cell], d, laws[mid], records[cell][2],
                                   stiffness_laws[mid], delta[cells[cell]].mean())
            load = stress[:,[[0,3,5],[3,1,4],[5,4,2]]] @ cut.normal
            arm = shape @ (x[cells[cell]]-origin)
            force += area*(_WEIGHTS @ load)
            moment += area*(_WEIGHTS @ np.cross(arm,load))
        # The force across the cut balances all loads on its minus side.
        # Include mid-edge DOFs, with ties assigned to the opposite trace.
        distance = cut.distances(coords)
        minus = distance <= 0 if cut.side == "plus" else distance < 0
        nodal = -internal[minus].sum(axis=0)
        torque = -np.cross(coords[minus]-origin,internal[minus]).sum(axis=0)
        result[name] = dict(nodal_force_N=nodal.tolist(),nodal_moment_Nm=torque.tolist(),
                            section_minus_nodal_N=(force-nodal).tolist(),
                            section_minus_nodal_Nm=(moment-torque).tolist(),
                            area_m2=float(cut.areas.sum()),normal=cut.normal.tolist(),
                            origin_m=origin.tolist(),side=cut.side,cells=len(np.unique(cut.ids)),
                            force_N=force.tolist(),moment_Nm=moment.tolist())
    return result
