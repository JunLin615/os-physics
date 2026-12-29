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


def _grid_patch(frame, x, faces, axis, center_m, length_m, width_m, tolerance_m=1e-10):
    from . import overlap
    center = np.asarray(center_m,float)
    if (center.shape != (3,) or not np.isfinite(center).all()
            or not 0 < length_m < np.inf or not 0 < width_m < np.inf):
        raise ValueError("check strain gauge center_m, length_m and width_m")
    a,b,c = x[faces].transpose(1,0,2)
    normals = np.cross(b-a,c-a)
    normal = normals[0]/np.linalg.norm(normals[0])
    transverse = np.cross(normal,axis)
    signs = np.array([[-1,-1],[-1,1],[1,1],[1,-1]])
    vertices = center+signs @ np.array([axis*length_m,transverse*width_m])/2
    # The overlay expects opposing winding. Preserve the shape order of
    # the reoriented solid faces for the subsequent strain interpolation.
    oriented = faces.copy()
    reverse = normals @ normal < 0
    oriented[reverse] = oriented[reverse,::-1]
    nodes, ids = np.unique(oriented,return_inverse=True)
    report = overlap.solve(frame, dict(nodes_m=vertices,triangles=[[0,1,2],[0,2,3]]),
                            dict(nodes_m=x[nodes],triangles=ids.reshape(-1,3)),
                            tolerance_m=tolerance_m, require_full=False, samples=True)
    if report["a"]["uncovered_faces"]:
        raise ValueError(f"uncovered strain gauge area {report['a']['uncovered_m2']} m²")
    inverse = np.linalg.inv(overlap.TRIANGLE_RULE)
    for sample in report["samples"]:
        yield oriented[sample["b_face"]],inverse @ sample["b_shape"]


def _calibration(spec):
    if (not isinstance(spec, dict)
            or set(spec) != {"source", "zero_strain", "drift_per_K", "range_delta_K"}
            or not isinstance(spec["source"], str) or not spec["source"].strip()):
        raise ValueError("gauge calibration needs source, zero_strain, drift_per_K and range_delta_K")
    limits = spec["range_delta_K"]
    if (not isinstance(limits, (list,tuple)) or len(limits) != 2
            or not all(type(v) in (float, int) and np.isfinite(v)
                       for v in (spec["zero_strain"], spec["drift_per_K"], *limits))
            or not limits[0] < limits[1]):
        raise ValueError("use finite gauge calibration values and increasing range_delta_K")
    return limits


def gauges(x, cells, records, u, material_ids, laws, delta_K, specs, stiffness_laws, frame):
    """Integrate normal strains and stress along a surface-mounted grid axis."""
    from itertools import combinations
    from ._radiation import _SHAPE, _WEIGHTS
    if not isinstance(specs, dict) or not specs:
        raise ValueError("strain_gauges needs named patches")
    owners = {}
    for index,cell in enumerate(cells):
        for tri in combinations(cell,3):
            key = tuple(sorted(tri))
            owners[key] = None if key in owners else index
    strains = _vertex_strains(x,cells,records,u)
    delta = np.zeros(len(x)) if delta_K is None else np.asarray(delta_K)
    reports = {}
    for name,spec in specs.items():
        if (not isinstance(name,str) or not name.strip() or "/" in name
                or set(spec)-{"footprint","offset_rad","calibration"} != {"axis","faces"}):
            raise ValueError("name each gauge and give axis and faces")
        axis = np.asarray(spec["axis"],float)
        faces = np.asarray(spec["faces"])
        if (axis.shape != (3,) or not 0 < np.linalg.norm(axis) < np.inf
                or faces.ndim != 2 or faces.shape[1] != 3 or not len(faces)
                or faces.dtype.kind not in "iu"):
            raise ValueError("provide a nonzero xyz gauge direction and triangular faces")
        axis = axis/np.linalg.norm(axis)
        limits = _calibration(spec["calibration"]) if "calibration" in spec else None
        normal = None
        seen = set()
        measure, center, total = 0., np.zeros(3), np.zeros(4)
        for face in faces:
            key = tuple(sorted(face))
            owner = owners.get(key)
            if owner is None or key in seen:
                raise ValueError("use unique exterior gauge faces")
            seen.add(key)
            a,b,c = x[face]
            n = np.cross(b-a,c-a)
            area = np.linalg.norm(n)/2
            if abs(n @ axis) > 2e-10*area:
                raise ValueError("gauge axis must be tangent to each triangle")
            if "offset_rad" in spec:
                # Anchor triangle winding need not point out of the owning cell.
                outward = n/(2*area)
                if outward @ (x[cells[owner]].mean(axis=0)-a) > 0:
                    outward = -outward
                if normal is None:
                    normal, origin = outward, a
                    tolerance = 1e-10*np.linalg.norm(np.ptp(x, axis=0))
                if (np.linalg.norm(normal-outward) > 1e-10
                        or abs(normal @ (a-origin)) > tolerance):
                    raise ValueError("rotating a gauge requires one outward planar surface")
        if normal is not None:
            angle = spec["offset_rad"]
            if type(angle) not in (int, float) or not np.isfinite(angle):
                raise ValueError("offset_rad requires a finite angle")
            axis = np.cos(angle)*axis + np.sin(angle)*np.cross(normal, axis)
        # Strain vector contains engineering shear. Stress contains tensor shear.
        projection = np.r_[axis**2,axis*np.roll(axis,-1)]
        stress_projection = projection*np.array([1,1,1,2,2,2])
        if "footprint" in spec:
            pieces = _grid_patch(frame, x, faces, axis, **spec["footprint"])
        else:
            pieces = ((face, np.eye(3)) for face in faces)
        for face, shape in pieces:
            owner = owners[tuple(sorted(face))]
            a,b,c = shape @ x[face]
            area = np.linalg.norm(np.cross(b-a,c-a))/2
            ids = np.argmax(face[:,None] == cells[owner],axis=1)
            weights = _SHAPE @ shape
            if limits is not None:
                corners = shape @ delta[face]
                tol = 1e-11*max(1., *map(abs, limits))
                if corners.min() < limits[0]-tol or corners.max() > limits[1]+tol:
                    raise ValueError(f"{name} gauge outside calibrated range_delta_K")
            d = weights @ delta[face]
            mid = material_ids[owner]
            alpha, law = laws[mid]
            expansion = d*(alpha @ projection)
            if law is not None:
                expansion += .5*d**2*(law[0] @ projection)
            strain = weights @ strains[owner,ids]
            stress = _trace_stress(strain,d[:,None],laws[mid],records[owner][2],
                                   stiffness_laws[mid],delta[cells[owner]].mean())
            total += area*(_WEIGHTS @ np.column_stack((strain @ projection, expansion,
                                                       stress @ stress_projection, d)))
            measure += area
            center += area*(a+b+c)/3
        if not measure > 0:
            raise ValueError("empty gauge area, check geometry")
        actual, free, normal, change = total/measure
        reports[name] = dict(axis=axis.tolist(),area_m2=float(measure),centroid_m=(center/measure).tolist(),
                             strain=float(actual),free_strain=float(free),elastic_strain=float(actual-free),
                             stress_Pa=float(normal),delta_K=float(change))
        if limits is not None:
            cal = spec["calibration"]
            value = actual + cal["zero_strain"] + change*cal["drift_per_K"]
            reports[name]["indicated_strain"] = float(value)
    return reports
