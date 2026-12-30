"""Small-strain elastic guides and fixed, frictionless unilateral stops."""
from collections import Counter
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix, diags

from ._sparse import factor


def _rule():
    # Symmetric degree-four triangle quadrature, normalized to unit area.
    for a, weight in ((.445948490915965, .223381589678011),
                      (.091576213509771, .109951743655322)):
        for i in range(3):
            yield np.roll([a,a,1-2*a], i), weight


def _subdivide(vertices, depth):
    if depth == 0:
        yield vertices
        return
    a,b,c = vertices
    ab,ac,bc = (a+b)/2,(a+c)/2,(b+c)/2
    for child in ((a,ab,ac),(ab,b,bc),(ac,bc,c),(ab,bc,ac)):
        yield from _subdivide(np.array(child),depth-1)


def _integration(depth):
    for vertices in _subdivide(np.eye(3),depth):
        for local,weight in _rule():
            yield local @ vertices, weight/4**depth


def _coverage(displacement, area):
    # Recover P2 Bernstein coefficients from the six evaluations on each
    # subtriangle. The convex hull encloses the computed gap polynomial,
    # even when no quadrature sample lies in its positive region.
    basis = np.array([list(L**2)+[2*i*j for i,j in combinations(L,2)] for L,_ in _rule()])
    coefficients = np.linalg.solve(basis,displacement.reshape(-1,6).T).T
    weights = area.reshape(-1,6).sum(axis=1)
    lower = weights[coefficients.min(axis=1)>0].sum()
    upper = weights[coefficients.max(axis=1)>0].sum()
    return dict(active_area_range_m2=[float(lower),float(upper)],
                compression_ceiling_m=float(max(0.,coefficients.max())))


def _samples(groups, x, cells, edges, size):
    exterior = Counter(tuple(sorted(face)) for cell in cells for face in combinations(cell,3))
    mids = {tuple(edge): len(x)+i for i,edge in enumerate(edges or ())}
    columns, data, weights, points, patches = [], [], [], [], []
    for spec in groups:
        if (not isinstance(spec,dict) or set(spec)-{"gap_m","rest_m","subdivisions"} != {"faces","normal","stiffness_N_m3"}
                or not isinstance(spec["faces"],list) or not spec["faces"]):
            raise ValueError("stop requires faces, normal, stiffness_N_m3 and optional gap_m")
        if "rest_m" in spec and ("gap_m" in spec or type(spec["rest_m"]) not in (float,int)
                                 or not np.isfinite(spec["rest_m"])):
            raise ValueError("use finite signed rest_m only on bilateral stops without gap_m")
        depth = spec.get("subdivisions",0)
        if type(depth) is not int or not 0 <= depth <= 5:
            raise ValueError("stop subdivisions must be an integer from 0 to 5")
        rule = list(_integration(depth))
        n = np.asarray(spec["normal"])
        k, gap = spec["stiffness_N_m3"], spec.get("gap_m",0.)
        if (n.shape != (3,) or n.dtype.kind not in "iuf" or not 0 < np.linalg.norm(n) < np.inf
                or type(k) not in (int,float) or not 0 < k < np.inf
                or type(gap) not in (int,float) or not 0 <= gap < np.inf):
            raise ValueError("stop requires nonzero normal, positive stiffness and nonnegative gap")
        n = n/np.linalg.norm(n)
        start = len(points)
        for face in spec["faces"]:
            if (not isinstance(face,list) or any(type(i) is not int for i in face)
                    or exterior.pop(tuple(sorted(face)),0) != 1):
                raise ValueError("use exterior triangles once across stops")
            ids = sorted(face)
            a,b,c = x[ids]
            area = np.linalg.norm(np.cross(b-a,c-a))/2
            if mids:
                ids += [mids[pair] for pair in combinations(ids,2)]
            dofs = (3*np.asarray(ids)[:,None]+np.arange(3)).ravel()
            for L,w in rule:
                shape = L if not mids else np.r_[L*(2*L-1),[4*i*j for i,j in combinations(L,2)]]
                columns.append(dofs)
                data.append(np.outer(shape,n).ravel())
                weights.append(area*w)
                points.append(L @ [a,b,c])
        patches.append((slice(start,len(points)),n,k,spec.get("rest_m",gap),"gap_m" in spec))
    rows = np.repeat(np.arange(len(points)),len(columns[0]))
    B = coo_matrix((np.ravel(data),(rows,np.ravel(columns))),shape=(len(points),size)).tocsr()
    B.eliminate_zeros()
    return B, np.array(weights), np.array(points), patches


def equilibrium(groups, x, cells, edges, K, f, u, tangent, hint, *, history=None):
    """Damped active-set Newton on the projected convex spring potential."""
    if any(isinstance(g, dict) and "clip_P1" in g for g in groups):
        from ._cut_stop import equilibrium as cut
        if len(groups) != 1:
            raise ValueError("clip_P1 requires a single stop")
        return cut(groups[0], x, cells, edges, K, f, u, tangent, hint)
    B, area, points, patches = _samples(groups,x,cells,edges,len(u))
    stiffness = area.copy()
    gaps = np.zeros_like(area)
    bilateral = np.zeros(len(area),bool)
    for s,n,k,gap,one_way in patches:
        stiffness[s] *= k
        gaps[s] = gap
        bilateral[s] = not one_way
    base = tangent.T @ K @ tangent
    normal = B @ tangent
    # A detached stop cannot be counted on to suppress a rigid mode.
    detached = None
    if base.shape[0] and not bilateral.all():
        detached = factor(base + normal.T @ diags(stiffness*bilateral) @ normal,hint)
    def record(fraction, accepted):
        # Compare the line model to a fresh projection of the rounded update.
        predicted = d+fraction*advance
        actual = B @ u - gaps
        history.append(dict(iteration=iteration, fraction=float(fraction), accepted=accepted,
                            initial=np.flatnonzero(active).tolist(),
                            predicted=np.flatnonzero(bilateral | (predicted > 0)).tolist(),
                            actual=np.flatnonzero(bilateral | (actual > 0)).tolist(),
                            projection_difference_m=float(max(abs(predicted-actual)))))

    for iteration in range(1,65):
        d = B @ u - gaps
        active = bilateral | (d > 0)
        if not base.shape[0]:
            break
        elastic = tangent.T @ (K @ u - f)
        grad = elastic + normal.T @ (stiffness*active*d)
        # Reuse the rigid-mode check only for an identical first tangent.
        # Release it before factoring any different contact set.
        if detached is not None and np.array_equal(active, bilateral):
            step = detached(-grad)
            detached = None
        else:
            detached = None
            H = base + normal.T @ diags(stiffness*active) @ normal
            step = factor(H,hint)(-grad)
        advance = normal @ step
        if np.array_equal(active,bilateral | (d+advance > 0)):
            u += tangent @ step
            # At a nearly closed gap the rounded update can move a point
            # across zero even when d + advance kept the same sign.
            unchanged = np.array_equal(active, bilateral | (B @ u - gaps > 0))
            if history is not None:
                record(1., unchanged)
            if unchanged:
                break
            continue
        # Minimize along the search direction when a full step overshoots.
        slope, curve = elastic @ step, step @ (base @ step)
        lo, hi = 0.,1.
        for _ in range(48):
            t = hi if _ == 0 else (lo+hi)/2
            trial = d+t*advance
            derivative = slope+t*curve + advance @ (stiffness*np.where(bilateral,trial,trial.clip(min=0)))
            if derivative <= 0:
                lo = t
                if t == 1.:
                    break
            else:
                hi = t
        u += tangent @ (lo*step)
        if history is not None:
            record(lo, False)
    else:
        raise ValueError("stop equilibrium did not converge in 64 steps; check gap and stiffness")
    d = B @ u - gaps
    active = bilateral | (d > 0)
    load = -stiffness*active*d
    results = []
    for spec,(s,n,k,gap,one_way) in zip(groups, patches):
        force = load[s,None]*n
        energy = float(-.5*load[s] @ d[s])
        coverage = _coverage(d[s],area[s]) if one_way else {}
        initial = 0. if one_way else .5*k*float(area[s].sum())*gap**2
        if not one_way and "rest_m" in spec:
            coverage.update(rest_m=gap, initial_energy_J=initial)
        results.append(dict(unilateral=one_way,area_m2=float(area[s].sum()),
                            samples=s.stop-s.start,**coverage,
                            active_area_m2=float(area[s] @ active[s]),
                            normal_force_N=float(load[s].sum()),force_N=force.sum(axis=0).tolist(),
                            moment_Nm=np.cross(points[s],force).sum(axis=0).tolist(),
                            energy_J=energy,work_on_solid_J=initial-energy,
                            peak_compression_m=float(max(0.,d[s].max()))))
    nodal = B.T @ load
    return K @ u - f - nodal, results, iteration, nodal
