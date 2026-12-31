"""Continuous edge recovery and isoparametric optical sampling for small strain."""
from itertools import combinations

import numpy as np
from scipy.spatial import cKDTree


def _recover(x, values, edges):
    """Evaluate local quadratic fits at shared edge midpoints."""
    tree = cKDTree(x)
    center = x[edges].mean(axis=1)
    result = []
    for p in center:
        size = min(24, len(x))
        while True:
            distances, _ = tree.query(p, size)
            # Include an entire tied shell, e.g. on rotationally symmetric rings.
            ids = sorted(tree.query_ball_point(p, distances[-1]*(1+1e-12)))
            offsets = x[ids]-p
            a,b,c = (offsets / np.maximum(np.max(abs(offsets), axis=0), 1e-30)).T
            design = np.column_stack([np.ones(len(ids)),a,b,c,a*a,b*b,c*c,a*b,b*c,c*a])
            coefficients, _, rank, _ = np.linalg.lstsq(design, values[ids], rcond=1e-11)
            if rank == 10:
                result.append(coefficients[0])
                break
            if size == len(x):
                raise ValueError("quadratic field recovery needs a full rank 3D patch, refine lens")
            size = min(2*size, len(x))
    return np.asarray(result)


def _correction(values, mid, ids):
    # w.T @ C @ w is the quadratic departure from linear interpolation.
    count = len(ids)
    C = np.zeros((count,count,values.shape[1]))
    for a,b in combinations(range(count),2):
        edge = tuple(sorted((ids[a], ids[b])))
        C[a,b] = C[b,a] = 2*mid[edge]-values[ids[a]]-values[ids[b]]
    return C


class Fields:
    def __init__(self, case, motion, index, law, faces):
        material, = case["materials"]
        if set(material)-{"nu","E_Pa","rho_kg_m3","alpha_per_K"} or "nu" not in material:
            raise ValueError("quadratic rays require constant isotropic elasticity and expansion")
        self.mu = material["E_Pa"]/(2*(1+material["nu"]))
        self.x = np.asarray(case["nodes_m"])
        self.cells = np.asarray(case["tetrahedra"])
        edges = sorted({tuple(sorted(e)) for ids in self.cells for e in combinations(ids,2)})
        values = np.column_stack((motion["displacement_m"],case["delta_K"]))
        self.temperature = "quadratic_recovery"
        if "thermal_edges" in case:
            self.temperature = "quadratic_heat"
            mid = np.empty((len(edges), 4))
            thermal = {tuple(e): t for e, t in zip(case["thermal_edges"], case["mid_delta_K"])}
            mid[:, 3] = [thermal[e] for e in edges]
        else:
            mid = _recover(self.x, values, np.array(edges))
        self.displacement = "quadratic_recovery"
        if "mid_edges" in motion:
            self.displacement = "quadratic_solid"
            known = {tuple(sorted(e)): d for e,d in zip(motion["mid_edges"], motion["mid_displacement_m"])}
            mid[:,:3] = [known[e] for e in edges]
        for field in (values, mid):
            field[:,3] = index+law.get("dn_per_K",0.)*field[:,3]
            if not np.all(field[:,3]>0):
                raise ValueError("nonpositive recovered index")
        self.values = values
        self.mid = dict(zip(edges,mid))
        self.faces = faces
        self.tri = (self.x+values[:,:3])[np.asarray(faces)]
        self.C = np.array([_correction(values,self.mid,f)[:,:,:3] for f in faces])

    def first(self, origin, direction, epsilon):
        from ._lens_trace import _basis
        # Project onto the plane transverse to the launch. Reject only if
        # the quadratic Bezier control hull cannot contain the origin.
        projection = _basis(direction)
        tri = (self.tri-origin) @ projection
        C = self.C @ projection
        hull = (tri[:,None]+tri[:,:,None]+C)/2
        possible = ((hull.min((1,2)) <= epsilon) & (hull.max((1,2)) >= -epsilon)).all(axis=1)
        hits = []
        for i in np.flatnonzero(possible):
            w = np.full(3,1/3)
            for _ in range(12):
                curve = np.einsum("i,ijc->jc",w,C[i])
                residual = w @ (tri[i]+curve)
                if np.linalg.norm(residual) < epsilon*.01:
                    if min(w) >= -1e-11:
                        curve = np.einsum("i,ijc->jc",w,self.C[i])
                        point = w @ (self.tri[i]+curve)
                        distance = (point-origin) @ direction
                        if distance > epsilon:
                            a,b,c = self.tri[i]+2*curve
                            normal = np.cross(b-a,c-a)
                            hits.append((distance,int(i),point,normal/np.linalg.norm(normal)))
                    break
                a,b,c = tri[i]+2*curve
                try:
                    step = np.linalg.solve(np.array([b-a,c-a]).T,residual)
                except np.linalg.LinAlgError:
                    break
                w[1:] -= step
                w[0] += step.sum()
                if min(w)<-2:
                    break
        if hits:
            hits.sort(key=lambda row:row[0])
            distance,i,p,n = hits[0]
            ties = [h for h in hits if h[0]-distance <= epsilon]
            return i,[h[1] for h in ties],p,n,np.array([h[3] for h in ties])

    def cell(self, i):
        ids = self.cells[i]
        xyz = self.x[ids]
        u = self.values[ids]
        C = _correction(self.values,self.mid,ids)
        inv = np.linalg.inv((xyz[1:]-xyz[0]).T)
        grad = np.vstack((-inv.sum(axis=0), inv))

        def sample(point):
            w = grad @ (point-xyz[0])
            w[0] += 1.
            for _ in range(8):
                curve = np.einsum("i,ijc->jc",w,C)
                value = w @ (u+curve)
                deriv = (u+2*curve).T @ grad
                F = np.eye(3)+deriv[:3]
                if np.linalg.det(F) <= 0:
                    raise ValueError("inverted quadratic lens mapping")
                physical = grad @ np.linalg.inv(F)
                error = (w @ xyz + value[:3])-point
                if np.linalg.norm(error) < 1e-14:
                    # Hydrostatic stress cancels in the transverse splitting.
                    sigma = self.mu*(deriv[:3]+deriv[:3].T)
                    return w, value[3], (u+2*curve)[:,3] @ physical, sigma, physical
                w -= physical @ error
            raise ValueError("unresolved quadratic lens inverse")
        return sample
