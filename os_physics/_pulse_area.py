"""Mortar quadrature in current bisector planes, with first-material memory."""

from itertools import groupby

import numpy as np
from scipy.sparse import csr_matrix, eye, kron

from ._pulse_active import Search
from .overlap import TRIANGLE_RULE, _clip, _shape


def _unit(v):
    norm = np.linalg.norm(v)
    if not norm > 0:
        raise ValueError("degenerate pulse contact face")
    return v/norm


def _normal(x):
    a, b, c = x
    return _unit(np.cross(b-a, c-a))


def _pieces(x, patches, normals, *, masks=False):
    for i, patch in enumerate(patches):
        for j, left in enumerate(patch["faces"]):
            a = x[left]
            na = _normal(a)
            if na @ normals[i] < 0:
                na = -na
            for k, right in enumerate(patch["other"]):
                b = x[right]
                nb = _normal(b)
                if nb @ normals[i] < 0:
                    nb = -nb
                if na @ nb <= 0 or min(na @ normals[i], nb @ normals[i]) <= 0:
                    raise ValueError("use mildly deformed, single-valued patch surfaces")
                n = _unit(na+nb)
                v = _unit(np.cross(n, a[1]-a[0]))
                axes = np.column_stack((np.cross(v,n), v))
                A, B = (a-a[0]) @ axes, (b-a[0]) @ axes
                for area, triangle in _clip(A, B):
                    L = _shape(A, np.linalg.inv(A[1:]-A[0]), triangle)
                    R = _shape(B, np.linalg.inv(B[1:]-B[0]), triangle)
                    if masks:
                        # Use the original partner to avoid inverting thin clipped tiles.
                        yield i, j, k, n, area, L, R, _shape(B, np.linalg.inv(B[1:]-B[0]), A)
                    else:
                        yield i, j, k, n, area, L, R


def _partition(cell, mask):
    """Split a convex polygon into its intersection and disjoint outside strips."""
    outside = []
    for plane in mask.T:
        d = cell @ plane
        d[abs(d) <= 32*np.finfo(float).eps] = 0.
        if d.max() <= 0:
            return None, None
        if d.min() >= 0:
            continue
        keep, drop = [], []
        for k, value in enumerate(d):
            prev = d[k-1]
            if (prev < 0 < value) or (prev > 0 > value):
                t = prev/(prev-value)
                cut = (1.-t)*cell[k-1]+t*cell[k]
                keep.append(cut)
                drop.append(cut)
            if value >= 0:
                keep.append(cell[k])
            if value <= 0:
                drop.append(cell[k])
        cell = np.array(keep)
        outside.append(np.array(drop))
    return cell, outside


def _eligible(cell, owners, depths, target):
    """Split overlapping projections at the affine zero-compression lines."""
    if len(owners) == 1:
        yield cell, 1
        return
    regions = [(cell, ())]
    for owner in owners:
        depth = depths[owner]
        scale = np.max(abs(depth))
        if not scale:
            continue
        plane = (depth/scale)[:, None]
        updated = []
        for polygon, active in regions:
            inside, outside = _partition(polygon, plane)
            if inside is None:
                updated.append((polygon, active))
            else:
                updated.extend((strip, active) for strip in outside)
                updated.append((inside, active+(owner,)))
        regions = updated
    for polygon, active in regions:
        # Keep all candidates on a separated region for subsequent closure.
        if not active or target in active:
            yield polygon, len(active or owners)


def _front(cell, owners, depths, target):
    """Clip to the upper envelope of affine signed compression.

    The most protruding layer wins even if all gaps are open. Planes
    coincident over the entire source chart retain symmetric shares.
    """
    count = 1
    for other in owners:
        if other == target:
            continue
        difference = depths[target]-depths[other]
        scale = np.max(abs(difference))
        if not scale:
            count += 1
            continue
        cell, _ = _partition(cell, (difference/scale)[:, None])
        if cell is None:
            return
    yield cell, count


def _shared(x, patches, normals, law, front=False):
    """Layer selection in each source material chart."""
    select = _front if front else _eligible
    for _, group in groupby(_pieces(x, patches, normals, masks=True), key=lambda p: p[:2]):
        pieces = list(group)
        partners = {p[2]: p[-1] for p in pieces}
        if len(partners) == 1:
            for piece in pieces:
                yield (*piece[:-1], 1)
            continue
        depths = {}
        for i,j,k,n,_,_,_,transform in pieces:
            if k not in depths:
                left = x[patches[i]["faces"][j]]
                right = x[patches[i]["other"][k]]
                # Evaluate separation on the source vertices, extrapolating
                # the opposing plane. Subtract a common origin first.
                gap = ((left-left[0])-transform @ (right-left[0])) @ n
                depths[k] = law[4,i]/law[0,i]-law[3,i]-gap
        for i,j,k,n,area,L,R,_ in pieces:
            # Work in barycentric coordinates of this clipped triangle.
            cells = [(np.eye(3), (k,))]
            for other, transform in partners.items():
                if other == k:
                    continue
                mask = L @ transform
                updated = []
                for cell, owners in cells:
                    inside, strips = _partition(cell, mask)
                    if inside is None:
                        updated.append((cell, owners))
                    else:
                        updated.extend((strip, owners) for strip in strips)
                        updated.append((inside, owners+(other,)))
                cells = updated
            local = {key: L @ d for key, d in depths.items()}
            tiles = (tile for polygon, owners in cells
                     for tile in select(polygon, owners, local, k))
            for cell, count in tiles:
                for t in range(2, len(cell)):
                    H = cell[[0,t-1,t]]
                    size = area*abs(np.linalg.det(H))/count
                    if size:
                        yield i,j,k,n,size,H @ L,H @ R,count


class Area(Search):
    """Renew both traces after each accepted step. No extension beyond old coverage."""

    def __init__(self, faces, patches, x, front=False):
        super().__init__(faces, patches, x)
        self.front = front
        self.reference += .5*(faces.area/faces.params[1]) @ (faces.q0**2).sum(axis=1)
        self.law, self.normals = [], []
        for i, patch in enumerate(patches):
            ids = np.flatnonzero(faces.index == i)
            if not len(ids) or "seat_z_m" in patch:
                raise ValueError("area search needs initial overlap and planar patches")
            n = faces.normal[ids[0]]
            nodes = x[np.unique(patch["faces"]+patch["other"])]
            if (np.linalg.norm(faces.normal[ids]-n, axis=1).max() > 1e-10
                    or np.max(abs((nodes-nodes[0]) @ n)) > 1e-10):
                raise ValueError("use one initially planar interface per area patch")
            self.normals.append(n)
            self.law.append(faces.params[:, ids[0]])
        self.law = np.array(self.law).T
        predicted = faces.params[3]-faces.params[4]/faces.params[0] - faces.B @ faces.offset
        if not np.allclose(predicted, faces.gap, atol=1e-12, rtol=1e-10):
            raise ValueError("area search needs geometric gaps without extra wear offsets")
        self.previous = {}
        for i, j, k, n, area, L, R, count in _shared(x, patches, self.normals, self.law, self.front):
            self.previous.setdefault((i,j), []).append((L[:,1:],count))
        faces.q = faces.q0
        self.old_positions = faces.pos

    def source_memory(self, faces, seed=None):
        """Lift P1 nodal values or return full-source L2 moments with zero extension."""
        from .solid_pulse import shear_basis
        from .frame import _array

        starts = np.cumsum([0]+[len(p["faces"]) for p in self.patches])
        basis = shear_basis(self.normals)
        shape = (3*starts[-1], 2)
        if seed is None:
            rhs = np.zeros(shape)
            coverage = np.zeros(starts[-1])
        else:
            values = _array(seed, shape, "source_shear_Pa")
            out = np.zeros_like(faces.q)
        for k, (i, j, L, weight) in enumerate(self.material):
            slot = starts[i]+j
            vertices = slice(3*slot, 3*slot+3)
            points = slice(3*k, 3*k+3)
            a, n = self.normals[i], faces.normal[3*k]
            # Shortest rotation of the reference basis to the current bisector.
            axes = basis[i]-np.outer(basis[i] @ n, a+n)/(1+a @ n)
            if seed is None:
                rhs[vertices] += weight * L.T @ (faces.q[points] @ axes.T)
                coverage[slot] += 3*weight
            else:
                out[points] = L @ values[vertices] @ axes
        if seed is not None:
            return out
        # Inverse of the P1 consistent mass matrix divided by triangle area.
        blocks = rhs.reshape(-1,3,2)
        nodal = 12*blocks-3*blocks.sum(axis=1,keepdims=True)
        return dict(source_shear_Pa=nodal.reshape(shape).tolist(),
                    source_coverage=coverage.tolist())

    def map(self, faces, u):
        reference = self.x+faces.offset.reshape(self.x.shape)
        current = reference+u.reshape(self.x.shape)
        indices, source, target, normal, areas, columns, weights, shear = ([] for _ in range(8))
        next_regions = {}
        material = []
        added = 0.
        multiplicity = []
        for i, j, k, n, area, L, R, copies in _shared(current, self.patches, self.normals, self.law, self.front):
            multiplicity.extend([copies]*3)
            patch = self.patches[i]
            left, right = patch["faces"][j], patch["other"][k]
            triangle = L[:,1:]
            next_regions.setdefault((i,j), []).append((triangle,copies))
            old = self.previous.get((i,j), [])
            reference_area = .5*abs(np.linalg.det(L))
            material.append((i, j, TRIANGLE_RULE @ L, 2*reference_area/(3*copies)))
            covered = sum(size/m for previous,m in old for size, _ in _clip(triangle, previous))
            if reference_area:
                added += area*max(0., 1-covered/reference_area)
            if hasattr(self, "donor"):
                self.tiles.append(((i,j),triangle,n,copies))
                # A frictionless patch has identically zero shear, including
                # slivers on which a material P1 inverse is unresolved.
                if self.law[2,i] == 0:
                    shear.extend(np.zeros((3,3)))
                else:
                    shear.extend(_project(triangle, n, self.donor.get((i,j), [])))
            for l, r in zip(TRIANGLE_RULE @ L, TRIANGLE_RULE @ R):
                indices.append(i)
                source.append(j)
                target.append(k)
                normal.append(n)
                areas.append(area/3)
                columns.extend([*left, *right])
                weights.extend([*l, *-r])
                if hasattr(self, "donor"):
                    continue
                q = np.zeros(3)
                for previous,_ in old:
                    edge = previous[1:]-previous[0]
                    if np.linalg.det(edge) == 0:
                        continue
                    coord = _shape(previous, np.linalg.inv(edge), l[None,1:])
                    if coord.min() >= -1e-12:
                        ids = np.flatnonzero(faces.index == i)
                        distance = np.linalg.norm(self.old_positions[ids]-l @ self.x[left], axis=1)
                        nearest = ids[distance.argmin()]
                        # Minimum rotation that transports a tangent vector.
                        a = faces.normal[nearest]
                        q = faces.q[nearest]
                        q = q-(q @ n)*(a+n)/(1+a @ n)
                        break
                shear.append(q)
        count = len(indices)
        faces.index = np.asarray(indices, int)
        faces.normal = np.asarray(normal).reshape(-1,3)
        faces.area = np.asarray(areas)
        faces.params = self.law[:,faces.index]
        self.columns, self.weights = columns, weights
        faces.G = csr_matrix((weights, columns, 6*np.arange(count+1)), shape=(count,len(current)))
        faces.jump = kron(faces.G, eye(3), format="csr")
        trace = csr_matrix((-faces.normal.ravel(), np.arange(3*count), 3*np.arange(count+1)),
                           shape=(count,3*count))
        faces.B = trace @ faces.jump
        faces.k = faces.params[0]*faces.area
        faces.gap = faces.params[3]-faces.params[4]/faces.params[0]+(
            (faces.G @ reference)*faces.normal).sum(axis=1)
        faces.local = faces.params.copy()
        faces.local[3], faces.local[4] = faces.gap, 0.
        faces.q = np.asarray(shear).reshape(-1,3)
        faces.q0 = np.zeros_like(faces.q)
        faces.p0 = np.zeros(count)
        left = faces.G.maximum(0.)
        right = (-faces.G).maximum(0.)
        self.positions = left @ current
        self.old_positions = left @ self.x
        self.target = target
        faces.pos = self.positions
        self.material = material
        self.previous = next_regions
        self.geometry = dict(source=source, target=target, area_m2=areas, multiplicity=multiplicity,
                             projected_m2=float(sum(areas)), entered_m2=float(added),
                             normal=faces.normal.tolist(), source_reference_m=self.old_positions.tolist(),
                             target_reference_m=(right @ self.x).tolist(),
                             target_m=(right @ current).tolist(), patch=indices)


def _project(triangle, normal, pieces):
    """L2 projection from old material triangles, with zero extension."""
    rhs = np.zeros((3,3))
    for previous, old_normal, nodal in pieces:
        for size, region in _clip(triangle, previous):
            points = TRIANGLE_RULE @ region
            old = _shape(previous, np.linalg.inv(previous[1:]-previous[0]), points)
            new = _shape(triangle, np.linalg.inv(triangle[1:]-triangle[0]), points)
            q = old @ nodal
            q -= np.outer(q @ normal, old_normal+normal)/(1+old_normal @ normal)
            rhs += size/3*(new.T @ q)
    # Consistent P1 mass inverse, followed by sampling at the Gauss points.
    area = .5*abs(np.linalg.det(triangle[1:]-triangle[0]))
    if not area:
        raise ValueError("unresolved swept material triangle")
    return TRIANGLE_RULE @ ((12*rhs-3*rhs.sum(axis=0))/area)


class Swept(Area):
    """Transfer a discontinuous P1 traction on the common material domain."""

    def __init__(self, faces, patches, x, front=False):
        super().__init__(faces, patches, x, front)
        self.tiles = None

    def map(self, faces, u):
        old = {}
        if self.tiles is None:
            for (i,j), triangles in self.previous.items():
                q = faces.q[faces.index == i]
                if self.patches[i].get("nonmatching"):
                    if not np.all(q == q[0]):
                        raise ValueError("use uniform initial shear on each nonmatching swept patch")
                    q = np.repeat(q[:1],3,axis=0)
                else:
                    q = q[3*j:3*j+3]
                for tri, copies in triangles:
                    nodal = np.column_stack((1-tri.sum(axis=1),tri)) @ q
                    old.setdefault((i,j), []).append((tri,self.normals[i],nodal/copies))
        else:
            for slot, (key, tri, normal, copies) in enumerate(self.tiles):
                nodal = np.linalg.solve(TRIANGLE_RULE, faces.q[3*slot:3*slot+3])
                old.setdefault(key, []).append((tri,normal,nodal/copies))
        self.tiles = []
        self.donor = old
        super().map(faces, u)
        del self.donor

    def advance(self, faces, system, demand, free, u, dt):
        from copy import deepcopy

        # Rebuild each trial from the same accepted shear. Never commit
        # dissipation or reproject through unsuccessful predictor meshes.
        guess = u
        for iteration in range(40):
            trial = deepcopy(faces)
            trial.search.map(trial, guess)
            remap = trial.energy(u)-faces.energy(u)
            result = trial.advance(system, demand, free, u, dt)
            updated = u + .5*dt*result[0]
            error = np.linalg.norm(updated-guess)
            if error <= 1e-12*max(1., np.linalg.norm(updated)):
                result[-1].update(midpoint_iterations=iteration+1, midpoint_error_m=float(error),
                                  midpoint_remap_J=remap)
                return trial, result
            guess = updated
        raise ValueError("swept contact midpoint unresolved, reduce dt_s")


def chord_candidates(patches, start, end, fraction):
    """Bound travel on projected swept pairs over a linear trial chord."""
    candidates, limit = [], 1.
    for i, patch in enumerate(patches):
        for j, left in enumerate(patch["faces"]):
            for k, right in enumerate(patch["other"]):
                a, b = start[left], start[right]
                c, d = end[left], end[right]
                # The six projected edge normals are separating axes at
                # entry. Extrema of each vertex difference are bounded by
                # the endpoint extrema. Interpolate those bounds in time.
                na, nb = _normal(a), _normal(b)
                n = _unit(na+nb if na @ nb >= 0 else na-nb)
                edges = [np.roll(face, -1, axis=0)-face for face in (a,b)]
                axes = np.cross(n, np.vstack(edges))
                first = (a[:,None]-b).reshape(-1,3)
                last = (c[:,None]-d).reshape(-1,3)
                lo, hi = 0., 1.
                for axis in np.vstack((axes,-axes)):
                    p = np.max(first @ axis)
                    q = np.max(last @ axis)
                    if max(p,q) < 0:
                        hi = -1.
                        break
                    if p < 0:
                        lo = max(lo,p/(p-q))
                    if q < 0:
                        hi = min(hi,p/(p-q))
                if hi <= lo:
                    continue
                altitude = min(np.linalg.norm(np.cross(e[0],e[1]))/
                               np.linalg.norm(e,axis=1).max() for e in edges)
                travel = np.linalg.norm(last-first,axis=1).max()
                if travel > fraction*altitude:
                    # Stay outside remote encounters for large free flights.
                    limit = min(limit,max(.95*lo,fraction*altitude/travel))
                candidates.append(dict(pair=[i,j,k], window=[float(lo),float(hi)],
                                       travel_m=float(travel), altitude_m=float(altitude)))
    return candidates, float(limit)


def _positive_windows(p, control, q):
    """Intervals with nonnegative quadratic Bernstein support, including touches."""
    # Rescale before squaring. For nearly linear motion avoid subtracting
    # similar roots by recovering the smaller root from the product.
    scale = max(abs(p), abs(control), abs(q))
    if scale == 0. or min(p, control, q) >= 0.:
        return [(0., 1.)]
    if max(p, control, q) < 0.:
        return []
    p, control, q = p/scale, control/scale, q/scale
    a, b = p-2*control+q, control-p
    disc = control*control-p*q
    if not a:
        root = -.5*p/b
        return [(0., root)] if p >= 0. and q < 0. else [(root, 1.)]
    if disc == 0. and a > 0.:
        return [(0., 1.)]
    if disc < 0.:
        return [(0., 1.)] if a > 0. else []
    v = -b-np.copysign(np.sqrt(disc), b)
    lo, hi = sorted((v/a, p/v)) if v else (0., 0.)
    spans = [(lo, hi)] if a < 0. else [(0., lo), (hi, 1.)]
    return [(max(0., x), min(1., y)) for x,y in spans if y >= 0. and x <= 1.]


def curve_candidates(patches, start, end, endpoint_step, fraction, resolution, moving=False):
    """Projected quadratic bounds matching both endpoint velocities of a midpoint step."""
    control = end-.5*endpoint_step
    candidates, limit = [], 1.
    for i, patch in enumerate(patches):
        for j, left in enumerate(patch["faces"]):
            for k, right in enumerate(patch["other"]):
                a, b = start[left], start[right]
                na, nb = _normal(a), _normal(b)
                n = _unit(na+nb if na @ nb >= 0 else na-nb)
                edges = [np.roll(face, -1, axis=0)-face for face in (a,b)]
                axes = np.cross(n, np.vstack(edges))
                delta = np.array([(x[left,None]-x[right]).reshape(-1,3)
                                  for x in (start, control, end)])
                topology = []
                if moving:
                    from ._pulse_bisector import windows
                    spans = windows(*(x[[left,right]] for x in (start,control,end)), topology=topology)
                else:
                    # Nonnegative Bernstein weights let us move the maximum
                    # over vertex pairs inside the sum for an upper bound.
                    spans = [(0., 1.)]
                    for axis in np.vstack((axes,-axes)):
                        support = (delta @ axis).max(axis=1)
                        windows = _positive_windows(*support)
                        spans = [(max(x,u), min(y,v)) for x,y in spans for u,v in windows
                                 if max(x,u) <= min(y,v)]
                        if not spans:
                            break
                if not spans:
                    continue
                altitude = min(np.linalg.norm(np.cross(e[0],e[1]))/
                               np.linalg.norm(e,axis=1).max() for e in edges)
                speed = 2*np.linalg.norm(np.diff(delta,axis=0),axis=2).max()
                # Split at closest approach to zero relative centroid
                # speed, so retracing the same displacement cannot
                # cancel both halves of a resolved friction excursion.
                initial, final = np.diff(delta.mean(axis=1),axis=0)
                change = final-initial
                turn = -(initial @ change)/(change @ change) if change.any() else -1.
                for lo,hi in spans:
                    candidates.append(dict(pair=[i,j,k], window=[float(lo),float(hi)],
                                           speed_bound_m=float(speed), altitude_m=float(altitude)))
                    if topology:
                        candidates[-1]["topology"] = [t for t in topology if lo < t < hi]
                    if hi <= lo:
                        continue
                    if lo < turn < hi and resolution < turn < 1.-resolution:
                        candidates[-1]["turn"] = float(turn)
                        limit = min(limit,turn)
                    if speed > fraction*altitude:
                        limit = min(limit,max(.95*lo,fraction*altitude/speed))
                    if 0. < lo and hi < 1.:
                        # Even a tiny corner crossing can be shorter than
                        # the altitude limit. Try an interior witness.
                        limit = min(limit,.5*(lo+hi))
                if len(spans) > 1 and spans[0][1] < spans[1][0]:
                    # Already loaded, then separate and reload.
                    limit = min(limit,.5*(spans[0][1]+spans[1][0]))
    return candidates, float(limit)
