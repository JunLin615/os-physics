"""Diffuse first-hit exchange for small, closed triangulated cavities."""

from collections import Counter

import numpy as np
from scipy.stats import qmc


def _hits(start, rays, source, triangles, normals, frames):
    distance = np.full(len(start), np.inf)
    target = np.full(len(start), -1)
    for j, tri in enumerate(triangles):
        if j == source:
            continue
        dot = rays @ normals[j]
        t = np.divide((tri[0]-start) @ normals[j], dot,
                      out=np.zeros_like(dot), where=abs(dot) > 1e-14)
        ids = np.flatnonzero((t > 0) & (t < distance))
        if not len(ids):
            continue
        points = start[ids] - tri[0] + t[ids, None]*rays[ids]
        uv = points @ frames[j]
        hits = ids[(uv.min(axis=1) >= -1e-12) & (uv.sum(axis=1) <= 1+1e-12)]
        distance[hits] = t[hits]
        target[hits] = j
    if np.any(target < 0) or np.any((rays * normals[target]).sum(axis=1) >= 0):
        raise ValueError("ray escaped or struck back face, check closed inward winding")
    return target


def _balance(area, raw):
    # Diagonal scaling preserves zero visibility and symmetric exchange.
    af = area[:, None]*raw
    exchange = (af+af.T)/2
    for _ in range(1000):
        total = exchange.sum(axis=1)
        if np.max(abs(total/area-1)) < 2e-13:
            return exchange/area[:, None]
        scale = np.sqrt(area/total)
        exchange *= np.outer(scale, scale)
    raise ValueError("unresolved reciprocal balance, refine rays or check geometry")


def solve(*, frame, vertices_m, triangles, patch, power=10, seed=0, method="rays"):
    """patch[i] is the zero-based thermal patch of inward triangle i."""
    v = np.asarray(vertices_m, float)
    ids = np.asarray(triangles)
    groups = np.asarray(patch)
    if (not isinstance(frame, str) or not frame.strip() or v.ndim != 2 or v.shape[1] != 3
            or not np.isfinite(v).all() or ids.ndim != 2 or ids.shape[1] != 3
            or not len(ids) or ids.dtype.kind not in 'iu' or ids.min() < 0 or ids.max() >= len(v)):
        raise ValueError("provide a frame, finite xyz vertices and valid triangle indices")
    if (groups.shape != (len(ids),) or groups.dtype.kind not in 'iu'
            or not np.array_equal(np.unique(groups), np.arange(len(np.unique(groups))))):
        raise ValueError("provide consecutive zero-based patch indices")
    if type(power) is not int or not 1 <= power <= 24 or type(seed) is not int or seed < 0:
        raise ValueError("integer power in 1..24 and nonnegative integer seed required")
    edges = Counter((a,b) for row in ids for a,b in zip(row, np.roll(row,-1)))
    if any(n != 1 or (b,a) not in edges for (a,b),n in edges.items()):
        raise ValueError("expected closed oriented manifold edges")
    tri = v[ids]
    sides = tri[:,1:] - tri[:,:1]
    cross = np.cross(sides[:,0], sides[:,1])
    length = np.linalg.norm(cross, axis=1)
    if np.any(length <= 1e-12*np.linalg.norm(sides, axis=2).max(axis=1)**2):
        raise ValueError("degenerate triangle")
    normals = cross/length[:,None]
    frames = np.linalg.pinv(sides)
    area = np.bincount(groups, weights=length/2)
    if method == "contour":
        from ._contour import factors
        raw = factors(v, ids, groups, normals, area)
        fine = _balance(area, raw)
        return dict(frame=frame, area_m2=area.tolist(), method=method,
                    raw_view_factors=raw.tolist(), view_factors=fine.tolist(),
                    max_closure_error=float(abs(raw.sum(axis=1)-1).max()),
                    max_correction=float(abs(raw-fine).max()))
    if method != "rays":
        raise ValueError("choose rays or contour")
    counts = np.zeros((2,len(area),len(area)))
    count = 2**power
    for i,(face,g) in enumerate(zip(tri,groups)):
        sampler = qmc.Sobol(4, scramble=True, seed=seed+i)
        tangent = sides[i,0]/np.linalg.norm(sides[i,0])
        transverse = np.cross(normals[i],tangent)
        batch = min(4096, count//2)
        for offset in range(0,count,batch):
            u,w,r,a = sampler.random(batch).T
            start = face[0]+np.sqrt(u[:,None])*(sides[i,0]+w[:,None]*(face[2]-face[1]))
            angle = 2*np.pi*a[:,None]
            rays = (np.sqrt(1-r[:,None])*normals[i] + np.sqrt(r[:,None]) *
                    (np.cos(angle)*tangent+np.sin(angle)*transverse))
            hit = _hits(start,rays,i,tri,normals,frames)
            counts[int(offset >= count//2),g] += length[i]/2*np.bincount(groups[hit], minlength=len(area))
    raw = counts.sum(axis=0)/count/area[:,None]
    fine = _balance(area, raw)
    return dict(frame=frame, area_m2=area.tolist(), rays_per_triangle=count, seed=seed,
                raw_view_factors=raw.tolist(), view_factors=fine.tolist(),
                max_half_change=float(abs(raw-2*counts[0]/count/area[:,None]).max()),
                max_correction=float(abs(raw-fine).max()))
